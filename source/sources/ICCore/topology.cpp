#include "headers/ICCore/topology_builder.h"

#include <algorithm>
#include <bit>
#include <tuple>
#include <type_traits>

#include "headers/ICCore/error.h"

using ICCore::Error;

namespace ICCore
{

namespace
{

/** @brief FNV-1a 64 bits: deterministic across runs (no pointer, no std::hash) */
class Fnv1a
{
public:
    void bytes(const void* data, std::size_t size)
    {
        const auto* p = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < size; ++i)
        {
            hash_ ^= p[i];
            hash_ *= 1099511628211ull;
        }
    }

    template <class T>
    void value(const T& v)
    {
        static_assert(std::is_trivially_copyable_v<T>);
        bytes(&v, sizeof(T));
    }

    void real(double v)
    {
        if (v == 0.0) v = 0.0;  // -0.0 and 0.0 compare equal: same hash
        value(std::bit_cast<std::uint64_t>(v));
    }

    void text(const std::string& s)
    {
        value(static_cast<std::uint64_t>(s.size()));
        bytes(s.data(), s.size());
    }

    std::uint64_t result() const { return hash_; }

private:
    std::uint64_t hash_ = 14695981039346656037ull;
};

std::uint32_t toIndex(std::size_t n)
{
    if (n >= NO_INDEX)
        throw Error(5010101, "ICCore::Topology", "Too many elements for 32 bits indices");
    return static_cast<std::uint32_t>(n);
}

}



////////////////////////////////////////////////////////////////////////////////
///////////////////////////////// INDEX TABLE //////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

void IndexTable::appendRow(std::span<const std::uint32_t> values)
{
    values_.insert(values_.end(), values.begin(), values.end());
    offsets_.push_back(toIndex(values_.size()));
}

IndexTable IndexTable::fromItemRows(std::span<const std::uint32_t> itemRow, std::size_t numRows)
{
    std::vector<std::uint32_t> offsets(numRows + 1, 0);
    for (const std::uint32_t row : itemRow)
        if (row != NO_INDEX) ++offsets[row + 1];
    for (std::size_t r = 0; r < numRows; ++r) offsets[r + 1] += offsets[r];

    std::vector<std::uint32_t> values(offsets[numRows]);
    std::vector<std::uint32_t> cursor(offsets.begin(), offsets.end() - 1);
    for (std::size_t item = 0; item < itemRow.size(); ++item)
        if (itemRow[item] != NO_INDEX) values[cursor[itemRow[item]]++] = toIndex(item);

    return fromParts(std::move(offsets), std::move(values));
}

IndexTable IndexTable::fromParts(std::vector<std::uint32_t> offsets, std::vector<std::uint32_t> values)
{
    if (offsets.empty() || offsets.front() != 0 || offsets.back() != values.size()
            || !std::is_sorted(offsets.begin(), offsets.end()))
        throw Error(5010201, "ICCore::IndexTable::fromParts", "Inconsistent offsets");

    IndexTable table;
    table.offsets_ = std::move(offsets);
    table.values_  = std::move(values);
    return table;
}



////////////////////////////////////////////////////////////////////////////////
////////////////////////////////// TOPOLOGY /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

BondIndex Topology::bondBetween(AtomIndex a, AtomIndex b) const
{
    if (neighbours(b).size() < neighbours(a).size()) std::swap(a, b);

    const auto atoms = neighbours(a);
    const auto bonds = atomBonds(a);
    for (std::size_t i = 0; i < atoms.size(); ++i)
        if (atoms[i] == b) return bonds[i];
    return NO_INDEX;
}

void Topology::buildIndexes()
{
    // Graph: neighbours of each atom in bond order (same order as the legacy
    // Atom::atomlinked list)
    const std::size_t nAtoms = numAtoms();
    std::vector<std::uint32_t> offsets(nAtoms + 1, 0);
    for (const Bond& bd : bonds_)
    {
        ++offsets[bd.atom1 + 1];
        ++offsets[bd.atom2 + 1];
    }
    for (std::size_t a = 0; a < nAtoms; ++a) offsets[a + 1] += offsets[a];

    std::vector<std::uint32_t> atoms(offsets[nAtoms]);
    std::vector<std::uint32_t> bonds(offsets[nAtoms]);
    std::vector<std::uint32_t> cursor(offsets.begin(), offsets.end() - 1);
    for (std::size_t b = 0; b < bonds_.size(); ++b)
    {
        const Bond& bd = bonds_[b];
        atoms[cursor[bd.atom1]]   = bd.atom2;
        bonds[cursor[bd.atom1]++] = toIndex(b);
        atoms[cursor[bd.atom2]]   = bd.atom1;
        bonds[cursor[bd.atom2]++] = toIndex(b);
    }
    neighbours_ = IndexTable::fromParts(offsets, std::move(atoms));
    atomBonds_  = IndexTable::fromParts(std::move(offsets), std::move(bonds));

    residueAtoms_ = IndexTable::fromItemRows(atomResidue_, numResidues());

    std::vector<std::uint32_t> residueChain(numResidues());
    for (std::size_t r = 0; r < numResidues(); ++r) residueChain[r] = residues_[r].chain;
    chainResidues_ = IndexTable::fromItemRows(residueChain, numChains());
}

void Topology::buildGroupIndex()
{
    const std::size_t nAtoms = numAtoms();
    std::vector<std::uint32_t> offsets(nAtoms + 1, 0);
    for (std::size_t g = 0; g < numGroups(); ++g)
        for (const AtomIndex a : groupAtoms(toIndex(g))) ++offsets[a + 1];
    for (std::size_t a = 0; a < nAtoms; ++a) offsets[a + 1] += offsets[a];

    std::vector<std::uint32_t> groups(offsets[nAtoms]);
    std::vector<std::uint32_t> cursor(offsets.begin(), offsets.end() - 1);
    for (std::size_t g = 0; g < numGroups(); ++g)
        for (const AtomIndex a : groupAtoms(toIndex(g))) groups[cursor[a]++] = toIndex(g);

    atomGroups_ = IndexTable::fromParts(std::move(offsets), std::move(groups));
}

std::vector<Bond> Topology::canonicalBonds() const
{
    std::vector<Bond> canonical(bonds_);
    for (Bond& bd : canonical)
        if (bd.atom2 < bd.atom1) std::swap(bd.atom1, bd.atom2);

    std::sort(canonical.begin(), canonical.end(), [](const Bond& l, const Bond& r) {
        return std::tie(l.atom1, l.atom2, l.order) < std::tie(r.atom1, r.atom2, r.order);
    });
    return canonical;
}

std::uint64_t Topology::computeIdentityHash() const
{
    Fnv1a h;
    h.value(static_cast<std::uint64_t>(numAtoms()));
    h.value(static_cast<std::uint64_t>(numResidues()));
    h.value(static_cast<std::uint64_t>(numChains()));
    h.value(static_cast<std::uint64_t>(numBonds()));

    for (std::size_t a = 0; a < numAtoms(); ++a)
    {
        h.value(atomicNumber_[a]);
        h.text(atomName_[a]);
        h.text(atomType_[a]);
        h.value(atomSerial_[a]);
        h.real(partialCharge_[a]);
        h.real(formalCharge_[a]);
        h.value(atomResidue_[a]);
    }
    for (const Residue& res : residues_)
    {
        h.text(res.name);
        h.value(res.number);
        h.value(res.chain);
        h.value(static_cast<std::uint8_t>(res.placeholder));
    }
    for (const std::string& chain : chainNames_) h.text(chain);
    h.value(static_cast<std::uint64_t>(numMolecules()));
    for (const AtomIndex start : moleculeStart_) h.value(start);
    for (const Bond& bd : canonicalBonds())
    {
        h.value(bd.atom1);
        h.value(bd.atom2);
        h.value(static_cast<std::uint8_t>(bd.order));
    }
    return h.result();
}

bool Topology::sameIdentity(const Topology& other) const
{
    if (identityHash_ != other.identityHash_) return false;

    const auto sameResidue = [](const Residue& l, const Residue& r) {
        return l.name == r.name && l.number == r.number && l.chain == r.chain && l.placeholder == r.placeholder;
    };
    const auto sameBond = [](const Bond& l, const Bond& r) {
        return l.atom1 == r.atom1 && l.atom2 == r.atom2 && l.order == r.order;
    };

    return atomicNumber_  == other.atomicNumber_
        && atomName_      == other.atomName_
        && atomType_      == other.atomType_
        && atomSerial_    == other.atomSerial_
        && partialCharge_ == other.partialCharge_
        && formalCharge_  == other.formalCharge_
        && atomResidue_   == other.atomResidue_
        && chainNames_    == other.chainNames_
        && moleculeStart_ == other.moleculeStart_
        && std::equal(residues_.begin(), residues_.end(),
                      other.residues_.begin(), other.residues_.end(), sameResidue)
        && std::ranges::equal(canonicalBonds(), other.canonicalBonds(), sameBond);
}

AnnotationDifferences Topology::annotationDifferences(const Topology& other) const
{
    if (!sameIdentity(other))
        throw Error(5010801, "ICCore::Topology::annotationDifferences",
                         "Annotations of topologies of different identities");

    AnnotationDifferences diff;
    for (std::size_t a = 0; a < numAtoms(); ++a)
        if (atomFlags_[a] != other.atomFlags_[a] || perceivedCharge_[a] != other.perceivedCharge_[a]) ++diff.atoms;

    for (std::size_t r = 0; r < numResidues(); ++r)
        if (residues_[r].residueClass != other.residues_[r].residueClass) ++diff.residues;

    const std::size_t common = std::min(numGroups(), other.numGroups());
    diff.groups = std::max(numGroups(), other.numGroups()) - common;
    for (std::size_t g = 0; g < common; ++g)
    {
        const AtomGroup& l = groups_[g];
        const AtomGroup& r = other.groups_[g];
        const auto la = groupAtoms(toIndex(g));
        const auto ra = other.groupAtoms(toIndex(g));
        if (l.kind != r.kind || l.label != r.label || l.flags != r.flags
                || !std::equal(la.begin(), la.end(), ra.begin(), ra.end()))
            ++diff.groups;
    }
    return diff;
}

void Topology::setResidueClass(ResidueIndex r, ResidueClass residueClass, AnnotationSource source)
{
    if (r >= numResidues())
        throw Error(5010601, "ICCore::Topology::setResidueClass", "Unknown residue");
    residues_[r].residueClass = residueClass;
    residues_[r].classSource  = source;
}

GroupIndex Topology::addGroup(AtomGroup group, std::span<const AtomIndex> atoms)
{
    if (atoms.empty())
        throw Error(5010701, "ICCore::Topology::addGroup", "Empty atom group");
    for (const AtomIndex a : atoms)
        if (a >= numAtoms())
            throw Error(5010702, "ICCore::Topology::addGroup", "Unknown atom in group");
    if (group.residue != NO_INDEX && group.residue >= numResidues())
        throw Error(5010703, "ICCore::Topology::addGroup", "Unknown residue for group");

    groups_.push_back(std::move(group));
    groupAtoms_.appendRow(atoms);
    return toIndex(groups_.size() - 1);
}



////////////////////////////////////////////////////////////////////////////////
////////////////////////////// ANNOTATION WRITER ////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

void AnnotationWriter::setAtomFlag(AtomIndex atom, AtomFlag flag, bool on)
{
    if (atom >= topology_.numAtoms())
        throw Error(5020101, "ICCore::AnnotationWriter::setAtomFlag", "Unknown atom");
    topology_.atomFlags_[atom].set(flag, on);
}

void AnnotationWriter::setPerceivedCharge(AtomIndex atom, std::int8_t charge)
{
    if (atom >= topology_.numAtoms())
        throw Error(5020102, "ICCore::AnnotationWriter::setPerceivedCharge", "Unknown atom");
    topology_.perceivedCharge_[atom] = charge;
}

void AnnotationWriter::setResidueClass(ResidueIndex residue, ResidueClass residueClass, AnnotationSource source)
{
    topology_.setResidueClass(residue, residueClass, source);
}

GroupIndex AnnotationWriter::addGroup(AtomGroup group, std::span<const AtomIndex> atoms)
{
    return topology_.addGroup(std::move(group), atoms);
}

PerceptionPipeline& PerceptionPipeline::add(std::shared_ptr<const Perceiver> perceiver)
{
    if (!perceiver)
        throw Error(5020201, "ICCore::PerceptionPipeline::add", "No perceiver given");
    perceivers_.push_back(std::move(perceiver));
    return *this;
}

bool PerceptionPipeline::validFor(const Topology& topology, const Conformation& conformation,
                                  const PerceptionOptions& options) const
{
    for (const auto& perceiver : perceivers_)
        if (perceiver->readsConformation(options) && !perceiver->sameResult(topology, conformation, options))
            return false;
    return true;
}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////// TOPOLOGY BUILDER ////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

TopologyBuilder::TopologyBuilder() : topology_(new Topology()) {}

std::size_t TopologyBuilder::numAtoms()    const { return topology_->numAtoms(); }
std::size_t TopologyBuilder::numResidues() const { return topology_->numResidues(); }
std::size_t TopologyBuilder::numChains()   const { return topology_->numChains(); }

ChainIndex TopologyBuilder::addChain(std::string name)
{
    topology_->chainNames_.push_back(std::move(name));
    return toIndex(topology_->chainNames_.size() - 1);
}

ResidueIndex TopologyBuilder::addResidue(std::string name, std::int32_t number, ChainIndex chain, bool placeholder)
{
    if (chain >= numChains())
        throw Error(5010301, "ICCore::TopologyBuilder::addResidue", "Unknown chain");

    Residue res;
    res.name   = std::move(name);
    res.number = number;
    res.chain  = chain;
    res.placeholder = placeholder;
    topology_->residues_.push_back(std::move(res));
    return toIndex(topology_->residues_.size() - 1);
}

AtomIndex TopologyBuilder::addAtom(AtomInput atom)
{
    if (atom.residue >= numResidues())
        throw Error(5010401, "ICCore::TopologyBuilder::addAtom",
                         "Unknown residue for atom " + atom.name);

    Topology& t = *topology_;
    t.atomicNumber_.push_back(atom.atomicNumber);
    t.atomName_.push_back(std::move(atom.name));
    t.atomType_.push_back(std::move(atom.type));
    t.atomSerial_.push_back(atom.serial);
    t.partialCharge_.push_back(atom.partialCharge);
    t.formalCharge_.push_back(atom.formalCharge);
    t.atomResidue_.push_back(atom.residue);
    t.atomFlags_.emplace_back();
    return toIndex(t.numAtoms() - 1);
}

BondIndex TopologyBuilder::addBond(AtomIndex atom1, AtomIndex atom2, BondOrder order)
{
    if (atom1 >= numAtoms() || atom2 >= numAtoms())
        throw Error(5010402, "ICCore::TopologyBuilder::addBond", "Unknown atom");
    if (atom1 == atom2)
        throw Error(5010403, "ICCore::TopologyBuilder::addBond", "Bond between an atom and itself");

    topology_->bonds_.push_back({atom1, atom2, order});
    return toIndex(topology_->bonds_.size() - 1);
}

void TopologyBuilder::startMolecule()
{
    topology_->moleculeStart_.push_back(static_cast<AtomIndex>(topology_->numAtoms()));
}

void TopologyBuilder::setAtomFlags(AtomIndex atom, AtomFlags flags)
{
    if (atom >= numAtoms())
        throw Error(5010404, "ICCore::TopologyBuilder::setAtomFlags", "Unknown atom");
    topology_->atomFlags_[atom] = flags;
}

void TopologyBuilder::setResidueClass(ResidueIndex residue, ResidueClass residueClass, AnnotationSource source)
{
    topology_->setResidueClass(residue, residueClass, source);
}

GroupIndex TopologyBuilder::addGroup(AtomGroup group, std::span<const AtomIndex> atoms)
{
    return topology_->addGroup(std::move(group), atoms);
}

void TopologyBuilder::logStep(std::string name, AnnotationSource source)
{
    topology_->perceptionLog_.push_back({std::move(name), source});
}

std::shared_ptr<const Topology> TopologyBuilder::build(const PerceptionPipeline& pipeline,
                                                       const Conformation* reference,
                                                       const PerceptionOptions& options)
{
    if (reference != nullptr && reference->numAtoms() != numAtoms())
        throw Error(5010501, "ICCore::TopologyBuilder::build",
                         "Reference conformation does not match the number of atoms");

    std::unique_ptr<Topology> topology = std::move(topology_);
    topology_.reset(new Topology());
    if (topology->moleculeStart_.empty()) topology->moleculeStart_.push_back(0);
    topology->perceivedCharge_.assign(topology->numAtoms(), 0);

    topology->buildIndexes();
    topology->buildGroupIndex();

    AnnotationWriter writer(*topology);
    for (const auto& perceiver : pipeline.perceivers())
    {
        perceiver->perceive(reference, options, writer);
        topology->perceptionLog_.push_back({perceiver->name(), perceiver->source()});
        topology->buildGroupIndex();  // next steps may look up the groups of an atom
    }

    topology->identityHash_ = topology->computeIdentityHash();
    return std::shared_ptr<const Topology>(std::move(topology));
}

std::shared_ptr<const Topology> TopologyBuilder::build()
{
    return build(PerceptionPipeline{}, nullptr, PerceptionOptions{});
}

}
