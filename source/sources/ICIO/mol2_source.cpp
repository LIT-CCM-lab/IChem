#include "headers/ICIO/mol2_source.h"

#include <algorithm>
#include <exception>
#include <string_view>
#include <utility>
#include <vector>

#include "headers/ICCore/parallel.h"
#include "headers/ICCore/topology_builder.h"

namespace ICIO
{

namespace
{

/** @brief Residue placeholder of the atoms whose substructure is not found */
constexpr std::uint32_t PLACEHOLDER = ICCore::NO_INDEX;

}

ICCore::Record buildRecord(std::span<const Mol2Molecule> molecules, ICCore::ConformationInfo info,
                           const ICCore::PerceptionPipeline* pipeline, const ICCore::PerceptionOptions& options)
{
    ICCore::TopologyBuilder builder;

    // Chains, then residues, of each molecule
    std::vector<std::vector<ICCore::ResidueIndex>> residues(molecules.size());
    std::size_t numAtoms = 0;
    for (std::size_t m = 0; m < molecules.size(); ++m)
    {
        std::vector<ICCore::ChainIndex> chains;
        for (const std::string& chain : molecules[m].chains) chains.push_back(builder.addChain(chain));
        for (const Mol2Molecule::Residue& residue : molecules[m].residues)
            residues[m].push_back(builder.addResidue(residue.name, residue.number, chains[residue.chain]));
        numAtoms += molecules[m].atoms.size();
    }

    // Atoms; the placeholder residue of a molecule is created when first used
    ICCore::Conformation conformation(numAtoms, std::move(info));
    std::vector<std::size_t> offsets;
    ICCore::AtomIndex a = 0;
    for (std::size_t m = 0; m < molecules.size(); ++m)
    {
        offsets.push_back(a);
        builder.startMolecule();
        ICCore::ResidueIndex placeholder = ICCore::NO_INDEX;
        for (const Mol2Molecule::Atom& atom : molecules[m].atoms)
        {
            ICCore::ResidueIndex residue;
            if (atom.residue != PLACEHOLDER)
            {
                residue = residues[m][atom.residue];
            }
            else
            {
                if (placeholder == ICCore::NO_INDEX)
                    placeholder = builder.addResidue("UNK", 1000, builder.addChain("XX"), true);
                residue = placeholder;
            }

            ICCore::AtomInput input;
            input.name          = atom.name;
            input.type          = atom.type;
            input.atomicNumber  = atom.atomicNumber;
            input.serial        = atom.serial;
            input.partialCharge = atom.charge;
            input.residue       = residue;
            builder.addAtom(std::move(input));
            conformation.setPosition(a++, atom.position);
        }
    }

    for (std::size_t m = 0; m < molecules.size(); ++m)
        for (const Mol2Molecule::Bond& bond : molecules[m].bonds)
            builder.addBond(static_cast<ICCore::AtomIndex>(offsets[m] + bond.atom1),
                            static_cast<ICCore::AtomIndex>(offsets[m] + bond.atom2), bond.order);

    ICCore::Record record;
    record.topology = pipeline != nullptr ? builder.build(*pipeline, &conformation, options) : builder.build();
    record.conformation = std::move(conformation);
    return record;
}

namespace
{

/** @brief Where the perception warnings of the current thread go (Mol2Source::Recorder) */
thread_local ICCore::WarningList* perceptionWarnings = nullptr;

/** @brief Records read ahead with several threads */
constexpr std::size_t CHUNK = 1024;

/** @brief Same molecule but for the positions and the name: same topology */
bool sameStructure(const Mol2Molecule& a, const Mol2Molecule& b)
{
    if (a.chains != b.chains || a.residues.size() != b.residues.size() || a.atoms.size() != b.atoms.size()
        || a.bonds.size() != b.bonds.size())
        return false;
    for (std::size_t r = 0; r < a.residues.size(); ++r)
        if (a.residues[r].name != b.residues[r].name || a.residues[r].number != b.residues[r].number
            || a.residues[r].chain != b.residues[r].chain)
            return false;
    for (std::size_t i = 0; i < a.atoms.size(); ++i)
    {
        const Mol2Molecule::Atom& x = a.atoms[i];
        const Mol2Molecule::Atom& y = b.atoms[i];
        if (x.name != y.name || x.type != y.type || x.atomicNumber != y.atomicNumber || x.serial != y.serial
            || !(x.charge == y.charge) || x.residue != y.residue)
            return false;
    }
    for (std::size_t k = 0; k < a.bonds.size(); ++k)
        if (a.bonds[k].atom1 != b.bonds[k].atom1 || a.bonds[k].atom2 != b.bonds[k].atom2
            || a.bonds[k].order != b.bonds[k].order)
            return false;
    return true;
}

}

/** @brief The diagnostics of the pipeline: the warnings of a perception go to the record perceived */
class Mol2Source::Recorder final : public ICCore::Diagnostics
{
public:
    void warning(std::string_view origin, const std::string& message) override
    {
        if (perceptionWarnings != nullptr) perceptionWarnings->warning(origin, message);
    }
};

/** @brief A record read ahead */
struct Mol2Source::Pending
{
    Mol2Text             text;
    Mol2Molecule         molecule;
    ICCore::WarningList  warnings;            // of the reading and conventions
    ICCore::WarningList  perception;          // of the perception
    std::exception_ptr   error;               // after its warnings
    bool                 empty     = false;   // no atom: skipped
    bool                 candidate = false;   // structure of the record before: may share its topology
    ICCore::Record       record;              // its conformation, and its topology when perceived
};

Mol2Source::Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline,
                       ICCore::PerceptionOptions options, ICCore::Diagnostics* diagnostics)
    : reader_(path), path_(path), diagnostics_(diagnostics), pipeline_(std::move(pipeline)), options_(options)
{
}

Mol2Source::Mol2Source(const std::string& path, const PipelineFactory& factory, ICCore::PerceptionOptions options,
                       ICCore::Diagnostics* diagnostics, unsigned threads)
    : reader_(path), path_(path), diagnostics_(diagnostics), recorder_(std::make_unique<Recorder>()),
      pipeline_(factory(recorder_.get())), options_(options), threads_(std::max(1u, threads))
{
}

Mol2Source::~Mol2Source() = default;

void Mol2Source::perceive(Pending& pending) const
{
    perceptionWarnings = &pending.perception;
    try
    {
        ICCore::ConformationInfo info = pending.record.conformation.info();
        pending.record = buildRecord({&pending.molecule, 1}, std::move(info), pipeline_.get(), options_);
    }
    catch (...)
    {
        pending.error = std::current_exception();
    }
    perceptionWarnings = nullptr;
}

bool Mol2Source::readChunk()
{
    pending_.clear();
    position_ = 0;
    const std::size_t size = threads_ > 1 ? CHUNK : 1;
    while (pending_.size() < size)
    {
        Pending pending;
        if (!reader_.nextText(pending.text)) break;
        pending_.push_back(std::move(pending));
    }
    if (pending_.empty()) return false;

    // 1. Blocks and conventions
    ICCore::parallelFor(pending_.size(), threads_, [&](std::size_t k) {
        Pending& p = pending_[k];
        try
        {
            Mol2Record mol2;
            reader_.parse(p.text, mol2);
            p.molecule = applyLegacyConventions(std::move(mol2), &p.warnings);
            p.empty    = p.molecule.atoms.empty();
        }
        catch (...)
        {
            p.error = std::current_exception();
        }
        p.text = Mol2Text{};
    });

    // 2. Record indices, and the records of the structure of the record
    //    before them (up to the first error: nothing after it is given)
    std::size_t index = numRecords_;
    std::size_t given = 0;  // records up to the first error included
    const Mol2Molecule* before = hasPrevious_ ? &previous_ : nullptr;
    for (Pending& p : pending_)
    {
        ++given;
        if (p.error) break;
        if (p.empty) continue;
        p.candidate = before != nullptr && sameStructure(p.molecule, *before);
        before = &p.molecule;
        p.record.conformation = ICCore::Conformation(p.molecule.atoms.size(), {path_, index++, p.molecule.name});
    }

    // 3. Perception of the records starting a structure; conformations of the others
    ICCore::parallelFor(given, threads_, [&](std::size_t k) {
        Pending& p = pending_[k];
        if (p.error || p.empty) return;
        if (!p.candidate)
        {
            perceive(p);
            return;
        }
        for (ICCore::AtomIndex a = 0; a < p.molecule.atoms.size(); ++a)
            p.record.conformation.setPosition(a, p.molecule.atoms[a].position);
    });
    return true;
}

bool Mol2Source::next(ICCore::Record& record)
{
    if (!recorder_)
    {
        // Every record perceived, one after the other
        while (true)
        {
            Mol2Record mol2;
            if (!reader_.next(mol2)) return false;
            const Mol2Molecule molecule = applyLegacyConventions(std::move(mol2), diagnostics_);
            if (molecule.atoms.empty()) continue;
            record = buildRecord({&molecule, 1}, {path_, numRecords_, molecule.name}, pipeline_.get(), options_);
            ++numRecords_;
            return true;
        }
    }

    while (true)
    {
        if (position_ == pending_.size() && !readChunk()) return false;
        Pending& p = pending_[position_++];

        p.warnings.giveTo(diagnostics_);
        if (p.error && p.perception.empty()) std::rethrow_exception(p.error);
        if (p.empty) continue;

        if (p.candidate)
        {
            // Another conformation of the structure of the record before
            if (pipeline_ == nullptr || pipeline_->validFor(*previousTopology_, p.record.conformation, options_))
            {
                previousPerception_.giveTo(diagnostics_);
                p.record.topology = previousTopology_;
            }
            else
            {
                perceive(p);
                p.candidate = false;
            }
        }
        p.perception.giveTo(diagnostics_);
        if (p.error) std::rethrow_exception(p.error);

        if (!p.candidate)
        {
            previousTopology_   = p.record.topology;
            previousPerception_ = std::move(p.perception);
            previous_           = std::move(p.molecule);
            hasPrevious_        = true;
        }
        record = std::move(p.record);
        ++numRecords_;
        return true;
    }
}

ICCore::Record readMol2Receptor(const std::string& path, const ICCore::PerceptionPipeline* pipeline,
                                const ICCore::PerceptionOptions& options, ICCore::Diagnostics* diagnostics)
{
    Mol2Reader reader(path);
    std::vector<Mol2Molecule> molecules;
    for (Mol2Record mol2; reader.next(mol2); mol2 = Mol2Record{})
    {
        Mol2Molecule molecule = applyLegacyConventions(std::move(mol2), diagnostics);
        if (!molecule.atoms.empty()) molecules.push_back(std::move(molecule));
    }

    const std::string name = molecules.empty() ? std::string() : molecules.front().name;
    return buildRecord(molecules, {path, 0, name}, pipeline, options);
}

}
