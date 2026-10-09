#include "headers/ICLegacyBridge/legacy_bridge.h"

#include <unordered_map>
#include <vector>

#include "headers/ICCore/topology_builder.h"
#include "headers/ICMole/atom.h"
#include "headers/ICMole/bond.h"
#include "headers/ICMole/chain.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICMole/moledata.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"

using ICMole::MoleExcept;

namespace ICLegacyBridge
{

using namespace ICCore;

namespace
{

BondOrder bondOrderFromLegacy(unsigned int bondType)
{
    switch (bondType)
    {
    case BondType::SINGLE:   return BondOrder::SINGLE;
    case BondType::DOUBLE:   return BondOrder::DOUBLE;
    case BondType::TRIPLE:   return BondOrder::TRIPLE;
    case BondType::AROMATIC: return BondOrder::AROMATIC;
    case BondType::AMIDE:    return BondOrder::AMIDE;
    case BondType::DUMMY:    return BondOrder::DUMMY;
    default:                 return BondOrder::UNKNOWN;
    }
}

ResidueClass residueClassFromLegacy(unsigned int resType)
{
    switch (resType)
    {
    case ResType::STD_AA:     return ResidueClass::STANDARD_AMINO_ACID;
    case ResType::MOD_AA:     return ResidueClass::MODIFIED_AMINO_ACID;
    case ResType::NUCLEIC:    return ResidueClass::NUCLEIC;
    case ResType::COFACTOR:   return ResidueClass::COFACTOR;
    case ResType::METAL:      return ResidueClass::METAL;
    case ResType::ION:        return ResidueClass::ION;
    case ResType::WATER:      return ResidueClass::WATER;
    case ResType::LIGAND:     return ResidueClass::LIGAND;
    case ResType::PROSTHETIC: return ResidueClass::PROSTHETIC;
    case ResType::ORGANOMET:  return ResidueClass::ORGANOMETALLIC;
    case ResType::SUGAR:      return ResidueClass::SUGAR;
    case ResType::UNWANTED:   return ResidueClass::UNWANTED;
    default:                  return ResidueClass::UNKNOWN;
    }
}

AtomFlags flagsFromLegacy(const ICMole::PhysProp& props)
{
    AtomFlags flags;
    flags.set(AtomFlag::AROMATIC,       props.isAromatic());
    flags.set(AtomFlag::ACCEPTOR,       props.isAcceptor());
    flags.set(AtomFlag::DONOR,          props.isDonor());
    flags.set(AtomFlag::CATION,         props.isCation());
    flags.set(AtomFlag::ANION,          props.isAnion());
    flags.set(AtomFlag::HYDROPHOBIC,    props.isHydrophobic());
    flags.set(AtomFlag::APOLAR,         props.isApolar());
    flags.set(AtomFlag::METAL_ACCEPTOR, props.isMetalA());
    flags.set(AtomFlag::METAL,          props.isMetal());
    flags.set(AtomFlag::DUMMY,          props.isDummy());
    flags.set(AtomFlag::RING,           props.isInRing());
    flags.set(AtomFlag::SUBSTITUENT,    props.isSubstituent());
    flags.set(AtomFlag::SCAFFOLD,       props.isScaffold());
    flags.set(AtomFlag::LINKER,         props.isLinker());
    flags.set(AtomFlag::WEAK_DONOR,     props.isweakDonor());
    flags.set(AtomFlag::WEAK_ACCEPTOR,  props.isweakAcceptor());
    return flags;
}

}



Record recordFromLegacy(std::span<const ICMole::Molecule* const> molecules,
                        ConformationInfo info,
                        const LegacyPreparation& prepared)
{
    TopologyBuilder builder;

    // Legacy objects are only looked up by address, never iterated in address
    // order: indices follow the molecule lists.
    std::unordered_map<const ICMole::Chain*, ChainIndex>    chains;
    std::unordered_map<const ICMole::Residu*, ResidueIndex> residues;
    std::unordered_map<const ICMole::Atom*, AtomIndex>      atoms;

    const auto chainIndex = [&](const ICMole::Chain* chain) {
        const auto it = chains.find(chain);
        if (it != chains.end()) return it->second;
        const ChainIndex c = builder.addChain(chain != nullptr ? chain->getName() : std::string());
        chains.emplace(chain, c);
        return c;
    };

    // Residues outside the molecule list (the "UNK" placeholder of atoms
    // without substructure) are added when first used
    bool residueLists = true;  // residues of the molecule lists first
    const auto residueIndex = [&](const ICMole::Residu* res) {
        const auto it = residues.find(res);
        if (it != residues.end()) return it->second;

        ResidueIndex r;
        if (res == nullptr)
        {
            r = builder.addResidue("UNK", 0, chainIndex(nullptr), true);
        }
        else
        {
            r = builder.addResidue(res->getName(), res->getFNum(), chainIndex(res->getChain()), !residueLists);
            if (prepared.residueTypes)
                builder.setResidueClass(r, residueClassFromLegacy(res->getResType()),
                                        AnnotationSource::INPUT_NAME);
        }
        residues.emplace(res, r);
        return r;
    };

    std::size_t numAtoms = 0;
    for (const ICMole::Molecule* molecule : molecules)
    {
        for (auto itC = molecule->firstChain(); itC != molecule->lastChain(); ++itC) chainIndex(*itC);
        for (auto itR = molecule->firstResidu(); itR != molecule->lastResidu(); ++itR) residueIndex(*itR);
        numAtoms += molecule->numAtom();
    }
    residueLists = false;

    Conformation conformation(numAtoms, std::move(info));
    atoms.reserve(numAtoms);
    for (const ICMole::Molecule* molecule : molecules)
    {
    builder.startMolecule();
    for (auto itA = molecule->firstAtom(); itA != molecule->lastAtom(); ++itA)
    {
        const ICMole::Atom& atm = **itA;

        AtomInput input;
        input.name          = atm.getName();
        input.type          = atm.getMOL2Type();
        input.atomicNumber  = static_cast<std::uint8_t>(atm.getAtomicNum());
        input.serial        = static_cast<std::int32_t>(atm.getFNum());
        input.partialCharge = atm.getPartialCharge();
        input.formalCharge  = atm.getFormalCharge();
        input.residue       = residueIndex(atm.getResidu());

        const AtomIndex a = builder.addAtom(std::move(input));
        if (prepared.atomTypes || prepared.rings) builder.setAtomFlags(a, flagsFromLegacy(atm.props));
        conformation.setPosition(a, {atm.fixpos.x, atm.fixpos.y, atm.fixpos.z});
        atoms.emplace(&atm, a);
    }
    }

    for (const ICMole::Molecule* molecule : molecules)
    for (auto itB = molecule->firstBond(); itB != molecule->lastBond(); ++itB)
    {
        const ICMole::Bond& bd = **itB;
        builder.addBond(atoms.at(&bd.getAtom1()), atoms.at(&bd.getAtom2()),
                        bondOrderFromLegacy(bd.getBondType()));
    }

    if (prepared.atomTypes)
        builder.logStep("ICMole MOL2 type checking: atom properties", AnnotationSource::INPUT_TYPE);
    if (prepared.residueTypes)
        builder.logStep("ICMole residue types: residue names", AnnotationSource::INPUT_NAME);

    if (prepared.rings)
    {
        std::vector<AtomIndex> ringAtoms;
        for (const ICMole::Molecule* molecule : molecules)
        for (auto itC = molecule->firstCycle(); itC != molecule->lastCycle(); ++itC)
        {
            const ICMole::Cycle& cycle = **itC;

            if (cycle.getNumAtom() == 0) continue;

            AtomGroup ring;
            ring.kind    = GroupKind::RING;
            ring.label   = "ring";
            ring.source  = AnnotationSource::CONNECTIVITY;
            ring.residue = residueIndex(cycle.getAtom(0)->getResidu());
            ring.flags.set(GroupFlag::AROMATIC, cycle.isAromatic());

            ringAtoms.clear();
            for (auto itA = cycle.first(); itA != cycle.end(); ++itA)
            {
                ringAtoms.push_back(atoms.at(*itA));
                // A ring spanning several residues (e.g. disulfide macrocycle) has no residue
                if (residueIndex((*itA)->getResidu()) != ring.residue) ring.residue = NO_INDEX;
            }

            builder.addGroup(std::move(ring), ringAtoms);
        }

        builder.logStep("ICMole ring perception", AnnotationSource::CONNECTIVITY);
        if (ICMole::Molecule::getAromaticityMode() == ICMole::AromaticityMode::SP2_PLANAR)
            builder.logStep("ICMole aromaticity: sp2 and planar rings", AnnotationSource::GEOMETRY);
        else
            builder.logStep("ICMole aromaticity: ring bond count", AnnotationSource::INPUT_TYPE);
    }

    Record record;
    record.topology     = builder.build();
    record.conformation = std::move(conformation);
    return record;
}

Record recordFromLegacy(const ICMole::Molecule& molecule,
                        ConformationInfo info,
                        const LegacyPreparation& prepared)
{
    const ICMole::Molecule* const molecules[] = {&molecule};
    return recordFromLegacy(molecules, std::move(info), prepared);
}

void applyConformation(const Conformation& conformation,
                       std::span<ICMole::Molecule* const> molecules)
{
    std::size_t numAtoms = 0;
    for (const ICMole::Molecule* molecule : molecules) numAtoms += molecule->numAtom();
    if (numAtoms != conformation.numAtoms())
        throw MoleExcept(5040301, "ICCore::applyConformation",
                         "Conformation of " + std::to_string(conformation.numAtoms())
                         + " atoms for molecules of " + std::to_string(numAtoms));

    AtomIndex a = 0;
    for (ICMole::Molecule* molecule : molecules)
    {
        for (auto itA = molecule->firstAtom(); itA != molecule->lastAtom(); ++itA, ++a)
        {
            const Vec3 p = conformation.position(a);
            (*itA)->fixpos.setCoords(p.x, p.y, p.z);
        }
        molecule->coordinatesChanged();
    }
}

EntityRole roleFromMoleType(unsigned int moleType)
{
    switch (moleType)
    {
    case MoleType::PROTEIN:
    case MoleType::NUCLEIC: return EntityRole::RECEPTOR;
    case MoleType::LIGAND:  return EntityRole::LIGAND;
    default:                return EntityRole::OTHER;
    }
}



////////////////////////////////////////////////////////////////////////////////
////////////////////////////// LEGACY FILE SOURCE ///////////////////////////////
////////////////////////////////////////////////////////////////////////////////

LegacyFileSource::LegacyFileSource(const std::string& path, unsigned int moleType)
    : reader_(std::make_unique<ICMole::MoleReader>()), path_(path), moleType_(moleType)
{
    reader_->loadNewFile(path);
    const unsigned int format = reader_->get_format_file();
    if (format != FileFormat::MOL2 && format != FileFormat::PDB)
        throw MoleExcept(5040201, "ICCore::LegacyFileSource", "Unsupported format for " + path);
}

LegacyFileSource::~LegacyFileSource() = default;

bool LegacyFileSource::next(Record& record)
{
    const bool isMOL2 = reader_->get_format_file() == FileFormat::MOL2;

    lastMolecule_.reset();
    while (!reader_->isEOF())
    {
        auto molecule = std::make_unique<ICMole::Molecule>(100, 100, moleType_);
        if (isMOL2)
        {
            reader_->loadNextMolecule(*molecule, moleType_);
            molecule->checkMOL2();
            molecule->ringPerception();
        }
        else
        {
            reader_->loadPDB(*molecule, moleType_);
        }

        if (molecule->numAtom() == 0) continue;  // as MoleReader::loadInComplex

        LegacyPreparation prepared;
        prepared.atomTypes    = isMOL2;
        prepared.residueTypes = isMOL2;
        prepared.rings        = isMOL2;

        record = recordFromLegacy(*molecule, {path_, numRecords_, molecule->getName()}, prepared);
        lastMolecule_ = std::move(molecule);
        ++numRecords_;
        return true;
    }
    return false;
}

std::unique_ptr<ICMole::Molecule> LegacyFileSource::takeLastMolecule()
{
    return std::move(lastMolecule_);
}



////////////////////////////////////////////////////////////////////////////////
//////////////////////////// FORMATS WITHOUT READER /////////////////////////////
////////////////////////////////////////////////////////////////////////////////

std::optional<Record> readLegacyReceptor(const std::string& path)
{
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    ICMole::Complex complex;
    ICMole::MoleReader reader;
    reader.loadNewFile(path);
    reader.loadInComplex(complex, MoleType::PROTEIN);
    if (complex.getMole(MoleType::PROTEIN) == nullptr) return std::nullopt;

    const std::vector<const ICMole::Molecule*> molecules(complex.firstMole(), complex.lastMole());
    LegacyPreparation prepared;
    prepared.atomTypes    = false;
    prepared.residueTypes = false;
    prepared.rings        = false;
    return recordFromLegacy(molecules, {path, 0, molecules.front()->getName()}, prepared);
}

std::unique_ptr<RecordSource> openLegacyLigands(const std::string& path)
{
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();
    return std::make_unique<LegacyFileSource>(path, MoleType::LIGAND);
}

}
