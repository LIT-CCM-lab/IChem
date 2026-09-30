// Unit tests of the ICCore topology / conformation model.
// Legacy molecules are read from test/dataset with ICMole and compared with
// their ICCore conversion.

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>

#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICCore/site_geometry.h"
#include "headers/ICCore/sites.h"
#include "headers/ICCore/topology_builder.h"
#include "headers/ICMole/atom.h"
#include "headers/ICMole/bond.h"
#include "headers/ICMole/chain.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"

using namespace ICCore;

namespace
{

int failures = 0;

#define CHECK(cond)                                                              \
    do {                                                                         \
        if (!(cond)) {                                                           \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #cond \
                      << std::endl;                                              \
            ++failures;                                                          \
        }                                                                        \
    } while (0)

const std::string PROTLIG = std::string(ICHEM_SOURCE_DIR) + "/test/dataset/protlig/";

bool contains(const std::vector<PerceptionStep>& log, const std::string& name)
{
    for (const PerceptionStep& step : log)
        if (step.name == name) return true;
    return false;
}

/** @brief First record of a MOL2 file, read and perceived as LegacyFileSource does */
void readLegacy(const std::string& path, unsigned int moleType, ICMole::Molecule& molecule)
{
    ICMole::MoleReader reader;
    reader.loadNewFile(path);
    reader.loadNextMolecule(molecule, moleType);
    molecule.checkMOL2();
    molecule.ringPerception();
}

/** @brief Every field of the conversion against the legacy molecule */
void testLegacyImport(const std::string& path, unsigned int moleType)
{
    ICMole::Molecule molecule(100, 100, moleType);
    readLegacy(path, moleType, molecule);
    const Record record = recordFromLegacy(molecule, {path, 0, molecule.getName()});
    const Topology& top = *record.topology;
    const Conformation& conf = record.conformation;

    CHECK(top.numAtoms() == molecule.numAtom());
    CHECK(conf.numAtoms() == molecule.numAtom());
    CHECK(top.numBonds() == molecule.numBonds());
    CHECK(top.numGroups() == molecule.numCycles());
    CHECK(conf.info().name == molecule.getName());

    std::unordered_map<const ICMole::Atom*, AtomIndex> index;
    for (auto it = molecule.firstAtom(); it != molecule.lastAtom(); ++it)
        index.emplace(*it, static_cast<AtomIndex>(index.size()));

    std::size_t nResidueAtoms = 0;
    for (ResidueIndex r = 0; r < top.numResidues(); ++r)
    {
        for (const AtomIndex a : top.residueAtoms(r)) CHECK(top.atomResidue(a) == r);
        nResidueAtoms += top.residueAtoms(r).size();
    }
    CHECK(nResidueAtoms == top.numAtoms());

    for (auto it = molecule.firstAtom(); it != molecule.lastAtom(); ++it)
    {
        const ICMole::Atom& atm = **it;
        const AtomIndex a = index.at(&atm);

        CHECK(top.atomName(a) == atm.getName());
        CHECK(top.atomType(a) == atm.getMOL2Type());
        CHECK(top.atomicNumber(a) == atm.getAtomicNum());
        CHECK(top.atomSerial(a) == static_cast<std::int32_t>(atm.getFNum()));
        CHECK(top.partialCharge(a) == atm.getPartialCharge());

        const Vec3 p = conf.position(a);
        CHECK(p.x == atm.fixpos.x && p.y == atm.fixpos.y && p.z == atm.fixpos.z);

        const AtomFlags flags = top.atomFlags(a);
        CHECK(flags.has(AtomFlag::AROMATIC)    == atm.props.isAromatic());
        CHECK(flags.has(AtomFlag::DONOR)       == atm.props.isDonor());
        CHECK(flags.has(AtomFlag::ACCEPTOR)    == atm.props.isAcceptor());
        CHECK(flags.has(AtomFlag::HYDROPHOBIC) == atm.props.isHydrophobic());
        CHECK(flags.has(AtomFlag::RING)        == atm.props.isInRing());

        const Residue& res = top.residue(top.atomResidue(a));
        CHECK(res.name == atm.getResidu()->getName());
        CHECK(res.number == atm.getResidu()->getFNum());
        CHECK(top.chainName(res.chain) == atm.getResidu()->getChainName());

        // Graph view: same neighbours in the same order as the legacy links
        const auto nbrs = top.neighbours(a);
        CHECK(nbrs.size() == atm.getNumBond());
        for (std::size_t k = 0; k < nbrs.size() && k < atm.getNumBond(); ++k)
        {
            CHECK(nbrs[k] == index.at(&atm.getAtomLinked(k)));
            const BondIndex b = top.atomBonds(a)[k];
            CHECK(top.bondBetween(a, nbrs[k]) == b);
            CHECK(top.bond(b).atom1 == a || top.bond(b).atom2 == a);
        }

        for (const GroupIndex g : top.atomGroups(a))
        {
            bool found = false;
            for (const AtomIndex ga : top.groupAtoms(g)) found = found || ga == a;
            CHECK(found);
        }
    }

    GroupIndex g = 0;
    for (auto itC = molecule.firstCycle(); itC != molecule.lastCycle(); ++itC, ++g)
    {
        const ICMole::Cycle& cycle = **itC;
        const auto atoms = top.groupAtoms(g);
        CHECK(top.group(g).kind == GroupKind::RING);
        CHECK(top.group(g).flags.has(GroupFlag::AROMATIC) == cycle.isAromatic());
        CHECK(atoms.size() == cycle.getNumAtom());
        for (std::size_t k = 0; k < atoms.size() && k < cycle.getNumAtom(); ++k)
            CHECK(atoms[k] == index.at(cycle.getAtom(k)));
    }

    CHECK(contains(top.perceptionLog(), "ICMole ring perception"));
    std::cout << "  " << path.substr(PROTLIG.size()) << ": " << top.numAtoms() << " atoms, "
              << top.numBonds() << " bonds, " << top.numResidues() << " residues, "
              << top.numChains() << " chains, " << top.numGroups() << " rings" << std::endl;
}

/** @brief Identical records of any file collapse into one entity per role */
void testRegistry()
{
    EntityRegistry registry;

    const std::string protein = PROTLIG + "1eou/protein.mol2";
    LegacyFileSource first(protein, MoleType::PROTEIN);
    LegacyFileSource second(protein, MoleType::PROTEIN);
    const auto refs1 = loadRecords(first, registry, EntityRole::RECEPTOR);
    const auto refs2 = loadRecords(second, registry, EntityRole::RECEPTOR);
    CHECK(refs1.size() == 1 && refs2.size() == 1);
    CHECK(registry.numEntities() == 1);
    CHECK(refs2.front() == (ConformationRef{0, 1}));
    CHECK(registry.entity(0).numConformations() == 2);

    const Conformation& c0 = registry.conformation({0, 0});
    const Conformation& c1 = registry.conformation({0, 1});
    CHECK(std::ranges::equal(c0.xs(), c1.xs()));
    CHECK(std::ranges::equal(c0.ys(), c1.ys()));
    CHECK(std::ranges::equal(c0.zs(), c1.zs()));
    CHECK(reinterpret_cast<std::uintptr_t>(c0.xs().data()) % 64 == 0);

    // Docking poses: one entity per distinct ligand
    LegacyFileSource poses1eou(PROTLIG + "1eou/redocked.mol2", MoleType::LIGAND);
    const auto poses = loadRecords(poses1eou, registry, EntityRole::LIGAND);
    CHECK(poses.size() == 30);
    CHECK(registry.numEntities() == 2);
    CHECK(registry.entity(1).numConformations() == 30);
    CHECK(registry.entity(1).role() == EntityRole::LIGAND);
    for (std::size_t i = 0; i < poses.size(); ++i)
    {
        CHECK(poses[i] == (ConformationRef{1, i}));
        CHECK(registry.conformation(poses[i]).info().record == i);
    }

    LegacyFileSource poses4d3j(PROTLIG + "4d3j/redocked.mol2", MoleType::LIGAND);
    const auto mixed = loadRecords(poses4d3j, registry, EntityRole::LIGAND);
    CHECK(mixed.size() == 60);
    CHECK(registry.numEntities() == 4);
    CHECK(registry.entity(2).numConformations() == 30);
    CHECK(registry.entity(3).numConformations() == 30);

    // Same topology, other role: never merged
    LegacyFileSource asLigand(protein, MoleType::PROTEIN);
    loadRecords(asLigand, registry, EntityRole::OTHER);
    CHECK(registry.numEntities() == 5);
    CHECK(registry.numConformations() == 2 + 30 + 60 + 1);

    // A conformation of the wrong size is refused and creates no entity
    bool thrown = false;
    try
    {
        registry.add(registry.entity(0).sharedTopology(), Conformation(3), EntityRole::LIGAND);
    }
    catch (const ICMole::MoleExcept&) { thrown = true; }
    CHECK(thrown);
    CHECK(registry.numEntities() == 5);
}

/** @brief Several legacy molecules as one record, and moving legacy atoms to a conformation */
void testLegacyEnsembleTools()
{
    const std::string ligand = PROTLIG + "1eou/ligand.mol2";
    ICMole::Molecule first(100, 100, MoleType::LIGAND);
    ICMole::Molecule second(100, 100, MoleType::LIGAND);
    readLegacy(ligand, MoleType::LIGAND, first);
    readLegacy(ligand, MoleType::LIGAND, second);

    const Record single = recordFromLegacy(first, {});
    const ICMole::Molecule* const both[] = {&first, &second};
    const Record merged = recordFromLegacy(both, {});
    const Topology& one = *single.topology;
    const Topology& two = *merged.topology;
    const AtomIndex n = static_cast<AtomIndex>(one.numAtoms());

    CHECK(two.numAtoms() == 2 * one.numAtoms());
    CHECK(two.numBonds() == 2 * one.numBonds());
    CHECK(two.numResidues() == 2 * one.numResidues());
    CHECK(two.numGroups() == 2 * one.numGroups());
    for (AtomIndex a = 0; a < n; ++a)
    {
        const auto nbrs = one.neighbours(a);
        const auto shifted = two.neighbours(a + n);
        CHECK(nbrs.size() == shifted.size());
        for (std::size_t k = 0; k < nbrs.size() && k < shifted.size(); ++k) CHECK(shifted[k] == nbrs[k] + n);
        CHECK(two.atomResidue(a) != two.atomResidue(a + n));
    }

    // Perceived annotations of the same topology
    CHECK(!one.annotationDifferences(*recordFromLegacy(second, {}).topology).any());
    bool thrown = false;
    try { one.annotationDifferences(two); }
    catch (const ICMole::MoleExcept&) { thrown = true; }
    CHECK(thrown);

    // Move the first pose of redocked.mol2 to its second pose
    LegacyFileSource poses(PROTLIG + "1eou/redocked.mol2", MoleType::LIGAND);
    Record pose1;
    Record pose2;
    CHECK(poses.next(pose1));
    const std::unique_ptr<ICMole::Molecule> molecule = poses.takeLastMolecule();
    CHECK(molecule != nullptr && poses.takeLastMolecule() == nullptr);
    CHECK(poses.next(pose2));
    CHECK(pose1.topology->sameIdentity(*pose2.topology));

    ICMole::Molecule* const moved[] = {molecule.get()};
    ICMole::Cycle& ring = **molecule->firstCycle();
    ring.getFixpos();  // cached centre of the first pose
    applyConformation(pose2.conformation, moved);

    AtomIndex a = 0;
    for (auto itA = molecule->firstAtom(); itA != molecule->lastAtom(); ++itA, ++a)
    {
        const Vec3 p = pose2.conformation.position(a);
        CHECK((*itA)->fixpos.x == p.x && (*itA)->fixpos.y == p.y && (*itA)->fixpos.z == p.z);
    }
    ICMole::Coords centre(0, 0, 0);
    for (auto itA = ring.first(); itA != ring.end(); ++itA) centre += (*itA)->fixpos;
    centre /= static_cast<double>(ring.getNumAtom());
    CHECK(ring.getFixpos().calcDist(centre) < 1e-9);  // recomputed, not the cached one

    thrown = false;
    try { applyConformation(Conformation(2), moved); }
    catch (const ICMole::MoleExcept&) { thrown = true; }
    CHECK(thrown);
}

bool same(const Vec3& v, const ICMole::Coords& c)
{
    return v.x == c.x && v.y == c.y && v.z == c.z;
}

/** @brief Site features and ring geometry against ICMole (exact arithmetic) */
void testSitesAndRingGeometry(const std::string& path, unsigned int moleType)
{
    ICMole::Molecule molecule(100, 100, moleType);
    readLegacy(path, moleType, molecule);
    const Record record = recordFromLegacy(molecule, {});
    const Topology& top = *record.topology;
    const SiteIndex sites(top);

    AtomIndex a = 0;
    std::size_t nDonors = 0, nSulfonamide = 0;
    for (auto it = molecule.firstAtom(); it != molecule.lastAtom(); ++it, ++a)
    {
        const ICMole::Atom& atm = **it;
        const Features f = sites.features(a);
        CHECK(f.has(Feature::DONOR)         == atm.props.isDonor());
        CHECK(f.has(Feature::ACCEPTOR)      == atm.props.isAcceptor());
        CHECK(f.has(Feature::WEAK_DONOR)    == atm.props.isweakDonor());
        CHECK(f.has(Feature::WEAK_ACCEPTOR) == atm.props.isweakAcceptor());
        CHECK(f.has(Feature::CATION)        == atm.props.isCation());
        CHECK(f.has(Feature::ANION)         == atm.props.isAnion());
        CHECK(f.has(Feature::HYDROPHOBIC)   == atm.props.isHydrophobic());
        CHECK(f.has(Feature::METAL)         == atm.props.isMetal());
        CHECK(f.has(Feature::HYDROGEN)      == atm.isHydrogen());
        CHECK(f.has(Feature::CARBON)        == atm.isCarbon());

        // Sulfonamide nitrogen rule of Interactions::checkMetalNitrogenSulfonamideCase
        bool linkedToSulfur = false;
        for (std::size_t i = 0; i < atm.getNumBond(); ++i) linkedToSulfur = linkedToSulfur || atm.getAtomLinked(i).isSulfur();
        CHECK(f.has(Feature::SULFONAMIDE_N) == (atm.isNitrogen() && linkedToSulfur));

        // Bonded hydrogens in the ICMole neighbour order
        std::vector<std::string> legacyH, siteH;
        for (std::size_t i = 0; i < atm.getNumBond(); ++i)
            if (atm.getAtomLinked(i).isHydrogen()) legacyH.push_back(atm.getAtomLinked(i).getName());
        for (const AtomIndex h : sites.hydrogens(a)) siteH.push_back(top.atomName(h));
        CHECK(legacyH == siteH);

        nDonors += f.has(Feature::DONOR);
        nSulfonamide += f.has(Feature::SULFONAMIDE_N);
    }
    CHECK(sites.atoms(Feature::DONOR).size() == nDonors);
    CHECK(sites.atoms(Feature::SULFONAMIDE_N).size() == nSulfonamide);

    // Aromatic rings: same rings, same order, same arithmetic as ICMole Cycle
    const RingGeometry rings(sites, record.conformation);
    std::size_t r = 0;
    for (auto itC = molecule.firstCycle(); itC != molecule.lastCycle(); ++itC)
    {
        ICMole::Cycle& cycle = **itC;
        if (!cycle.isAromatic()) continue;
        CHECK(r < rings.numRings());
        if (r >= rings.numRings()) break;

        cycle.calcVector();
        CHECK(same(rings.centroid(r), cycle.getFixpos()));
        CHECK(same(rings.normalPoint(r), cycle.getNormVector()));
        for (std::size_t k = 0; k < cycle.getNumAtom(); ++k)
            CHECK(same(rings.atomNormalPoint(r, k), cycle.getNormVector(k)));
        ++r;
    }
    CHECK(r == rings.numRings());
    std::cout << "  " << path.substr(PROTLIG.size()) << ": " << nDonors << " donors, "
              << nSulfonamide << " sulfonamide N, " << rings.numRings() << " aromatic rings" << std::endl;
}

/** @brief Ethanol, with optional changes to test the strict identity */
std::shared_ptr<const Topology> ethanol(const std::string& oxygenType = "O.3",
                                        BondOrder coBond = BondOrder::SINGLE,
                                        bool reverseBonds = false)
{
    TopologyBuilder builder;
    const ChainIndex c = builder.addChain("A");
    const ResidueIndex r = builder.addResidue("EOH", 1, c);
    const AtomIndex c1 = builder.addAtom({"C1", "C.3", 6, 1, 0.0, 0.0, r});
    const AtomIndex c2 = builder.addAtom({"C2", "C.3", 6, 2, 0.0, 0.0, r});
    const AtomIndex o  = builder.addAtom({"O", oxygenType, 8, 3, 0.0, 0.0, r});
    const AtomIndex h  = builder.addAtom({"H", "H", 1, 4, 0.0, 0.0, r});
    if (reverseBonds)
    {
        builder.addBond(h, o, BondOrder::SINGLE);
        builder.addBond(o, c2, coBond);
        builder.addBond(c2, c1, BondOrder::SINGLE);
    }
    else
    {
        builder.addBond(c1, c2, BondOrder::SINGLE);
        builder.addBond(c2, o, coBond);
        builder.addBond(o, h, BondOrder::SINGLE);
    }
    return builder.build();
}

void testIdentity()
{
    const auto reference = ethanol();
    CHECK(reference->sameIdentity(*ethanol()));
    CHECK(reference->identityHash() == ethanol()->identityHash());

    // Same bonds listed in another order: same topology
    CHECK(reference->sameIdentity(*ethanol("O.3", BondOrder::SINGLE, true)));

    CHECK(!reference->sameIdentity(*ethanol("O.2")));
    CHECK(!reference->sameIdentity(*ethanol("O.3", BondOrder::DOUBLE)));
    CHECK(reference->identityHash() != ethanol("O.2")->identityHash());

    CHECK(reference->bondBetween(1, 2) == 1);
    CHECK(reference->bondBetween(0, 3) == NO_INDEX);
    CHECK(reference->chainResidues(0).size() == 1);
}

/** @brief Marks oxygens as acceptors and O-H groups as hydroxyl motifs */
class HydroxylPerceiver final : public Perceiver
{
public:
    std::string      name()   const override { return "test hydroxyl"; }
    AnnotationSource source() const override { return AnnotationSource::CONNECTIVITY; }

    void perceive(const Conformation*, const PerceptionOptions&, AnnotationWriter& out) const override
    {
        const Topology& top = out.topology();
        for (AtomIndex a = 0; a < top.numAtoms(); ++a)
        {
            if (top.atomicNumber(a) != 8) continue;
            out.setAtomFlag(a, AtomFlag::ACCEPTOR);
            for (const AtomIndex n : top.neighbours(a))
                if (top.atomicNumber(n) == 1)
                {
                    const AtomIndex atoms[] = {a, n};
                    out.addGroup({GroupKind::MOTIF, "hydroxyl", top.atomResidue(a), source(), {}}, atoms);
                }
        }
    }
};

/** @brief Reads the groups of the previous step: hydroxyl oxygens are donors */
class DonorPerceiver final : public Perceiver
{
public:
    std::string      name()   const override { return "test donor"; }
    AnnotationSource source() const override { return AnnotationSource::CONNECTIVITY; }

    void perceive(const Conformation*, const PerceptionOptions&, AnnotationWriter& out) const override
    {
        const Topology& top = out.topology();
        for (AtomIndex a = 0; a < top.numAtoms(); ++a)
            for (const GroupIndex g : top.atomGroups(a))
                if (top.group(g).label == "hydroxyl" && top.atomicNumber(a) == 8)
                    out.setAtomFlag(a, AtomFlag::DONOR);
    }
};

/** @brief Needs coordinates */
class GeometryPerceiver final : public Perceiver
{
public:
    std::string      name()   const override { return "test geometry"; }
    AnnotationSource source() const override { return AnnotationSource::GEOMETRY; }

    void perceive(const Conformation* reference, const PerceptionOptions&, AnnotationWriter&) const override
    {
        if (reference == nullptr) throw ICMole::MoleExcept(5999999, "test", "no reference");
    }
};

void testPipeline()
{
    TopologyBuilder builder;
    const ChainIndex c = builder.addChain("A");
    const ResidueIndex r = builder.addResidue("MOH", 1, c);
    builder.addAtom({"C", "C.3", 6, 1, 0.0, 0.0, r});
    builder.addAtom({"O", "O.3", 8, 2, 0.0, 0.0, r});
    builder.addAtom({"H", "H", 1, 3, 0.0, 0.0, r});
    builder.addBond(0, 1, BondOrder::SINGLE);
    builder.addBond(1, 2, BondOrder::SINGLE);

    PerceptionPipeline pipeline;
    pipeline.add(std::make_shared<HydroxylPerceiver>()).add(std::make_shared<DonorPerceiver>());
    const Conformation reference(3);
    const auto top = builder.build(pipeline, &reference, PerceptionOptions{});

    CHECK(top->numGroups() == 1);
    CHECK(top->group(0).kind == GroupKind::MOTIF);
    CHECK(top->atomGroups(1).size() == 1 && top->atomGroups(2).size() == 1);
    CHECK(top->atomGroups(0).empty());
    CHECK(top->atomFlags(1).has(AtomFlag::ACCEPTOR));
    CHECK(top->atomFlags(1).has(AtomFlag::DONOR));
    CHECK(!top->atomFlags(0).has(AtomFlag::DONOR));
    CHECK(top->perceptionLog().size() == 2);
    CHECK(top->perceptionLog()[0].name == "test hydroxyl");
    CHECK(top->perceptionLog()[1].name == "test donor");
    CHECK(builder.numAtoms() == 0);  // builder reset by build()

    // A perceiver needing geometry fails without reference conformation
    TopologyBuilder other;
    other.addResidue("X", 1, other.addChain("A"));
    PerceptionPipeline geometry;
    geometry.add(std::make_shared<GeometryPerceiver>());
    bool thrown = false;
    try { other.build(geometry, nullptr, PerceptionOptions{}); }
    catch (const ICMole::MoleExcept&) { thrown = true; }
    CHECK(thrown);

    // Invalid input is refused
    thrown = false;
    try { TopologyBuilder b; b.addAtom({"C", "C.3", 6, 1, 0.0, 0.0, 0}); }
    catch (const ICMole::MoleExcept&) { thrown = true; }
    CHECK(thrown);
}

void testIndexTable()
{
    const std::uint32_t rows[] = {2, NO_INDEX, 0, 2};
    const IndexTable table = IndexTable::fromItemRows(rows, 3);
    CHECK(table.numRows() == 3);
    CHECK(table.row(0).size() == 1 && table.row(0)[0] == 2);
    CHECK(table.row(1).empty());
    CHECK(table.row(2).size() == 2 && table.row(2)[0] == 0 && table.row(2)[1] == 3);
}

}

int main()
{
    // Legacy reading needs the IChem data (HETLIST) of this source tree
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);

    try
    {
        testIndexTable();
        testIdentity();
        testPipeline();
        std::cout << "Legacy import:" << std::endl;
        testLegacyImport(PROTLIG + "1eou/protein.mol2", MoleType::PROTEIN);
        testLegacyImport(PROTLIG + "2rh1/protein.mol2", MoleType::PROTEIN);
        testLegacyImport(PROTLIG + "1eou/ligand.mol2", MoleType::LIGAND);
        testLegacyImport(PROTLIG + "4d3j/ligand.mol2", MoleType::LIGAND);
        testRegistry();
        testLegacyEnsembleTools();
        std::cout << "Sites and ring geometry:" << std::endl;
        testSitesAndRingGeometry(PROTLIG + "1eou/protein.mol2", MoleType::PROTEIN);
        testSitesAndRingGeometry(PROTLIG + "2rh1/protein.mol2", MoleType::PROTEIN);
        testSitesAndRingGeometry(PROTLIG + "1eou/ligand.mol2", MoleType::LIGAND);
        testSitesAndRingGeometry(PROTLIG + "4d3j/ligand.mol2", MoleType::LIGAND);
    }
    catch (ICMole::MoleExcept& e)
    {
        std::cerr << "Unexpected exception: " << e.getData() << std::endl;
        ++failures;
    }

    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " ICCore check(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] ICCore tests passed" << std::endl;
    return EXIT_SUCCESS;
}
