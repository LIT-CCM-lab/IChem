// Unit tests of the pharmacophore perception (ICPharm), on test/dataset
// receptors and ligands converted from ICMole.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "headers/ICLegacyBridge/legacy_bridge.h"
#include "headers/ICCore/error.h"
#include "headers/ICCore/site_geometry.h"
#include "headers/ICCore/sites.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"
#include "headers/ICCore/topology_builder.h"
#include "headers/ICPerceive/formal_charge.h"
#include "headers/ICPharm/perception.h"
#include "headers/ICPharm/rules.h"

using namespace ICPharm;
using ICCore::Feature;

namespace
{

int failures = 0;

#define CHECK(...)                                                                     \
    do {                                                                               \
        if (!(__VA_ARGS__)) {                                                          \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #__VA_ARGS__ \
                      << std::endl;                                                    \
            ++failures;                                                                \
        }                                                                              \
    } while (0)

const std::string PROTLIG = std::string(ICHEM_SOURCE_DIR) + "/test/dataset/protlig/";

bool same(const Vec3& a, const Vec3& b)
{
    return a.x == b.x && a.y == b.y && a.z == b.z;
}

/** @brief Receptor file as the IFP ensemble mode reads it */
ICCore::Record readReceptor(const std::string& path)
{
    ICMole::Complex complex;
    ICMole::MoleReader reader;
    reader.loadNewFile(path);
    reader.loadInComplex(complex, MoleType::PROTEIN);
    const std::vector<const ICMole::Molecule*> molecules(complex.firstMole(), complex.lastMole());
    return ICLegacyBridge::recordFromLegacy(molecules, {path, 0, ""});
}

ICCore::Record readFirstLigand(const std::string& path)
{
    ICLegacyBridge::LegacyFileSource source(path, MoleType::LIGAND);
    ICCore::Record record;
    source.next(record);
    return record;
}

/** @brief Atoms of a type in the set, by anchor, in perception order */
std::vector<AtomIndex> anchors(const PharmacophoreSet& set, PharmacophoreType type)
{
    std::vector<AtomIndex> atoms;
    for (const PharmacophoreIndex p : set.ofType(type)) atoms.push_back(set.anchor(p));
    return atoms;
}

std::vector<AtomIndex> featureAtoms(const ICCore::SiteIndex& sites, Feature feature, bool noMetal = false)
{
    std::vector<AtomIndex> atoms;
    for (const AtomIndex a : sites.atoms(feature))
        if (!noMetal || !sites.features(a).has(Feature::METAL)) atoms.push_back(a);
    return atoms;
}

std::vector<AtomIndex> heavyNeighbours(const ICCore::Topology& top, AtomIndex a)
{
    std::vector<AtomIndex> atoms;
    for (const AtomIndex n : top.neighbours(a))
        if (top.atomicNumber(n) != 1) atoms.push_back(n);
    return atoms;
}

/** @brief Halogen bond donors and acceptors, by brute force */
std::vector<AtomIndex> halogenAtoms(const ICCore::SiteIndex& sites, bool donors)
{
    const ICCore::Topology& top = sites.topology();
    std::vector<AtomIndex> atoms;
    for (AtomIndex a = 0; a < top.numAtoms(); ++a)
    {
        const std::uint8_t z = top.atomicNumber(a);
        const std::size_t n = top.neighbours(a).size();
        if (donors ? (z == 17 || z == 35 || z == 53) && n == 1 && heavyNeighbours(top, a).size() == 1
                   : sites.features(a).has(Feature::ACCEPTOR) || (z == 16 && n <= 2 && top.perceivedCharge(a) <= 0))
            atoms.push_back(a);
    }
    return atoms;
}

/** @brief Atoms giving the directions of an atom pharmacophore */
std::vector<AtomIndex> expectedDirections(const ICCore::SiteIndex& sites, PharmacophoreType type, AtomIndex a)
{
    switch (type)
    {
    case PharmacophoreType::HB_DONOR:
    case PharmacophoreType::WEAK_HB_DONOR:
        return {sites.hydrogens(a).begin(), sites.hydrogens(a).end()};
    case PharmacophoreType::HALOGEN_DONOR:
    case PharmacophoreType::HALOGEN_ACCEPTOR:
        return heavyNeighbours(sites.topology(), a);
    default:
        return {};
    }
}

/** @brief Default definitions against the atom features and the ring geometry */
void testDefaults(const ICCore::Record& record)
{
    const ICCore::Topology& top = *record.topology;
    const ICCore::Conformation& conf = record.conformation;
    const ICCore::SiteIndex sites(top);
    const PharmacophoreSet set = PerceptionRules::defaults().perceive(sites, conf);

    CHECK(anchors(set, PharmacophoreType::HB_DONOR)         == featureAtoms(sites, Feature::DONOR));
    CHECK(anchors(set, PharmacophoreType::HB_ACCEPTOR)      == featureAtoms(sites, Feature::ACCEPTOR));
    CHECK(anchors(set, PharmacophoreType::WEAK_HB_DONOR)    == featureAtoms(sites, Feature::WEAK_DONOR));
    CHECK(anchors(set, PharmacophoreType::WEAK_HB_ACCEPTOR) == featureAtoms(sites, Feature::WEAK_ACCEPTOR));
    CHECK(anchors(set, PharmacophoreType::CATION)           == featureAtoms(sites, Feature::CATION, true));
    CHECK(anchors(set, PharmacophoreType::ANION)            == featureAtoms(sites, Feature::ANION));
    CHECK(anchors(set, PharmacophoreType::METAL)            == featureAtoms(sites, Feature::METAL));
    CHECK(anchors(set, PharmacophoreType::METAL_ACCEPTOR)   == featureAtoms(sites, Feature::ACCEPTOR));
    CHECK(anchors(set, PharmacophoreType::HYDROPHOBIC)      == featureAtoms(sites, Feature::HYDROPHOBIC));
    CHECK(set.ofType(PharmacophoreType::AROMATIC_RING).size() == sites.aromaticRings().size());
    CHECK(anchors(set, PharmacophoreType::HALOGEN_DONOR)    == halogenAtoms(sites, true));
    CHECK(anchors(set, PharmacophoreType::HALOGEN_ACCEPTOR) == halogenAtoms(sites, false));

    for (PharmacophoreIndex p = 0; p < set.size(); ++p)
    {
        if (set.type(p) == PharmacophoreType::AROMATIC_RING) continue;
        const AtomIndex a = set.anchor(p);
        CHECK(set.orderKey(p) == a);
        CHECK(set.residue(p) == top.atomResidue(a));
        CHECK(same(set.point(p), conf.position(a)));
        CHECK(set.members(p).size() == 1 && set.members(p)[0] == a);

        const std::vector<AtomIndex> directions = expectedDirections(sites, set.type(p), a);
        CHECK(set.numDirections(p) == directions.size());
        for (std::size_t k = 0; k < std::min(directions.size(), set.numDirections(p)); ++k)
        {
            CHECK(set.directionAtom(p, k) == directions[k]);
            CHECK(same(set.directionEnd(p, k), conf.position(directions[k])));
        }
    }

    // Rings: the legacy Cycle geometry, after all atoms in the order keys
    const ICCore::RingGeometry rings(sites, conf);
    const auto ringSet = set.ofType(PharmacophoreType::AROMATIC_RING);
    for (std::size_t r = 0; r < ringSet.size(); ++r)
    {
        const PharmacophoreIndex p = ringSet[r];
        const auto atoms = top.groupAtoms(sites.aromaticRings()[r]);
        CHECK(set.anchor(p) == ICCore::NO_INDEX);
        CHECK(set.orderKey(p) == top.numAtoms() + r);
        CHECK(std::ranges::equal(set.members(p), atoms));
        CHECK(set.residue(p) == top.atomResidue(atoms[0]));
        CHECK(same(set.point(p), rings.centroid(r)));
        CHECK(set.numDirections(p) == atoms.size() + 1);
        CHECK(same(set.directionEnd(p, 0), rings.normalPoint(r)));
        for (std::size_t k = 0; k < atoms.size(); ++k)
        {
            CHECK(set.directionAtom(p, k + 1) == atoms[k]);
            CHECK(same(set.directionEnd(p, k + 1), rings.atomNormalPoint(r, k)));
        }
    }
}

/** @brief Same pharmacophores, coordinates of the located types bit-equal, NaN for the others */
void checkSameSet(const PharmacophoreSet& actual, const PharmacophoreSet& expected, const PharmacophoreNeeds& needs)
{
    CHECK(actual.size() == expected.size());
    if (actual.size() != expected.size()) return;
    for (PharmacophoreIndex p = 0; p < expected.size(); ++p)
    {
        CHECK(actual.type(p) == expected.type(p));
        CHECK(actual.residue(p) == expected.residue(p));
        CHECK(actual.anchor(p) == expected.anchor(p));
        CHECK(actual.orderKey(p) == expected.orderKey(p));
        CHECK(std::ranges::equal(actual.members(p), expected.members(p)));
        CHECK(actual.numDirections(p) == expected.numDirections(p));
        const bool located = needs.has(expected.type(p));
        CHECK(located ? same(actual.point(p), expected.point(p)) : std::isnan(actual.point(p).x));
        for (std::size_t k = 0; k < expected.numDirections(p); ++k)
        {
            CHECK(actual.directionAtom(p, k) == expected.directionAtom(p, k));
            CHECK(located ? same(actual.directionEnd(p, k), expected.directionEnd(p, k))
                          : std::isnan(actual.directionEnd(p, k).x));
        }
    }
}

/**
 * @brief One model per topology, located in several conformations: the same
 * sets as perceiving each conformation, and only the types asked for
 */
void testModel(const ICCore::Record& record)
{
    const ICCore::SiteIndex sites(*record.topology);
    const PerceptionRules rules = PerceptionRules::defaults();
    CHECK(!rules.dependsOnCoordinates());
    const std::shared_ptr<const PharmacophoreModel> model = rules.model(sites);

    // The record, and a moved copy of it
    ICCore::Conformation moved(record.conformation.numAtoms());
    for (AtomIndex a = 0; a < moved.numAtoms(); ++a)
    {
        const Vec3 p = record.conformation.position(a);
        moved.setPosition(a, {p.y + 1.5, p.z - 2.25, p.x * 0.5});
    }
    for (const ICCore::Conformation* conf : std::initializer_list<const ICCore::Conformation*>{&record.conformation, &moved})
    {
        const PharmacophoreSet expected = rules.perceive(sites, *conf);
        checkSameSet(PharmacophoreSet(model, *conf), expected, PharmacophoreNeeds::all());

        PharmacophoreNeeds some;
        some.add(PharmacophoreType::HYDROPHOBIC).add(PharmacophoreType::AROMATIC_RING);
        const PharmacophoreSet part(model, *conf, some);
        CHECK(part.located() == some);
        checkSameSet(part, expected, some);
        checkSameSet(PharmacophoreSet(model, *conf, PharmacophoreNeeds()), expected, PharmacophoreNeeds());
    }

    // Rules looking at the environment need a conformation
    PerceptionOptions options;
    options.hydrophobicEnvironment = true;
    const PerceptionRules environment = PerceptionRules::defaults(options);
    CHECK(environment.dependsOnCoordinates());
    unsigned int code = 0;
    try
    {
        environment.model(sites);
    }
    catch (ICCore::Error& e)
    {
        code = e.getCode();
    }
    CHECK(code == 5070101);
    checkSameSet(PharmacophoreSet(environment.model(sites, {}, &record.conformation), record.conformation),
                 environment.perceive(sites, record.conformation), PharmacophoreNeeds::all());

    // A conformation of another topology
    code = 0;
    try
    {
        PharmacophoreSet(model, ICCore::Conformation(record.conformation.numAtoms() + 1));
    }
    catch (ICCore::Error& e)
    {
        code = e.getCode();
    }
    CHECK(code == 5070201);
}

/** @brief A region keeps exactly the pharmacophores anchored in it, unchanged */
void testRegion(const ICCore::Record& record)
{
    const ICCore::Topology& top = *record.topology;
    const ICCore::SiteIndex sites(top);
    const PerceptionRules rules = PerceptionRules::defaults();
    const PharmacophoreSet full = rules.perceive(sites, record.conformation);

    std::vector<std::uint8_t> region(top.numAtoms(), 0);
    for (AtomIndex a = 0; a < top.numAtoms(); ++a) region[a] = top.atomResidue(a) % 2 == 0;
    const PharmacophoreSet part = rules.perceive(sites, record.conformation, region);

    std::size_t expected = 0;
    for (PharmacophoreIndex p = 0; p < full.size(); ++p)
    {
        const auto members = full.members(p);
        const bool kept = std::any_of(members.begin(), members.end(), [&](AtomIndex a) { return region[a] != 0; });
        if (!kept) continue;

        // Same pharmacophore, at the next position of the same type
        const auto partOfType = part.ofType(full.type(p));
        const auto fullOfType = full.ofType(full.type(p));
        std::size_t rank = 0;
        for (const PharmacophoreIndex q : fullOfType)
        {
            if (q == p) break;
            const auto m = full.members(q);
            if (std::any_of(m.begin(), m.end(), [&](AtomIndex a) { return region[a] != 0; })) ++rank;
        }
        CHECK(rank < partOfType.size());
        if (rank >= partOfType.size()) continue;
        const PharmacophoreIndex q = partOfType[rank];
        CHECK(std::ranges::equal(part.members(q), members));
        CHECK(same(part.point(q), full.point(p)));
        CHECK(part.numDirections(q) == full.numDirections(p));
        ++expected;
    }
    CHECK(part.size() == expected);
}

/** @brief Environment test of HydrophobicAtom against a brute-force count */
void testEnvironment(const ICCore::Record& record)
{
    const ICCore::Topology& top = *record.topology;
    const ICCore::Conformation& conf = record.conformation;
    const ICCore::SiteIndex sites(top);
    PerceptionOptions options;
    options.hydrophobicEnvironment = true;
    const PharmacophoreSet set = PerceptionRules::defaults(options).perceive(sites, conf);

    std::vector<AtomIndex> expected;
    for (const AtomIndex a : sites.atoms(Feature::HYDROPHOBIC))
    {
        std::size_t n = 0, hydrophobic = 0;
        const Vec3 pa = conf.position(a);
        for (AtomIndex b = 0; b < top.numAtoms(); ++b)
        {
            if (sites.features(b).has(Feature::HYDROGEN)) continue;
            const Vec3 pb = conf.position(b);
            // Squared distance as NeighborSearch (nanoflann) computes it
            double d2 = 0.0, diff = pa.x - pb.x;
            d2 += diff * diff; diff = pa.y - pb.y;
            d2 += diff * diff; diff = pa.z - pb.z;
            d2 += diff * diff;
            if (d2 >= 4.5 * 4.5) continue;
            ++n;
            if (sites.features(b).has(Feature::HYDROPHOBIC)) ++hydrophobic;
        }
        if (n != 0 && 100.0 * static_cast<double>(hydrophobic) / static_cast<double>(n) > 50.0) expected.push_back(a);
    }
    CHECK(anchors(set, PharmacophoreType::HYDROPHOBIC) == expected);
    CHECK(expected.size() < sites.atoms(Feature::HYDROPHOBIC).size());
}

/**
 * @brief Formal charges from the explicit valence, and the metal acceptors
 * they give: sulfonamide N(-), thiolate S(-), ammonium N(+), neutral NH2
 */
void testCharges()
{
    using ICCore::AtomFlag;
    using ICCore::BondOrder;

    // S(=O)(=O)(C)N(-)H, plus C-S(-), plus N+H3-C, plus C-NH2 (neutral)
    ICCore::TopologyBuilder builder;
    const ICCore::ChainIndex chain = builder.addChain("A");
    const ICCore::ResidueIndex residue = builder.addResidue("LIG", 1, chain);
    std::size_t n = 0;
    auto atom = [&](std::uint8_t z, const char* type) {
        return builder.addAtom({"X" + std::to_string(n++), type, z, static_cast<std::int32_t>(n), 0.0, 0.0, residue});
    };
    const AtomIndex s = atom(16, "S.o2"), o1 = atom(8, "O.2"), o2 = atom(8, "O.2"), c = atom(6, "C.3");
    const AtomIndex nAnion = atom(7, "N.3"), h1 = atom(1, "H");
    builder.addBond(s, o1, BondOrder::DOUBLE);
    builder.addBond(s, o2, BondOrder::DOUBLE);
    builder.addBond(s, c, BondOrder::SINGLE);
    builder.addBond(s, nAnion, BondOrder::SINGLE);
    builder.addBond(nAnion, h1, BondOrder::SINGLE);
    const AtomIndex c2 = atom(6, "C.3"), thiolate = atom(16, "S.3");
    builder.addBond(c2, thiolate, BondOrder::SINGLE);
    const AtomIndex ammonium = atom(7, "N.4"), c3 = atom(6, "C.3");
    builder.addBond(ammonium, c3, BondOrder::SINGLE);
    for (int k = 0; k < 3; ++k) builder.addBond(ammonium, atom(1, "H"), BondOrder::SINGLE);
    const AtomIndex amine = atom(7, "N.3"), c4 = atom(6, "C.3");
    builder.addBond(amine, c4, BondOrder::SINGLE);
    for (int k = 0; k < 2; ++k) builder.addBond(amine, atom(1, "H"), BondOrder::SINGLE);
    for (const AtomIndex o : {o1, o2})
    {
        ICCore::AtomFlags f;
        f.set(AtomFlag::ACCEPTOR);
        builder.setAtomFlags(o, f);
    }

    ICCore::PerceptionPipeline pipeline;
    pipeline.add(std::make_shared<ICPerceive::FormalChargePerceiver>());
    ICCore::Conformation conf(builder.numAtoms());
    const auto top = builder.build(pipeline, &conf, {});

    CHECK(top->perceivedCharge(nAnion) == -1);
    CHECK(top->perceivedCharge(thiolate) == -1);
    CHECK(top->perceivedCharge(ammonium) == 1);
    CHECK(top->perceivedCharge(amine) == 0);
    CHECK(top->perceivedCharge(s) == 0);   // valence 6: no charge
    CHECK(top->perceivedCharge(o1) == 0);

    const ICCore::SiteIndex sites(*top);
    const PharmacophoreSet set = PerceptionRules::defaults().perceive(sites, conf);
    CHECK(anchors(set, PharmacophoreType::METAL_ACCEPTOR) == std::vector<AtomIndex>{o1, o2, nAnion, thiolate});

    // Without any hydrogen, no charge is perceived
    ICCore::TopologyBuilder bare;
    const ICCore::ChainIndex bareChain = bare.addChain("A");
    const ICCore::ResidueIndex bareResidue = bare.addResidue("LIG", 1, bareChain);
    const AtomIndex bareN = bare.addAtom({"N1", "N.3", 7, 1, 0.0, 0.0, bareResidue});
    const AtomIndex bareC = bare.addAtom({"C1", "C.3", 6, 2, 0.0, 0.0, bareResidue});
    bare.addBond(bareN, bareC, BondOrder::SINGLE);
    ICCore::Conformation bareConf(2);
    CHECK(bare.build(pipeline, &bareConf, {})->perceivedCharge(bareN) == 0);
}

/**
 * @brief Halogen bond donors (C-Cl, C-Br, C-I; not F, iodide, H-Cl or a
 * halogen with two neighbours) and acceptors (H-bond acceptors, divalent
 * sulfur; not sulfoxide or sulfone), with their direction atoms
 */
void testHalogens()
{
    using ICCore::BondOrder;

    ICCore::TopologyBuilder builder;
    const ICCore::ChainIndex chain = builder.addChain("A");
    const ICCore::ResidueIndex residue = builder.addResidue("LIG", 1, chain);
    std::size_t n = 0;
    auto atom = [&](std::uint8_t z, const char* type) {
        return builder.addAtom({"X" + std::to_string(n++), type, z, static_cast<std::int32_t>(n), 0.0, 0.0, residue});
    };
    auto bonded = [&](AtomIndex x, std::uint8_t z, const char* type) {
        const AtomIndex a = atom(z, type);
        builder.addBond(x, a, BondOrder::SINGLE);
        return a;
    };

    const AtomIndex c1 = atom(6, "C.ar"), cl = bonded(c1, 17, "Cl");
    const AtomIndex c2 = atom(6, "C.3"),  br = bonded(c2, 35, "Br");
    const AtomIndex c3 = atom(6, "C.ar"), io = bonded(c3, 53, "I");
    const AtomIndex c4 = atom(6, "C.3");
    bonded(c4, 9, "F");
    atom(53, "I");                                        // iodide
    const AtomIndex hcl = atom(17, "Cl");
    bonded(hcl, 1, "H");
    const AtomIndex bridge = atom(17, "Cl");              // two neighbours
    bonded(bridge, 6, "C.3");
    bonded(bridge, 6, "C.3");

    const AtomIndex c5 = atom(6, "C.2"), o = atom(8, "O.2");
    builder.addBond(c5, o, BondOrder::DOUBLE);
    const AtomIndex water = atom(8, "O.3");
    bonded(water, 1, "H");
    bonded(water, 1, "H");
    const AtomIndex c6 = atom(6, "C.3"), thioether = bonded(c6, 16, "S.3");
    const AtomIndex c7 = bonded(thioether, 6, "C.3");
    const AtomIndex c8 = atom(6, "C.3"), thiol = bonded(c8, 16, "S.3");
    bonded(thiol, 1, "H");
    const AtomIndex sulfoxide = atom(16, "S.O");
    bonded(sulfoxide, 6, "C.3");
    bonded(sulfoxide, 6, "C.3");
    builder.addBond(sulfoxide, atom(8, "O.2"), BondOrder::DOUBLE);
    const AtomIndex sulfone = atom(16, "S.O2");
    bonded(sulfone, 6, "C.3");
    bonded(sulfone, 6, "C.3");
    builder.addBond(sulfone, atom(8, "O.2"), BondOrder::DOUBLE);
    builder.addBond(sulfone, atom(8, "O.2"), BondOrder::DOUBLE);

    for (const AtomIndex a : {o, water})
    {
        ICCore::AtomFlags f;
        f.set(ICCore::AtomFlag::ACCEPTOR);
        builder.setAtomFlags(a, f);
    }
    ICCore::PerceptionPipeline pipeline;
    pipeline.add(std::make_shared<ICPerceive::FormalChargePerceiver>());
    ICCore::Conformation conf(builder.numAtoms());
    const auto top = builder.build(pipeline, &conf, {});
    const ICCore::SiteIndex sites(*top);
    const PharmacophoreSet set = PerceptionRules::defaults().perceive(sites, conf);

    CHECK(anchors(set, PharmacophoreType::HALOGEN_DONOR) == std::vector<AtomIndex>{cl, br, io});
    CHECK(anchors(set, PharmacophoreType::HALOGEN_ACCEPTOR) == std::vector<AtomIndex>{o, water, thioether, thiol});

    auto directions = [&](PharmacophoreType type, std::size_t k) {
        std::vector<AtomIndex> atoms;
        const PharmacophoreIndex p = set.ofType(type)[k];
        for (std::size_t d = 0; d < set.numDirections(p); ++d) atoms.push_back(set.directionAtom(p, d));
        return atoms;
    };
    CHECK(directions(PharmacophoreType::HALOGEN_DONOR, 0) == std::vector<AtomIndex>{c1});
    CHECK(directions(PharmacophoreType::HALOGEN_DONOR, 2) == std::vector<AtomIndex>{c3});
    CHECK(directions(PharmacophoreType::HALOGEN_ACCEPTOR, 0) == std::vector<AtomIndex>{c5});
    CHECK(directions(PharmacophoreType::HALOGEN_ACCEPTOR, 1).empty());
    CHECK(directions(PharmacophoreType::HALOGEN_ACCEPTOR, 2) == (std::vector<AtomIndex>{c6, c7}));
    CHECK(directions(PharmacophoreType::HALOGEN_ACCEPTOR, 3) == std::vector<AtomIndex>{c8});

    // The sulfur acceptors are halogen bond acceptors only
    CHECK(anchors(set, PharmacophoreType::HB_ACCEPTOR) == (std::vector<AtomIndex>{o, water}));
}

}

int main()
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    try
    {
        testCharges();
        testHalogens();
        for (const char* entry : {"1eou", "2rh1", "4d3j"})
        {
            const ICCore::Record receptor = readReceptor(PROTLIG + entry + "/protein.mol2");
            const ICCore::Record ligand   = readFirstLigand(PROTLIG + entry + "/redocked.mol2");
            testDefaults(receptor);
            testDefaults(ligand);
            testRegion(receptor);
            testEnvironment(receptor);
            testModel(receptor);
            testModel(ligand);
        }
    }
    catch (ICMole::MoleExcept& e)
    {
        std::cerr << "Unexpected exception: " << e.getData() << std::endl;
        ++failures;
    }

    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " check(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] pharmacophore perception" << std::endl;
    return EXIT_SUCCESS;
}
