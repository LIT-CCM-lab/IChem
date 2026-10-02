// Unit tests of the pharmacophore perception (ICPharm), on test/dataset
// receptors and ligands converted from ICMole.

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICCore/site_geometry.h"
#include "headers/ICCore/sites.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"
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
    return ICCore::recordFromLegacy(molecules, {path, 0, ""});
}

ICCore::Record readFirstLigand(const std::string& path)
{
    ICCore::LegacyFileSource source(path, MoleType::LIGAND);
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

    for (PharmacophoreIndex p = 0; p < set.size(); ++p)
    {
        if (set.type(p) == PharmacophoreType::AROMATIC_RING) continue;
        const AtomIndex a = set.anchor(p);
        CHECK(set.orderKey(p) == a);
        CHECK(set.residue(p) == top.atomResidue(a));
        CHECK(same(set.point(p), conf.position(a)));
        CHECK(set.members(p).size() == 1 && set.members(p)[0] == a);

        const bool donor = set.type(p) == PharmacophoreType::HB_DONOR || set.type(p) == PharmacophoreType::WEAK_HB_DONOR;
        const auto hydrogens = sites.hydrogens(a);
        CHECK(set.numDirections(p) == (donor ? hydrogens.size() : 0));
        for (std::size_t k = 0; donor && k < hydrogens.size(); ++k)
        {
            CHECK(set.directionAtom(p, k) == hydrogens[k]);
            CHECK(same(set.directionEnd(p, k), conf.position(hydrogens[k])));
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

}

int main()
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    try
    {
        for (const char* entry : {"1eou", "2rh1", "4d3j"})
        {
            const ICCore::Record receptor = readReceptor(PROTLIG + entry + "/protein.mol2");
            const ICCore::Record ligand   = readFirstLigand(PROTLIG + entry + "/redocked.mol2");
            testDefaults(receptor);
            testDefaults(ligand);
            testRegion(receptor);
            testEnvironment(receptor);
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
