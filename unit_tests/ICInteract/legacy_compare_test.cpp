// Native interaction detection (ICPharm + ICInteract) against the legacy one
// (ICMole Interactions, canonical order), on the same inputs.
//
//  1. Detection: the legacy interactions without merges against the native
//     rules + LegacyHydrophobicSelection, bit by bit, as multisets (atoms,
//     distance and angle exactly). Every difference must come from one of
//     the deliberate changes of the symmetric detection:
//       a. pi-cation: same thresholds whichever partner holds the ring
//       b. metals: never cations, metal coordination in both directions
//       c. no nitrogen-sulfur metal rule
//       d. --newH: environment counted on heavy atoms, at perception
//       e. no duplicate interactions
//     The interactions found by both must come in the same order (per bit).
//  2. Filters: the legacy interactions without merges, filtered by the native
//     StackingMerge and HydrophobicClustering, against the legacy merged
//     interactions, exactly and in order (per bit), except for the stackings
//     of the records affected by the deliberate change
//       i. fused ring systems over all the rings of each partner (legacy: the
//          receptor systems among the stacking rings of one residue only)
//
// Usage: legacy_compare_tests            a subset of test/dataset (ctest)
//        legacy_compare_tests --full     every fraglit pair

#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "headers/ICCalcs/interaction.h"
#include "headers/ICLegacyBridge/legacy_bridge.h"
#include "headers/ICCore/site_geometry.h"
#include "headers/ICInteract/geometry.h"
#include "headers/ICInteract/pipeline.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"

namespace fs = std::filesystem;
using ICCore::AtomIndex;
using ICCore::Feature;
using ICInteract::InteractionKind;

namespace
{

int failures = 0;
std::size_t compared = 0;
bool verbose = false;  // print the explained differences (ICHEM_COMPARE_VERBOSE set)

constexpr unsigned MASK_BASE = 0x7Fu;
constexpr unsigned MASK_ALL  = 0x7FFu;

struct Variant
{
    std::string            name;
    unsigned               mask;
    ICMole::StackMerge     legacyMerge;
    ICInteract::StackMerge merge;
    bool                   oldh;
    bool                   customThresholds = false;  // non-default distances and angles
};

// Non-default thresholds, applied to both kernels
void customize(ICMole::Interactions& legacy, ICInteract::DetectionParameters& native)
{
    legacy.setDist_Arom(5.0);            native.stacking.distance.max = 5.0;
    legacy.setDist_Hyd(4.0);             native.hydrophobic.max = 4.0;
    legacy.setMinDist_H(2.5);            native.hbond.distance.min = 2.5;
    legacy.setAngl_PICation(160 * M_PI / 180);     native.piCation.angle = 160 * M_PI / 180;
    legacy.setAngl_Tol_PICation(20 * M_PI / 180);  native.piCation.angleTolerance = 20 * M_PI / 180;
    legacy.setAngl_Tol_H(45 * M_PI / 180);         native.hbond.angleTolerance = 45 * M_PI / 180;
}

////////////////////////////////// ROWS //////////////////////////////////////

using AtomSet = std::vector<AtomIndex>;

struct Row
{
    int     bit;
    AtomSet receptor, ligand;  // sorted
    double  distance;
    double  angle;  // NaN when none

    // Exact identity (angle by its bits, NaN included)
    std::tuple<int, AtomSet, AtomSet, std::uint64_t, std::uint64_t> key() const
    {
        std::uint64_t d, a;
        std::memcpy(&d, &distance, sizeof d);
        const double angleOrZero = std::isnan(angle) ? 0.0 : angle;
        std::memcpy(&a, &angleOrZero, sizeof a);
        return {bit, receptor, ligand, d, std::isnan(angle) ? ~0ull : a};
    }

    std::string text() const
    {
        std::ostringstream oss;
        oss.precision(17);
        oss << "bit " << bit << " receptor";
        for (auto x : receptor) oss << ' ' << x;
        oss << " ligand";
        for (auto x : ligand) oss << ' ' << x;
        oss << " dist " << distance << " angle " << angle;
        return oss.str();
    }
};

using AtomIndexMap = std::unordered_map<const ICMole::Atom*, AtomIndex>;

AtomIndexMap indexAtoms(const std::vector<ICMole::Molecule*>& molecules)
{
    AtomIndexMap index;
    AtomIndex a = 0;
    for (const ICMole::Molecule* m : molecules)
        for (auto it = m->firstAtom(); it != m->lastAtom(); ++it) index.emplace(*it, a++);
    return index;
}

AtomSet legacySide(ICMole::Atom* ref, const ICMole::AtomList& merged, bool stackMerged, const AtomIndexMap& index)
{
    AtomSet set;
    if (stackMerged)
        for (const ICMole::Atom* a : merged) set.push_back(index.at(a));
    else if (const ICMole::Cycle* cycle = ref->getParent().getCycleFromCenter(ref))
        for (auto it = cycle->first(); it != cycle->end(); ++it) set.push_back(index.at(*it));
    else
        set.push_back(index.at(ref));
    std::sort(set.begin(), set.end());
    return set;
}

std::vector<Row> legacyRows(const ICMole::InterResults& result, const AtomIndexMap& recIndex, const AtomIndexMap& ligIndex)
{
    std::vector<Row> rows;
    for (const ICMole::InterPoint& ip : result.listInters)
    {
        if (ip.merged_to != -1) continue;
        rows.push_back({ICMole::ifpInteractionBit(ip.interaction),
                        legacySide(ip.Prot_Ref, ip.mergedProtAtoms, ip.stackMerged, recIndex),
                        legacySide(ip.Lig_Ref, ip.mergedLigAtoms, ip.stackMerged, ligIndex),
                        ip.dist,
                        ip.angle != -100000 ? ip.angle : std::nan("")});
    }
    return rows;
}

std::vector<Row> nativeRows(const ICInteract::InteractionTable& table,
                            const ICInteract::PartnerFrame& receptor, const ICInteract::PartnerFrame& ligand)
{
    std::vector<Row> rows;
    for (std::size_t i = 0; i < table.size(); ++i)
    {
        const ICInteract::Interaction it = table.get(i);
        const auto r = ICInteract::siteAtoms(table, it.a, receptor.pharmacophores());
        const auto l = ICInteract::siteAtoms(table, it.b, ligand.pharmacophores());
        Row row{ICInteract::legacyBit(it.kind, it.role, ICInteract::Side::A),
                AtomSet(r.begin(), r.end()), AtomSet(l.begin(), l.end()), it.distance, it.angle};
        std::sort(row.receptor.begin(), row.receptor.end());
        std::sort(row.ligand.begin(), row.ligand.end());
        rows.push_back(std::move(row));
    }
    return rows;
}

///////////////////////////// CHANGE CLASSES /////////////////////////////////

enum Change { PICATION_THRESHOLDS, METALS, SULFONAMIDE, DENSITY, DUPLICATE, FUSED_SYSTEMS, UNEXPLAINED, NUM_CHANGES };
const char* const CHANGE_NAMES[NUM_CHANGES] = {
    "a pi-cation thresholds (rows)", "b metals (rows)", "c sulfonamide rule (rows)", "d --newH environment (rows)",
    "e duplicates (rows)", "i fused systems (records, stacking merge)", "UNEXPLAINED"};

std::array<std::size_t, NUM_CHANGES> totals{};

/** @brief Hydrophobic environment of a receptor atom (more than 50 % of hydrophobic points within 4.5 A) */
bool hydrophobicEnvironment(const ICCore::SiteIndex& sites, const ICCore::Conformation& conf,
                            const std::vector<ICCore::Vec3>& extraPoints, AtomIndex atom)
{
    const ICCore::Vec3 pa = conf.position(atom);
    auto within = [&](const ICCore::Vec3& pb) {
        double d2 = 0.0, diff = pa.x - pb.x;
        d2 += diff * diff; diff = pa.y - pb.y;
        d2 += diff * diff; diff = pa.z - pb.z;
        d2 += diff * diff;
        return d2 < 4.5 * 4.5;
    };
    std::size_t n = 0, hydrophobic = 0;
    for (AtomIndex b = 0; b < sites.topology().numAtoms(); ++b)
    {
        if (sites.features(b).has(Feature::HYDROGEN) || !within(conf.position(b))) continue;
        ++n;
        if (sites.features(b).has(Feature::HYDROPHOBIC)) ++hydrophobic;
    }
    for (const ICCore::Vec3& p : extraPoints)
        if (within(p)) ++n;
    return n != 0 && 100.0 * static_cast<double>(hydrophobic) / static_cast<double>(n) > 50.0;
}

struct Context
{
    const ICCore::SiteIndex&    recSites;
    const ICCore::SiteIndex&    ligSites;
    const ICCore::Conformation& recConf;
    const ICInteract::DetectionParameters& params;
    double legacyMinArom;  // legacy minimum distance of the ligand-ring pi-cation
    bool   density;        // --newH
    // Receptor residues having an atom whose environment test changed, and atoms failing the new test
    const std::vector<std::uint8_t>& densityChangedResidue;
    const std::vector<std::uint8_t>& failsNewDensity;
};

bool hasFeature(const ICCore::SiteIndex& sites, const AtomSet& atoms, Feature feature)
{
    return atoms.size() == 1 && sites.features(atoms[0]).has(feature);
}

bool sulfonamideNitrogen(const ICCore::SiteIndex& sites, const AtomSet& atoms)
{
    if (atoms.size() != 1 || sites.topology().atomicNumber(atoms[0]) != 7) return false;
    for (const AtomIndex n : sites.topology().neighbours(atoms[0]))
        if (sites.topology().atomicNumber(n) == 16) return true;
    return false;
}

Change classify(const Row& row, bool legacyOnly, bool duplicate, const Context& ctx)
{
    switch (row.bit)
    {
    case 0:
        if (legacyOnly && duplicate) return DUPLICATE;
        if (ctx.density && (ctx.densityChangedResidue[ctx.recSites.topology().atomResidue(row.receptor[0])]
                            || ctx.failsNewDensity[row.receptor[0]]))
            return DENSITY;
        break;
    case 6:
        if (legacyOnly && hasFeature(ctx.ligSites, row.ligand, Feature::METAL)) return METALS;
        break;
    case 7:
    {
        const bool ligandRing = row.ligand.size() > 1;
        const AtomSet& cation = ligandRing ? row.receptor : row.ligand;
        const ICCore::SiteIndex& cationSites = ligandRing ? ctx.recSites : ctx.ligSites;
        if (legacyOnly && hasFeature(cationSites, cation, Feature::METAL)) return METALS;
        const ICInteract::PiCationParameters& p = ctx.params.piCation;
        if (!legacyOnly && ligandRing && row.distance < ctx.legacyMinArom) return PICATION_THRESHOLDS;
        if (!legacyOnly && !ligandRing
            && !ICInteract::normalAngleWithin(row.angle, p.angle, p.angleTolerance, false))
            return PICATION_THRESHOLDS;
        break;
    }
    case 8:
        if (!legacyOnly && hasFeature(ctx.ligSites, row.ligand, Feature::METAL)) return METALS;
        if (legacyOnly && sulfonamideNitrogen(ctx.ligSites, row.ligand)) return SULFONAMIDE;
        break;
    default:
        break;
    }
    return UNEXPLAINED;
}

/**
 * @brief Legacy and native rows of one bit: unmatched rows classified,
 * matched rows in the same order. Returns false on an unexplained difference.
 */
bool compareRows(const std::vector<Row>& legacy, const std::vector<Row>& native, const Context& ctx,
                 const std::string& where)
{
    bool ok = true;
    using Key = decltype(legacy.front().key());
    std::map<Key, std::size_t> nativeCount, legacyCount, legacySeen;
    for (const Row& r : native) ++nativeCount[r.key()];
    for (const Row& r : legacy) ++legacyCount[r.key()];

    std::vector<Key> legacyMatched, nativeMatched;
    for (const Row& r : legacy)
    {
        const Key key = r.key();
        const std::size_t seen = legacySeen[key]++;
        const auto found = nativeCount.find(key);
        if (found != nativeCount.end() && seen < found->second)
        {
            legacyMatched.push_back(key);
            continue;
        }
        const Change change = classify(r, true, found != nativeCount.end(), ctx);
        ++totals[change];
        if (verbose && change != UNEXPLAINED)
            std::cout << "  [" << CHANGE_NAMES[change] << "] legacy only " << where << ": " << r.text() << "\n";
        if (change == UNEXPLAINED)
        {
            ok = false;
            std::cerr << "LEGACY ONLY " << where << ": " << r.text() << "\n";
        }
    }

    std::map<Key, std::size_t> nativeSeen;
    for (const Row& r : native)
    {
        const Key key = r.key();
        const std::size_t seen = nativeSeen[key]++;
        const auto found = legacyCount.find(key);
        if (found != legacyCount.end() && seen < found->second)
        {
            nativeMatched.push_back(key);
            continue;
        }
        const Change change = classify(r, false, found != legacyCount.end(), ctx);
        ++totals[change];
        if (verbose && change != UNEXPLAINED)
            std::cout << "  [" << CHANGE_NAMES[change] << "] native only " << where << ": " << r.text() << "\n";
        if (change == UNEXPLAINED)
        {
            ok = false;
            std::cerr << "NATIVE ONLY " << where << ": " << r.text() << "\n";
        }
    }

    if (legacyMatched != nativeMatched)
    {
        ok = false;
        std::cerr << "ORDER " << where << ": the common interactions come in another order\n";
    }
    return ok;
}

///////////////////////////////// FILTERS ////////////////////////////////////

/** @brief Legacy rows of the filtered kinds (hydrophobic, stackings) as a native table */
ICInteract::InteractionTable legacyTable(const ICMole::InterResults& result,
                                         const AtomIndexMap& recIndex, const AtomIndexMap& ligIndex,
                                         const ICInteract::PartnerFrame& receptor, const ICInteract::PartnerFrame& ligand)
{
    // Pharmacophore of each hydrophobic atom, and of each ring (by its sorted atoms)
    auto lookup = [](const ICPharm::PharmacophoreSet& set) {
        std::map<std::pair<int, AtomSet>, ICPharm::PharmacophoreIndex> index;
        for (const auto type : {ICPharm::PharmacophoreType::HYDROPHOBIC, ICPharm::PharmacophoreType::AROMATIC_RING})
            for (const ICPharm::PharmacophoreIndex p : set.ofType(type))
            {
                AtomSet members(set.members(p).begin(), set.members(p).end());
                std::sort(members.begin(), members.end());
                index.emplace(std::make_pair(static_cast<int>(type), members), p);
            }
        return index;
    };
    const auto recLookup = lookup(receptor.pharmacophores());
    const auto ligLookup = lookup(ligand.pharmacophores());

    ICInteract::InteractionTable table;
    for (const ICMole::InterPoint& ip : result.listInters)
    {
        const int bit = ICMole::ifpInteractionBit(ip.interaction);
        if (bit > 2) continue;
        const int type = static_cast<int>(bit == 0 ? ICPharm::PharmacophoreType::HYDROPHOBIC
                                                   : ICPharm::PharmacophoreType::AROMATIC_RING);
        ICInteract::Interaction it;
        it.kind     = ICInteract::legacyBitKind(bit);
        it.anchorA  = recLookup.at({type, legacySide(ip.Prot_Ref, ip.mergedProtAtoms, false, recIndex)});
        it.anchorB  = ligLookup.at({type, legacySide(ip.Lig_Ref, ip.mergedLigAtoms, false, ligIndex)});
        it.a        = {ICInteract::SiteKind::PHARMACOPHORE, it.anchorA};
        it.b        = {ICInteract::SiteKind::PHARMACOPHORE, it.anchorB};
        it.distance = ip.dist;
        it.angle    = ip.angle != -100000 ? ip.angle : std::nan("");
        it.center   = {ip.center.x, ip.center.y, ip.center.z};
        table.append(it);
    }
    return table;
}

/** @brief Fused system of each aromatic ring pharmacophore, over all the rings of the set */
std::map<ICPharm::PharmacophoreIndex, std::size_t> globalSystems(const ICPharm::PharmacophoreSet& set)
{
    const auto rings = set.ofType(ICPharm::PharmacophoreType::AROMATIC_RING);
    std::vector<std::span<const AtomIndex>> members;
    for (const ICPharm::PharmacophoreIndex r : rings) members.push_back(set.members(r));
    const std::vector<std::size_t> system = ICInteract::fusedSystems(members);
    std::map<ICPharm::PharmacophoreIndex, std::size_t> systems;
    for (std::size_t k = 0; k < rings.size(); ++k) systems.emplace(rings[k], system[k]);
    return systems;
}

/**
 * @brief True when the legacy stacking merge groups the receptor rings
 * otherwise than the native one: in each (ligand system, receptor residue,
 * kind) group, legacy receptor fused systems are computed among the stacking
 * rings of the group, native ones over all the receptor rings
 */
bool fusedSystemsDiffer(const ICInteract::InteractionTable& raw,
                        const ICInteract::PartnerFrame& receptor, const ICInteract::PartnerFrame& ligand)
{
    const ICPharm::PharmacophoreSet& set = receptor.pharmacophores();
    const auto receptorSystems = globalSystems(set);
    const auto ligandSystems   = globalSystems(ligand.pharmacophores());

    std::map<std::tuple<std::size_t, ICCore::ResidueIndex, InteractionKind>, std::vector<ICPharm::PharmacophoreIndex>> groups;
    for (std::size_t i = 0; i < raw.size(); ++i)
    {
        if (raw.kind(i) != InteractionKind::STACK_FACE_FACE && raw.kind(i) != InteractionKind::STACK_EDGE_FACE) continue;
        const ICInteract::Interaction it = raw.get(i);
        auto& group = groups[{ligandSystems.at(it.anchorB), set.residue(it.anchorA), it.kind}];
        if (std::find(group.begin(), group.end(), it.anchorA) == group.end()) group.push_back(it.anchorA);
    }
    for (const auto& [key, group] : groups)
    {
        std::vector<std::span<const AtomIndex>> members;
        for (const ICPharm::PharmacophoreIndex r : group) members.push_back(set.members(r));
        const std::vector<std::size_t> local = ICInteract::fusedSystems(members);
        for (std::size_t x = 0; x < group.size(); ++x)
            for (std::size_t y = x + 1; y < group.size(); ++y)
                if ((local[x] == local[y]) != (receptorSystems.at(group[x]) == receptorSystems.at(group[y])))
                    return true;
    }
    return false;
}

/////////////////////////////////// RUN //////////////////////////////////////

/** @brief Both kernels on every record of the ligand file against the receptor */
void compare(const std::string& receptorFile, const std::string& ligandFile, const Variant& v)
{
    // Legacy receptor, as the IFP ensemble mode loads it
    auto complex = std::make_unique<ICMole::Complex>();
    ICMole::MoleReader reader;
    reader.loadNewFile(receptorFile);
    reader.loadInComplex(*complex, MoleType::PROTEIN);
    std::vector<ICMole::Molecule*> recMolecules(complex->firstMole(), complex->lastMole());
    const std::vector<const ICMole::Molecule*> recConst(recMolecules.begin(), recMolecules.end());
    const AtomIndexMap recIndex = indexAtoms(recMolecules);

    ICMole::Interactions legacy(*complex);
    legacy.detectIFPTypes(v.mask);
    legacy.setCanonicalOrder(true);

    // Native receptor
    const ICCore::Record recRecord = ICLegacyBridge::recordFromLegacy(recConst, {receptorFile, 0, ""});
    const ICCore::SiteIndex recSites(*recRecord.topology);

    ICInteract::DetectionSettings settings;
    settings.kinds = 0;
    for (int bit = 0; bit < 11; ++bit)
        if (ICMole::ifpBitActive(v.mask, bit)) settings.kinds |= 1u << static_cast<unsigned>(ICInteract::legacyBitKind(bit));
    settings.legacyHydrophobicSelection = true;
    if (v.customThresholds) customize(legacy, settings.params);
    const ICInteract::DetectionPipeline pipeline(settings);

    ICPharm::PerceptionOptions recOptions;
    recOptions.hydrophobicEnvironment = !v.oldh;
    const ICPharm::PerceptionRules recRules = ICPharm::PerceptionRules::defaults(recOptions);
    const ICPharm::PerceptionRules plainRules = ICPharm::PerceptionRules::defaults();
    const ICInteract::PartnerFrame recFrame(recSites, recRecord.conformation, recRules);
    const ICInteract::PartnerFrame recPlainFrame(recSites, recRecord.conformation, plainRules);

    // Native filters of the variant (on the legacy raw interactions)
    std::vector<std::unique_ptr<ICInteract::InteractionFilter>> filters;
    if (v.merge != ICInteract::StackMerge::NONE) filters.push_back(std::make_unique<ICInteract::StackingMerge>(v.merge));
    filters.push_back(std::make_unique<ICInteract::HydrophobicClustering>());

    // Environment tests, legacy (ring centres counted) and native
    std::vector<std::uint8_t> densityChangedResidue, failsNewDensity;
    if (!v.oldh)
    {
        const ICCore::RingGeometry rings(recSites, recRecord.conformation);
        std::vector<ICCore::Vec3> centres;
        for (std::size_t r = 0; r < rings.numRings(); ++r) centres.push_back(rings.centroid(r));
        densityChangedResidue.assign(recRecord.topology->numResidues(), 0);
        failsNewDensity.assign(recRecord.topology->numAtoms(), 0);
        for (const AtomIndex a : recSites.atoms(Feature::HYDROPHOBIC))
        {
            const bool before = hydrophobicEnvironment(recSites, recRecord.conformation, centres, a);
            const bool after  = hydrophobicEnvironment(recSites, recRecord.conformation, {}, a);
            if (before != after) densityChangedResidue[recRecord.topology->atomResidue(a)] = 1;
            failsNewDensity[a] = !after;
        }
    }
    const double legacyMinArom = ICInteract::DetectionParameters{}.stacking.distance.min;

    ICLegacyBridge::LegacyFileSource ligands(ligandFile, MoleType::LIGAND);
    ICCore::Record ligRecord;
    std::size_t record = 0;
    while (ligands.next(ligRecord))
    {
        const std::unique_ptr<ICMole::Molecule> ligand = ligands.takeLastMolecule();
        const AtomIndexMap ligIndex = indexAtoms({ligand.get()});
        const ICCore::SiteIndex ligSites(*ligRecord.topology);
        const ICInteract::PartnerFrame ligFrame(ligSites, ligRecord.conformation, plainRules);
        const std::string where = fs::path(ligandFile).filename().string() + " record " + std::to_string(record)
                                + " [" + v.name + "]";

        // 1. Detection, without merges
        legacy.setStackMerge(ICMole::StackMerge::NONE);
        ICMole::InterResults raw;
        legacy.detectInteractions(*ligand, raw, false, v.oldh);
        const std::vector<Row> expected = legacyRows(raw, recIndex, ligIndex);
        compared += expected.size();
        const std::vector<Row> actual   = nativeRows(pipeline.detect(recFrame, ligFrame), recFrame, ligFrame);

        const Context ctx{recSites, ligSites, recRecord.conformation, settings.params, legacyMinArom, !v.oldh,
                          densityChangedResidue, failsNewDensity};
        for (int bit = 0; bit < 11; ++bit)
        {
            std::vector<Row> l, n;
            for (const Row& r : expected) if (r.bit == bit) l.push_back(r);
            for (const Row& r : actual)   if (r.bit == bit) n.push_back(r);
            if (!compareRows(l, n, ctx, where + " bit " + std::to_string(bit))) ++failures;
        }

        // 2. Filters, on the legacy interactions
        legacy.setStackMerge(v.legacyMerge);
        ICMole::InterResults merged;
        legacy.detectInteractions(*ligand, merged, true, v.oldh);
        const ICInteract::PartnerFrame ligPlainFrame(ligSites, ligRecord.conformation, plainRules);
        ICInteract::InteractionTable table = legacyTable(raw, recIndex, ligIndex, recPlainFrame, ligPlainFrame);
        for (const auto& filter : filters) table = filter->apply(table, recPlainFrame, ligPlainFrame);

        const bool fusedChange = v.merge != ICInteract::StackMerge::NONE
                              && fusedSystemsDiffer(legacyTable(raw, recIndex, ligIndex, recPlainFrame, ligPlainFrame),
                                                    recPlainFrame, ligPlainFrame);
        if (fusedChange) ++totals[FUSED_SYSTEMS];
        const std::vector<Row> legacyFiltered = legacyRows(merged, recIndex, ligIndex);
        const std::vector<Row> nativeFiltered = nativeRows(table, recPlainFrame, ligPlainFrame);
        for (int bit = 0; bit <= (fusedChange ? 0 : 2); ++bit)
        {
            std::vector<Row> l, n;
            for (const Row& r : legacyFiltered) if (r.bit == bit) l.push_back(r);
            for (const Row& r : nativeFiltered) if (r.bit == bit) n.push_back(r);
            std::size_t k = 0;
            while (k < l.size() && k < n.size() && l[k].key() == n[k].key()) ++k;
            if (k == l.size() && k == n.size()) continue;
            ++failures;
            std::cerr << "FILTERS " << where << " bit " << bit << ": " << l.size() << " legacy / " << n.size()
                      << " native, first difference at " << k << "\n";
            if (k < l.size()) std::cerr << "   legacy: " << l[k].text() << "\n";
            if (k < n.size()) std::cerr << "   native: " << n[k].text() << "\n";
        }

        ++record;
        ligRecord = ICCore::Record{};
    }
}

}

int main(int argc, char** argv)
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    const bool full = argc > 1 && std::string(argv[1]) == "--full";
    verbose = std::getenv("ICHEM_COMPARE_VERBOSE") != nullptr;

    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();
    ICMole::Residu::Rules[MoleType::PROTEIN][ResType::WATER]    = MoleType::PROTEIN;
    ICMole::Residu::Rules[MoleType::PROTEIN][ResType::COFACTOR] = MoleType::PROTEIN;

    const std::vector<Variant> variants = {
        {"all, center",            MASK_ALL,  ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"basic, noMerge",         MASK_BASE, ICMole::StackMerge::NONE,    ICInteract::StackMerge::NONE,    true},
        {"all, closest, newH",     MASK_ALL,  ICMole::StackMerge::CLOSEST, ICInteract::StackMerge::CLOSEST, false},
        {"weakh",                  0x600u,    ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"picat",                  0x080u,    ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"metal",                  0x100u,    ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"all, custom thresholds", MASK_ALL,  ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true, true},
    };

    const std::string data = std::string(ICHEM_SOURCE_DIR) + "/test/dataset/";
    std::vector<std::pair<std::string, std::string>> inputs;
    std::vector<fs::path> proteins;
    for (const auto& entry : fs::directory_iterator(data + "fraglit"))
        if (entry.path().filename().string().ends_with("_protein.mol2")) proteins.push_back(entry.path());
    std::sort(proteins.begin(), proteins.end());
    if (!full && proteins.size() > 25) proteins.resize(25);
    for (const fs::path& p : proteins)
    {
        std::string l = p.string();
        l.replace(l.size() - std::string("_protein.mol2").size(), std::string::npos, "_ligand.mol2");
        inputs.emplace_back(p.string(), l);
    }
    for (const char* entry : {"1eou", "2rh1", "4d3j"})
        inputs.emplace_back(data + "protlig/" + entry + "/protein.mol2", data + "protlig/" + entry + "/redocked.mol2");

    try
    {
        for (const Variant& v : variants)
            for (const auto& [receptor, ligand] : inputs) compare(receptor, ligand, v);
    }
    catch (ICMole::MoleExcept& e)
    {
        std::cerr << "Unexpected exception: " << e.getData() << std::endl;
        ++failures;
    }

    std::cout << compared << " legacy interactions compared" << std::endl;
    std::cout << "Differences with the legacy detection, by deliberate change:" << std::endl;
    for (int c = 0; c < NUM_CHANGES; ++c) std::cout << "  " << CHANGE_NAMES[c] << ": " << totals[c] << std::endl;
    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " comparison(s) differ" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] native detection: legacy interactions retrieved, filters identical" << std::endl;
    return EXIT_SUCCESS;
}
