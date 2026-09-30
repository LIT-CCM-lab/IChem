// Parity of the native interaction detection (ICInteract) with the legacy one
// (ICMole Interactions, canonical order): same interactions, in the same
// order, with the same atoms, distances and angles.
//
// Usage: parity_unit_tests            a subset of test/dataset (ctest)
//        parity_unit_tests --full     every fraglit pair

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "headers/ICCalcs/interaction.h"
#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICInteract/detector.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"

namespace fs = std::filesystem;

namespace
{

int failures = 0;
std::size_t compared = 0;

constexpr unsigned MASK_BASE = 0x7Fu;
constexpr unsigned MASK_ALL  = 0x7FFu;

struct Variant
{
    std::string          name;
    unsigned             mask;
    ICMole::StackMerge   legacyMerge;
    ICInteract::StackMerge merge;
    bool                 oldh;
    bool                 customThresholds = false;  // non-default distances and angles
};

// Non-default thresholds, applied to both kernels
void customize(ICMole::Interactions& legacy, ICInteract::DetectionParameters& native)
{
    legacy.setDist_Arom(5.0);            native.Dist_Arom = 5.0;
    legacy.setDist_Hyd(4.0);             native.Dist_Hyd = 4.0;
    legacy.setMinDist_H(2.5);            native.dist_H = 2.5;
    legacy.setAngl_PICation(160 * M_PI / 180);     native.Angl_PiCation = 160 * M_PI / 180;
    legacy.setAngl_Tol_PICation(20 * M_PI / 180);  native.AngT_PiCation = 20 * M_PI / 180;
    legacy.setAngl_Tol_H(45 * M_PI / 180);         native.AngT_H = 45 * M_PI / 180;
}

// One side of an interaction as sorted topology atom indices
using AtomSet = std::vector<ICCore::AtomIndex>;

struct Row
{
    int         kind;
    AtomSet     receptor, ligand;
    double      distance;
    double      angle;  // NaN when none
    std::string text() const
    {
        std::ostringstream oss;
        oss.precision(17);
        oss << "kind " << kind << " receptor";
        for (auto a : receptor) oss << ' ' << a;
        oss << " ligand";
        for (auto a : ligand) oss << ' ' << a;
        oss << " dist " << distance << " angle " << angle;
        return oss.str();
    }
};

using AtomIndexMap = std::unordered_map<const ICMole::Atom*, ICCore::AtomIndex>;

AtomIndexMap indexAtoms(const std::vector<ICMole::Molecule*>& molecules)
{
    AtomIndexMap index;
    ICCore::AtomIndex a = 0;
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
                            const ICCore::SiteIndex& recSites, const ICCore::SiteIndex& ligSites)
{
    std::vector<Row> rows;
    for (std::size_t i = 0; i < table.size(); ++i)
    {
        const ICInteract::Interaction it = table.get(i);
        AtomSet r = ICInteract::siteAtoms(table, it.receptor, recSites);
        AtomSet l = ICInteract::siteAtoms(table, it.ligand, ligSites);
        std::sort(r.begin(), r.end());
        std::sort(l.begin(), l.end());
        rows.push_back({static_cast<int>(it.kind), r, l, it.distance, it.angle});
    }
    return rows;
}

bool sameRow(const Row& a, const Row& b)
{
    const bool sameAngle = (std::isnan(a.angle) && std::isnan(b.angle)) || a.angle == b.angle;
    return a.kind == b.kind && a.receptor == b.receptor && a.ligand == b.ligand
        && a.distance == b.distance && sameAngle;
}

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
    legacy.setStackMerge(v.legacyMerge);

    // Native receptor
    const ICCore::Record recRecord = ICCore::recordFromLegacy(recConst, {receptorFile, 0, ""});
    const ICCore::SiteIndex recSites(*recRecord.topology);
    const ICInteract::ReceptorFrame recFrame(recSites, recRecord.conformation);

    ICInteract::DetectionSettings settings;
    settings.kinds = 0;
    for (int bit = 0; bit < 11; ++bit)
        if (ICMole::ifpBitActive(v.mask, bit)) settings.kinds |= 1u << bit;
    settings.densityFilter = !v.oldh;
    settings.stackMerge = v.merge;
    if (v.customThresholds) customize(legacy, settings.params);

    ICCore::LegacyFileSource ligands(ligandFile, MoleType::LIGAND);
    ICCore::Record ligRecord;
    std::size_t record = 0;
    while (ligands.next(ligRecord))
    {
        const std::unique_ptr<ICMole::Molecule> ligand = ligands.takeLastMolecule();
        const AtomIndexMap ligIndex = indexAtoms({ligand.get()});

        ICMole::InterResults legacyResult;
        legacy.detectInteractions(*ligand, legacyResult, true, v.oldh);
        const std::vector<Row> expected = legacyRows(legacyResult, recIndex, ligIndex);

        const ICCore::SiteIndex ligSites(*ligRecord.topology);
        const ICInteract::LigandFrame ligFrame(ligSites, ligRecord.conformation);
        const std::vector<Row> actual = nativeRows(ICInteract::detect(recFrame, ligFrame, settings), recSites, ligSites);

        compared += expected.size();
        std::size_t k = 0;
        while (k < expected.size() && k < actual.size() && sameRow(expected[k], actual[k])) ++k;
        if (k != expected.size() || k != actual.size())
        {
            ++failures;
            std::cerr << "DIFFER " << fs::path(ligandFile).filename().string() << " record " << record
                      << " [" << v.name << "]: " << expected.size() << " legacy / " << actual.size()
                      << " native interactions, first difference at " << k << "\n";
            if (k < expected.size()) std::cerr << "   legacy: " << expected[k].text() << "\n";
            if (k < actual.size())   std::cerr << "   native: " << actual[k].text() << "\n";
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

    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();
    ICMole::Residu::Rules[MoleType::PROTEIN][ResType::WATER]    = MoleType::PROTEIN;
    ICMole::Residu::Rules[MoleType::PROTEIN][ResType::COFACTOR] = MoleType::PROTEIN;

    const std::vector<Variant> variants = {
        {"all, center",           MASK_ALL,  ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"basic, noMerge",        MASK_BASE, ICMole::StackMerge::NONE,    ICInteract::StackMerge::NONE,    true},
        {"all, closest, newH",    MASK_ALL,  ICMole::StackMerge::CLOSEST, ICInteract::StackMerge::CLOSEST, false},
        {"weakh",                 0x600u,    ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"picat",                 0x080u,    ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"metal",                 0x100u,    ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true},
        {"all, custom thresholds", MASK_ALL, ICMole::StackMerge::CENTER,  ICInteract::StackMerge::CENTER,  true, true},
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
    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " ligand record(s) differ" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] native detection identical to the legacy one" << std::endl;
    return EXIT_SUCCESS;
}
