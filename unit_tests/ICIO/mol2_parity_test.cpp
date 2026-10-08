// Native MOL2 reader (ICIO) against ICMole's reader converted by the legacy
// bridge: same records, topologies (atoms, residues, chains, bonds in file
// order, neighbour order), coordinates (bit-identical) and record names, as
// ligand records and as receptor files; same error codes on malformed files.
// Also checks that the native tables equal the ICMole ones.
//
// Usage: mol2_parity_tests            a subset of the MOL2 files of test/
//        mol2_parity_tests --full     every MOL2 file of test/

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICIO/mol2_source.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/moledata.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"

namespace fs = std::filesystem;

namespace
{

int failures = 0;
std::size_t records = 0, receptors = 0, rejected = 0;

#define CHECK(...)                                                                     \
    do {                                                                               \
        if (!(__VA_ARGS__)) {                                                          \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #__VA_ARGS__ \
                      << std::endl;                                                    \
            ++failures;                                                                \
        }                                                                              \
    } while (0)

void testTables()
{
    CHECK(ICCore::MOL2_TYPES.size() == NB_MOL2);
    for (std::size_t i = 0; i < NB_MOL2 && i < ICCore::MOL2_TYPES.size(); ++i)
    {
        CHECK(ICCore::MOL2_TYPES[i].type == MOL2_SPEC[i].mol2type);
        CHECK(ICCore::MOL2_TYPES[i].properties == MOL2_SPEC[i].property);
        CHECK(ICCore::MOL2_TYPES[i].atomicNumber == MOL2_SPEC[i].atomic_num);
    }
    CHECK(ICCore::AMINO_ACIDS.size() == NBAA);
    for (std::size_t i = 0; i < NBAA && i < ICCore::AMINO_ACIDS.size(); ++i)
    {
        CHECK(ICCore::AMINO_ACIDS[i].code == AAcid[i].code);
        CHECK(ICCore::AMINO_ACIDS[i].name == AAcid[i].name);
        const bool water = AAcid[i].restype == ResType::WATER;
        CHECK((ICCore::AMINO_ACIDS[i].residueClass == ICCore::ResidueClass::WATER) == water);
    }
}

bool samePositions(const ICCore::Conformation& a, const ICCore::Conformation& b)
{
    return std::ranges::equal(a.xs(), b.xs()) && std::ranges::equal(a.ys(), b.ys())
        && std::ranges::equal(a.zs(), b.zs());
}

/** @brief Same structure, in the same order (identity, bond list, neighbours), same coordinates and name */
bool sameRecord(const ICCore::Record& legacy, const ICCore::Record& native, const std::string& where)
{
    const ICCore::Topology& l = *legacy.topology;
    const ICCore::Topology& n = *native.topology;
    bool same = l.sameIdentity(n) && l.numBonds() == n.numBonds() && l.numResidues() == n.numResidues();
    for (ICCore::BondIndex b = 0; same && b < l.numBonds(); ++b)
        same = l.bond(b).atom1 == n.bond(b).atom1 && l.bond(b).atom2 == n.bond(b).atom2 && l.bond(b).order == n.bond(b).order;
    for (ICCore::AtomIndex a = 0; same && a < l.numAtoms(); ++a)
        same = std::ranges::equal(l.neighbours(a), n.neighbours(a));
    same = same && samePositions(legacy.conformation, native.conformation)
                && legacy.conformation.info().name == native.conformation.info().name
                && legacy.conformation.info().record == native.conformation.info().record;
    if (!same)
    {
        std::cerr << "DIFFER " << where << ": " << l.numAtoms() << "/" << n.numAtoms() << " atoms, "
                  << l.numResidues() << "/" << n.numResidues() << " residues, "
                  << l.numChains() << "/" << n.numChains() << " chains, "
                  << l.numBonds() << "/" << n.numBonds() << " bonds\n";
        for (ICCore::AtomIndex a = 0; a < std::min(l.numAtoms(), n.numAtoms()); ++a)
            if (l.atomName(a) != n.atomName(a) || l.atomType(a) != n.atomType(a) || l.atomicNumber(a) != n.atomicNumber(a)
                || l.atomResidue(a) != n.atomResidue(a) || l.atomSerial(a) != n.atomSerial(a))
            {
                std::cerr << "   first atom differing: " << a << " " << l.atomName(a) << "/" << n.atomName(a) << " "
                          << l.atomType(a) << "/" << n.atomType(a) << " Z " << int(l.atomicNumber(a)) << "/"
                          << int(n.atomicNumber(a)) << " residue " << l.atomResidue(a) << "/" << n.atomResidue(a) << "\n";
                break;
            }
    }
    return same;
}

/** @brief Error code of a call, 0 when it succeeds (-1: another exception) */
template <class F>
long errorCode(F&& f)
{
    try { f(); return 0; }
    catch (ICMole::MoleExcept& e) { return e.getCode(); }
    catch (std::exception&)       { return -1; }
}

void compareLigandRecords(const std::string& path)
{
    std::vector<ICCore::Record> legacy, native;
    const long legacyError = errorCode([&] {
        ICCore::LegacyFileSource source(path, MoleType::LIGAND);
        ICCore::Record record;
        while (source.next(record)) { legacy.push_back(std::move(record)); record = ICCore::Record{}; }
    });
    const long nativeError = errorCode([&] {
        ICIO::Mol2Source source(path);
        ICCore::Record record;
        while (source.next(record)) { native.push_back(std::move(record)); record = ICCore::Record{}; }
    });

    // A legacy std::exception (out of range bond atom) is a native MoleExcept
    if (legacyError != nativeError && !(legacyError == -1 && nativeError == 2020703))
    {
        std::cerr << "ERRORS " << path << " (records): legacy " << legacyError << ", native " << nativeError << "\n";
        ++failures;
        return;
    }
    if (legacyError != 0)
    {
        ++rejected;
        std::cout << "  rejected by both (error " << legacyError << "): " << path << std::endl;
    }
    if (legacy.size() != native.size())
    {
        std::cerr << "RECORDS " << path << ": legacy " << legacy.size() << ", native " << native.size() << "\n";
        ++failures;
        return;
    }
    for (std::size_t r = 0; r < legacy.size(); ++r)
        if (!sameRecord(legacy[r], native[r], path + " record " + std::to_string(r))) ++failures;
    records += legacy.size();
}

void compareReceptor(const std::string& path)
{
    ICCore::Record legacy, native;
    const long legacyError = errorCode([&] {
        ICMole::Complex complex;
        ICMole::MoleReader reader;
        reader.loadNewFile(path);
        reader.loadInComplex(complex, MoleType::PROTEIN);
        const std::vector<const ICMole::Molecule*> molecules(complex.firstMole(), complex.lastMole());
        ICCore::LegacyPreparation prepared;
        legacy = ICCore::recordFromLegacy(molecules, {path, 0, molecules.empty() ? "" : molecules.front()->getName()}, prepared);
    });
    const long nativeError = errorCode([&] { native = ICIO::readMol2Receptor(path); });

    if (legacyError != nativeError && !(legacyError == -1 && nativeError == 2020703))
    {
        std::cerr << "ERRORS " << path << " (receptor): legacy " << legacyError << ", native " << nativeError << "\n";
        ++failures;
        return;
    }
    if (legacyError != 0) return;
    if (!sameRecord(legacy, native, path + " (receptor)")) ++failures;
    ++receptors;
}

}

int main(int argc, char** argv)
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    const bool full = argc > 1 && std::string(argv[1]) == "--full";
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    testTables();

    std::vector<fs::path> files;
    for (const auto& entry : fs::recursive_directory_iterator(std::string(ICHEM_SOURCE_DIR) + "/test"))
        if (entry.is_regular_file() && entry.path().extension() == ".mol2") files.push_back(entry.path());
    std::sort(files.begin(), files.end());
    if (!full)
    {
        // Every non-fraglit file, and one fraglit file in 20
        std::vector<fs::path> subset;
        std::size_t k = 0;
        for (const fs::path& f : files)
            if (f.string().find("/fraglit/") == std::string::npos || k++ % 20 == 0) subset.push_back(f);
        files = std::move(subset);
    }

    for (const fs::path& f : files)
    {
        compareLigandRecords(f.string());
        compareReceptor(f.string());
    }

    std::cout << files.size() << " files: " << records << " records, " << receptors << " receptors identical, "
              << rejected << " files rejected by both readers" << std::endl;
    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " difference(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] native MOL2 reader identical to ICMole's" << std::endl;
    return EXIT_SUCCESS;
}
