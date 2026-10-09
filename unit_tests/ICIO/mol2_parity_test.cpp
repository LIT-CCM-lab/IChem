// Native MOL2 reader (ICIO) against ICMole's reader converted by the legacy
// bridge: same records, topologies (atoms, residues, chains, bonds in file
// order, neighbour order), coordinates (bit-identical) and record names, as
// ligand records and as receptor files; same error codes on malformed files.
// Also checks that the native tables equal the ICMole ones, and the edge
// cases where the native reader deliberately differs (files ICMole rejects or
// misreads).
//
// Usage: mol2_parity_tests            a subset of the MOL2 files of test/
//        mol2_parity_tests --full     every MOL2 file of test/

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <unistd.h>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICLegacyBridge/legacy_bridge.h"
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
bool sameRecord(const ICCore::Record& legacy, const ICCore::Record& native, const std::string& where, bool verbose = true)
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
    if (!same && verbose)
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

/** @brief Records of a file read as ligands, or the error code */
struct Outcome
{
    long                        error = 0;
    std::vector<ICCore::Record> records;
};

Outcome readLegacy(const std::string& path)
{
    Outcome out;
    out.error = errorCode([&] {
        ICLegacyBridge::LegacyFileSource source(path, MoleType::LIGAND);
        ICCore::Record record;
        while (source.next(record)) { out.records.push_back(std::move(record)); record = ICCore::Record{}; }
    });
    return out;
}

Outcome readNative(const std::string& path)
{
    Outcome out;
    out.error = errorCode([&] {
        ICIO::Mol2Source source(path);
        ICCore::Record record;
        while (source.next(record)) { out.records.push_back(std::move(record)); record = ICCore::Record{}; }
    });
    return out;
}

/** @brief A legacy std::exception (out of range bond atom) is a native MoleExcept */
bool sameError(long legacy, long native)
{
    return legacy == native || (legacy == -1 && native == 2020703);
}

void compareLigandRecords(const std::string& path)
{
    const Outcome legacy = readLegacy(path);
    const Outcome native = readNative(path);

    if (!sameError(legacy.error, native.error))
    {
        std::cerr << "ERRORS " << path << " (records): legacy " << legacy.error << ", native " << native.error << "\n";
        ++failures;
        return;
    }
    if (legacy.error != 0)
    {
        ++rejected;
        std::cout << "  rejected by both (error " << legacy.error << "): " << path << std::endl;
    }
    if (legacy.records.size() != native.records.size())
    {
        std::cerr << "RECORDS " << path << ": legacy " << legacy.records.size() << ", native " << native.records.size() << "\n";
        ++failures;
        return;
    }
    for (std::size_t r = 0; r < legacy.records.size(); ++r)
        if (!sameRecord(legacy.records[r], native.records[r], path + " record " + std::to_string(r))) ++failures;
    records += legacy.records.size();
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
        ICLegacyBridge::LegacyPreparation prepared;
        legacy = ICLegacyBridge::recordFromLegacy(molecules, {path, 0, molecules.empty() ? "" : molecules.front()->getName()}, prepared);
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

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////// EDGE CASES //////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

const std::string MOLECULE = "@<TRIPOS>MOLECULE\nLIG\n 3 2 1 0 0\nSMALL\nUSER_CHARGES\n\n";
const std::string ATOMS =
    "@<TRIPOS>ATOM\n"
    "      1 C1          0.0000    0.0000    0.0000 C.3     1  LIG1       -0.1000\n"
    "      2 O1          1.4000    0.0000    0.0000 O.3     1  LIG1       -0.5000\n"
    "      3 H1          1.8000    0.9000    0.0000 H       1  LIG1        0.4000\n";
const std::string BONDS = "@<TRIPOS>BOND\n     1     1     2    1\n     2     2     3    1\n";
const std::string SUBSTRUCTURES = "@<TRIPOS>SUBSTRUCTURE\n     1 LIG1        1 RESIDUE           4 A     LIG     0 ROOT\n";
const std::string RECORD = MOLECULE + ATOMS + BONDS + SUBSTRUCTURES;

/** @brief Files of the edge cases, in a fresh directory */
class Files
{
public:
    Files()
    {
        std::string pattern = (fs::temp_directory_path() / "mol2_parity_test.XXXXXX").string();
        if (mkdtemp(pattern.data()) == nullptr) throw std::runtime_error("mkdtemp");
        dir_ = pattern;
    }
    ~Files()
    {
        for (const fs::path& f : files_) fs::remove(f);
        fs::remove(dir_);
    }

    std::string write(const std::string& content)
    {
        const fs::path path = dir_ / ("case" + std::to_string(files_.size()) + ".mol2");
        std::ofstream(path, std::ios::binary) << content;
        files_.push_back(path);
        return path.string();
    }

private:
    fs::path              dir_;
    std::vector<fs::path> files_;
};

bool sameOutcome(const Outcome& a, const Outcome& b, const std::string& where, bool verbose = true)
{
    if (!sameError(a.error, b.error) || a.records.size() != b.records.size()) return false;
    for (std::size_t r = 0; r < a.records.size(); ++r)
        if (!sameRecord(a.records[r], b.records[r], where, verbose)) return false;
    return true;
}

std::string withLineEnd(const std::string& text, const std::string& end)
{
    std::string out;
    for (char c : text) out += c == '\n' ? end : std::string(1, c);
    return out;
}

void testEdgeCases()
{
    Files files;

    // Read the same by both readers
    const std::vector<std::pair<std::string, std::string>> same = {
        {"standard", RECORD},
        {"text before the first record, two records", "# score -7.1\n\n" + RECORD + RECORD},
        {"CRLF", withLineEnd(RECORD, "\r\n")},
        {"CR CR LF", withLineEnd(RECORD, "\r\r\n")},
        {"comment lines in the blocks", MOLECULE + "@<TRIPOS>ATOM\n# atoms\n" + ATOMS.substr(14)
                                        + "@<TRIPOS>BOND\n#\n" + BONDS.substr(14) + "# end of bonds\n"
                                        + "@<TRIPOS>SUBSTRUCTURE\n# residues\n" + SUBSTRUCTURES.substr(22)},
        {"no final newline", RECORD.substr(0, RECORD.size() - 1)},
        {"name longer than 200 characters", "@<TRIPOS>MOLECULE\n" + std::string(201, 'n') + "\n 3 2 1\nSMALL\n" + ATOMS + BONDS},
        {"no counts", "@<TRIPOS>MOLECULE\nLIG\n 3\nSMALL\n" + ATOMS + BONDS},
        {"no molecule type", "@<TRIPOS>MOLECULE\nLIG\n 3 2\n" + ATOMS + BONDS},
        {"fewer atoms than counted", "@<TRIPOS>MOLECULE\nLIG\n 4 2\nSMALL\n" + ATOMS + BONDS},
        {"more atoms than counted", "@<TRIPOS>MOLECULE\nLIG\n 2 1\nSMALL\n" + ATOMS + "@<TRIPOS>BOND\n 1 1 2 1\n"},
        {"more bonds than counted", "@<TRIPOS>MOLECULE\nLIG\n 3 1\nSMALL\n" + ATOMS + BONDS},
        {"bond atom above the atom count", MOLECULE + ATOMS + "@<TRIPOS>BOND\n 1 1 2 1\n 2 2 4 1\n"},
        {"bond of an atom with itself", MOLECULE + ATOMS + "@<TRIPOS>BOND\n 1 1 2 1\n 2 2 2 1\n"},
        {"too few atom fields", MOLECULE + "@<TRIPOS>ATOM\n 1 C1 0 0 0\n" + BONDS},
        {"fewer substructures than counted", "@<TRIPOS>MOLECULE\nLIG\n 3 2 2\nSMALL\n" + ATOMS + SUBSTRUCTURES + BONDS},
        {"no SET block", "@<TRIPOS>MOLECULE\nLIG\n 3 2 1 0 1\nSMALL\n" + ATOMS + BONDS + SUBSTRUCTURES},
        {"empty file", ""},
        {"no record", "nothing\n"},
    };
    for (const auto& [name, content] : same)
    {
        const std::string path = files.write(content);
        const Outcome legacy = readLegacy(path);
        const Outcome native = readNative(path);
        if (!sameOutcome(legacy, native, name))
        {
            std::cerr << "EDGE CASE \"" << name << "\": legacy " << legacy.error << " (" << legacy.records.size()
                      << " records), native " << native.error << " (" << native.records.size() << " records)\n";
            ++failures;
        }
    }

    // Deliberate changes: what the legacy reader does, and what the native reader does instead
    struct Changed
    {
        std::string name;
        std::string content;
        long        legacyError;    // legacy error code, 0 when it reads the file
        std::size_t legacyRecords;  // records read by the legacy reader when it reads the file
        std::string nativeAs;       // the native reader reads the file as this one
    };
    const std::string ion = "@<TRIPOS>MOLECULE\nZN\n 1 0 1\nSMALL\n\n@<TRIPOS>ATOM\n 1 ZN 0 0 0 Zn 1 ZN1 2.0\n"
                            "@<TRIPOS>SUBSTRUCTURE\n 1 ZN1 1 RESIDUE 4 A ZN 0 ROOT\n";
    const std::vector<Changed> changed = {
        {"BOND before ATOM", MOLECULE + BONDS + ATOMS + SUBSTRUCTURES, 2020408, 0, RECORD},
        {"SUBSTRUCTURE between ATOM and BOND", MOLECULE + ATOMS + SUBSTRUCTURES + BONDS, 2020408, 0, RECORD},
        {"UNITY_ATOM_ATTR between ATOM and BOND",
         MOLECULE + ATOMS + "@<TRIPOS>UNITY_ATOM_ATTR\n1 1\ncharge 0\n" + BONDS + SUBSTRUCTURES, 2020408, 0, RECORD},
        {"empty line after the atoms", MOLECULE + ATOMS + "\n" + BONDS + SUBSTRUCTURES, 2020408, 0, RECORD},
        {"no BOND block without bond", ion, 2020408, 0, ion + "@<TRIPOS>BOND\n"},
        {"record without BOND block and without bond, then a record", ion + RECORD, 2020408, 0,
         ion + "@<TRIPOS>BOND\n" + RECORD},
        {"record without BOND block, then a record (merged by the legacy reader)",
         MOLECULE + ATOMS + SUBSTRUCTURES + RECORD, 0, 1, "invalid: 2010406"},
        {"repeated SUBSTRUCTURE (residues accumulated by the legacy reader)",
         MOLECULE + ATOMS + BONDS + "@<TRIPOS>SUBSTRUCTURE\n     1 LIG1        1 RESIDUE           4 B     LIG     0 ROOT\n"
                  + SUBSTRUCTURES, 0, 1, RECORD},
        {"atom block cut by the end of the file",
         "@<TRIPOS>MOLECULE\nLIG\n 4 0 1\nSMALL\n\n" + SUBSTRUCTURES + ATOMS, 2020602, 0, "invalid: 2020601"},
        {"substructure block cut by the end of the file",
         "@<TRIPOS>MOLECULE\nLIG\n 3 2 2\nSMALL\n" + ATOMS + BONDS + SUBSTRUCTURES, 2020502, 0, "invalid: 2020501"},
    };
    for (const Changed& c : changed)
    {
        const std::string path = files.write(c.content);
        const Outcome legacy = readLegacy(path);
        const Outcome native = readNative(path);

        Outcome expected;
        if (c.nativeAs.starts_with("invalid: ")) expected.error = std::stol(c.nativeAs.substr(9));
        else                                     expected = readNative(files.write(c.nativeAs));

        const bool legacyAsExpected = legacy.error == c.legacyError && (c.legacyError != 0 || legacy.records.size() == c.legacyRecords);
        if (!legacyAsExpected || !sameOutcome(native, expected, c.name) || sameOutcome(legacy, native, c.name, false))
        {
            std::cerr << "CHANGED CASE \"" << c.name << "\": legacy " << legacy.error << " (" << legacy.records.size()
                      << " records), native " << native.error << " (" << native.records.size()
                      << " records), native expected " << expected.error << " (" << expected.records.size() << " records)\n";
            ++failures;
        }
    }
    std::cout << same.size() << " edge cases read the same, " << changed.size() << " deliberate changes checked" << std::endl;
}

}

int main(int argc, char** argv)
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    const bool full = argc > 1 && std::string(argv[1]) == "--full";
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    testTables();
    testEdgeCases();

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
