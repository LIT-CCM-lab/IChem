// Unit tests of the MOL2 reader (ICIO): each block on a few lines of text
// (fields, error codes), the record reader (block order, records, format
// table, carriage returns) and ICMole's conventions (residues, elements,
// warnings).

#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

#include "headers/ICIO/mol2_conventions.h"
#include "headers/ICIO/mol2_reader.h"
#include "headers/ICIO/mol2_source.h"
#include "headers/ICCore/error.h"

using namespace ICIO;
namespace fs = std::filesystem;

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

/** @brief Error code of a call, 0 when it succeeds (-1: another exception) */
template <class F>
long errorCode(F&& f)
{
    try { f(); return 0; }
    catch (ICCore::Error& e) { return e.getCode(); }
    catch (std::exception&)       { return -1; }
}

/** @brief Message of the MoleExcept thrown by a call (empty when none) */
template <class F>
std::string errorMessage(F&& f)
{
    try { f(); }
    catch (ICCore::Error& e) { return e.getData(); }
    return "";
}

/** @brief A section made of these lines, its marker on line 10 */
struct Text
{
    std::vector<std::string> lines;
    Mol2Section section(std::string_view tag = "") const
    {
        views.assign(lines.begin(), lines.end());
        return Mol2Section(tag, views, 10);
    }
    mutable std::vector<std::string_view> views;
};

bool same(const ICCore::Vec3& a, const ICCore::Vec3& b)
{
    return a.x == b.x && a.y == b.y && a.z == b.z;
}

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// BLOCKS /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

/** @brief Numbers as atof / atoi give them, bit for bit, for any field */
void testNumbers()
{
    auto sameReal = [](const std::string& text) {
        const double expected = std::atof(text.c_str());
        const double actual = mol2Real(text);
        const bool ok = std::memcmp(&expected, &actual, sizeof(double)) == 0;
        if (!ok) std::cerr << "mol2Real(\"" << text << "\") = " << actual << ", atof: " << expected << std::endl;
        return ok;
    };
    auto sameInteger = [](const std::string& text) {
        const bool ok = mol2Integer(text) == std::atoi(text.c_str());
        if (!ok) std::cerr << "mol2Integer(\"" << text << "\") = " << mol2Integer(text) << std::endl;
        return ok;
    };

    for (const char* text : {"0", "-0", "+0", "0.000", "-0.000", "1.", "-1.", ".5", "-.5", "+.5", ".", "-", "+", "",
                             "12.345", "-12.345", "1e3", "1E-2", "-1.5e+2", "0x1p3", "inf", "-nan", "1.2.3",
                             "12abc", "--1", "1-", "00000000000000000001.5", "123456789012345.6", "12345678901234.5",
                             "0.0000000000000000000001", "0.00000000000000000000001", "1.5000000000000000000000",
                             "99999999999999.9", "0.1", "0.2", "0.3", "1.000000000000001", "3.141592653589793",
                             "-179.995", "89.9995", "1\r", "4.2\t"})
    {
        CHECK(sameReal(text));
        CHECK(sameInteger(text));
    }
    for (const char* text : {"123456789", "-123456789", "1234567890", "2147483647", "-2147483648", "+42", "0012", "7a"})
        CHECK(sameInteger(text));

    // Random decimals as MOL2 files write them, and longer ones
    std::mt19937_64 random(42);
    std::uniform_int_distribution<int> digit(0, 9), length(0, 9), coin(0, 3);
    int failed = 0;
    for (int n = 0; n < 2000000 && failed < 10; ++n)
    {
        std::string text;
        if (coin(random) == 0) text += '-';
        const int before = length(random) % 5, after = length(random) + (coin(random) == 0 ? 12 : 0);
        for (int k = 0; k < before; ++k) text += static_cast<char>('0' + digit(random));
        if (coin(random) != 0) text += '.';
        for (int k = 0; k < after; ++k) text += static_cast<char>('0' + digit(random));
        if (!sameReal(text)) ++failed;
        if (!sameInteger(text)) ++failed;
    }
    CHECK(failed == 0);
}

void testMarkers()
{
    CHECK(isMol2Marker("@<TRIPOS>ATOM"));
    CHECK(isMol2Marker("  @<TRIPOS>BOND  "));
    CHECK(!isMol2Marker("ATOM"));
    CHECK(mol2MarkerTag("@<TRIPOS>ATOM") == "ATOM");
    CHECK(mol2MarkerTag(" @<TRIPOS>UNITY_ATOM_ATTR extra") == "UNITY_ATOM_ATTR");
    CHECK(mol2MarkerTag("@<TRIPOS>MOLECULE\r") == "MOLECULE");
    CHECK(mol2MarkerTag("@<TRIPOS>").empty());
    CHECK(mol2MarkerTag("no marker").empty());
}

void testMoleculeBlock()
{
    Mol2MoleculeBlock block;
    const Text text{{"  ligand 1 \t", " 3 2 1 0 4", "SMALL", "USER_CHARGES", "", "comment"}};
    block.read(text.section());
    CHECK(block.name == "ligand 1");
    CHECK(block.numAtoms == 3 && block.numBonds == 2 && block.numSubstructures == 1 && block.numSets == 4);
    CHECK(block.moleculeType == "SMALL" && block.chargeType == "USER_CHARGES");

    // Only two counts: no substructure nor set
    block.read(Text{{"x", "5 4", "PROTEIN"}}.section());
    CHECK(block.numAtoms == 5 && block.numBonds == 4 && block.numSubstructures == 0 && block.numSets == 0);
    CHECK(block.chargeType.empty());

    CHECK(errorCode([&] { block.read(Text{{"x", "5", "SMALL"}}.section()); }) == 2010402);
    CHECK(errorCode([&] { block.read(Text{{"x"}}.section()); }) == 2010402);
    CHECK(errorCode([&] { block.read(Text{{"x", "5 4"}}.section()); }) == 2010403);
    CHECK(errorCode([&] { block.read(Text{{std::string(201, 'a'), "5 4", "SMALL"}}.section()); }) == 2020400);
    CHECK(errorCode([&] { block.read(Text{{std::string(200, 'a'), "5 4", "SMALL"}}.section()); }) == 0);
}

void testAtomBlock()
{
    Mol2AtomBlock block;
    const Text text{{
        "      1 C1         -1.23449    0.0005   12.0 C.ar    7  PHE7       -0.1430",
        "# a comment",
        "2\tN\t1\t2\t3\tN.am",
    }};
    block.read(text.section(), 2);
    CHECK(block.size() == 2);
    CHECK(block[0].id == 1 && block[0].name == "C1" && block[0].type == "C.ar");
    CHECK(same(block[0].position, {-1.234, 0.001, 12.0}));  // rounded to 3 decimals
    CHECK(block[0].substructureId == 7 && block[0].substructureName == "PHE7" && block[0].charge == -0.143);
    // Missing substructure and charge fields
    CHECK(block[1].id == 2 && block[1].name == "N" && block[1].type == "N.am");
    CHECK(block[1].substructureId == 0 && block[1].substructureName.empty() && block[1].charge == 0.0);

    // atoi / atof leniency
    block.read(Text{{"3x A 1.5e1 +2 -0 C.3 2b"}}.section(), 1);
    CHECK(block[0].id == 3 && same(block[0].position, {15.0, 2.0, 0.0}) && block[0].substructureId == 2);

    // Lines after the atoms: empty or comment
    CHECK(errorCode([&] { block.read(Text{{"1 C 0 0 0 C.3", ""}}.section(), 1); }) == 0);
    CHECK(errorCode([&] { block.read(Text{{"1 C 0 0 0 C.3", "  # comment"}}.section(), 1); }) == 0);
    CHECK(errorCode([&] { block.read(Text{{"1 C 0 0 0 C.3", "2 C 0 0 0 C.3"}}.section(), 1); }) == 2020408);
    // Fewer atoms than counted
    CHECK(errorCode([&] { block.read(Text{{"1 C 0 0 0 C.3"}}.section(), 2); }) == 2020601);
    CHECK(errorCode([&] { block.read(Text{{"1 C 0 0 0 C.3", "END", "2 C 0 0 0 C.3"}}.section(), 2); }) == 2020601);
    CHECK(errorCode([&] { block.read(Text{{"1 C 0 0 0"}}.section(), 1); }) == 2020602);
    // The message names the line: "1 C 0 0 0" is line 11
    CHECK(errorMessage([&] { block.read(Text{{"1 C 0 0 0"}}.section(), 1); }).find("(line 11)") != std::string::npos);
}

void testBondBlock()
{
    Mol2BondBlock block;
    const Text text{{
        "1 1 2 1", "2 2 3 2", "# comment", "3 3 4 3", "4 4 5 ar", "5 5 6 am", "6 6 1 du", "7 1 3 un", "8 1 4", "",
    }};
    block.read(text.section(), 8, 6);
    CHECK(block.size() == 8);
    CHECK(block[0].atom1 == 0 && block[0].atom2 == 1 && block[0].order == ICCore::BondOrder::SINGLE);
    CHECK(block[1].order == ICCore::BondOrder::DOUBLE);
    CHECK(block[2].order == ICCore::BondOrder::TRIPLE);
    CHECK(block[3].order == ICCore::BondOrder::AROMATIC);
    CHECK(block[4].order == ICCore::BondOrder::AMIDE);
    CHECK(block[5].order == ICCore::BondOrder::DUMMY && block[6].order == ICCore::BondOrder::DUMMY);
    CHECK(block[7].order == ICCore::BondOrder::DUMMY);  // no type

    CHECK(errorCode([&] { block.read(Text{{"1 1 7 1"}}.section(), 1, 6); }) == 2020703);
    CHECK(errorCode([&] { block.read(Text{{"1 0 2 1"}}.section(), 1, 6); }) == 2020703);
    CHECK(errorCode([&] { block.read(Text{{"1 2 2 1"}}.section(), 1, 6); }) == 1040601);
    CHECK(errorCode([&] { block.read(Text{{"1"}}.section(), 1, 6); }) == 1040601);  // atoms default to the first
    CHECK(errorCode([&] { block.read(Text{{"1 1 2 1"}}.section(), 2, 6); }) == 2020701);
    CHECK(errorCode([&] { block.read(Text{{"1 1 2 1", "2 2 3 1"}}.section(), 1, 6); }) == 2020409);
    CHECK(errorCode([&] { block.read(Text{{"1 1 2 1"}}.section(), 0, 6); }) == 2020409);
}

void testSubstructureBlock()
{
    Mol2SubstructureBlock block;
    const Text text{{"1 ALA12 4 RESIDUE 1 A ALA 1 ROOT", "# comment", "2 **** 9", "3 extra line ignored"}};
    block.read(text.section(), 2);
    CHECK(block.size() == 2);
    CHECK(block[0].id == 1 && block[0].name == "ALA12" && block[0].rootAtom == 4 && block[0].type == "RESIDUE");
    CHECK(block[0].chain == "A" && block[0].subType == "ALA");
    CHECK(block[1].id == 2 && block[1].name == "****" && block[1].chain.empty() && block[1].subType.empty());

    CHECK(errorCode([&] { block.read(Text{{"1 ALA12 4"}}.section(), 2); }) == 2020501);
    CHECK(errorCode([&] { block.read(Text{{"1 ALA12"}}.section(), 1); }) == 2020502);
}

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// RECORDS ////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

/** @brief Files of the test, in a fresh directory */
class Files
{
public:
    Files()
    {
        std::string pattern = (fs::temp_directory_path() / "mol2_blocks_test.XXXXXX").string();
        if (mkdtemp(pattern.data()) == nullptr) throw std::runtime_error("mkdtemp");
        dir_ = pattern;
    }
    ~Files()
    {
        for (const fs::path& f : files_) fs::remove(f);
        fs::remove(dir_);
    }

    std::string write(const std::string& name, const std::string& content)
    {
        const fs::path path = dir_ / name;
        std::ofstream(path, std::ios::binary) << content;
        files_.push_back(path);
        return path.string();
    }

private:
    fs::path              dir_;
    std::vector<fs::path> files_;
};

const std::string MOLECULE = "@<TRIPOS>MOLECULE\nLIG\n 3 2 2 0 0\nSMALL\nUSER_CHARGES\n\n";
const std::string ATOMS =
    "@<TRIPOS>ATOM\n"
    "      1 C1          0.0000    0.0000    0.0000 C.3     1  LIG1       -0.1000\n"
    "      2 O1          1.4000    0.0000    0.0000 O.3     1  LIG1       -0.5000\n"
    "      3 ZN          3.0000    0.0000    0.0000 Zn      2  ZN2         2.0000\n";
const std::string BONDS = "@<TRIPOS>BOND\n     1     1     2    1\n     2     2     3    du\n";
const std::string SUBSTRUCTURES =
    "@<TRIPOS>SUBSTRUCTURE\n"
    "     1 LIG1        1 RESIDUE           4 A     LIG     0 ROOT\n"
    "     2 ZN2         3 RESIDUE           4 A     ZN      0 ROOT\n";

std::vector<Mol2Record> readAll(const std::string& path, Mol2Format format = Mol2Format::standard())
{
    std::vector<Mol2Record> records;
    Mol2Reader reader(path, std::move(format));
    for (Mol2Record record; reader.next(record); record = Mol2Record{}) records.push_back(std::move(record));
    return records;
}

bool sameAtoms(const Mol2AtomBlock& a, const Mol2AtomBlock& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i].id != b[i].id || a[i].name != b[i].name || !same(a[i].position, b[i].position)
                || a[i].type != b[i].type || a[i].substructureId != b[i].substructureId
                || a[i].substructureName != b[i].substructureName || a[i].charge != b[i].charge)
            return false;
    return true;
}

bool sameRecord(const Mol2Record& a, const Mol2Record& b)
{
    bool same = a.molecule.name == b.molecule.name && sameAtoms(a.atoms, b.atoms)
             && a.bonds.size() == b.bonds.size() && a.substructures.size() == b.substructures.size();
    for (std::size_t i = 0; same && i < a.bonds.size(); ++i)
        same = a.bonds[i].atom1 == b.bonds[i].atom1 && a.bonds[i].atom2 == b.bonds[i].atom2
            && a.bonds[i].order == b.bonds[i].order;
    for (std::size_t i = 0; same && i < a.substructures.size(); ++i)
        same = a.substructures[i].line == b.substructures[i].line;
    return same;
}

void testReader()
{
    Files files;
    const std::string standard = files.write("standard.mol2", "# DOCK score\n\n" + MOLECULE + ATOMS + BONDS + SUBSTRUCTURES);
    const std::vector<Mol2Record> reference = readAll(standard);
    CHECK(reference.size() == 1);
    CHECK(reference[0].atoms.size() == 3 && reference[0].bonds.size() == 2 && reference[0].substructures.size() == 2);
    CHECK((reference[0].sections == std::vector<std::string>{"ATOM", "BOND", "SUBSTRUCTURE"}));

    // Blocks in any order after MOLECULE, other blocks between them
    for (const std::string& content : {
             MOLECULE + SUBSTRUCTURES + BONDS + ATOMS,
             MOLECULE + BONDS + ATOMS + SUBSTRUCTURES,
             MOLECULE + ATOMS + "@<TRIPOS>UNITY_ATOM_ATTR\n1 1\ncharge 0\n" + BONDS + SUBSTRUCTURES,
             MOLECULE + "@<TRIPOS>COMMENT\nfree text\n" + ATOMS + "\n# trailing comment\n" + BONDS + SUBSTRUCTURES})
    {
        const std::vector<Mol2Record> records = readAll(files.write("order.mol2", content));
        CHECK(records.size() == 1 && sameRecord(records[0], reference[0]));
    }

    // Several records; a record may have no atom
    const std::string empty = "@<TRIPOS>MOLECULE\nempty\n0 0\nSMALL\n@<TRIPOS>ATOM\n";
    const std::vector<Mol2Record> three = readAll(files.write("three.mol2",
        MOLECULE + ATOMS + BONDS + SUBSTRUCTURES + empty + MOLECULE + ATOMS + BONDS + SUBSTRUCTURES));
    CHECK(three.size() == 3);
    CHECK(three.size() == 3 && three[1].molecule.name == "empty" && three[1].atoms.empty());
    CHECK(three.size() == 3 && sameRecord(three[2], reference[0]));

    // Carriage returns, no final newline
    std::string crlf;
    for (char c : MOLECULE + ATOMS + BONDS + SUBSTRUCTURES)
        crlf += c == '\n' ? std::string("\r\n") : std::string(1, c);
    crlf.pop_back();
    crlf.pop_back();
    const std::vector<Mol2Record> windows = readAll(files.write("crlf.mol2", crlf));
    CHECK(windows.size() == 1 && sameRecord(windows[0], reference[0]));
    // Of two consecutive carriage returns, the second is kept (MoleReader::getLine)
    const std::vector<Mol2Record> doubled = readAll(files.write("crcr.mol2",
        "@<TRIPOS>MOLECULE\nLIG\r\r\n 3 2 2\nSMALL\n" + ATOMS + BONDS + SUBSTRUCTURES));
    CHECK(doubled.size() == 1 && doubled[0].molecule.name == "LIG");  // trimmed

    // Carriage returns anywhere in a line: removed as MoleReader::getLine does
    {
        auto getLine = [](std::string line) {
            const std::size_t length = line.length();
            for (std::size_t i = 0; i < length && i < line.length(); ++i)
                if (line[i] == '\r') line.replace(i, 1, "");
            return line;
        };
        std::vector<std::string> patterns;
        for (int mask = 0; mask < (1 << 8); ++mask)  // every mix of 'a' and '\r' up to 8 characters
            for (int length = 1; length <= 8; ++length)
            {
                std::string line;
                for (int k = 0; k < length; ++k) line += (mask >> k) & 1 ? '\r' : 'a';
                patterns.push_back(line);
            }
        std::string content = MOLECULE + "@<TRIPOS>COMMENT\n";
        for (const std::string& line : patterns) content += "x" + line + "y\n";
        std::vector<std::string> comments;
        Mol2Format format = Mol2Format::standard();
        format.set("COMMENT", [&comments](const Mol2Section& section, Mol2Record&) {
            for (const std::string_view line : section.lines()) comments.emplace_back(line);
        });
        readAll(files.write("cr.mol2", content + ATOMS + BONDS), format);
        bool allSame = comments.size() == patterns.size();
        for (std::size_t k = 0; allSame && k < patterns.size(); ++k)
            allSame = comments[k] == getLine("x" + patterns[k] + "y");
        CHECK(allSame);
    }

    // Lines longer than the read buffer, and files of many buffers
    const std::string longComment = "# " + std::string(200000, 'x') + "\n";
    const std::vector<Mol2Record> longLine = readAll(files.write("long.mol2",
        longComment + MOLECULE + "@<TRIPOS>COMMENT\n" + longComment + ATOMS + BONDS + SUBSTRUCTURES + longComment));
    CHECK(longLine.size() == 1 && sameRecord(longLine[0], reference[0]));
    std::string many;
    for (int k = 0; k < 3000; ++k) many += MOLECULE + ATOMS + BONDS + SUBSTRUCTURES;
    const std::vector<Mol2Record> manyRecords = readAll(files.write("many.mol2", many));
    bool allSame = manyRecords.size() == 3000;
    for (const Mol2Record& record : manyRecords) allSame = allSame && sameRecord(record, reference[0]);
    CHECK(allSame);
    // Empty lines, a NUL character kept in a name, and record texts
    const std::vector<Mol2Record> nul = readAll(files.write("nul.mol2",
        "\n\n@<TRIPOS>MOLECULE\nLI" + std::string(1, '\0') + "G\n 3 2 2\nSMALL\n\n" + ATOMS + BONDS + SUBSTRUCTURES));
    CHECK(nul.size() == 1 && nul[0].molecule.name == "LI" + std::string(1, '\0') + "G");
    {
        Mol2Reader reader(files.write("texts.mol2", "header\n" + MOLECULE + ATOMS + BONDS + "\n" + MOLECULE + ATOMS + BONDS));
        Mol2Text first, second, none;
        CHECK(reader.nextText(first) && reader.nextText(second) && !reader.nextText(none));
        CHECK(first.firstLine == 2 && second.firstLine == 2 + first.lines.size());
        Mol2Record parsed;
        reader.parse(second, parsed);
        CHECK(sameAtoms(parsed.atoms, reference[0].atoms));
    }

    // Record errors
    CHECK(errorCode([&] { readAll(files.write("e1.mol2", "")); }) == 2010405);
    CHECK(errorCode([&] { readAll(files.write("e2.mol2", "no record\n")); }) == 2010405);
    CHECK(errorCode([&] { readAll(files.write("e3.mol2", MOLECULE + BONDS + SUBSTRUCTURES)); }) == 2010405);
    CHECK(errorCode([&] { readAll(files.write("e4.mol2", MOLECULE + ATOMS + SUBSTRUCTURES)); }) == 2010406);
    CHECK(errorCode([&] { readAll(files.write("e5.mol2",
        "@<TRIPOS>MOLECULE\nLIG\n 3 2 2 0 1\nSMALL\n" + ATOMS + BONDS + SUBSTRUCTURES)); }) == 2010407);
    CHECK(errorCode([&] { readAll(files.write("e6.mol2",
        "@<TRIPOS>MOLECULE\nLIG\n 3 2 2 0 1\nSMALL\n" + ATOMS + BONDS + "@<TRIPOS>SET\n" + SUBSTRUCTURES)); }) == 0);
    // No BOND block needed without bond
    CHECK(errorCode([&] { readAll(files.write("e7.mol2", "@<TRIPOS>MOLECULE\nLIG\n 3 0 2\nSMALL\n" + ATOMS + SUBSTRUCTURES)); }) == 0);
    // The error names the line of the file: the bond "1 1 4 1" is line 12
    const std::string message = errorMessage([&] {
        readAll(files.write("e8.mol2", MOLECULE + ATOMS + "@<TRIPOS>BOND\n1 1 4 1\n2 2 3 1\n"));
    });
    CHECK(message.find("(line 12)") != std::string::npos);
}

void testFormat()
{
    Files files;
    const std::string path = files.write("format.mol2", MOLECULE + "@<TRIPOS>COMMENT\nscore -7.2\n" + ATOMS + BONDS + SUBSTRUCTURES);

    // Blocks skipped
    Mol2Format format = Mol2Format::standard();
    format.remove("BOND").remove("SUBSTRUCTURE");
    CHECK(format.find("BOND") == nullptr && format.find("ATOM") != nullptr);
    std::vector<Mol2Record> records = readAll(path, format);
    CHECK(records.size() == 1 && records[0].atoms.size() == 3 && records[0].bonds.empty() && records[0].substructures.empty());
    CHECK(records.size() == 1 && (records[0].sections == std::vector<std::string>{"COMMENT", "ATOM", "BOND", "SUBSTRUCTURE"}));

    // A block read by another reader: positions only
    format.set("ATOM", [](const Mol2Section& section, Mol2Record& record) {
        Mol2AtomBlock all;
        all.read(section, record.molecule.numAtoms);
        record.atoms = Mol2AtomBlock();
        CHECK(all.size() == 3);
    });
    records = readAll(path, format);
    CHECK(records.size() == 1 && records[0].atoms.empty());

    // A new block
    std::vector<std::string> comments;
    format = Mol2Format::standard();
    format.set("COMMENT", [&comments](const Mol2Section& section, Mol2Record&) {
        for (const std::string_view line : section.lines()) comments.emplace_back(line);
    });
    records = readAll(path, format);
    CHECK(records.size() == 1 && records[0].bonds.size() == 2);
    CHECK((comments == std::vector<std::string>{"score -7.2"}));
}

////////////////////////////////////////////////////////////////////////////////
///////////////////////////////// CONVENTIONS //////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

class Collected final : public ICCore::Diagnostics
{
public:
    void warning(std::string_view, const std::string& message) override { messages.push_back(message); }
    std::vector<std::string> messages;
};

void testConventions()
{
    Files files;
    const std::string atoms =
        "@<TRIPOS>ATOM\n"
        "1 N   0 0 0 N.am  1 ALA12\n"
        "2 CA  0 0 0 C.3   1 ALA12\n"
        "3 P   0 0 0 P.3   2 G7\n"
        "4 O   0 0 0 O.3   3 HOH500\n"
        "5 X   0 0 0 Co    4 ****\n"
        "6 Y   0 0 0 Qq    5 <0>\n"
        "7 Z   0 0 0 C.3\n"
        "8 W   0 0 0 C.3   6 ALA12B\n"
        "9 V   0 0 0 C.3   9 MISSING\n"
        "10 U  0 0 0 C.3   7 XYZ99\n";
    const std::string substructures =
        "@<TRIPOS>SUBSTRUCTURE\n"
        "1 ALA12 1 RESIDUE 1 A ALA\n"
        "2 G7 3 RESIDUE 1 B G\n"
        "3 HOH500 4\n"
        "4 **** 5 RESIDUE 1 ****\n"
        "5 <0> 6\n"
        "6 ALA12B 8 RESIDUE 1 A ALA\n"
        "1 TMP 1\n"
        "7 XYZ99 10 RESIDUE 1 A LIG\n";
    const std::string path = files.write("conventions.mol2",
        "@<TRIPOS>MOLECULE\nM\n10 1 8\nPROTEIN\n" + atoms + "@<TRIPOS>BOND\n1 1 2 nc\n" + substructures);

    Collected diagnostics;
    std::vector<Mol2Record> records = readAll(path);
    CHECK(records.size() == 1);
    if (records.size() != 1) return;
    const Mol2Molecule molecule = applyLegacyConventions(std::move(records[0]), &diagnostics);

    CHECK(molecule.name == "M");
    CHECK((molecule.chains == std::vector<std::string>{"A", "B", "XX"}));
    // ALA12 of sub-type ALA: ALA 12; G7 of sub-type G: G 7; HOH500 without
    // sub-type: HOH 500 (amino acid table); "****" without chain: TMP 0 of
    // chain XX; "<0>": its first characters; ALA12B: ALA 12 again; TMP: TMP 0
    // again; XYZ99 of sub-type LIG: LIG 99
    CHECK(molecule.residues.size() == 6);
    if (molecule.residues.size() == 6)
    {
        CHECK(molecule.residues[0].name == "ALA" && molecule.residues[0].number == 12  && molecule.residues[0].chain == 0);
        CHECK(molecule.residues[1].name == "G"   && molecule.residues[1].number == 7   && molecule.residues[1].chain == 1);
        CHECK(molecule.residues[2].name == "HOH" && molecule.residues[2].number == 500 && molecule.residues[2].chain == 2);
        CHECK(molecule.residues[3].name == "TMP" && molecule.residues[3].number == 0   && molecule.residues[3].chain == 2);
        CHECK(molecule.residues[4].name == "<0>" && molecule.residues[4].number == 0   && molecule.residues[4].chain == 2);
        CHECK(molecule.residues[5].name == "LIG" && molecule.residues[5].number == 99  && molecule.residues[5].chain == 0);
    }
    CHECK(molecule.atoms.size() == 10);
    if (molecule.atoms.size() == 10)
    {
        CHECK(molecule.atoms[0].residue == 0 && molecule.atoms[1].residue == 0);
        CHECK(molecule.atoms[2].residue == 1 && molecule.atoms[3].residue == 2);
        CHECK(molecule.atoms[4].residue == ICCore::NO_INDEX);  // the substructure is (4, TMP), the atom says (4, ****)
        CHECK(molecule.atoms[5].residue == 3);                 // "<...>": substructure (1, TMP)
        CHECK(molecule.atoms[6].residue == ICCore::NO_INDEX);  // no substructure
        CHECK(molecule.atoms[7].residue == 0);                 // ALA12B: ALA 12 of chain A
        CHECK(molecule.atoms[8].residue == ICCore::NO_INDEX);  // substructure not found
        CHECK(molecule.atoms[9].residue == 5);
        CHECK(molecule.atoms[0].atomicNumber == 7 && molecule.atoms[2].atomicNumber == 15);
        CHECK(molecule.atoms[4].type == "Co.oh" && molecule.atoms[4].atomicNumber == 27);
        CHECK(molecule.atoms[5].type == "Qq" && molecule.atoms[5].atomicNumber == 0);
    }
    CHECK(molecule.bonds.size() == 1 && molecule.bonds[0].order == ICCore::BondOrder::DUMMY);

    // Warnings: substructures, then atoms, then bonds
    CHECK((diagnostics.messages == std::vector<std::string>{
        "substructure name differs from its type: 7 XYZ99 10 RESIDUE 1 A LIG",
        "unknown MOL2 type Qq of atom Y",
        "dummy bond between atoms N and CA"}));

    // A bond of an atom that was not read
    Mol2Format noAtoms = Mol2Format::standard();
    noAtoms.remove("ATOM");
    records = readAll(path, noAtoms);
    CHECK(records.size() == 1 && errorCode([&] { applyLegacyConventions(std::move(records[0])); }) == 2020703);
}

}

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// SOURCE /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

/** @brief Every warning, in order */
class AllWarnings final : public ICCore::Diagnostics
{
public:
    void warning(std::string_view origin, const std::string& message) override
    {
        lines.push_back(std::string(origin) + ": " + message);
    }
    std::vector<std::string> lines;
};

/**
 * @brief A perceiver reading the conformation: atom 0 flagged when its x is
 * positive, a warning for each perception
 */
class SignProbe final : public ICCore::Perceiver
{
public:
    explicit SignProbe(ICCore::Diagnostics* diagnostics) : diagnostics_(diagnostics) {}

    std::string name() const override { return "sign probe"; }
    ICCore::AnnotationSource source() const override { return ICCore::AnnotationSource::CONNECTIVITY; }

    void perceive(const ICCore::Conformation* reference, const ICCore::PerceptionOptions&,
                  ICCore::AnnotationWriter& out) const override
    {
        const bool positive = reference->position(0).x > 0;
        out.setAtomFlag(0, ICCore::AtomFlag::AROMATIC, positive);
        if (diagnostics_ != nullptr)
            diagnostics_->warning("sign probe", (positive ? "positive " : "negative ") + out.topology().atomName(0));
    }

    bool sameResult(const ICCore::Topology& topology, const ICCore::Conformation& conformation,
                    const ICCore::PerceptionOptions&) const override
    {
        return topology.atomFlags(0).has(ICCore::AtomFlag::AROMATIC) == (conformation.position(0).x > 0);
    }

private:
    ICCore::Diagnostics* diagnostics_;
};

std::shared_ptr<const ICCore::PerceptionPipeline> signPipeline(ICCore::Diagnostics* diagnostics)
{
    auto pipeline = std::make_shared<ICCore::PerceptionPipeline>();
    pipeline->add(std::make_shared<SignProbe>(diagnostics));
    return pipeline;
}

struct SourceRun
{
    std::vector<std::string> records;       // name, index, x of atom 0, flag of atom 0
    std::vector<std::string> warnings;
    long                     error = 0;
    std::size_t              shared = 0;    // records sharing the topology of the previous one
};

SourceRun readSource(const std::string& path, bool reuse, unsigned threads)
{
    SourceRun run;
    AllWarnings warnings;
    try
    {
        std::unique_ptr<Mol2Source> source;
        if (reuse) source = std::make_unique<Mol2Source>(path, PipelineFactory(signPipeline), ICCore::PerceptionOptions{},
                                                         &warnings, threads);
        else       source = std::make_unique<Mol2Source>(path, signPipeline(&warnings), ICCore::PerceptionOptions{},
                                                         &warnings);
        ICCore::Record record;
        std::shared_ptr<const ICCore::Topology> last;
        while (source->next(record))
        {
            if (record.topology == last) ++run.shared;
            last = record.topology;
            const ICCore::ConformationInfo& info = record.conformation.info();
            run.records.push_back(info.name + " " + std::to_string(info.record) + " "
                                  + std::to_string(record.conformation.position(0).x) + " "
                                  + std::to_string(record.topology->atomFlags(0).has(ICCore::AtomFlag::AROMATIC)));
            record = ICCore::Record{};
        }
    }
    catch (ICCore::Error& e)
    {
        run.error = e.getCode();
    }
    run.warnings = warnings.lines;
    return run;
}

/**
 * @brief Records shared or perceived, read by chunks on several threads: the
 * records, annotations, warnings and errors of a reading that perceives
 * every record, in the same order
 */
void testSource()
{
    Files files;
    auto record = [](int k, double x, const std::string& atom, const std::string& type) {
        return "@<TRIPOS>MOLECULE\npose" + std::to_string(k) + "\n 2 1 1\nSMALL\n@<TRIPOS>ATOM\n"
             + "      1 " + atom + "  " + std::to_string(x) + "  0.0  0.0 " + type + "  1  LIG1  0.1\n"
             + "      2 C2  1.5  0.0  0.0 C.3  1  LIG1  0.0\n"
             + "@<TRIPOS>BOND\n     1     1     2    1\n"
             + "@<TRIPOS>SUBSTRUCTURE\n     1 LIG1        1 RESIDUE 4 A LIG 0 ROOT\n";
    };
    std::string text, failing;
    for (int k = 0; k < 2600; ++k)
    {
        const double x = (k / 7) % 3 == 0 ? -1.0 - k * 0.001 : 1.0 + k * 0.001;   // sign changes
        const std::string atom = (k / 100) % 4 == 3 ? "N1" : "C1";                // structure changes
        const std::string type = k % 997 == 5 ? "Q" + std::to_string(k) : "C.3";  // unknown types: warnings
        const std::string r = k == 1800 ? record(k, x, atom, type).replace(record(k, x, atom, type).find(" 2 1 1"), 6, " 5 1 1")
                                        : record(k, x, atom, type);
        if (k % 500 == 250) text += "@<TRIPOS>MOLECULE\nempty" + std::to_string(k) + "\n 0 0\nSMALL\n@<TRIPOS>ATOM\n";
        text += record(k, x, atom, type);
        failing += r;
    }
    for (const std::string& content : {text, failing})
    {
        const std::string path = files.write("source.mol2", content);
        const SourceRun reference = readSource(path, false, 1);
        CHECK(!reference.records.empty());
        for (const unsigned threads : {1u, 3u, 16u})
        {
            const SourceRun run = readSource(path, true, threads);
            CHECK(run.records == reference.records);
            CHECK(run.warnings == reference.warnings);
            CHECK(run.error == reference.error);
            CHECK(run.shared > run.records.size() / 2);
        }
    }
    CHECK(readSource(files.write("failing.mol2", failing), false, 1).error == 2020601);
}

int main()
{
    testNumbers();
    testMarkers();
    testMoleculeBlock();
    testAtomBlock();
    testBondBlock();
    testSubstructureBlock();
    testReader();
    testFormat();
    testConventions();
    testSource();

    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " check(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] MOL2 blocks, reader and conventions" << std::endl;
    return EXIT_SUCCESS;
}
