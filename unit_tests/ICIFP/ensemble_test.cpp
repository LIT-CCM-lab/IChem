// Unit tests of the IFP ensemble mode (IChem IFP -r ... -l ...) on test/dataset

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICIFP/ensemble.h"

using namespace ICIFP;
namespace fs = std::filesystem;

namespace
{

int failures = 0;

// Variadic: conditions may contain commas (e.g. map[{i, j}])
#define CHECK(...)                                                                     \
    do {                                                                               \
        if (!(__VA_ARGS__)) {                                                          \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #__VA_ARGS__ \
                      << std::endl;                                                    \
            ++failures;                                                                \
        }                                                                              \
    } while (0)

const std::string DATA = std::string(ICHEM_SOURCE_DIR) + "/test/dataset/protlig/1eou/";

std::vector<std::string> readLines(const fs::path& path)
{
    std::ifstream in(path);
    std::vector<std::string> lines;
    for (std::string line; std::getline(in, line);) lines.push_back(line);
    return lines;
}

std::vector<std::string> split(const std::string& line)
{
    std::vector<std::string> fields;
    std::istringstream iss(line);
    for (std::string field; std::getline(iss, field, '\t');) fields.push_back(field);
    return fields;
}

bool throws(const std::vector<std::string>& inputs)
{
    try { parseEnsembleInputs(inputs); }
    catch (const ICMole::MoleExcept&) { return true; }
    return false;
}

void testParseInputs()
{
    const EnsembleInputs inputs = parseEnsembleInputs({"-r", "a.mol2", "b.mol2", "-l", "c.mol2", "-o", "out"});
    CHECK((inputs.receptorFiles == std::vector<std::string>{"a.mol2", "b.mol2"}));
    CHECK((inputs.ligandFiles == std::vector<std::string>{"c.mol2"}));
    CHECK(inputs.outputDir == "out");
    CHECK(parseEnsembleInputs({"-l", "c", "-r", "a"}).outputDir == ".");

    CHECK(isEnsembleForm({"-r", "a", "-l", "b"}));
    CHECK(!isEnsembleForm({"protein.mol2", "ligand.mol2"}));

    CHECK(throws({"-l", "c.mol2"}));                    // no receptor
    CHECK(throws({"-r", "a.mol2"}));                    // no ligand
    CHECK(throws({"x.mol2", "-r", "a", "-l", "b"}));    // file outside the lists
    CHECK(throws({"-r", "a", "-l", "b", "-o"}));        // -o without directory
    CHECK(throws({"-r", "a", "-l", "b", "-q", "c"}));   // unknown option
}

// Same receptor file twice: one receptor entity with 2 identical conformations
void testEnsemble(const fs::path& directory)
{
    const IFPOptions options = parseIFPOptions({{"--all", {"TRUE"}}});

    EnsembleInputs inputs;
    inputs.receptorFiles = {DATA + "protein.mol2", DATA + "protein.mol2"};
    inputs.ligandFiles   = {DATA + "redocked.mol2", DATA + "ligand.mol2"};
    inputs.outputDir     = directory.string();
    runEnsembleIFP(inputs, options);

    // 30 poses and the crystal ligand: two ligand topologies, two complexes
    for (const char* name : {"IFP_R1_L1.txt", "IFP_R1_L1.bits", "IFP_R1_L2.txt", "IFP_R1_L2.bits"})
        CHECK(fs::exists(directory / name));
    CHECK(!fs::exists(directory / "IFP_R2_L1.txt"));

    const auto bits = readLines(directory / "IFP_R1_L1.bits");
    CHECK(bits.size() == 60);
    CHECK(readLines(directory / "IFP_R1_L2.bits").size() == 2);

    // Cross product order (i, j), and identical receptors give identical bits
    std::map<std::pair<int, int>, std::string> fingerprint;
    for (std::size_t k = 0; k < bits.size(); ++k)
    {
        const auto f = split(bits[k]);
        CHECK(f.size() == 3);
        if (f.size() != 3) continue;
        CHECK(std::stoi(f[0]) == static_cast<int>(k / 30) + 1);
        CHECK(std::stoi(f[1]) == static_cast<int>(k % 30) + 1);
        fingerprint[{std::stoi(f[0]), std::stoi(f[1])}] = f[2];
    }
    for (int j = 1; j <= 30; ++j) CHECK(fingerprint[{1, j}] == fingerprint[{2, j}]);

    // Listing: header, definition, interactions, values of both receptors
    const auto listing = readLines(directory / "IFP_R1_L1.txt");
    CHECK(listing.size() > 40);
    CHECK(listing.at(1) == "# mode\tallvall\tcross");
    CHECK(listing.at(3) == "# receptor conformations (R1)");

    std::size_t definition = 0, interactions = 0, values = 0;
    for (std::size_t k = 0; k < listing.size(); ++k)
    {
        if (listing[k] == "# IFP definition") definition = k;
        if (listing[k] == "# interactions")   interactions = k;
        if (listing[k] == "# values")          values = k;
    }
    CHECK(definition != 0 && interactions > definition && values > interactions);
    // 13 bits per residue of the definition (--all: halogen bonds included)
    const std::string& residues = listing.at(definition + 1);
    CHECK(static_cast<std::size_t>(std::count(residues.begin(), residues.end(), '|')) * 13
          == fingerprint[{1, 1}].size());

    const std::size_t numInteractions = values - interactions - 2;
    std::map<std::pair<int, int>, std::vector<std::string>> rows;  // (i, j) -> "ID dist angle"
    for (std::size_t k = values + 2; k < listing.size(); ++k)
    {
        const auto f = split(listing[k]);
        CHECK(f.size() == 5);
        if (f.size() != 5) continue;
        CHECK(std::stoul(f[0]) >= 1 && std::stoul(f[0]) <= numInteractions);
        rows[{std::stoi(f[1]), std::stoi(f[2])}].push_back(f[0] + ' ' + f[3] + ' ' + f[4]);
    }
    for (int j = 1; j <= 30; ++j) CHECK((rows[{1, j}] == rows[{2, j}]));

    // Paired mode needs as many receptor as ligand conformations
    IFPOptions paired = options;
    paired.pairing = Pairing::PAIRED;
    bool thrown = false;
    try { runEnsembleIFP(inputs, paired); }
    catch (const ICMole::MoleExcept&) { thrown = true; }
    CHECK(thrown);
}

bool fails(const OptionMap& options)
{
    try { parseIFPOptions(options); }
    catch (const ICMole::MoleExcept&) { return true; }
    return false;
}

// Profiles: interaction bits and layout widths (13 bits with the halogen bonds)
void testProfiles()
{
    auto profile = [](const char* name) { return parseIFPOptions({{name, {}}}); };
    const IFPOptions all = profile("--all"), basic = profile("--basic"), xbond = profile("--xbond");
    CHECK(bitsPerResidue(all.bitMask) == 13);
    CHECK(bitsPerResidue(xbond.bitMask) == 13);
    CHECK(bitsPerResidue(basic.bitMask) == 11);
    for (const char* name : {"--weakh", "--picat", "--metal"}) CHECK(bitsPerResidue(profile(name).bitMask) == 11);
    CHECK(bitsPerResidue(profile("--old").bitMask) == 7);
    for (int bit = 0; bit < 13; ++bit)
    {
        CHECK(bitActive(all.bitMask, bit));
        CHECK(bitActive(xbond.bitMask, bit) == (bit >= 11));
        CHECK(bitActive(basic.bitMask, bit) == (bit < 7));
    }
    CHECK(xbond.profileName == "xbond");

    const IFPOptions custom = parseIFPOptions({{"--xbond", {}}, {"-D_Xb", {"3.5"}}, {"-d_Xb", {"2.5"}},
                                               {"-D_Xpi", {"4.5"}}, {"-d_Xpi", {"3.0"}}, {"-a_Xd", {"160"}},
                                               {"-at_Xd", {"25"}}, {"-a_Xa", {"110"}}, {"-at_Xa", {"35"}}});
    const InteractionOverrides& o = custom.overrides;
    CHECK(o.has_D_Xb && o.D_Xb == 3.5 && o.has_d_Xb && o.d_Xb == 2.5);
    CHECK(o.has_D_Xpi && o.D_Xpi == 4.5 && o.has_d_Xpi && o.d_Xpi == 3.0);
    CHECK(o.has_a_Xd && o.a_Xd == 160 && o.has_at_Xd && o.at_Xd == 25);
    CHECK(o.has_a_Xa && o.a_Xa == 110 && o.has_at_Xa && o.at_Xa == 35);

    CHECK(fails({{"--all", {}}, {"--xbond", {}}}));
    CHECK(fails({{"--xbond", {}}, {"-d_Xb", {"3.0"}}, {"-D_Xb", {"2.9"}}}));
    CHECK(fails({{"--xbond", {}}, {"-d_Xpi", {"4.5"}}, {"-D_Xpi", {"4.0"}}}));
    CHECK(fails({{"--xbond", {}}, {"-D_Xb", {"4.1234"}}}));
}

// Halogen bond of triclosan (CL15) to the Met98 backbone oxygen (fraglit 1P45_1_3)
void testHalogenBond(const fs::path& directory)
{
    const std::string fraglit = std::string(ICHEM_SOURCE_DIR) + "/test/dataset/fraglit/";
    EnsembleInputs inputs;
    inputs.receptorFiles = {fraglit + "1P45_1_3_protein.mol2"};
    inputs.ligandFiles   = {fraglit + "1P45_1_3_ligand.mol2"};

    for (const char* name : {"--all", "--xbond", "--basic"})
    {
        const fs::path out = directory / ("halogen" + std::string(name));
        fs::create_directories(out);
        inputs.outputDir = out.string();
        runEnsembleIFP(inputs, parseIFPOptions({{name, {}}}));

        const auto listing = readLines(out / "IFP_R1_L1.txt");
        const auto bits = readLines(out / "IFP_R1_L1.bits");
        CHECK(bits.size() == 1);
        if (bits.size() != 1) continue;
        const std::string fingerprint = split(bits[0]).at(2);

        std::size_t definition = 0;
        std::vector<std::string> halogenRows;
        for (std::size_t k = 0; k < listing.size(); ++k)
        {
            if (listing[k] == "# IFP definition") definition = k + 1;
            const auto f = split(listing[k]);
            if (f.size() == 8 && f[1].rfind("Halogen_", 0) == 0) halogenRows.push_back(listing[k]);
        }
        CHECK(definition != 0);
        if (definition == 0) continue;

        // Position of Met98 in the definition ("|A  M98")
        std::vector<std::string> labels;
        std::istringstream iss(listing[definition]);
        for (std::string label; std::getline(iss, label, '|');)
            if (!label.empty()) labels.push_back(label);
        const auto met = std::find_if(labels.begin(), labels.end(), [](const std::string& l) {
            return l.size() >= 4 && l.compare(l.size() - 4, 4, " M98") == 0;
        });
        CHECK(met != labels.end());
        const std::size_t position = static_cast<std::size_t>(met - labels.begin());

        const bool halogen = std::string(name) != "--basic";
        const std::size_t width = halogen ? 13 : 11;
        CHECK(fingerprint.size() == labels.size() * width);
        if (!halogen)
        {
            CHECK(halogenRows.empty());
            continue;
        }
        CHECK(halogenRows.size() == 1);
        CHECK(halogenRows.size() == 1
              && halogenRows[0].substr(halogenRows[0].find('\t') + 1) == "Halogen_Bond\tO\t1473\tMET 98-A\tCL15\t15\tTCL 400-A");
        CHECK(fingerprint.at(position * width + 11) == '1');
        // --xbond: the halogen bits only
        if (std::string(name) == "--xbond") CHECK(std::count(fingerprint.begin(), fingerprint.end(), '1') == 1);
    }
}

}

int main()
{
    // Legacy reading needs the IChem data (HETLIST) of this source tree
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);

    std::string pattern = (fs::temp_directory_path() / "ichem_ifp_ensemble_XXXXXX").string();
    if (mkdtemp(pattern.data()) == nullptr)
    {
        std::cerr << "Cannot create a temporary directory" << std::endl;
        return EXIT_FAILURE;
    }
    const fs::path directory(pattern);

    try
    {
        ICMole::Residu::loadRules();
        ICMole::Molecule::loadRules();
        testParseInputs();
        testEnsemble(directory);
        testProfiles();
        testHalogenBond(directory);
    }
    catch (ICMole::MoleExcept& e)
    {
        std::cerr << "Unexpected exception: " << e.getData() << std::endl;
        ++failures;
    }
    fs::remove_all(directory);

    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " IFP ensemble check(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] IFP ensemble tests passed" << std::endl;
    return EXIT_SUCCESS;
}
