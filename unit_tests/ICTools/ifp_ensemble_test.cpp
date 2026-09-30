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
#include "headers/ICTools/ifp_ensemble.hpp"

using namespace IFPInternal;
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
    configureResidueRules(options);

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
    // 11 bits per residue of the definition
    const std::string& residues = listing.at(definition + 1);
    CHECK(static_cast<std::size_t>(std::count(residues.begin(), residues.end(), '|')) * 11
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
