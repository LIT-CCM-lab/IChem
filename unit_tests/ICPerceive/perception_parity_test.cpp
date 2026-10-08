// Native perception of MOL2 files (ICIO reader + ICPerceive perceivers)
// against ICMole's, converted by the legacy bridge: same atom properties, as
// ligand records and as receptor files.
//
// Usage: perception_parity_tests            a subset of the MOL2 files of test/
//        perception_parity_tests --full     every MOL2 file of test/

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICIO/mol2_source.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"
#include "headers/ICPerceive/pipeline.h"

namespace fs = std::filesystem;
using ICCore::AtomFlag;

namespace
{

int failures = 0;
std::size_t records = 0, receptors = 0, atoms = 0;

// Atom properties perceived so far by the native pipeline (aromatic: also
// set by the aromatic rings, compared with the ring perception)
constexpr std::uint32_t COMPARED_FLAGS =
    static_cast<std::uint32_t>(AtomFlag::ACCEPTOR)
  | static_cast<std::uint32_t>(AtomFlag::DONOR) | static_cast<std::uint32_t>(AtomFlag::CATION)
  | static_cast<std::uint32_t>(AtomFlag::ANION) | static_cast<std::uint32_t>(AtomFlag::HYDROPHOBIC)
  | static_cast<std::uint32_t>(AtomFlag::APOLAR) | static_cast<std::uint32_t>(AtomFlag::METAL_ACCEPTOR)
  | static_cast<std::uint32_t>(AtomFlag::METAL) | static_cast<std::uint32_t>(AtomFlag::DUMMY)
  | static_cast<std::uint32_t>(AtomFlag::WEAK_DONOR) | static_cast<std::uint32_t>(AtomFlag::WEAK_ACCEPTOR);

const char* const FLAG_NAMES[16] = {"aromatic", "acceptor", "donor", "cation", "anion", "hydrophobic", "apolar",
                                    "metalA", "metal", "dummy", "ring", "substituent", "scaffold", "linker",
                                    "weakDonor", "weakAcceptor"};

bool sameAnnotations(const ICCore::Topology& legacy, const ICCore::Topology& native, const std::string& where)
{
    if (!legacy.sameIdentity(native))
    {
        std::cerr << "IDENTITY " << where << "\n";
        return false;
    }
    bool same = true;
    for (ICCore::AtomIndex a = 0; a < legacy.numAtoms(); ++a)
    {
        const std::uint32_t l = legacy.atomFlags(a).bits() & COMPARED_FLAGS;
        const std::uint32_t n = native.atomFlags(a).bits() & COMPARED_FLAGS;
        if (l == n) continue;
        if (same)
        {
            std::cerr << "FLAGS " << where << ": atom " << a << " " << legacy.atomName(a) << " "
                      << legacy.atomType(a) << " legacy/native:";
            for (int f = 0; f < 16; ++f)
                if (((l ^ n) >> f) & 1u) std::cerr << " " << FLAG_NAMES[f] << " " << ((l >> f) & 1u) << "/" << ((n >> f) & 1u);
            std::cerr << "\n";
        }
        same = false;
    }
    atoms += legacy.numAtoms();
    return same;
}

void compareLigandRecords(const std::string& path, const std::shared_ptr<const ICCore::PerceptionPipeline>& pipeline)
{
    std::vector<ICCore::Record> legacy, native;
    try
    {
        ICCore::LegacyFileSource source(path, MoleType::LIGAND);
        ICCore::Record record;
        while (source.next(record)) { legacy.push_back(std::move(record)); record = ICCore::Record{}; }
    }
    catch (...) { return; }  // malformed: checked by mol2_parity_tests

    ICIO::Mol2Source source(path, pipeline);
    ICCore::Record record;
    while (source.next(record)) { native.push_back(std::move(record)); record = ICCore::Record{}; }

    if (legacy.size() != native.size())
    {
        std::cerr << "RECORDS " << path << "\n";
        ++failures;
        return;
    }
    for (std::size_t r = 0; r < legacy.size(); ++r)
        if (!sameAnnotations(*legacy[r].topology, *native[r].topology, path + " record " + std::to_string(r))) ++failures;
    records += legacy.size();
}

void compareReceptor(const std::string& path, const std::shared_ptr<const ICCore::PerceptionPipeline>& pipeline)
{
    ICCore::Record legacy;
    try
    {
        ICMole::Complex complex;
        ICMole::MoleReader reader;
        reader.loadNewFile(path);
        reader.loadInComplex(complex, MoleType::PROTEIN);
        const std::vector<const ICMole::Molecule*> molecules(complex.firstMole(), complex.lastMole());
        legacy = ICCore::recordFromLegacy(molecules, {path, 0, molecules.empty() ? "" : molecules.front()->getName()});
    }
    catch (...) { return; }

    const ICCore::Record native = ICIO::readMol2Receptor(path, pipeline.get());
    if (!sameAnnotations(*legacy.topology, *native.topology, path + " (receptor)")) ++failures;
    ++receptors;
}

}

int main(int argc, char** argv)
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    const bool full = argc > 1 && std::string(argv[1]) == "--full";
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    const std::shared_ptr<const ICCore::PerceptionPipeline> pipeline = ICPerceive::mol2Pipeline();

    std::vector<fs::path> files;
    for (const auto& entry : fs::recursive_directory_iterator(std::string(ICHEM_SOURCE_DIR) + "/test"))
        if (entry.is_regular_file() && entry.path().extension() == ".mol2") files.push_back(entry.path());
    std::sort(files.begin(), files.end());
    if (!full)
    {
        std::vector<fs::path> subset;
        std::size_t k = 0;
        for (const fs::path& f : files)
            if (f.string().find("/fraglit/") == std::string::npos || k++ % 20 == 0) subset.push_back(f);
        files = std::move(subset);
    }

    try
    {
        for (const fs::path& f : files)
        {
            compareLigandRecords(f.string(), pipeline);
            compareReceptor(f.string(), pipeline);
        }
    }
    catch (ICMole::MoleExcept& e)
    {
        std::cerr << "Unexpected exception: " << e.getData() << std::endl;
        ++failures;
    }

    std::cout << files.size() << " files: " << records << " records, " << receptors << " receptors, "
              << atoms << " atoms compared" << std::endl;
    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " difference(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] native perception identical to ICMole's" << std::endl;
    return EXIT_SUCCESS;
}
