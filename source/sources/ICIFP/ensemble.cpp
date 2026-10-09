#include "headers/ICIFP/ensemble.h"
#include "headers/ICCore/error.h"
#include "headers/ICIFP/calculator.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <thread>
#include <tuple>
#include <unordered_map>

#include "headers/ICCore/version.h"

using namespace std;
using ICCore::Error;

namespace ICIFP {

namespace {

// Unique interaction of a complex: type and atoms (topology indices, sorted)
struct InteractionKey {
    unsigned int                   type = 0;
    std::vector<ICCore::AtomIndex> receptor;
    std::vector<ICCore::AtomIndex> ligand;

    bool operator<(const InteractionKey& other) const {
        return std::tie(type, receptor, ligand) < std::tie(other.type, other.receptor, other.ligand);
    }
};

// Interactions and bitstring of one (receptor conformation, ligand
// conformation) pair, computed independently of the other pairs
struct PairRow {
    InteractionKey key;
    std::string    definition;  // type and both sides
    std::string    value;       // distance <TAB> angle
};

struct PairResult {
    std::vector<PairRow> rows;
    std::string          bits;
};

// Output of one complex (receptor entity, ligand entity), written at the end
struct ComplexOutput {
    std::map<InteractionKey, std::size_t> ids;
    std::vector<std::string> interactions;  // line of interaction ID k at k-1
    std::vector<std::string> values;
    std::vector<std::string> bits;
};

// Residue as in the legacy listing, without its padding: "MET 258-A"
std::string residueName(const ICCore::Topology& topology, ICCore::ResidueIndex residue) {
    const ICCore::Residue& res = topology.residue(residue);
    return res.name + ' ' + std::to_string(res.number) + '-' + topology.chainName(res.chain);
}

// "names <TAB> serials <TAB> residue", ring atoms separated by commas
std::string describeSide(const ICCore::Topology& topology, const std::vector<ICCore::AtomIndex>& atoms) {
    std::string names;
    std::string serials;
    for (std::size_t k = 0; k < atoms.size(); ++k) {
        if (k != 0) {
            names   += ',';
            serials += ',';
        }
        names   += topology.atomName(atoms[k]);
        serials += std::to_string(topology.atomSerial(atoms[k]));
    }
    return names + '\t' + serials + '\t' + residueName(topology, topology.atomResidue(atoms.front()));
}

std::string fixed(double value, int decimals) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(decimals) << value;
    return oss.str();
}

// Listing lines and bitstring of one pair (computed by the threads)
PairResult formatPair(const IFPResult& result, const ICCore::Topology& receptor, const ICCore::Topology& ligand) {
    PairResult formatted;
    for (const IFPRow& row : result.rows) {
        PairRow pairRow;
        pairRow.key = {static_cast<unsigned int>(row.bit), row.receptorAtoms, row.ligandAtoms};
        std::sort(pairRow.key.receptor.begin(), pairRow.key.receptor.end());
        std::sort(pairRow.key.ligand.begin(), pairRow.key.ligand.end());
        pairRow.definition = std::string(ICInteract::legacyBitName(row.bit)) + '\t'
                           + describeSide(receptor, row.receptorAtoms) + '\t'
                           + describeSide(ligand, row.ligandAtoms);
        pairRow.value = fixed(row.distance, 3) + '\t'
                      + (std::isnan(row.angle) ? std::string("/") : fixed(row.angle * 180 / M_PI, 2));
        formatted.rows.push_back(std::move(pairRow));
    }
    formatted.bits = result.bits;
    return formatted;
}

// Interaction ids are given in order of first appearance: pairs must be
// appended in output order
void appendPair(ComplexOutput& output, std::size_t i, std::size_t j, PairResult& result) {
    const std::string pair = std::to_string(i + 1) + '\t' + std::to_string(j + 1);
    for (PairRow& row : result.rows) {
        const auto [found, inserted] = output.ids.emplace(std::move(row.key), output.ids.size() + 1);
        const std::string id = std::to_string(found->second);
        if (inserted) output.interactions.push_back(id + '\t' + row.definition);
        output.values.push_back(id + '\t' + pair + '\t' + row.value);
    }
    output.bits.push_back(pair + '\t' + result.bits);
}

// body(k) for k in [0, n), on up to `threads` threads; the first exception is rethrown
template <class Body>
void parallelFor(std::size_t n, unsigned threads, Body&& body) {
    if (threads <= 1 || n <= 1) {
        for (std::size_t k = 0; k < n; ++k) body(k);
        return;
    }

    std::atomic<std::size_t> next{0};
    std::exception_ptr error;
    std::mutex errorMutex;
    auto worker = [&]() {
        try {
            for (std::size_t k = next.fetch_add(1); k < n; k = next.fetch_add(1)) body(k);
        }
        catch (...) {
            std::lock_guard<std::mutex> lock(errorMutex);
            if (!error) error = std::current_exception();
            next = n;
        }
    };

    std::vector<std::thread> pool;
    const std::size_t numThreads = std::min<std::size_t>(threads, n);
    for (std::size_t t = 0; t < numThreads; ++t) pool.emplace_back(worker);
    for (std::thread& thread : pool) thread.join();
    if (error) std::rethrow_exception(error);
}

std::string modeName(std::size_t numReceptors, std::size_t numLigands, Pairing pairing) {
    if (pairing == Pairing::PAIRED) return "paired";
    if (numReceptors == 1 && numLigands == 1) return "1v1";
    if (numReceptors == 1 || numLigands == 1) return "1vall";
    return "allvall";
}

void writeConformations(std::ostream& out, const ICCore::Entity& entity) {
    for (std::size_t c = 0; c < entity.numConformations(); ++c) {
        const ICCore::ConformationInfo& info = entity.conformation(c).info();
        out << "# " << c + 1 << '\t' << info.source << ':' << info.record + 1 << '\t' << info.name << '\n';
    }
}

void writeComplex(const std::filesystem::path& directory,
                  std::size_t r, std::size_t l,
                  const ICCore::Entity& receptor, const ICCore::Entity& ligand,
                  const Layout& layout, const std::string& mode,
                  const IFPOptions& options, const ComplexOutput& output) {

    const std::string name = "IFP_R" + std::to_string(r + 1) + "_L" + std::to_string(l + 1);

    const std::filesystem::path listingPath = directory / (name + ".txt");
    std::ofstream listing(listingPath);
    if (!listing) {
        throw Error(9020108, "IChem::IFP", "Cannot write " + listingPath.string());
    }
    listing << "# IChem " << ICHEM_VERSION << " IFP\n"
            << "# mode\t" << mode << '\n'
            << "# fingerprint\t" << options.profileName << '\n'
            << "# receptor conformations (R" << r + 1 << ")\n";
    writeConformations(listing, receptor);
    listing << "# ligand conformations (L" << l + 1 << ")\n";
    writeConformations(listing, ligand);
    listing << "# IFP definition\n" << layout.definition << '\n'
            << "# interactions\n"
            << "ID\ttype\treceptor_atoms\treceptor_serials\treceptor_residue"
               "\tligand_atoms\tligand_serials\tligand_residue\n";
    for (const std::string& line : output.interactions) listing << line << '\n';
    listing << "# values\n"
            << "ID\ti\tj\tdistance\tangle\n";
    for (const std::string& line : output.values) listing << line << '\n';

    const std::filesystem::path bitsPath = directory / (name + ".bits");
    std::ofstream bits(bitsPath);
    if (!bits) {
        throw Error(9020108, "IChem::IFP", "Cannot write " + bitsPath.string());
    }
    for (const std::string& line : output.bits) bits << line << '\n';
}

} // namespace



bool isEnsembleForm(const std::vector<std::string>& inputValues) {
    return std::any_of(inputValues.begin(), inputValues.end(), [](const std::string& token) {
        return token == "-r" || token == "-l" || token == "-o";
    });
}

EnsembleInputs parseEnsembleInputs(const std::vector<std::string>& inputValues) {
    EnsembleInputs inputs;
    std::vector<std::string>* list = nullptr;
    bool expectDirectory = false;
    bool directoryGiven  = false;

    for (const std::string& token : inputValues) {
        if (expectDirectory) {
            inputs.outputDir = token;
            expectDirectory = false;
            continue;
        }
        if (token == "-r") {
            list = &inputs.receptorFiles;
        }
        else if (token == "-l") {
            list = &inputs.ligandFiles;
        }
        else if (token == "-o") {
            if (directoryGiven) {
                throw Error(9020101, "IChem::IFP", "Option -o given twice");
            }
            directoryGiven  = true;
            expectDirectory = true;
            list = nullptr;
        }
        else if (!token.empty() && token[0] == '-') {
            throw Error(9020101, "IChem::IFP",
                             "Unknown IFP input option " + token + " (expected -r, -l or -o)");
        }
        else if (list == nullptr) {
            throw Error(9020101, "IChem::IFP", "File " + token + " given outside of the -r / -l lists");
        }
        else {
            list->push_back(token);
        }
    }

    if (expectDirectory) {
        throw Error(9020101, "IChem::IFP", "Option -o requires a directory");
    }
    if (inputs.receptorFiles.empty()) {
        throw Error(9020101, "IChem::IFP", "No receptor file given (-r)");
    }
    if (inputs.ligandFiles.empty()) {
        throw Error(9020101, "IChem::IFP", "No ligand file given (-l)");
    }
    return inputs;
}

void runEnsembleIFP(const EnsembleInputs& inputs, const IFPOptions& options) {

    ICCore::EntityRegistry registry;
    std::vector<ReceptorEntity> receptors;
    std::vector<LigandEntity>   ligands;
    std::vector<ICCore::ConformationRef> receptorRefs;
    std::vector<ICCore::ConformationRef> ligandRefs;

    const InputReader reader(options.aromaticity);
    loadReceptors(reader, inputs.receptorFiles, registry, receptors, receptorRefs);
    loadLigands(reader, inputs.ligandFiles, registry, ligands, ligandRefs);

    if (options.pairing == Pairing::PAIRED && receptorRefs.size() != ligandRefs.size()) {
        throw Error(9020107, "IChem::IFP",
                         "-multi paired needs as many receptor structures (" + std::to_string(receptorRefs.size())
                         + ") as ligand conformations (" + std::to_string(ligandRefs.size()) + ")");
    }

    const Layout layout = buildLayout(receptors, options);

    // Pharmacophores of each topology, once for all its conformations
    const IFPCalculator calculator(options);
    for (ReceptorEntity& receptor : receptors) calculator.prepare(receptor);
    for (LigandEntity& ligand : ligands)       calculator.prepare(ligand);

    // Registry entity -> position in receptors / ligands
    std::unordered_map<std::size_t, std::size_t> receptorSlot;
    std::unordered_map<std::size_t, std::size_t> ligandSlot;
    for (std::size_t r = 0; r < receptors.size(); ++r) receptorSlot.emplace(receptors[r].entity, r);
    for (std::size_t l = 0; l < ligands.size(); ++l)   ligandSlot.emplace(ligands[l].entity, l);

    // Complexes (receptor slot, ligand slot), written in this order
    std::map<std::pair<std::size_t, std::size_t>, ComplexOutput> outputs;

    // Pairs in output order
    struct PairTask { std::size_t r, i, l, j; };
    std::vector<PairTask> tasks;
    if (options.pairing == Pairing::CROSS) {
        for (std::size_t r = 0; r < receptors.size(); ++r) {
            const std::size_t numI = registry.entity(receptors[r].entity).numConformations();
            for (std::size_t i = 0; i < numI; ++i)
                for (std::size_t l = 0; l < ligands.size(); ++l) {
                    const std::size_t numJ = registry.entity(ligands[l].entity).numConformations();
                    for (std::size_t j = 0; j < numJ; ++j) tasks.push_back({r, i, l, j});
                }
        }
    }
    else {
        for (std::size_t k = 0; k < receptorRefs.size(); ++k)
            tasks.push_back({receptorSlot.at(receptorRefs[k].entity), receptorRefs[k].conformation,
                             ligandSlot.at(ligandRefs[k].entity), ligandRefs[k].conformation});
    }

    // One frame (pharmacophores, KD-trees) per receptor conformation, shared read-only
    std::map<std::pair<std::size_t, std::size_t>, std::unique_ptr<ICInteract::PartnerFrame>> frames;
    for (const PairTask& task : tasks) {
        auto& frame = frames[{task.r, task.i}];
        if (!frame) {
            frame = calculator.receptorFrame(receptors[task.r],
                                             registry.entity(receptors[task.r].entity).conformation(task.i));
        }
    }

    // Pairs computed in parallel by chunks, appended in output order: the
    // output does not depend on the number of threads
    const unsigned threads = options.threads == 0 ? std::max(1u, std::thread::hardware_concurrency())
                                                  : options.threads;
    constexpr std::size_t CHUNK = 1024;
    std::vector<PairResult> results;
    for (std::size_t first = 0; first < tasks.size(); first += CHUNK) {
        const std::size_t count = std::min(CHUNK, tasks.size() - first);
        results.assign(count, PairResult{});
        parallelFor(count, threads, [&](std::size_t k) {
            const PairTask& task = tasks[first + k];
            const ReceptorEntity& receptor = receptors[task.r];
            const LigandEntity& ligand = ligands[task.l];
            const IFPResult result = calculator.compute(receptor, *frames.at({task.r, task.i}), ligand.model,
                                                        registry.entity(ligand.entity).conformation(task.j), layout);
            results[k] = formatPair(result, receptor.sites->topology(), ligand.sites->topology());
        });
        for (std::size_t k = 0; k < count; ++k) {
            const PairTask& task = tasks[first + k];
            appendPair(outputs[{task.r, task.l}], task.i, task.j, results[k]);
        }
    }

    std::filesystem::path directory(inputs.outputDir);
    try {
        std::filesystem::create_directories(directory);
    }
    catch (const std::filesystem::filesystem_error& e) {
        throw Error(9020108, "IChem::IFP", "Cannot create " + inputs.outputDir + ": " + e.what());
    }

    const std::string mode = modeName(receptorRefs.size(), ligandRefs.size(), options.pairing)
                           + (options.pairing == Pairing::CROSS ? "\tcross" : "");
    for (const auto& [slots, output] : outputs) {
        writeComplex(directory, slots.first, slots.second,
                     registry.entity(receptors[slots.first].entity),
                     registry.entity(ligands[slots.second].entity),
                     layout, mode, options, output);
    }
}

} // namespace ICIFP
