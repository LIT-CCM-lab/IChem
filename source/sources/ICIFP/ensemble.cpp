#include "headers/ICIFP/ensemble.h"
#include "headers/ICCore/error.h"
#include "headers/ICIFP/calculator.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <thread>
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

    bool operator==(const InteractionKey& other) const = default;
};

struct InteractionKeyHash {
    std::size_t operator()(const InteractionKey& key) const {
        std::uint64_t h = 1469598103934665603ULL ^ key.type;
        auto mix = [&h](std::uint64_t v) { h = (h ^ v) * 1099511628211ULL; };
        mix(key.receptor.size());
        for (const ICCore::AtomIndex a : key.receptor) mix(a);
        mix(key.ligand.size());
        for (const ICCore::AtomIndex a : key.ligand) mix(a);
        return static_cast<std::size_t>(h);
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
    std::unordered_map<InteractionKey, std::size_t, InteractionKeyHash> ids;  // lookup only: ids by first appearance
    std::string interactions;  // lines ending with '\n'; line of interaction ID k is the k-th
    std::string values;
    std::string bits;
};

void appendInteger(std::string& out, long long value) {
    std::array<char, 24> digits;
    const auto end = std::to_chars(digits.data(), digits.data() + digits.size(), value).ptr;
    out.append(digits.data(), end);
}

// As std::fixed << std::setprecision(decimals): printf "%.*f" in the C locale
// (std::to_chars gives the same characters, faster, when the library has it)
void appendFixed(std::string& out, double value, int decimals) {
    std::array<char, 64> text;
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
    const std::to_chars_result result =
        std::to_chars(text.data(), text.data() + text.size(), value, std::chars_format::fixed, decimals);
    if (result.ec == std::errc()) {
        out.append(text.data(), result.ptr);
        return;
    }
#endif
    const int n = std::snprintf(text.data(), text.size(), "%.*f", decimals, value);
    if (n < static_cast<int>(text.size())) {
        out.append(text.data(), static_cast<std::size_t>(n));
        return;
    }
    std::string large(static_cast<std::size_t>(n) + 1, '\0');
    std::snprintf(large.data(), large.size(), "%.*f", decimals, value);
    out.append(large.data(), static_cast<std::size_t>(n));
}

// "names <TAB> serials <TAB> residue", ring atoms separated by commas; the
// residue as in the legacy listing, without its padding: "MET 258-A"
void appendSide(std::string& out, const ICCore::Topology& topology, const std::vector<ICCore::AtomIndex>& atoms) {
    for (std::size_t k = 0; k < atoms.size(); ++k) {
        if (k != 0) out += ',';
        out += topology.atomName(atoms[k]);
    }
    out += '\t';
    for (std::size_t k = 0; k < atoms.size(); ++k) {
        if (k != 0) out += ',';
        appendInteger(out, topology.atomSerial(atoms[k]));
    }
    out += '\t';
    const ICCore::Residue& res = topology.residue(topology.atomResidue(atoms.front()));
    out += res.name;
    out += ' ';
    appendInteger(out, res.number);
    out += '-';
    out += topology.chainName(res.chain);
}

// Listing lines and bitstring of one pair (computed by the threads)
PairResult formatPair(IFPResult&& result, const ICCore::Topology& receptor, const ICCore::Topology& ligand) {
    PairResult formatted;
    formatted.rows.reserve(result.rows.size());
    for (IFPRow& row : result.rows) {
        PairRow pairRow;
        pairRow.definition.reserve(128);
        pairRow.definition.append(ICInteract::legacyBitName(row.bit)).append(1, '\t');
        appendSide(pairRow.definition, receptor, row.receptorAtoms);
        pairRow.definition += '\t';
        appendSide(pairRow.definition, ligand, row.ligandAtoms);

        appendFixed(pairRow.value, row.distance, 3);
        pairRow.value += '\t';
        if (std::isnan(row.angle)) pairRow.value += '/';
        else appendFixed(pairRow.value, row.angle * 180 / M_PI, 2);

        pairRow.key = {static_cast<unsigned int>(row.bit), std::move(row.receptorAtoms), std::move(row.ligandAtoms)};
        std::sort(pairRow.key.receptor.begin(), pairRow.key.receptor.end());
        std::sort(pairRow.key.ligand.begin(), pairRow.key.ligand.end());
        formatted.rows.push_back(std::move(pairRow));
    }
    formatted.bits = std::move(result.bits);
    return formatted;
}

// Interaction ids are given in order of first appearance: pairs must be
// appended in output order
void appendPair(ComplexOutput& output, std::size_t i, std::size_t j, PairResult& result) {
    std::string pair;
    appendInteger(pair, static_cast<long long>(i + 1));
    pair += '\t';
    appendInteger(pair, static_cast<long long>(j + 1));

    for (PairRow& row : result.rows) {
        const std::size_t nextId = output.ids.size() + 1;
        const auto [found, inserted] = output.ids.try_emplace(std::move(row.key), nextId);
        std::string id;
        appendInteger(id, static_cast<long long>(found->second));
        if (inserted) output.interactions.append(id).append(1, '\t').append(row.definition).append(1, '\n');
        output.values.append(id).append(1, '\t').append(pair).append(1, '\t').append(row.value).append(1, '\n');
    }
    output.bits.append(pair).append(1, '\t').append(result.bits).append(1, '\n');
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
    listing << output.interactions;
    listing << "# values\n"
            << "ID\ti\tj\tdistance\tangle\n";
    listing << output.values;

    const std::filesystem::path bitsPath = directory / (name + ".bits");
    std::ofstream bits(bitsPath);
    if (!bits) {
        throw Error(9020108, "IChem::IFP", "Cannot write " + bitsPath.string());
    }
    bits << output.bits;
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
            IFPResult result = calculator.compute(receptor, *frames.at({task.r, task.i}), ligand.model,
                                                  registry.entity(ligand.entity).conformation(task.j), layout);
            results[k] = formatPair(std::move(result), receptor.sites->topology(), ligand.sites->topology());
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
