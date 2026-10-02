#include "headers/ICTools/ifp_ensemble.hpp"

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

#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICCore/sites.h"
#include "headers/ICInteract/pipeline.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"
#include "headers/ICPharm/perception.h"
#include "headers/ICTools/switch.h"

using namespace std;
using namespace ICMole;

namespace IFPInternal {

namespace {

constexpr std::size_t NO_POSITION = std::numeric_limits<std::size_t>::max();

// Receptor entity: its interaction sites, and the legacy complex of its first
// structure for the IFP residue layout (residue rules, fingerprint order)
struct ReceptorEntity {
    std::size_t                        entity = 0;  // index in the registry
    std::unique_ptr<Complex>           complex;
    std::unique_ptr<ICCore::SiteIndex> sites;
    // Topology residue of each legacy residue of the complex
    std::unordered_map<const Residu*, ICCore::ResidueIndex> residueIndex;
    // Position in the common layout of each topology residue (NO_POSITION if none)
    std::vector<std::size_t>           layoutPosition;
};

struct LigandEntity {
    std::size_t                        entity = 0;
    std::unique_ptr<ICCore::SiteIndex> sites;
};

// IFP residues of all receptors: same bit layout for every file of a run
struct Layout {
    short       bitsPerResidue = 11;
    std::size_t numResidues    = 0;
    std::string definition;
};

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

void warnIfPerceptionDiffers(const ICCore::Topology& reference,
                             const ICCore::Topology& other,
                             const std::string& what) {
    const ICCore::AnnotationDifferences diff = reference.annotationDifferences(other);
    if (!diff.any()) return;

    cerr << "WARNING|IFP: " << what
         << ": perceived properties differ from the first conformation of the same topology ("
         << diff.atoms << " atom(s), " << diff.groups << " ring(s), " << diff.residues
         << " residue(s)); those of the first conformation are used" << endl;
}

void loadReceptors(const EnsembleInputs& inputs,
                   ICCore::EntityRegistry& registry,
                   std::vector<ReceptorEntity>& receptors,
                   std::vector<ICCore::ConformationRef>& refs) {

    for (const std::string& file : inputs.receptorFiles) {
        // Every record of the file is part of the receptor, as in the
        // protein + ligand mode
        auto complex = std::make_unique<Complex>();
        MoleReader reader;
        reader.loadNewFile(file);
        const bool isMOL2 = reader.get_format_file() == FileFormat::MOL2;
        reader.loadInComplex(*complex, MoleType::PROTEIN);

        if (complex->getMole(MoleType::PROTEIN) == nullptr) {
            throw MoleExcept(9020102, "IChem::IFP", "No protein found in " + file);
        }

        std::vector<Molecule*> molecules(complex->firstMole(), complex->lastMole());
        const std::vector<const Molecule*> constMolecules(molecules.begin(), molecules.end());

        ICCore::LegacyPreparation prepared;
        prepared.atomTypes    = isMOL2;
        prepared.residueTypes = isMOL2;
        prepared.rings        = isMOL2;

        ICCore::Record record = ICCore::recordFromLegacy(
            constMolecules, {file, 0, molecules.front()->getName()}, prepared);
        const std::shared_ptr<const ICCore::Topology> topology = record.topology;
        const ICCore::ConformationRef ref =
            registry.add(topology, std::move(record.conformation), ICCore::EntityRole::RECEPTOR);
        refs.push_back(ref);

        if (ref.conformation != 0) {
            warnIfPerceptionDiffers(registry.entity(ref.entity).topology(), *topology, "receptor " + file);
            continue;
        }

        ReceptorEntity receptor;
        receptor.entity = ref.entity;
        receptor.sites  = std::make_unique<ICCore::SiteIndex>(registry.entity(ref.entity).topology());

        // recordFromLegacy creates the residues of the molecules first, in order
        ICCore::ResidueIndex r = 0;
        for (const Molecule* mol : molecules)
            for (auto itR = mol->firstResidu(); itR != mol->lastResidu(); ++itR, ++r) {
                const ICCore::Residue& residue = topology->residue(r);
                if (residue.name != (*itR)->getName() || residue.number != (*itR)->getFNum()) {
                    throw MoleExcept(9020109, "IChem::IFP", "Residue order mismatch in " + file);
                }
                receptor.residueIndex.emplace(*itR, r);
            }
        receptor.layoutPosition.assign(topology->numResidues(), NO_POSITION);
        receptor.complex = std::move(complex);
        receptors.push_back(std::move(receptor));
    }
}

void loadLigands(const EnsembleInputs& inputs,
                 ICCore::EntityRegistry& registry,
                 std::vector<LigandEntity>& ligands,
                 std::vector<ICCore::ConformationRef>& refs) {

    for (const std::string& file : inputs.ligandFiles) {
        ICCore::LegacyFileSource source(file, MoleType::LIGAND);
        ICCore::Record record;

        while (source.next(record)) {
            const std::shared_ptr<const ICCore::Topology> topology = record.topology;
            const std::size_t recordIndex = record.conformation.info().record;
            const ICCore::ConformationRef ref =
                registry.add(topology, std::move(record.conformation), ICCore::EntityRole::LIGAND);
            refs.push_back(ref);
            record = ICCore::Record{};

            if (ref.conformation != 0) {
                warnIfPerceptionDiffers(registry.entity(ref.entity).topology(), *topology,
                                        "ligand " + file + " record " + std::to_string(recordIndex + 1));
                continue;
            }

            LigandEntity ligand;
            ligand.entity = ref.entity;
            ligand.sites  = std::make_unique<ICCore::SiteIndex>(registry.entity(ref.entity).topology());
            ligands.push_back(std::move(ligand));
        }
    }

    if (refs.empty()) {
        throw MoleExcept(9020102, "IChem::IFP", "No ligand found in the -l files");
    }
}

// Receptors in input order, residues in fingerprint order: a residue is new
// when its (chain, number, name, occurrence) was not seen in a previous
// receptor. With one receptor this is the protein + ligand mode layout.
Layout buildLayout(std::vector<ReceptorEntity>& receptors, unsigned int bitMask) {
    Layout layout;
    layout.bitsPerResidue = ifpBitsPerResidue(bitMask);

    using ResidueKey = std::tuple<std::string, int, std::string, std::size_t>;
    std::map<ResidueKey, std::size_t> positions;

    for (ReceptorEntity& receptor : receptors) {
        std::map<std::tuple<std::string, int, std::string>, std::size_t> occurrences;

        for (const Residu* res : ifpResidues(*receptor.complex)) {
            const auto id = std::make_tuple(res->getChainName(), res->getFNum(), res->getName());
            const ResidueKey key = std::tuple_cat(id, std::make_tuple(occurrences[id]++));

            const auto [it, inserted] = positions.emplace(key, positions.size());
            if (inserted) layout.definition += ifpResidueLabel(*res, layout.bitsPerResidue);
            receptor.layoutPosition[receptor.residueIndex.at(res)] = it->second;
        }
    }

    layout.numResidues = positions.size();
    return layout;
}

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

// Detection settings of the IFP options (angles given in degrees)
ICInteract::DetectionSettings detectionSettings(const IFPOptions& options) {
    ICInteract::DetectionSettings settings;
    ICInteract::DetectionParameters& p = settings.params;
    const InteractionOverrides& o = options.overrides;

    if (o.has_D_Hb)  p.hbond.distance.max     = o.D_Hb;
    if (o.has_D_Hyd) p.hydrophobic.max        = o.D_Hyd;
    if (o.has_D_Io)  p.ionic.max              = o.D_Io;
    if (o.has_D_Me)  p.metal.max              = o.D_Me;
    if (o.has_D_Ar)  p.stacking.distance.max  = o.D_Ar;
    if (o.has_D_WHb) p.weakHBond.distance.max = o.D_WHb;
    if (o.has_D_Pic) p.piCation.distance.max  = o.D_Pic;

    if (o.has_d_Hb)  p.hbond.distance.min     = o.d_Hb;
    if (o.has_d_Hyd) p.hydrophobic.min        = o.d_Hyd;
    if (o.has_d_Io)  p.ionic.min              = o.d_Io;
    if (o.has_d_Me)  p.metal.min              = o.d_Me;
    if (o.has_d_Ar)  p.stacking.distance.min  = o.d_Ar;
    if (o.has_d_WHb) p.weakHBond.distance.min = o.d_WHb;
    if (o.has_d_Pic) p.piCation.distance.min  = o.d_Pic;

    constexpr double DEG = M_PI / 180.0;
    if (o.has_a_H)     p.hbond.angle             = o.a_H * DEG;
    if (o.has_at_H)    p.hbond.angleTolerance    = o.at_H * DEG;
    if (o.has_a_ArFF)  p.stacking.faceAngle      = o.a_ArFF * DEG;
    if (o.has_at_ArFF) p.stacking.faceTolerance  = o.at_ArFF * DEG;
    if (o.has_a_ArEF)  p.stacking.edgeAngle      = o.a_ArEF * DEG;
    if (o.has_at_ArEF) p.stacking.edgeTolerance  = o.at_ArEF * DEG;
    if (o.has_a_Pic)   p.piCation.angle          = o.a_Pic * DEG;
    if (o.has_at_Pic)  p.piCation.angleTolerance = o.at_Pic * DEG;

    // Only the kinds of the fingerprint profile
    settings.kinds = 0;
    for (int bit = 0; bit < 11; ++bit)
        if (ifpBitActive(options.bitMask, bit))
            settings.kinds |= 1u << static_cast<unsigned>(ICInteract::legacyBitKind(bit));

    // Legacy selections, unless every interaction is asked for (--raw)
    settings.legacyHydrophobicSelection = !options.rawInteractions;
    settings.clusterHydrophobic         = !options.rawInteractions;
    settings.stackMerge                 = ICInteract::StackMerge::NONE;
    if (!options.rawInteractions || options.stackMergeGiven) {
        switch (options.stackMerge) {
            case StackMerge::NONE:    settings.stackMerge = ICInteract::StackMerge::NONE;    break;
            case StackMerge::CLOSEST: settings.stackMerge = ICInteract::StackMerge::CLOSEST; break;
            case StackMerge::CENTER:  settings.stackMerge = ICInteract::StackMerge::CENTER;  break;
        }
    }
    return settings;
}

std::string fixed(double value, int decimals) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(decimals) << value;
    return oss.str();
}

// IFP view of the interactions: the receptor (partner A) is the reference
PairResult computePair(const ReceptorEntity& receptor, const ICInteract::PartnerFrame& receptorFrame,
                       const LigandEntity& ligand, const ICCore::Conformation& ligandConformation,
                       const ICPharm::PerceptionRules& ligandRules,
                       const Layout& layout, const IFPOptions& options,
                       const ICInteract::DetectionPipeline& pipeline) {

    const ICInteract::PartnerFrame ligandFrame(*ligand.sites, ligandConformation, ligandRules);
    const ICInteract::InteractionTable table = pipeline.detect(receptorFrame, ligandFrame);
    const ICPharm::PharmacophoreSet& recPharm = receptorFrame.pharmacophores();
    const ICPharm::PharmacophoreSet& ligPharm = ligandFrame.pharmacophores();
    const ICCore::Topology& recTop = receptor.sites->topology();
    const ICCore::Topology& ligTop = ligand.sites->topology();

    PairResult result;
    Fingerprint ifp(static_cast<unsigned int>(layout.numResidues * static_cast<std::size_t>(layout.bitsPerResidue)));

    for (std::size_t row = 0; row < table.size(); ++row) {
        const ICInteract::Interaction it = table.get(row);

        const int bit = ICInteract::legacyBit(it.kind, it.role, ICInteract::Side::A);
        if (!ifpBitActive(options.bitMask, bit)) continue;

        const std::size_t position = receptor.layoutPosition[recPharm.residue(it.anchorA)];
        if (position != NO_POSITION) {
            ifp.bitOn(static_cast<unsigned int>(position * static_cast<std::size_t>(layout.bitsPerResidue)
                                                + static_cast<std::size_t>(bit)));
        }

        const auto receptorSide = ICInteract::siteAtoms(table, it.a, recPharm);
        const auto ligandSide   = ICInteract::siteAtoms(table, it.b, ligPharm);
        const std::vector<ICCore::AtomIndex> receptorAtoms(receptorSide.begin(), receptorSide.end());
        const std::vector<ICCore::AtomIndex> ligandAtoms(ligandSide.begin(), ligandSide.end());

        PairRow pairRow;
        pairRow.key = {static_cast<unsigned int>(bit), receptorAtoms, ligandAtoms};
        std::sort(pairRow.key.receptor.begin(), pairRow.key.receptor.end());
        std::sort(pairRow.key.ligand.begin(), pairRow.key.ligand.end());
        pairRow.definition = std::string(ICInteract::legacyBitName(bit)) + '\t'
                           + describeSide(recTop, receptorAtoms) + '\t'
                           + describeSide(ligTop, ligandAtoms);
        pairRow.value = fixed(it.distance, 3) + '\t'
                      + (it.hasAngle() ? fixed(it.angle * 180 / M_PI, 2) : std::string("/"));
        result.rows.push_back(std::move(pairRow));
    }

    result.bits = ifp.toString();
    return result;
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
        throw MoleExcept(9020108, "IChem::IFP", "Cannot write " + listingPath.string());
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
        throw MoleExcept(9020108, "IChem::IFP", "Cannot write " + bitsPath.string());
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
                throw MoleExcept(9020101, "IChem::IFP", "Option -o given twice");
            }
            directoryGiven  = true;
            expectDirectory = true;
            list = nullptr;
        }
        else if (!token.empty() && token[0] == '-') {
            throw MoleExcept(9020101, "IChem::IFP",
                             "Unknown IFP input option " + token + " (expected -r, -l or -o)");
        }
        else if (list == nullptr) {
            throw MoleExcept(9020101, "IChem::IFP", "File " + token + " given outside of the -r / -l lists");
        }
        else {
            list->push_back(token);
        }
    }

    if (expectDirectory) {
        throw MoleExcept(9020101, "IChem::IFP", "Option -o requires a directory");
    }
    if (inputs.receptorFiles.empty()) {
        throw MoleExcept(9020101, "IChem::IFP", "No receptor file given (-r)");
    }
    if (inputs.ligandFiles.empty()) {
        throw MoleExcept(9020101, "IChem::IFP", "No ligand file given (-l)");
    }
    return inputs;
}

void runEnsembleIFP(const EnsembleInputs& inputs, const IFPOptions& options) {

    ICCore::EntityRegistry registry;
    std::vector<ReceptorEntity> receptors;
    std::vector<LigandEntity>   ligands;
    std::vector<ICCore::ConformationRef> receptorRefs;
    std::vector<ICCore::ConformationRef> ligandRefs;

    loadReceptors(inputs, registry, receptors, receptorRefs);
    loadLigands(inputs, registry, ligands, ligandRefs);

    if (options.pairing == Pairing::PAIRED && receptorRefs.size() != ligandRefs.size()) {
        throw MoleExcept(9020107, "IChem::IFP",
                         "-multi paired needs as many receptor structures (" + std::to_string(receptorRefs.size())
                         + ") as ligand conformations (" + std::to_string(ligandRefs.size()) + ")");
    }

    const Layout layout = buildLayout(receptors, options.bitMask);

    // Registry entity -> position in receptors / ligands
    std::unordered_map<std::size_t, std::size_t> receptorSlot;
    std::unordered_map<std::size_t, std::size_t> ligandSlot;
    for (std::size_t r = 0; r < receptors.size(); ++r) receptorSlot.emplace(receptors[r].entity, r);
    for (std::size_t l = 0; l < ligands.size(); ++l)   ligandSlot.emplace(ligands[l].entity, l);

    // Complexes (receptor slot, ligand slot), written in this order
    std::map<std::pair<std::size_t, std::size_t>, ComplexOutput> outputs;

    const ICInteract::DetectionPipeline pipeline(detectionSettings(options));

    // Pharmacophore definitions: --newH applies to the receptor
    ICPharm::PerceptionOptions receptorPerception;
    receptorPerception.hydrophobicEnvironment = !options.oldHydrophobic;
    const ICPharm::PerceptionRules receptorRules = ICPharm::PerceptionRules::defaults(receptorPerception);
    const ICPharm::PerceptionRules ligandRules   = ICPharm::PerceptionRules::defaults();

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
            frame = std::make_unique<ICInteract::PartnerFrame>(
                *receptors[task.r].sites, registry.entity(receptors[task.r].entity).conformation(task.i),
                receptorRules);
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
            results[k] = computePair(receptors[task.r], *frames.at({task.r, task.i}),
                                     ligands[task.l], registry.entity(ligands[task.l].entity).conformation(task.j),
                                     ligandRules, layout, options, pipeline);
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
        throw MoleExcept(9020108, "IChem::IFP", "Cannot create " + inputs.outputDir + ": " + e.what());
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

} // namespace IFPInternal
