#include "headers/ICIFP/calculator.h"
#include "headers/ICCore/error.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <map>
#include <optional>
#include <tuple>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICCore/parallel.h"
#include "headers/ICIO/mol2_source.h"
#include "headers/ICLegacyBridge/legacy_bridge.h"
#include "headers/ICPerceive/pipeline.h"

using namespace std;
using ICCore::Error;

namespace ICIFP {

namespace {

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
    if (o.has_D_Xb)  p.halogenBond.distance.max   = o.D_Xb;
    if (o.has_D_Xpi) p.halogenBond.piDistance.max = o.D_Xpi;

    if (o.has_d_Hb)  p.hbond.distance.min     = o.d_Hb;
    if (o.has_d_Hyd) p.hydrophobic.min        = o.d_Hyd;
    if (o.has_d_Io)  p.ionic.min              = o.d_Io;
    if (o.has_d_Me)  p.metal.min              = o.d_Me;
    if (o.has_d_Ar)  p.stacking.distance.min  = o.d_Ar;
    if (o.has_d_WHb) p.weakHBond.distance.min = o.d_WHb;
    if (o.has_d_Pic) p.piCation.distance.min  = o.d_Pic;
    if (o.has_d_Xb)  p.halogenBond.distance.min   = o.d_Xb;
    if (o.has_d_Xpi) p.halogenBond.piDistance.min = o.d_Xpi;

    constexpr double DEG = M_PI / 180.0;
    if (o.has_a_H)     p.hbond.angle             = o.a_H * DEG;
    if (o.has_at_H)    p.hbond.angleTolerance    = o.at_H * DEG;
    if (o.has_a_ArFF)  p.stacking.faceAngle      = o.a_ArFF * DEG;
    if (o.has_at_ArFF) p.stacking.faceTolerance  = o.at_ArFF * DEG;
    if (o.has_a_ArEF)  p.stacking.edgeAngle      = o.a_ArEF * DEG;
    if (o.has_at_ArEF) p.stacking.edgeTolerance  = o.at_ArEF * DEG;
    if (o.has_a_Pic)   p.piCation.angle          = o.a_Pic * DEG;
    if (o.has_at_Pic)  p.piCation.angleTolerance = o.at_Pic * DEG;
    if (o.has_a_Xd)    p.halogenBond.donorAngle        = o.a_Xd * DEG;
    if (o.has_at_Xd)   p.halogenBond.donorTolerance    = o.at_Xd * DEG;
    if (o.has_a_Xa)    p.halogenBond.acceptorAngle     = o.a_Xa * DEG;
    if (o.has_at_Xa)   p.halogenBond.acceptorTolerance = o.at_Xa * DEG;

    // Only the kinds of the fingerprint profile
    settings.kinds = 0;
    for (int bit = 0; bit < bitsPerResidue(options.bitMask); ++bit)
        if (bitActive(options.bitMask, bit))
            settings.kinds |= 1u << static_cast<unsigned>(ICInteract::legacyBitKind(bit));

    // Legacy selections, unless every interaction is asked for (--raw)
    settings.legacyHydrophobicSelection = !options.rawInteractions;
    settings.clusterHydrophobic         = !options.rawInteractions;
    settings.stackMerge                 = ICInteract::StackMerge::NONE;
    if (!options.rawInteractions || options.stackMergeGiven) settings.stackMerge = options.stackMerge;
    return settings;
}

}

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// INPUTS /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

void StderrDiagnostics::warning(std::string_view origin, const std::string& message) {
    std::string line = "WARNING|IFP: ";
    line.append(origin).append(": ").append(message);
    if (printed_.insert(line).second) cerr << line << endl;
}

namespace {

// MOL2 file by its extension, as MoleReader::loadNewFile decides
bool isMol2(const std::string& path) {
    if (path.length() < 4) return false;
    const std::string extension = path.substr(path.length() - 4);
    return extension == "mol2" || extension == "MOL2";
}

// Receptor file read by ICMole (formats other than MOL2): no perception
ICCore::Record legacyReceptor(const std::string& path) {
    std::optional<ICCore::Record> record = ICLegacyBridge::readLegacyReceptor(path);
    if (!record) {
        throw Error(9020102, "IChem::IFP", "No protein found in " + path);
    }
    return std::move(*record);
}

}

InputReader::InputReader(ICCore::AromaticityModel aromaticity, unsigned threads)
    : diagnostics_(std::make_unique<StderrDiagnostics>()),
      dictionary_(ICPerceive::ResidueDictionary::fromInstallation()),
      threads_(threads) {
    options_.aromaticity = aromaticity;
}

InputReader::~InputReader() = default;

ICCore::Record InputReader::receptor(const std::string& path, ICCore::Diagnostics* diagnostics) const {
    if (!isMol2(path)) return legacyReceptor(path);
    if (diagnostics == nullptr) diagnostics = diagnostics_.get();
    const std::shared_ptr<const ICCore::PerceptionPipeline> pipeline = ICPerceive::mol2Pipeline(diagnostics, dictionary_);
    ICCore::Record record = ICIO::readMol2Receptor(path, pipeline.get(), options_, diagnostics);
    if (record.topology->numAtoms() == 0) {
        throw Error(9020102, "IChem::IFP", "No protein found in " + path);
    }
    return record;
}

std::unique_ptr<ICCore::RecordSource> InputReader::ligands(const std::string& path) const {
    if (!isMol2(path)) return ICLegacyBridge::openLegacyLigands(path);
    // Docked poses of one molecule share its topology (ICIO::Mol2Source)
    const std::shared_ptr<const ICPerceive::ResidueDictionary> dictionary = dictionary_;
    const ICIO::PipelineFactory factory = [dictionary](ICCore::Diagnostics* diagnostics) {
        return ICPerceive::mol2Pipeline(diagnostics, dictionary);
    };
    return std::make_unique<ICIO::Mol2Source>(path, factory, options_, diagnostics_.get(), threads_);
}

void loadReceptors(const InputReader& reader,
                   const std::vector<std::string>& files,
                   ICCore::EntityRegistry& registry,
                   std::vector<ReceptorEntity>& receptors,
                   std::vector<ICCore::ConformationRef>& refs) {

    // MOL2 files read in parallel, kept with their warnings or error; the
    // other formats (ICMole, which prints) one after the other
    struct Loaded {
        ICCore::Record      record;
        ICCore::WarningList warnings;
        std::exception_ptr  error;
    };
    const bool parallel = reader.threads() > 1 && files.size() > 1 && std::all_of(files.begin(), files.end(), isMol2);
    std::vector<Loaded> loaded(parallel ? files.size() : 0);
    ICCore::parallelFor(loaded.size(), reader.threads(), [&](std::size_t k) {
        try {
            loaded[k].record = reader.receptor(files[k], &loaded[k].warnings);
        }
        catch (...) {
            loaded[k].error = std::current_exception();
        }
    });

    for (std::size_t k = 0; k < files.size(); ++k) {
        const std::string& file = files[k];
        // Every record of the file is part of the receptor
        ICCore::Record record;
        if (parallel) {
            loaded[k].warnings.giveTo(reader.diagnostics());
            if (loaded[k].error) std::rethrow_exception(loaded[k].error);
            record = std::move(loaded[k].record);
        }
        else {
            record = reader.receptor(file);
        }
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
        receptors.push_back(std::move(receptor));
    }
}

void loadLigands(const InputReader& reader,
                 const std::vector<std::string>& files,
                 ICCore::EntityRegistry& registry,
                 std::vector<LigandEntity>& ligands,
                 std::vector<ICCore::ConformationRef>& refs) {

    for (const std::string& file : files) {
        const std::unique_ptr<ICCore::RecordSource> source = reader.ligands(file);
        ICCore::Record record;

        while (source->next(record)) {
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
        throw Error(9020102, "IChem::IFP", "No ligand found in the -l files");
    }
}

namespace {

// Residues of the IFP: amino acids, metals and nucleic acids of the receptor,
// waters and cofactors unless --solvent / --cofactor (ICMole Residu::Rules)
bool layoutClass(ICCore::ResidueClass residueClass, const IFPOptions& options) {
    switch (residueClass) {
        case ICCore::ResidueClass::STANDARD_AMINO_ACID:
        case ICCore::ResidueClass::MODIFIED_AMINO_ACID:
        case ICCore::ResidueClass::METAL:
        case ICCore::ResidueClass::NUCLEIC:  return true;
        case ICCore::ResidueClass::WATER:    return options.includeSolvent;
        case ICCore::ResidueClass::COFACTOR: return options.includeCofactor;
        default:                             return false;
    }
}

// "|A  F123": chain, padding to the residue width, one-letter code (standard
// amino acids) or name, number (ICMole ifpResidueLabel)
std::string residueLabel(const ICCore::Topology& topology, ICCore::ResidueIndex r, short bitsPerResidue) {
    const ICCore::Residue& residue = topology.residue(r);
    std::string name = residue.name;
    if (residue.residueClass == ICCore::ResidueClass::STANDARD_AMINO_ACID)
        for (const ICCore::AminoAcidEntry& aa : ICCore::AMINO_ACIDS)
            if (aa.name == residue.name) {
                name = std::string(aa.code);
                break;
            }
    const std::string core = name + std::to_string(residue.number);

    std::string label = "|" + topology.chainName(residue.chain);
    for (int k = 0; k < bitsPerResidue - static_cast<int>(core.length()) - 2; ++k) label += " ";
    return label + core;
}

}

Layout buildLayout(std::vector<ReceptorEntity>& receptors, const IFPOptions& options) {
    Layout layout;
    layout.bitsPerResidue = bitsPerResidue(options.bitMask);

    using ResidueKey = std::tuple<std::string, int, std::string, std::size_t>;
    std::map<ResidueKey, std::size_t> positions;

    for (ReceptorEntity& receptor : receptors) {
        const ICCore::Topology& topology = receptor.sites->topology();
        receptor.layoutPosition.assign(topology.numResidues(), NO_POSITION);
        std::map<std::tuple<std::string, int, std::string>, std::size_t> occurrences;

        for (ICCore::ResidueIndex r = 0; r < topology.numResidues(); ++r) {
            const ICCore::Residue& residue = topology.residue(r);
            if (residue.placeholder || !layoutClass(residue.residueClass, options)) continue;

            const auto id = std::make_tuple(topology.chainName(residue.chain), static_cast<int>(residue.number), residue.name);
            const ResidueKey key = std::tuple_cat(id, std::make_tuple(occurrences[id]++));
            const auto [it, inserted] = positions.emplace(key, positions.size());
            if (inserted) layout.definition += residueLabel(topology, r, layout.bitsPerResidue);
            receptor.layoutPosition[r] = it->second;
        }
    }

    layout.numResidues = positions.size();
    return layout;
}


////////////////////////////////////////////////////////////////////////////////
///////////////////////////////// CALCULATOR ///////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

namespace {

ICPharm::PerceptionRules receptorRules(const IFPOptions& options) {
    ICPharm::PerceptionOptions perception;
    perception.hydrophobicEnvironment = !options.oldHydrophobic;  // --newH applies to the receptor
    return ICPharm::PerceptionRules::defaults(perception);
}

}

IFPCalculator::IFPCalculator(const IFPOptions& options)
    : options_(options),
      receptorRules_(receptorRules(options)),
      ligandRules_(ICPharm::PerceptionRules::defaults()),
      pipeline_(detectionSettings(options)) {}

void IFPCalculator::prepare(ReceptorEntity& receptor) const {
    if (!receptorRules_.dependsOnCoordinates()) receptor.model = receptorRules_.model(*receptor.sites);
}

void IFPCalculator::prepare(LigandEntity& ligand) const {
    ligand.model = ligandModel(*ligand.sites);
}

std::shared_ptr<const ICPharm::PharmacophoreModel> IFPCalculator::ligandModel(const ICCore::SiteIndex& sites) const {
    return ligandRules_.model(sites);
}

std::unique_ptr<ICInteract::PartnerFrame> IFPCalculator::receptorFrame(const ReceptorEntity& receptor,
                                                                       const ICCore::Conformation& conformation) const {
    std::shared_ptr<const ICPharm::PharmacophoreModel> model = receptor.model;
    if (!model) model = receptorRules_.model(*receptor.sites, {}, &conformation);
    return std::make_unique<ICInteract::PartnerFrame>(std::move(model), conformation, pipeline_.needs());
}

// IFP view of the interactions: the receptor (partner A) is the reference
IFPResult IFPCalculator::compute(const ReceptorEntity& receptor, const ICInteract::PartnerFrame& receptorFrame,
                                 std::shared_ptr<const ICPharm::PharmacophoreModel> ligandModel,
                                 const ICCore::Conformation& ligandConformation, const Layout& layout) const {

    const ICInteract::PartnerFrame ligandFrame(std::move(ligandModel), ligandConformation, pipeline_.needs());
    const ICInteract::InteractionTable table = pipeline_.detect(receptorFrame, ligandFrame);
    const ICPharm::PharmacophoreSet& recPharm = receptorFrame.pharmacophores();
    const ICPharm::PharmacophoreSet& ligPharm = ligandFrame.pharmacophores();

    IFPResult result;
    result.bits.assign(layout.numResidues * static_cast<std::size_t>(layout.bitsPerResidue), '0');

    for (std::size_t row = 0; row < table.size(); ++row) {
        const ICInteract::Interaction it = table.get(row);

        const int bit = ICInteract::legacyBit(it.kind, it.role, ICInteract::Side::A);
        if (!bitActive(options_.bitMask, bit)) continue;

        const std::size_t position = receptor.layoutPosition[recPharm.residue(it.anchorA)];
        if (position != NO_POSITION) {
            result.bits[position * static_cast<std::size_t>(layout.bitsPerResidue) + static_cast<std::size_t>(bit)] = '1';
        }

        const auto receptorSide = ICInteract::siteAtoms(table, it.a, recPharm);
        const auto ligandSide   = ICInteract::siteAtoms(table, it.b, ligPharm);
        IFPRow ifpRow;
        ifpRow.bit           = bit;
        ifpRow.receptorAtoms.assign(receptorSide.begin(), receptorSide.end());
        ifpRow.ligandAtoms.assign(ligandSide.begin(), ligandSide.end());
        ifpRow.distance      = it.distance;
        ifpRow.angle         = it.angle;
        result.rows.push_back(std::move(ifpRow));
    }
    return result;
}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////// RECEPTOR FILE //////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

ReceptorFile::ReceptorFile(const std::string& path, const IFPOptions& options)
    : reader_(options.aromaticity), calculator_(options) {
    std::vector<ICCore::ConformationRef> refs;
    loadReceptors(reader_, {path}, registry_, receptors_, refs);
    layout_ = buildLayout(receptors_, options);
    calculator_.prepare(receptors_.front());
    frame_  = calculator_.receptorFrame(receptors_.front(), registry_.entity(receptors_.front().entity).conformation(0));
}

ReceptorFile::~ReceptorFile() = default;

const ICCore::Topology& ReceptorFile::topology() const {
    return receptors_.front().sites->topology();
}

std::vector<LigandIFP> ReceptorFile::fingerprints(const std::string& ligandFile) const {
    std::vector<LigandIFP> ligands;
    const std::unique_ptr<ICCore::RecordSource> source = reader_.ligands(ligandFile);
    ICCore::Record record;
    while (source->next(record)) {
        const ICCore::SiteIndex sites(*record.topology);
        LigandIFP ligand;
        ligand.name     = record.conformation.info().name;
        ligand.topology = record.topology;
        ligand.result   = calculator_.compute(receptors_.front(), *frame_, calculator_.ligandModel(sites),
                                              record.conformation, layout_);
        ligands.push_back(std::move(ligand));
        record = ICCore::Record{};
    }
    return ligands;
}

// (protein, ligandFile) -> IFPEntry list, used by the 4-file mode and the API
std::vector<IFPEntry> computeIFPsFromFiles(const std::string& proteinFile, const std::string& ligandFile, const IFPOptions& options) {
    const ReceptorFile receptor(proteinFile, options);

    std::vector<IFPEntry> entries;
    for (LigandIFP& ligand : receptor.fingerprints(ligandFile))
        entries.push_back(IFPEntry{ligand.name, receptor.definition(), ligand.result.bits});

    if (entries.empty()) {
        throw Error(9020102, "IChem::IFP", "No ligand found in " + ligandFile);
    }
    return entries;
}

double tanimoto(const std::string& reference, const std::string& compared) {
    if (reference.size() != compared.size()) {
        throw Error(1140201, "Similarity::Tanimoto", "Reference and comparison fingerprint are not the same size");
    }
    double onlyReference = 0, onlyCompared = 0, both = 0;
    for (std::size_t k = 0; k < reference.size(); ++k) {
        const bool r = reference[k] != '0';
        const bool c = compared[k] != '0';
        if (r && !c) onlyReference += 1;
        if (!r && c) onlyCompared += 1;
        if (r && c)  both += 1;
    }
    if (onlyReference + onlyCompared + both == 0) return 0;
    return both / (onlyReference + onlyCompared + both);
}

} // namespace ICIFP
