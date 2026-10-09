#include "headers/ICTools/ifp_core.hpp"

#include <cmath>
#include <iostream>
#include <map>
#include <tuple>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICLegacyBridge/legacy_bridge.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/residu.h"
#include "headers/ICIO/mol2_source.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICPars/molereader.h"
#include "headers/ICPerceive/pipeline.h"

using namespace std;
using namespace ICMole;

namespace IFPInternal {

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
    Complex complex;
    MoleReader reader;
    reader.loadNewFile(path);
    reader.loadInComplex(complex, MoleType::PROTEIN);
    if (complex.getMole(MoleType::PROTEIN) == nullptr) {
        throw MoleExcept(9020102, "IChem::IFP", "No protein found in " + path);
    }
    const std::vector<const Molecule*> molecules(complex.firstMole(), complex.lastMole());
    ICLegacyBridge::LegacyPreparation prepared;
    prepared.atomTypes    = false;
    prepared.residueTypes = false;
    prepared.rings        = false;
    return ICLegacyBridge::recordFromLegacy(molecules, {path, 0, molecules.front()->getName()}, prepared);
}

}

InputReader::InputReader()
    : diagnostics_(std::make_unique<StderrDiagnostics>()),
      pipeline_(ICPerceive::mol2Pipeline(diagnostics_.get())) {
    // --oldAro is a global option of the command line (and of the API calls)
    options_.aromaticity = Molecule::getAromaticityMode() == AromaticityMode::BOND_COUNT
                         ? ICCore::AromaticityModel::BOND_COUNT : ICCore::AromaticityModel::SP2_PLANAR;
}

InputReader::~InputReader() = default;

ICCore::Record InputReader::receptor(const std::string& path) const {
    if (!isMol2(path)) return legacyReceptor(path);
    ICCore::Record record = ICIO::readMol2Receptor(path, pipeline_.get(), options_, diagnostics_.get());
    if (record.topology->numAtoms() == 0) {
        throw MoleExcept(9020102, "IChem::IFP", "No protein found in " + path);
    }
    return record;
}

std::unique_ptr<ICCore::RecordSource> InputReader::ligands(const std::string& path) const {
    if (!isMol2(path)) return std::make_unique<ICLegacyBridge::LegacyFileSource>(path, MoleType::LIGAND);
    return std::make_unique<ICIO::Mol2Source>(path, pipeline_, options_, diagnostics_.get());
}

void loadReceptors(const InputReader& reader,
                   const std::vector<std::string>& files,
                   ICCore::EntityRegistry& registry,
                   std::vector<ReceptorEntity>& receptors,
                   std::vector<ICCore::ConformationRef>& refs) {

    for (const std::string& file : files) {
        // Every record of the file is part of the receptor
        ICCore::Record record = reader.receptor(file);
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
        throw MoleExcept(9020102, "IChem::IFP", "No ligand found in the -l files");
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
    layout.bitsPerResidue = ifpBitsPerResidue(options.bitMask);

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

std::unique_ptr<ICInteract::PartnerFrame> IFPCalculator::receptorFrame(const ICCore::SiteIndex& sites,
                                                                       const ICCore::Conformation& conformation) const {
    return std::make_unique<ICInteract::PartnerFrame>(sites, conformation, receptorRules_);
}

// IFP view of the interactions: the receptor (partner A) is the reference
IFPResult IFPCalculator::compute(const ReceptorEntity& receptor, const ICInteract::PartnerFrame& receptorFrame,
                                 const ICCore::SiteIndex& ligandSites, const ICCore::Conformation& ligandConformation,
                                 const Layout& layout) const {

    const ICInteract::PartnerFrame ligandFrame(ligandSites, ligandConformation, ligandRules_);
    const ICInteract::InteractionTable table = pipeline_.detect(receptorFrame, ligandFrame);
    const ICPharm::PharmacophoreSet& recPharm = receptorFrame.pharmacophores();
    const ICPharm::PharmacophoreSet& ligPharm = ligandFrame.pharmacophores();

    IFPResult result;
    const std::size_t size = layout.numResidues * static_cast<std::size_t>(layout.bitsPerResidue);
    result.fp = Fingerprint(static_cast<unsigned int>(size));
    result.bits.assign(size, '0');

    for (std::size_t row = 0; row < table.size(); ++row) {
        const ICInteract::Interaction it = table.get(row);

        const int bit = ICInteract::legacyBit(it.kind, it.role, ICInteract::Side::A);
        if (!ifpBitActive(options_.bitMask, bit)) continue;

        const std::size_t position = receptor.layoutPosition[recPharm.residue(it.anchorA)];
        if (position != NO_POSITION) {
            const std::size_t index = position * static_cast<std::size_t>(layout.bitsPerResidue) + static_cast<std::size_t>(bit);
            result.fp.bitOn(static_cast<unsigned int>(index));
            result.bits[index] = '1';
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
    : calculator_(options) {
    std::vector<ICCore::ConformationRef> refs;
    loadReceptors(reader_, {path}, registry_, receptors_, refs);
    layout_ = buildLayout(receptors_, options);
    frame_  = calculator_.receptorFrame(*receptors_.front().sites,
                                        registry_.entity(receptors_.front().entity).conformation(0));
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
        ligand.result   = calculator_.compute(receptors_.front(), *frame_, sites, record.conformation, layout_);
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
        entries.push_back(IFPEntry{ligand.name, ligand.result.fp, receptor.definition()});

    if (entries.empty()) {
        throw MoleExcept(9020102, "IChem::IFP", "No ligand found in " + ligandFile);
    }
    return entries;
}

} // namespace IFPInternal
