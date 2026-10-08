#include "headers/ICTools/ifp_api.hpp"
#include "headers/ICTools/ifp_core.hpp"
#include "headers/ICTools/ifp_engine.hpp"
#include "headers/ICMole/moledata.h"

#include "headers/ICCalcs/interaction.h"
#include "headers/ICMole/similarity.h"
#include "ichemo.h"

#include <stdexcept> // std::runtime_error
#include <sstream>
#include <algorithm>
#include <cmath>

using namespace std;
using namespace ICMole;

namespace {

// Ring aromaticity model for the duration of one API call. It is a process-wide
// Molecule setting (the CLI sets it from --oldAro) applied when molecules are
// loaded, so it is set before any file is read and restored afterwards.
class AromaticityModeScope {
public:
    explicit AromaticityModeScope(const bool oldAromaticity)
        : previous(Molecule::getAromaticityMode()) {
        Molecule::setAromaticityMode(oldAromaticity ? AromaticityMode::BOND_COUNT
                                                    : AromaticityMode::SP2_PLANAR);
    }
    ~AromaticityModeScope() { Molecule::setAromaticityMode(previous); }
    AromaticityModeScope(const AromaticityModeScope&) = delete;
    AromaticityModeScope& operator=(const AromaticityModeScope&) = delete;
private:
    AromaticityMode previous;
};

// Convert IFPConfig -> IFPOptions (via the same parser used by the CLI)
IFPInternal::IFPOptions makeIFPOptionsFromConfig(const IFPAPI::IFPConfig& cfg) {
    using namespace IFPInternal;

    OptionMap optMap;

    // One at the time
    if (cfg.all) {
        optMap["--all"] = {};
    }
    if (cfg.basic) {
        optMap["--basic"] = {};
    }
    if (cfg.weakh) {
        optMap["--weakh"] = {};
    }
    if (cfg.picat) {
        optMap["--picat"] = {};
    }
    if (cfg.metal) {
        optMap["--metal"] = {};
    }
    if (cfg.old_layout) {
        optMap["--old"] = {};
    }
   

    // Rules
    if (!cfg.includeSolvent) {
        optMap["--solvent"] = {};
    }
    if (!cfg.includeCofactor) {
        optMap["--cofactor"] = {};
    }
    if (!cfg.oldHydrophobic) {
        optMap["--newH"] = {};
    }
    if (cfg.mergeStack) {
        optMap["-mergeStack"] = {*cfg.mergeStack};
    }
    if (cfg.raw) {
        optMap["--raw"] = {};
    }

    // Helper to add numeric options if set
    auto setDoubleOpt = [&](const std::string& key, const std::optional<double>& val) {
        if (val) {
            std::ostringstream oss;
            oss.setf(std::ios::fixed, std::ios::floatfield);
            oss.precision(3);
            oss << *val;
            optMap[key] = {oss.str()};
        }
    };

    // Distances max
    setDoubleOpt("-D_Hb",  cfg.D_Hb);
    setDoubleOpt("-D_Hyd", cfg.D_Hyd);
    setDoubleOpt("-D_Io",  cfg.D_Io);
    setDoubleOpt("-D_Me",  cfg.D_Me);
    setDoubleOpt("-D_Ar",  cfg.D_Ar);
    setDoubleOpt("-D_Pic", cfg.D_Pic);
    setDoubleOpt("-D_WHb", cfg.D_WHb);

    // Distances min
    setDoubleOpt("-d_Hb",  cfg.d_Hb);
    setDoubleOpt("-d_Hyd", cfg.d_Hyd);
    setDoubleOpt("-d_Io",  cfg.d_Io);
    setDoubleOpt("-d_Me",  cfg.d_Me);
    setDoubleOpt("-d_Ar",  cfg.d_Ar);
    setDoubleOpt("-d_Pic", cfg.d_Pic);
    setDoubleOpt("-d_WHb", cfg.d_WHb);

    // Angles
    setDoubleOpt("-a_H",     cfg.a_H);
    setDoubleOpt("-at_H",    cfg.at_H);
    setDoubleOpt("-a_ArFF",  cfg.a_ArFF);
    setDoubleOpt("-at_ArFF", cfg.at_ArFF);
    setDoubleOpt("-a_ArEF",  cfg.a_ArEF);
    setDoubleOpt("-at_ArEF", cfg.at_ArEF);
    setDoubleOpt("-a_Pic",   cfg.a_Pic);
    setDoubleOpt("-at_Pic",  cfg.at_Pic);

    // We let the parser build IFPOptions and do all checks
    IFPOptions options = parseIFPOptions(optMap);
    return options;
}


// API name of a legacy IFP bit
static std::string interactionTypeToString(int bit)
{
    switch (bit) {
        case 0:  return "Hydrophobic";
        case 1:  return "Aromatic_FaceToFace";
        case 2:  return "Aromatic_EdgeToFace";
        case 3:  return "HBond_protein";
        case 4:  return "HBond_ligand";
        case 5:  return "Ionic_protein";
        case 6:  return "Ionic_ligand";
        case 7:  return "PiCation";
        case 8:  return "Metal";
        case 9:  return "WeakHBond_protein";
        case 10: return "WeakHBond_ligand";
        default: return "Unknown(" + std::to_string(bit) + ")";
    }
}

// Residue identifier as ICMole::Residu::getIdentifier: "NAM 123-A"
static std::string residueIdentifier(const ICCore::Topology& topology, ICCore::ResidueIndex residue)
{
    const ICCore::Residue& res = topology.residue(residue);
    std::ostringstream oss;
    oss.width(3); oss << res.name;
    oss.width(4); oss << res.number;
    oss << "-" << topology.chainName(res.chain);
    return oss.str();
}

// Interactions of one ligand as API records. A ring (or merged ring system)
// side is named DuAr with id -1, as the legacy ring centres were; its residue
// is the one of its first atom.
static IFPAPI::LigandInteractions buildLigandInteractions(const IFPInternal::LigandIFP& ligand,
                                                          const ICCore::Topology& receptor) {
    IFPAPI::LigandInteractions out;
    out.ligand_name = ligand.name;
    out.interactions.reserve(ligand.result.rows.size());

    const ICCore::Topology& ligandTop = *ligand.topology;
    for (const IFPInternal::IFPRow& row : ligand.result.rows) {
        IFPAPI::InteractionRecord rec;
        rec.type_interaction = interactionTypeToString(row.bit);
        rec.distance = row.distance;
        rec.angle = std::isnan(row.angle) ? std::nullopt : std::optional<double>(row.angle * 180.0 / M_PI);

        const ICCore::AtomIndex recAtom = row.receptorAtoms.front();
        const bool recRing = row.receptorAtoms.size() > 1;
        rec.atom_prot = recRing ? "DuAr" : receptor.atomName(recAtom);
        rec.id_atom_prot = recRing ? -1 : receptor.atomSerial(recAtom);
        const ICCore::ResidueIndex residue = receptor.atomResidue(recAtom);
        rec.residue_identifier = residueIdentifier(receptor, residue);
        rec.chain = receptor.chainName(receptor.residue(residue).chain);

        const ICCore::AtomIndex ligAtom = row.ligandAtoms.front();
        const bool ligRing = row.ligandAtoms.size() > 1;
        rec.atom_lig = ligRing ? "DuAr" : ligandTop.atomName(ligAtom);
        rec.id_atom_lig = ligRing ? -1 : ligandTop.atomSerial(ligAtom);

        out.interactions.push_back(std::move(rec));
    }
    return out;
}

// Interactions of every ligand record of a file
static std::vector<IFPAPI::LigandInteractions> computeInteractionsForLigandFile(const std::string& proteinFile, const std::string& ligandFile, const IFPInternal::IFPOptions& options) {

    using namespace IFPInternal;

    // Rules
    Residu::loadRules();
    Molecule::loadRules();
    configureResidueRules(options);

    const ReceptorFile receptor(proteinFile, options);

    std::vector<IFPAPI::LigandInteractions> results;
    for (const LigandIFP& ligand : receptor.fingerprints(ligandFile))
        results.push_back(buildLigandInteractions(ligand, receptor.topology()));

    if (results.empty()) {
        throw MoleExcept(9020102, "IChem::IFP", "No ligand found in " + ligandFile);
    }
    return results;
}

// For fingerprints: reuse computeIFPsFromFiles
static std::vector<IFPAPI::LigandFingerprint> buildLigandFingerprints(const std::vector<IFPInternal::IFPEntry>& entries) {
    
    std::vector<IFPAPI::LigandFingerprint> out;
    out.reserve(entries.size());

    for (const auto& entry : entries) {
        IFPAPI::LigandFingerprint ligandFingerprint;
        ligandFingerprint.ligand_name = entry.name;
        ligandFingerprint.residues = entry.fpString;
        ligandFingerprint.bitstring = entry.fp.toString();
        out.push_back(std::move(ligandFingerprint));
    }

    return out;
}

} // anonymous namespace

namespace IFPAPI {

std::vector<LigandInteractions> compute_ifp_interactions(const std::string& protein_file, const std::string& ligand_file, const IFPConfig& cfg) {
    const AromaticityModeScope aromaticity(cfg.oldAromaticity);
    
    try {
        auto options = makeIFPOptionsFromConfig(cfg);
        return computeInteractionsForLigandFile(protein_file, ligand_file, options);
    }
    catch (MoleExcept& e) {
        e.addTrace("IFPAPI::compute_ifp_interactions");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}

std::vector<LigandFingerprint> compute_ifp_fingerprints(const std::string& protein_file, const std::string& ligand_file, const IFPConfig& cfg) {
    const AromaticityModeScope aromaticity(cfg.oldAromaticity);
    
    using namespace IFPInternal;

    try {
        auto options = makeIFPOptionsFromConfig(cfg);

        Residu::loadRules();
        Molecule::loadRules();
        configureResidueRules(options);

        auto entries = computeIFPsFromFiles(protein_file, ligand_file, options);
        return buildLigandFingerprints(entries);
    }
    catch (MoleExcept& e) {
        e.addTrace("IFPAPI::compute_ifp_fingerprints");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}

std::vector<TanimotoScore> compute_ifp_tanimoto(const std::string& protein_file, const std::string& ligand_file, const std::string& reference_file, const IFPConfig& cfg) {
    const AromaticityModeScope aromaticity(cfg.oldAromaticity);
    
    using namespace IFPInternal;

    try {
        auto options = makeIFPOptionsFromConfig(cfg);

        Residu::loadRules();
        Molecule::loadRules();
        configureResidueRules(options);

        // One protein, two ligand files
        std::vector<IFPEntry> dockedEntries = computeIFPsFromFiles(protein_file, ligand_file, options);
        std::vector<IFPEntry> refEntries = computeIFPsFromFiles(protein_file, reference_file, options);

        std::vector<TanimotoScore> scores;
        scores.reserve(dockedEntries.size() * refEntries.size());

        Similarity sims(false);

        for (const auto& d : dockedEntries) {
            for (const auto& r : refEntries) {

                // Safety: ensure fingerprints are compatible
                if (d.fpString.size() != r.fpString.size()) {
                    throw MoleExcept(9020105,"IChem::IFP","Cannot compare fingerprints with different sizes");
                }

                sims.setRef(r.fp);   // REF
                sims.setComp(d.fp);  // DOCKED

                TanimotoScore ts;
                // Docked side
                ts.ligand = d.name;
                ts.ligand_residues = d.fpString;
                ts.ligand_bitstring = d.fp.toString();

                // Reference side
                ts.reference = r.name;
                ts.reference_residues = r.fpString;
                ts.reference_bitstring = r.fp.toString();

                ts.tanimoto = sims.Tanimoto();

                scores.push_back(std::move(ts));
            }
        }

        return scores;
    }
    catch (MoleExcept& e) {
        e.addTrace("IFPAPI::compute_ifp_tanimoto");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}


std::vector<TanimotoScore> compute_ifp_tanimoto_ensembles(const std::string& protein1_file, const std::string& ligand1_file, const std::string& protein2_file, const std::string& ligand2_file, const IFPConfig& cfg) {
    const AromaticityModeScope aromaticity(cfg.oldAromaticity);
    
    using namespace IFPInternal;

    try {
        auto options = makeIFPOptionsFromConfig(cfg);

        Residu::loadRules();
        Molecule::loadRules();
        configureResidueRules(options);

        std::vector<IFPEntry> dockedEntries =
            computeIFPsFromFiles(protein1_file, ligand1_file, options);
        std::vector<IFPEntry> refEntries =
            computeIFPsFromFiles(protein2_file, ligand2_file, options);

        if (!dockedEntries.empty() && !refEntries.empty()) {
            if (dockedEntries.front().fpString.size() !=
                refEntries.front().fpString.size()) {
                throw MoleExcept(9020105,"IChem::IFP","Cannot compare fingerprints with different sizes in ensemble mode"
                );
            }
        }

        std::vector<TanimotoScore> scores;
        scores.reserve(dockedEntries.size() * refEntries.size());

        Similarity sims(false);

        for (const auto& d : dockedEntries) {
            for (const auto& r : refEntries) {

                if (d.fpString.size() != r.fpString.size()) {
                    throw MoleExcept(9020105, "IChem::IFP", "Cannot compare fingerprints with different sizes in ensemble mode");
                }

                sims.setRef(r.fp);   // ensemble2 as "reference"
                sims.setComp(d.fp);  // ensemble1 as "ligand"

                TanimotoScore ts;
                ts.ligand           = d.name;
                ts.ligand_residues  = d.fpString;
                ts.ligand_bitstring = d.fp.toString();

                ts.reference = r.name;
                ts.reference_residues = r.fpString;
                ts.reference_bitstring = r.fp.toString();

                ts.tanimoto = sims.Tanimoto();

                scores.push_back(std::move(ts));
            }
        }

        return scores;
    }
    catch (MoleExcept& e) {
        e.addTrace("IFPAPI::compute_ifp_tanimoto_ensembles");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}


} // namespace IFPAPI
