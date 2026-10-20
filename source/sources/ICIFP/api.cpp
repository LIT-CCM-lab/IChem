#include "headers/ICIFP/api.h"
#include "headers/ICCore/error.h"
#include "headers/ICIFP/calculator.h"
#include "headers/ICIFP/options.h"

#include <stdexcept> // std::runtime_error
#include <sstream>
#include <algorithm>
#include <cmath>

using namespace std;
using ICCore::Error;

namespace ICIFP {

namespace {

// Convert IFPConfig -> IFPOptions (via the same parser used by the CLI)
IFPOptions makeIFPOptionsFromConfig(const IFPConfig& cfg) {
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
    if (cfg.xbond) {
        optMap["--xbond"] = {};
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
    setDoubleOpt("-D_Xb",  cfg.D_Xb);
    setDoubleOpt("-D_Xpi", cfg.D_Xpi);

    // Distances min
    setDoubleOpt("-d_Hb",  cfg.d_Hb);
    setDoubleOpt("-d_Hyd", cfg.d_Hyd);
    setDoubleOpt("-d_Io",  cfg.d_Io);
    setDoubleOpt("-d_Me",  cfg.d_Me);
    setDoubleOpt("-d_Ar",  cfg.d_Ar);
    setDoubleOpt("-d_Pic", cfg.d_Pic);
    setDoubleOpt("-d_WHb", cfg.d_WHb);
    setDoubleOpt("-d_Xb",  cfg.d_Xb);
    setDoubleOpt("-d_Xpi", cfg.d_Xpi);

    // Angles
    setDoubleOpt("-a_H",     cfg.a_H);
    setDoubleOpt("-at_H",    cfg.at_H);
    setDoubleOpt("-a_ArFF",  cfg.a_ArFF);
    setDoubleOpt("-at_ArFF", cfg.at_ArFF);
    setDoubleOpt("-a_ArEF",  cfg.a_ArEF);
    setDoubleOpt("-at_ArEF", cfg.at_ArEF);
    setDoubleOpt("-a_Pic",   cfg.a_Pic);
    setDoubleOpt("-at_Pic",  cfg.at_Pic);
    setDoubleOpt("-a_Xd",    cfg.a_Xd);
    setDoubleOpt("-at_Xd",   cfg.at_Xd);
    setDoubleOpt("-a_Xa",    cfg.a_Xa);
    setDoubleOpt("-at_Xa",   cfg.at_Xa);

    // We let the parser build IFPOptions and do all checks
    IFPOptions options = parseIFPOptions(optMap);
    options.aromaticity = cfg.oldAromaticity ? ICCore::AromaticityModel::BOND_COUNT
                                             : ICCore::AromaticityModel::SP2_PLANAR;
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
        case 11: return "HalogenBond";
        case 12: return "HalogenPi";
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
static LigandInteractions buildLigandInteractions(const LigandIFP& ligand,
                                                          const ICCore::Topology& receptor) {
    LigandInteractions out;
    out.ligand_name = ligand.name;
    out.interactions.reserve(ligand.result.rows.size());

    const ICCore::Topology& ligandTop = *ligand.topology;
    for (const IFPRow& row : ligand.result.rows) {
        InteractionRecord rec;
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
static std::vector<LigandInteractions> computeInteractionsForLigandFile(const std::string& proteinFile, const std::string& ligandFile, const IFPOptions& options) {

    const ReceptorFile receptor(proteinFile, options);

    std::vector<LigandInteractions> results;
    for (const LigandIFP& ligand : receptor.fingerprints(ligandFile))
        results.push_back(buildLigandInteractions(ligand, receptor.topology()));

    if (results.empty()) {
        throw Error(9020102, "IChem::IFP", "No ligand found in " + ligandFile);
    }
    return results;
}

// For fingerprints: reuse computeIFPsFromFiles
static std::vector<LigandFingerprint> buildLigandFingerprints(const std::vector<IFPEntry>& entries) {
    
    std::vector<LigandFingerprint> out;
    out.reserve(entries.size());

    for (const auto& entry : entries) {
        LigandFingerprint ligandFingerprint;
        ligandFingerprint.ligand_name = entry.name;
        ligandFingerprint.residues = entry.residues;
        ligandFingerprint.bitstring = entry.bits;
        out.push_back(std::move(ligandFingerprint));
    }

    return out;
}

} // anonymous namespace

std::vector<LigandInteractions> compute_ifp_interactions(const std::string& protein_file, const std::string& ligand_file, const IFPConfig& cfg) {
    
    try {
        auto options = makeIFPOptionsFromConfig(cfg);
        return computeInteractionsForLigandFile(protein_file, ligand_file, options);
    }
    catch (Error& e) {
        e.addTrace("compute_ifp_interactions");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}

std::vector<LigandFingerprint> compute_ifp_fingerprints(const std::string& protein_file, const std::string& ligand_file, const IFPConfig& cfg) {
    
    try {
        auto options = makeIFPOptionsFromConfig(cfg);

        auto entries = computeIFPsFromFiles(protein_file, ligand_file, options);
        return buildLigandFingerprints(entries);
    }
    catch (Error& e) {
        e.addTrace("compute_ifp_fingerprints");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}

std::vector<TanimotoScore> compute_ifp_tanimoto(const std::string& protein_file, const std::string& ligand_file, const std::string& reference_file, const IFPConfig& cfg) {
    
    try {
        auto options = makeIFPOptionsFromConfig(cfg);

        // One protein, two ligand files
        std::vector<IFPEntry> dockedEntries = computeIFPsFromFiles(protein_file, ligand_file, options);
        std::vector<IFPEntry> refEntries = computeIFPsFromFiles(protein_file, reference_file, options);

        std::vector<TanimotoScore> scores;
        scores.reserve(dockedEntries.size() * refEntries.size());

        for (const auto& d : dockedEntries) {
            for (const auto& r : refEntries) {

                // Safety: ensure fingerprints are compatible
                if (d.residues.size() != r.residues.size()) {
                    throw Error(9020105,"IChem::IFP","Cannot compare fingerprints with different sizes");
                }

                TanimotoScore ts;
                // Docked side
                ts.ligand = d.name;
                ts.ligand_residues = d.residues;
                ts.ligand_bitstring = d.bits;

                // Reference side
                ts.reference = r.name;
                ts.reference_residues = r.residues;
                ts.reference_bitstring = r.bits;

                ts.tanimoto = tanimoto(r.bits, d.bits);

                scores.push_back(std::move(ts));
            }
        }

        return scores;
    }
    catch (Error& e) {
        e.addTrace("compute_ifp_tanimoto");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}


std::vector<TanimotoScore> compute_ifp_tanimoto_ensembles(const std::string& protein1_file, const std::string& ligand1_file, const std::string& protein2_file, const std::string& ligand2_file, const IFPConfig& cfg) {
    
    try {
        auto options = makeIFPOptionsFromConfig(cfg);

        std::vector<IFPEntry> dockedEntries =
            computeIFPsFromFiles(protein1_file, ligand1_file, options);
        std::vector<IFPEntry> refEntries =
            computeIFPsFromFiles(protein2_file, ligand2_file, options);

        if (!dockedEntries.empty() && !refEntries.empty()) {
            if (dockedEntries.front().residues.size() !=
                refEntries.front().residues.size()) {
                throw Error(9020105,"IChem::IFP","Cannot compare fingerprints with different sizes in ensemble mode"
                );
            }
        }

        std::vector<TanimotoScore> scores;
        scores.reserve(dockedEntries.size() * refEntries.size());

        for (const auto& d : dockedEntries) {
            for (const auto& r : refEntries) {

                if (d.residues.size() != r.residues.size()) {
                    throw Error(9020105, "IChem::IFP", "Cannot compare fingerprints with different sizes in ensemble mode");
                }

                TanimotoScore ts;
                ts.ligand           = d.name;
                ts.ligand_residues  = d.residues;
                ts.ligand_bitstring = d.bits;

                ts.reference = r.name;
                ts.reference_residues = r.residues;
                ts.reference_bitstring = r.bits;

                ts.tanimoto = tanimoto(r.bits, d.bits);

                scores.push_back(std::move(ts));
            }
        }

        return scores;
    }
    catch (Error& e) {
        e.addTrace("compute_ifp_tanimoto_ensembles");
        std::ostringstream oss;
        oss << "IChem::IFP error " << e.getCode() << " - " << e.getData();
        throw std::runtime_error(oss.str());
    }
}


} // namespace ICIFP
