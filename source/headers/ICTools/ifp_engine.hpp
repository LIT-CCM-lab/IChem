#ifndef IFP_ENGINE_HPP
#define IFP_ENGINE_HPP

#include <string>
#include <vector>

#include "headers/ICCore/perception.h"
#include "headers/ICInteract/settings.h"
#include "headers/ICTools/ifp_module.hpp"

namespace IFPInternal {

// Reuse the same OptionMap as the CLI module
using OptionMap = IFPModule::OptionMap;

// Bit mask of the IFP options: bit k (0..10) for the interaction bit k of a
// residue, and this flag for the "old" 7-bit layout (--old)
inline constexpr unsigned OLD_LAYOUT_FLAG = 1u << 31;

/** @brief Bits per residue of the layout: 7 ("old" layout) or 11 */
short bitsPerResidue(unsigned bitMask);

/** @brief Bit of the profile, and within the layout */
bool bitActive(unsigned bitMask, int bit);

/**
 * @brief Tanimoto coefficient of two bitstrings ('0' / '1'): bits set in
 * both over bits set in either, 0 when none is set
 * @throw ICCore::Error 1140201 when the sizes differ
 */
double tanimoto(const std::string& reference, const std::string& compared);

/** @brief -mergeStack value: "center", "closest" or "noMerge" */
ICInteract::StackMerge parseStackMerge(const std::string& value);

// Threshold overrides
struct InteractionOverrides {
    // Max distances
    bool has_D_Hb   = false; double D_Hb  = 0.0;
    bool has_D_Hyd  = false; double D_Hyd = 0.0;
    bool has_D_Io   = false; double D_Io  = 0.0;
    bool has_D_Me   = false; double D_Me  = 0.0;
    bool has_D_Ar   = false; double D_Ar  = 0.0;
    bool has_D_Pic  = false; double D_Pic = 0.0;
    bool has_D_WHb  = false; double D_WHb = 0.0;

    // Min distances
    bool has_d_Hb   = false; double d_Hb  = 0.0;
    bool has_d_Hyd  = false; double d_Hyd = 0.0;
    bool has_d_Io   = false; double d_Io  = 0.0;
    bool has_d_Me   = false; double d_Me  = 0.0;
    bool has_d_Ar   = false; double d_Ar  = 0.0;
    bool has_d_Pic  = false; double d_Pic = 0.0;
    bool has_d_WHb  = false; double d_WHb = 0.0;

    // Angles
    bool has_a_H    = false; double a_H    = 0.0;
    bool has_at_H   = false; double at_H   = 0.0;
    bool has_a_ArFF = false; double a_ArFF = 0.0;
    bool has_at_ArFF= false; double at_ArFF= 0.0;
    bool has_a_ArEF = false; double a_ArEF = 0.0;
    bool has_at_ArEF= false; double at_ArEF= 0.0;
    bool has_a_Pic  = false; double a_Pic  = 0.0;
    bool has_at_Pic = false; double at_Pic = 0.0;
};

// Receptor x ligand conformation pairs of the ensemble mode (-multi)
enum class Pairing {
    CROSS,  // every receptor conformation with every ligand conformation
    PAIRED  // i-th receptor conformation with i-th ligand conformation
};

// Options used by both CLI and API
struct IFPOptions {
    std::string fingerprintName;

    // Profile option given (--all, --basic...), without the dashes
    std::string profileName;

    Pairing pairing = Pairing::CROSS;
    bool pairingGiven = false; // -multi given (refused by the Tanimoto modes)

    // Threads computing the pairs of the ensemble mode (-threads, 0: all cores)
    unsigned threads = 1;

    bool includeSolvent = true;
    bool includeCofactor = true;
    bool oldHydrophobic  = true;

    // Ring aromaticity of the native perception (--oldAro: BOND_COUNT)
    ICCore::AromaticityModel aromaticity = ICCore::AromaticityModel::SP2_PLANAR;

    // 11 bit mask
    unsigned bitMask = 0;

    // Redundant fused-ring stacking handling (-mergeStack), merged by default
    ICInteract::StackMerge stackMerge = ICInteract::StackMerge::CENTER;
    bool stackMergeGiven = false;

    // Ensemble mode: every interaction found, without the legacy hydrophobic
    // selection, hydrophobic clustering and stacking merge (--raw; -mergeStack
    // still applies when given)
    bool rawInteractions = false;

    InteractionOverrides overrides;
};

// One ligand IFP result
struct IFPEntry {
    std::string name;
    std::string residues;  // IFP definition of the receptor
    std::string bits;      // '0' / '1' characters
};

// Parse CLI options into IFPOptions
IFPOptions parseIFPOptions(const OptionMap& optionsValues);

// Fingerprints of every ligand record of a file against a receptor file
// (Tanimoto forms and API; implemented in ifp_core.cpp)
std::vector<IFPEntry> computeIFPsFromFiles(const std::string& proteinFile, const std::string& ligandFile, const IFPOptions&  options);

} // namespace IFPInternal

#endif // IFP_ENGINE_HPP
