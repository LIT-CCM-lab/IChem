#ifndef ICINTERACT_SETTINGS_H
#define ICINTERACT_SETTINGS_H

#include <cmath>
#include <cstdint>
#include <string_view>

/**
 * @file settings.h
 * @brief Interaction kinds and detection settings of the native (ICCore based)
 * interaction detection.
 */
namespace ICInteract
{

/** @brief Interaction kinds (same set as the legacy InterType) */
enum class InteractionKind : std::uint8_t
{
    HYDROPHOBIC,
    AR_FACE_FACE,
    AR_EDGE_FACE,
    HBOND_PROT,     /*!< Receptor donor */
    HBOND_LIG,      /*!< Ligand donor */
    IONIC_PROT,     /*!< Receptor cation */
    IONIC_LIG,      /*!< Ligand cation */
    PI_CATION,
    METAL,
    WHBOND_PROT,    /*!< Receptor weak donor */
    WHBOND_LIG      /*!< Ligand weak donor */
};

inline constexpr std::size_t NUM_KINDS = 11;

/** @brief Name used by the IFP listings (legacy names, e.g. "HBond_PROT") */
std::string_view kindName(InteractionKind kind);

/** @brief Bit of the kind within the 11 bits of a residue (the IFP layout) */
inline constexpr int ifpBit(InteractionKind kind) { return static_cast<int>(kind); }

/** @brief Distances (Angstrom) and angles (radian), with the legacy defaults */
struct DetectionParameters
{
    // Maximal distances
    double Dist_H        = 3.5;
    double Dist_Hyd      = 4.5;
    double Dist_Ionic    = 4.0;
    double Dist_Metal    = 2.8;
    double Dist_Arom     = 5.5;
    double Dist_PiCation = 5.0;
    double Dist_WHBond   = 3.5;

    // Minimal distances
    double dist_H        = 2.3;
    double dist_Hyd      = 3.2;
    double dist_Ionic    = 2.3;
    double dist_Metal    = 1.8;
    double dist_Arom     = 3.2;
    double dist_WHBond   = 2.3;
    double dist_PiCation = 2.3;

    // Angle windows: median +/- tolerance
    double Angl_H        = M_PI;
    double AngT_H        = M_PI / 3;
    double Angl_AromFF   = M_PI;
    double AngT_AromFF   = M_PI / 6;
    double Angl_AromEF   = M_PI / 2;
    double AngT_AromEF   = M_PI / 3;
    double Angl_PiCation = M_PI;
    double AngT_PiCation = M_PI / 6;
    double Angl_WHBond   = M_PI;
    double AngT_WHBond   = M_PI / 6;
};

/** @brief Stackings between two fused ring systems (-mergeStack) */
enum class StackMerge : std::uint8_t
{
    NONE,     /*!< Every ring-ring stacking */
    CLOSEST,  /*!< Only the shortest one */
    CENTER    /*!< Face/Face: one stacking between the fitted planes; Edge/Face: as CLOSEST */
};

struct DetectionSettings
{
    DetectionParameters params;

    /** @brief Detected kinds, bit i = InteractionKind i (all by default) */
    std::uint32_t kinds = (1u << NUM_KINDS) - 1;

    /** @brief Hydrophobic receptor atoms must have a hydrophobic environment (--newH) */
    bool densityFilter = false;

    /** @brief Merge hydrophobic contacts closer than 1 Angstrom */
    bool clusterHydrophobic = true;

    StackMerge stackMerge = StackMerge::CENTER;

    bool detects(InteractionKind kind) const
    {
        return (kinds >> static_cast<unsigned>(kind)) & 1u;
    }
};

}

#endif // ICINTERACT_SETTINGS_H
