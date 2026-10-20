#ifndef ICINTERACT_SETTINGS_H
#define ICINTERACT_SETTINGS_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string_view>

/**
 * @file settings.h
 * @brief Interaction kinds and detection settings.
 *
 * Detection is symmetric: it looks at two partners, A and B, without
 * assuming which one is the receptor. The direction of an interaction (which
 * partner holds the donor, the cation...) is its role side; receptor/ligand
 * names (e.g. HBond_PROT) only appear in views relative to a reference
 * partner, such as the IFP.
 */
namespace ICInteract
{

enum class InteractionKind : std::uint8_t
{
    HYDROPHOBIC,
    STACK_FACE_FACE,
    STACK_EDGE_FACE,
    HBOND,           /*!< Role: the donor partner */
    WEAK_HBOND,      /*!< Role: the donor partner */
    IONIC,           /*!< Role: the cation partner */
    PI_CATION,       /*!< Role: the ring partner */
    METAL,           /*!< Role: the metal partner */
    HALOGEN_BOND,    /*!< Halogen to an N, O or S acceptor. Role: the halogen partner */
    HALOGEN_PI       /*!< Halogen to an aromatic ring. Role: the halogen partner */
};

inline constexpr std::size_t NUM_KINDS = 10;

std::string_view kindName(InteractionKind kind);

/** @brief Partner of a complex */
enum class Side : std::uint8_t
{
    A,
    B,
    NONE   /*!< Interaction without direction (hydrophobic, stacking) */
};

/** @brief Distance range between two pharmacophore points, in Angstrom */
struct DistanceWindow
{
    double min = 0.0;
    double max = 0.0;
};

/** @brief Donor-acceptor distance, and angle donor-H...acceptor at the hydrogen (radian) */
struct HBondParameters
{
    DistanceWindow distance;
    double angle          = M_PI;
    double angleTolerance = M_PI / 3;
};

/** @brief Ring centroid-cation distance, and angle to the ring normal (or its supplement) */
struct PiCationParameters
{
    DistanceWindow distance{2.3, 5.0};
    double angle          = M_PI;
    double angleTolerance = M_PI / 6;
};

/**
 * @brief Ring centroid distance (also the window of the ring carbon pairs
 * tested), and the windows of the angle between ring atom normals
 */
struct StackingParameters
{
    DistanceWindow distance{3.2, 5.5};
    double faceAngle     = M_PI;
    double faceTolerance = M_PI / 6;
    double edgeAngle     = M_PI / 2;
    double edgeTolerance = M_PI / 3;
};

/**
 * @brief Halogen bonds (PLIP defaults, from Auffinger et al. 2004): the
 * halogen-acceptor distance, the angle R-X...A at the halogen X (R: the atom
 * bonded to it) and the angle X...A-Y at the acceptor, for each heavy-atom
 * neighbour Y (radian). Halogen-pi: the halogen-ring centroid distance and the
 * same angle at the halogen.
 */
struct HalogenBondParameters
{
    DistanceWindow distance{2.3, 4.0};
    DistanceWindow piDistance{2.3, 4.0};
    double donorAngle        = 165 * (M_PI / 180);
    double donorTolerance    = 30 * (M_PI / 180);
    double acceptorAngle     = 120 * (M_PI / 180);
    double acceptorTolerance = 30 * (M_PI / 180);
};

/** @brief Thresholds of every rule, with the legacy defaults */
struct DetectionParameters
{
    DistanceWindow     hydrophobic{3.2, 4.5};
    StackingParameters stacking;
    HBondParameters    hbond{{2.3, 3.5}, M_PI, M_PI / 3};
    HBondParameters    weakHBond{{2.3, 3.5}, M_PI, M_PI / 6};
    DistanceWindow     ionic{2.3, 4.0};
    PiCationParameters piCation;
    DistanceWindow     metal{1.8, 2.8};
    HalogenBondParameters halogenBond;
};

/** @brief Stackings between two fused ring systems */
enum class StackMerge : std::uint8_t
{
    NONE,     /*!< Every ring-ring stacking */
    CLOSEST,  /*!< Only the shortest one */
    CENTER    /*!< Face/Face: one stacking between the fitted planes; Edge/Face: as CLOSEST */
};

struct DetectionSettings
{
    DetectionParameters params;

    /** @brief Kinds reported, bit i = InteractionKind i (all by default) */
    std::uint32_t kinds = (1u << NUM_KINDS) - 1;

    bool detects(InteractionKind kind) const
    {
        return (kinds >> static_cast<unsigned>(kind)) & 1u;
    }

    // Filters, applied in this order. None by default: every interaction found is reported.

    /** @brief Hydrophobic contacts selected as the legacy detection does (LegacyHydrophobicSelection) */
    bool legacyHydrophobicSelection = false;

    StackMerge stackMerge = StackMerge::NONE;

    /** @brief Merge hydrophobic contacts closer than 1 Angstrom (HydrophobicClustering) */
    bool clusterHydrophobic = false;
};

}

#endif // ICINTERACT_SETTINGS_H
