#ifndef ICCORE_SITES_H
#define ICCORE_SITES_H

#include <cstdint>
#include <span>
#include <vector>

#include "headers/ICCore/topology.h"

namespace ICCore
{

/** @brief Atom features used to find interaction candidates (bit flags) */
enum class Feature : std::uint32_t
{
    DONOR          = 1u << 0,
    ACCEPTOR       = 1u << 1,
    WEAK_DONOR     = 1u << 2,
    WEAK_ACCEPTOR  = 1u << 3,
    CATION         = 1u << 4,
    ANION          = 1u << 5,
    HYDROPHOBIC    = 1u << 6,
    METAL          = 1u << 7,
    AROMATIC       = 1u << 8,
    SULFONAMIDE_N  = 1u << 9,   /*!< Nitrogen bonded to a sulfur (metal coordination rule) */
    HYDROGEN       = 1u << 10,  /*!< Atomic number 1, as ICMole's isHydrogen() */
    CARBON         = 1u << 11
};

using Features = FlagSet<Feature>;

/**
 * @brief Interaction sites of a topology: the features of each atom, the atoms
 * having each feature (in atom order), the aromatic rings, and the hydrogens
 * bonded to each atom (in neighbour order).
 *
 * Features derive from the perceived atom flags (and the element for
 * SULFONAMIDE_N, HYDROGEN, CARBON). A site index is built once per topology and
 * shared by every conformation.
 */
class SiteIndex
{
public:
    explicit SiteIndex(const Topology& topology);

    const Topology& topology() const { return *topology_; }

    Features features(AtomIndex atom) const { return features_[atom]; }

    /** @brief Atoms with a feature, in atom order */
    std::span<const AtomIndex> atoms(Feature feature) const;

    /** @brief Aromatic rings (atom group indices), in group order */
    std::span<const GroupIndex> aromaticRings() const { return aromaticRings_; }

    /** @brief Hydrogens bonded to an atom, in neighbour order */
    std::span<const AtomIndex> hydrogens(AtomIndex atom) const { return hydrogens_.row(atom); }

private:
    const Topology*                     topology_;
    std::vector<Features>               features_;
    std::vector<std::vector<AtomIndex>> byFeature_;
    std::vector<GroupIndex>             aromaticRings_;
    IndexTable                          hydrogens_;
};

}

#endif // ICCORE_SITES_H
