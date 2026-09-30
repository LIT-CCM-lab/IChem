#ifndef ICINTERACT_TABLE_H
#define ICINTERACT_TABLE_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

#include "headers/ICCore/core_types.h"
#include "headers/ICCore/topology.h"
#include "headers/ICInteract/settings.h"

namespace ICInteract
{

using ICCore::AtomIndex;
using ICCore::Vec3;

/** @brief What one side of an interaction is */
enum class SiteKind : std::uint8_t
{
    ATOM,     /*!< index = atom index */
    RING,     /*!< index = aromatic ring slot (ICCore::SiteIndex::aromaticRings order) */
    ATOM_SET  /*!< index = atom set of the table (merged fused rings) */
};

struct SiteRef
{
    SiteKind      kind  = SiteKind::ATOM;
    std::uint32_t index = ICCore::NO_INDEX;

    friend bool operator==(const SiteRef&, const SiteRef&) = default;
};

/** @brief One interaction, as appended to or read from an InteractionTable */
struct Interaction
{
    InteractionKind kind = InteractionKind::HYDROPHOBIC;
    SiteRef   receptor;         /*!< Receptor side */
    SiteRef   ligand;           /*!< Ligand side */
    SiteRef   receptorAnchor;   /*!< Atom or ring representing the receptor side (residue of the IFP bit) */
    SiteRef   ligandAnchor;     /*!< Atom or ring representing the ligand side */
    double    distance = 0.0;
    double    angle    = std::numeric_limits<double>::quiet_NaN();  /*!< Radian, NaN when not defined */
    AtomIndex hydrogen = ICCore::NO_INDEX;  /*!< Hydrogen of an H-bond */
    Vec3      center;           /*!< Midpoint of the two interacting points */

    bool hasAngle() const { return !std::isnan(angle); }
};

/**
 * @brief Interactions of one (receptor conformation, ligand conformation)
 * pair, stored as a structure of arrays, in canonical order.
 *
 * Tables are not modified by filters: a filter builds a new table, and each
 * of its interactions lists the interactions of the input table it comes from
 * (sources; empty for raw detections).
 */
class InteractionTable
{
public:
    std::size_t size() const { return kind_.size(); }
    bool empty() const { return kind_.empty(); }

    Interaction get(std::size_t i) const;

    InteractionKind kind(std::size_t i) const { return kind_[i]; }
    double distance(std::size_t i) const { return distance_[i]; }

    /** @brief Atoms of an ATOM_SET site */
    std::span<const AtomIndex> atomSet(std::uint32_t set) const { return atomSets_.row(set); }

    /** @brief Interactions of the input table this one comes from */
    std::span<const std::uint32_t> sources(std::size_t i) const { return sources_.row(i); }

    /** @brief Store an atom set, to be referenced by an ATOM_SET site */
    std::uint32_t addAtomSet(std::span<const AtomIndex> atoms);

    std::size_t append(const Interaction& interaction, std::span<const std::uint32_t> sources = {});

private:
    std::vector<InteractionKind> kind_;
    std::vector<SiteRef>         receptor_, ligand_, receptorAnchor_, ligandAnchor_;
    std::vector<double>          distance_, angle_;
    std::vector<AtomIndex>       hydrogen_;
    std::vector<double>          cx_, cy_, cz_;
    ICCore::IndexTable           sources_;
    ICCore::IndexTable           atomSets_;
};

}

#endif // ICINTERACT_TABLE_H
