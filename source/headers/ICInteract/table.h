#ifndef ICINTERACT_TABLE_H
#define ICINTERACT_TABLE_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string_view>
#include <vector>

#include "headers/ICCore/core_types.h"
#include "headers/ICCore/topology.h"
#include "headers/ICInteract/settings.h"
#include "headers/ICPharm/pharmacophore.h"

namespace ICInteract
{

using ICCore::AtomIndex;
using ICCore::Vec3;
using ICPharm::PharmacophoreIndex;

/** @brief What one side of an interaction is */
enum class SiteKind : std::uint8_t
{
    PHARMACOPHORE,  /*!< index = pharmacophore of the partner */
    ATOM_SET        /*!< index = atom set of the table (merged stackings) */
};

struct SiteRef
{
    SiteKind      kind  = SiteKind::PHARMACOPHORE;
    std::uint32_t index = ICCore::NO_INDEX;

    friend bool operator==(const SiteRef&, const SiteRef&) = default;
};

/** @brief One interaction, as appended to or read from an InteractionTable */
struct Interaction
{
    InteractionKind    kind = InteractionKind::HYDROPHOBIC;
    Side               role = Side::NONE;  /*!< Partner of the donor, cation, metal or pi-cation ring */
    SiteRef            a;                  /*!< Side on partner A */
    SiteRef            b;                  /*!< Side on partner B */
    PharmacophoreIndex anchorA = ICCore::NO_INDEX;  /*!< Pharmacophore representing side A (its residue...) */
    PharmacophoreIndex anchorB = ICCore::NO_INDEX;
    double    distance = 0.0;
    double    angle    = std::numeric_limits<double>::quiet_NaN();  /*!< Radian, NaN when not defined */
    AtomIndex hydrogen = ICCore::NO_INDEX;  /*!< Hydrogen of an H-bond (atom of the role partner) */
    Vec3      center;                       /*!< Midpoint of the two interacting points */

    bool hasAngle() const { return !std::isnan(angle); }
};

/**
 * @brief Interactions of one pair of partner conformations, stored as a
 * structure of arrays: grouped by rule (kind), each rule in its own order.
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
    const SiteRef& siteA(std::size_t i) const { return a_[i]; }
    const SiteRef& siteB(std::size_t i) const { return b_[i]; }

    /** @brief Room for `rows` interactions */
    void reserve(std::size_t rows);

    /** @brief Atoms of an ATOM_SET site */
    std::span<const AtomIndex> atomSet(std::uint32_t set) const { return atomSets_.row(set); }

    /** @brief Interactions of the input table this one comes from */
    std::span<const std::uint32_t> sources(std::size_t i) const { return sources_.row(i); }

    /** @brief Store an atom set, to be referenced by an ATOM_SET site */
    std::uint32_t addAtomSet(std::span<const AtomIndex> atoms);

    std::size_t append(const Interaction& interaction, std::span<const std::uint32_t> sources = {});

    /** @brief Append row i of another table (its atom sets copied), with the given sources */
    std::size_t appendFrom(const InteractionTable& other, std::size_t i, std::span<const std::uint32_t> sources);

private:
    std::vector<InteractionKind>    kind_;
    std::vector<Side>               role_;
    std::vector<SiteRef>            a_, b_;
    std::vector<PharmacophoreIndex> anchorA_, anchorB_;
    std::vector<double>             distance_, angle_;
    std::vector<AtomIndex>          hydrogen_;
    std::vector<double>             cx_, cy_, cz_;
    ICCore::IndexTable              sources_;
    ICCore::IndexTable              atomSets_;
};

/** @brief Atoms of one side of an interaction: the pharmacophore members, or the atom set */
std::span<const AtomIndex> siteAtoms(const InteractionTable& table, const SiteRef& site,
                                     const ICPharm::PharmacophoreSet& pharmacophores);

/**
 * @brief Bit of the IFP (0..12) of an interaction, relative to a reference
 * partner (the receptor): 0 hydrophobic, 1 face/face, 2 edge/face, 3/4 H-bond
 * with the donor on the reference / other partner, 5/6 ionic with the cation
 * on the reference / other partner, 7 pi-cation, 8 metal, 9/10 weak H-bond
 * (donor on the reference / other partner), 11 halogen bond, 12 halogen-pi
 * (halogen on either partner). Bits 0..10 are those of the legacy IFP.
 */
int legacyBit(InteractionKind kind, Side role, Side reference);

/** @brief Kind of an IFP bit (0..12) */
InteractionKind legacyBitKind(int bit);

/** @brief Name of a legacy IFP bit in the listings ("HBond_PROT"...) */
std::string_view legacyBitName(int bit);

}

#endif // ICINTERACT_TABLE_H
