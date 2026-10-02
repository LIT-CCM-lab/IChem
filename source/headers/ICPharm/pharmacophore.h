#ifndef ICPHARM_PHARMACOPHORE_H
#define ICPHARM_PHARMACOPHORE_H

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

#include "headers/ICCore/aligned.h"
#include "headers/ICCore/core_types.h"
#include "headers/ICCore/topology.h"

/**
 * @file pharmacophore.h
 * @brief Pharmacophores: the interaction sites of one conformation of a
 * molecule (or of a set of molecules: a receptor, a ligand...).
 *
 * A pharmacophore has a type, member atoms, one point and 0..n directions.
 * Pharmacophores are perceived for each conformation (PerceptionRules), so
 * that a definition may depend on the coordinates; interaction rules only see
 * pharmacophores, never atom types.
 */
namespace ICPharm
{

using ICCore::AtomIndex;
using ICCore::ResidueIndex;
using ICCore::Vec3;

using PharmacophoreIndex = std::uint32_t;

enum class PharmacophoreType : std::uint8_t
{
    HB_DONOR,          /*!< Heavy atom; directions: its hydrogens */
    HB_ACCEPTOR,
    WEAK_HB_DONOR,     /*!< Carbon; directions: its hydrogens */
    WEAK_HB_ACCEPTOR,
    CATION,
    ANION,
    METAL,
    METAL_ACCEPTOR,    /*!< Atom able to coordinate a metal */
    HYDROPHOBIC,
    AROMATIC_RING      /*!< Point: centroid; directions: ring normal, then the normal at each member */
};

inline constexpr std::size_t NUM_PHARMACOPHORE_TYPES = 10;

std::string_view typeName(PharmacophoreType type);

/**
 * @brief One direction of a pharmacophore, stored as the point it leads to
 * (as ICMole stores normals), with the atom defining it when there is one.
 *
 * The direction vector is end - origin, where the origin is the
 * pharmacophore point, or the member atom for the per-member ring normals.
 */
struct Direction
{
    Vec3      end;
    AtomIndex atom = ICCore::NO_INDEX;  /*!< Hydrogen of a donor, member atom of a ring normal */
};

/**
 * @brief Pharmacophores of one conformation, stored as a structure of
 * arrays. Built once by a Builder, immutable afterwards (shared read-only by
 * the threads computing interactions).
 */
class PharmacophoreSet
{
public:
    class Builder;

    std::size_t size() const { return type_.size(); }

    PharmacophoreType type(PharmacophoreIndex p) const { return type_[p]; }

    /** @brief Residue the pharmacophore is credited to (the first member's) */
    ResidueIndex residue(PharmacophoreIndex p) const { return residue_[p]; }

    Vec3 point(PharmacophoreIndex p) const { return {x_[p], y_[p], z_[p]}; }

    /** @brief Atom the pharmacophore is centred on, NO_INDEX when it is not one atom (rings) */
    AtomIndex anchor(PharmacophoreIndex p) const { return anchor_[p]; }

    /**
     * @brief Sort key in the legacy point order: the anchor atom index, and
     * after all atoms, the other pharmacophores (rings) in perception order
     */
    std::uint32_t orderKey(PharmacophoreIndex p) const { return orderKey_[p]; }

    std::span<const AtomIndex> members(PharmacophoreIndex p) const { return members_.row(p); }

    std::size_t numDirections(PharmacophoreIndex p) const { return dirOffsets_[p + 1] - dirOffsets_[p]; }
    Vec3 directionEnd(PharmacophoreIndex p, std::size_t k) const
    {
        const std::size_t i = dirOffsets_[p] + k;
        return {dx_[i], dy_[i], dz_[i]};
    }
    AtomIndex directionAtom(PharmacophoreIndex p, std::size_t k) const { return dirAtom_[dirOffsets_[p] + k]; }

    /** @brief Pharmacophores of one type, in perception order */
    std::span<const PharmacophoreIndex> ofType(PharmacophoreType type) const
    {
        return byType_[static_cast<std::size_t>(type)];
    }

private:
    std::vector<PharmacophoreType>  type_;
    std::vector<ResidueIndex>       residue_;
    ICCore::AlignedVector<double>   x_, y_, z_;
    std::vector<AtomIndex>          anchor_;
    std::vector<std::uint32_t>      orderKey_;
    ICCore::IndexTable              members_;
    std::vector<std::uint32_t>      dirOffsets_{0};
    ICCore::AlignedVector<double>   dx_, dy_, dz_;
    std::vector<AtomIndex>          dirAtom_;
    std::vector<std::vector<PharmacophoreIndex>> byType_ = std::vector<std::vector<PharmacophoreIndex>>(NUM_PHARMACOPHORE_TYPES);
};

/** @brief Appends pharmacophores, then gives the immutable set */
class PharmacophoreSet::Builder
{
public:
    /** @param numAtoms Atoms of the topology (order keys of the pharmacophores without anchor) */
    explicit Builder(std::size_t numAtoms) : numAtoms_(numAtoms) {}

    PharmacophoreIndex add(PharmacophoreType type, ResidueIndex residue, const Vec3& point, AtomIndex anchor,
                           std::span<const AtomIndex> members, std::span<const Direction> directions = {});

    PharmacophoreSet build() &&;

private:
    std::size_t      numAtoms_;
    std::uint32_t    numUnanchored_ = 0;
    PharmacophoreSet set_;
};

}

#endif // ICPHARM_PHARMACOPHORE_H
