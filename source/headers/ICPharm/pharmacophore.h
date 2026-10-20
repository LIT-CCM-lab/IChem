#ifndef ICPHARM_PHARMACOPHORE_H
#define ICPHARM_PHARMACOPHORE_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <string_view>
#include <vector>

#include "headers/ICCore/aligned.h"
#include "headers/ICCore/core_types.h"
#include "headers/ICCore/topology.h"

/**
 * @file pharmacophore.h
 * @brief Pharmacophores: the interaction sites of a molecule (or of a set of
 * molecules: a receptor, a ligand...).
 *
 * A pharmacophore has a type, member atoms, one point and 0..n directions.
 * Which pharmacophores a molecule has depends on its topology (the atom
 * typing), except for the definitions looking at the environment of an atom:
 * the PharmacophoreModel holds this part, built once per topology (or per
 * conformation for those definitions). A PharmacophoreSet adds the points and
 * directions of one conformation, computed only for the types asked for.
 * Interaction rules only see pharmacophores, never atom types.
 */
namespace ICCore { class Conformation; class SiteIndex; }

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
    AROMATIC_RING,     /*!< Point: centroid; directions: ring normal, then the normal at each member */
    HALOGEN_DONOR,     /*!< Cl, Br or I; direction: the atom it is bonded to */
    HALOGEN_ACCEPTOR   /*!< N, O or S with a lone pair; directions: its heavy-atom neighbours */
};

inline constexpr std::size_t NUM_PHARMACOPHORE_TYPES = 12;

std::string_view typeName(PharmacophoreType type);

class PharmacophoreRule;

/** @brief Pharmacophore types whose points and directions are needed */
class PharmacophoreNeeds
{
public:
    static PharmacophoreNeeds all() { return PharmacophoreNeeds((1u << NUM_PHARMACOPHORE_TYPES) - 1); }

    PharmacophoreNeeds() = default;

    PharmacophoreNeeds& add(PharmacophoreType type)
    {
        types_ |= 1u << static_cast<unsigned>(type);
        return *this;
    }

    PharmacophoreNeeds& add(const PharmacophoreNeeds& other)
    {
        types_ |= other.types_;
        return *this;
    }

    bool has(PharmacophoreType type) const { return (types_ >> static_cast<unsigned>(type)) & 1u; }

    bool operator==(const PharmacophoreNeeds&) const = default;

private:
    explicit PharmacophoreNeeds(std::uint32_t types) : types_(types) {}

    std::uint32_t types_ = 0;
};

/**
 * @brief The pharmacophores of a molecule without their coordinates: types,
 * residues, anchors, members, and the atoms defining their directions.
 *
 * Built by PerceptionRules::model, immutable afterwards (shared read-only by
 * the conformations of the molecule and by the threads). It keeps the rules
 * that defined its pharmacophores, which give their coordinates
 * (PharmacophoreRule::locate). The site index must outlive the model.
 */
class PharmacophoreModel
{
public:
    class Builder;

    /** @brief The pharmacophores [first, last) defined by one rule */
    struct RulePart
    {
        std::shared_ptr<const PharmacophoreRule> rule;
        PharmacophoreIndex                       first = 0;
        PharmacophoreIndex                       last  = 0;
    };

    const ICCore::SiteIndex& sites() const { return *sites_; }

    std::size_t size() const { return type_.size(); }

    PharmacophoreType type(PharmacophoreIndex p) const { return type_[p]; }

    /** @brief Residue the pharmacophore is credited to (the first member's) */
    ResidueIndex residue(PharmacophoreIndex p) const { return residue_[p]; }

    /** @brief Atom the pharmacophore is centred on, NO_INDEX when it is not one atom (rings) */
    AtomIndex anchor(PharmacophoreIndex p) const { return anchor_[p]; }

    /**
     * @brief Sort key in the legacy point order: the anchor atom index, and
     * after all atoms, the other pharmacophores (rings) in perception order
     */
    std::uint32_t orderKey(PharmacophoreIndex p) const { return orderKey_[p]; }

    std::span<const AtomIndex> members(PharmacophoreIndex p) const { return members_.row(p); }

    /** @brief Index given by the defining rule (the aromatic ring of a ring pharmacophore), NO_INDEX if none */
    std::uint32_t source(PharmacophoreIndex p) const { return source_[p]; }

    std::size_t numDirections(PharmacophoreIndex p) const { return dirOffsets_[p + 1] - dirOffsets_[p]; }

    /** @brief First direction of p in the direction arrays */
    std::size_t firstDirection(PharmacophoreIndex p) const { return dirOffsets_[p]; }

    std::size_t totalDirections() const { return dirAtom_.size(); }

    /** @brief Atom defining direction k of p: hydrogen of a donor, member atom of a ring normal, NO_INDEX if none */
    AtomIndex directionAtom(PharmacophoreIndex p, std::size_t k) const { return dirAtom_[dirOffsets_[p] + k]; }

    /** @brief Pharmacophores of one type, in perception order */
    std::span<const PharmacophoreIndex> ofType(PharmacophoreType type) const
    {
        return byType_[static_cast<std::size_t>(type)];
    }

    std::span<const RulePart> parts() const { return parts_; }

private:
    const ICCore::SiteIndex*        sites_ = nullptr;
    std::vector<PharmacophoreType>  type_;
    std::vector<ResidueIndex>       residue_;
    std::vector<AtomIndex>          anchor_;
    std::vector<std::uint32_t>      orderKey_;
    std::vector<std::uint32_t>      source_;
    ICCore::IndexTable              members_;
    std::vector<std::uint32_t>      dirOffsets_{0};
    std::vector<AtomIndex>          dirAtom_;
    std::vector<std::vector<PharmacophoreIndex>> byType_ = std::vector<std::vector<PharmacophoreIndex>>(NUM_PHARMACOPHORE_TYPES);
    std::vector<RulePart>           parts_;
};

/** @brief Appends pharmacophores, rule by rule, then gives the immutable model */
class PharmacophoreModel::Builder
{
public:
    explicit Builder(const ICCore::SiteIndex& sites);

    /** @brief The pharmacophores added from now on are defined by `rule` */
    void startRule(std::shared_ptr<const PharmacophoreRule> rule);

    PharmacophoreIndex add(PharmacophoreType type, ResidueIndex residue, AtomIndex anchor,
                           std::span<const AtomIndex> members, std::span<const AtomIndex> directionAtoms = {},
                           std::uint32_t source = ICCore::NO_INDEX);

    PharmacophoreModel build() &&;

private:
    void closeRule();

    std::size_t        numAtoms_;
    std::uint32_t      numUnanchored_ = 0;
    PharmacophoreModel model_;
};

/**
 * @brief Pharmacophores of one conformation: a shared model, and the points
 * and directions of the types asked for (NaN for the others). Stored as a
 * structure of arrays, immutable once built.
 */
class PharmacophoreSet
{
public:
    class Writer;

    /** @brief Locates the pharmacophores of the needed types (PharmacophoreRule::locate) */
    PharmacophoreSet(std::shared_ptr<const PharmacophoreModel> model, const ICCore::Conformation& conformation,
                     const PharmacophoreNeeds& needs = PharmacophoreNeeds::all());

    const PharmacophoreModel& model() const { return *model_; }
    const std::shared_ptr<const PharmacophoreModel>& sharedModel() const { return model_; }

    /** @brief The types whose points and directions were computed */
    const PharmacophoreNeeds& located() const { return located_; }

    std::size_t size() const { return model_->size(); }
    PharmacophoreType type(PharmacophoreIndex p) const { return model_->type(p); }
    ResidueIndex residue(PharmacophoreIndex p) const { return model_->residue(p); }
    AtomIndex anchor(PharmacophoreIndex p) const { return model_->anchor(p); }
    std::uint32_t orderKey(PharmacophoreIndex p) const { return model_->orderKey(p); }
    std::span<const AtomIndex> members(PharmacophoreIndex p) const { return model_->members(p); }
    std::size_t numDirections(PharmacophoreIndex p) const { return model_->numDirections(p); }
    AtomIndex directionAtom(PharmacophoreIndex p, std::size_t k) const { return model_->directionAtom(p, k); }
    std::span<const PharmacophoreIndex> ofType(PharmacophoreType type) const { return model_->ofType(type); }

    Vec3 point(PharmacophoreIndex p) const { return {x_[p], y_[p], z_[p]}; }

    /** @brief Direction k of p, stored as the point it leads to (as ICMole stores normals) */
    Vec3 directionEnd(PharmacophoreIndex p, std::size_t k) const
    {
        const std::size_t i = model_->firstDirection(p) + k;
        return {dx_[i], dy_[i], dz_[i]};
    }

private:
    std::shared_ptr<const PharmacophoreModel> model_;
    PharmacophoreNeeds                        located_;
    ICCore::AlignedVector<double>             x_, y_, z_;
    ICCore::AlignedVector<double>             dx_, dy_, dz_;
};

/** @brief Write access to the coordinates of a set, given to PharmacophoreRule::locate */
class PharmacophoreSet::Writer
{
public:
    explicit Writer(PharmacophoreSet& set) : set_(set) {}

    void setPoint(PharmacophoreIndex p, const Vec3& point)
    {
        set_.x_[p] = point.x;
        set_.y_[p] = point.y;
        set_.z_[p] = point.z;
    }

    void setDirectionEnd(PharmacophoreIndex p, std::size_t k, const Vec3& end)
    {
        const std::size_t i = set_.model_->firstDirection(p) + k;
        set_.dx_[i] = end.x;
        set_.dy_[i] = end.y;
        set_.dz_[i] = end.z;
    }

private:
    PharmacophoreSet& set_;
};

}

#endif // ICPHARM_PHARMACOPHORE_H
