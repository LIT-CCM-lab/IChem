#ifndef ICPHARM_RULES_H
#define ICPHARM_RULES_H

#include <span>
#include <vector>

#include "headers/ICPharm/perception.h"

/**
 * @file rules.h
 * @brief Default pharmacophore definitions. They reproduce the interaction
 * sites of the legacy detection, from the perceived atom properties
 * (ICCore::Feature), with these symmetric choices:
 *  - a metal is never a cation (it is a METAL pharmacophore);
 *  - a metal acceptor is an H-bond acceptor, or an anionic N, O or S (no
 *    nitrogen-sulfur special case).
 * The halogen bond donors and acceptors have no legacy counterpart.
 */
namespace ICPharm
{

/** @brief Pharmacophores of one atom: point = the atom, member = the atom */
class AtomRule : public PharmacophoreRule
{
public:
    void define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const override;

protected:
    /** @brief Atoms to consider, in atom order */
    virtual std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const = 0;

    virtual bool accepts(const PerceptionInput& /*input*/, AtomIndex /*atom*/) const { return true; }

    /** @brief Atoms giving the directions of the pharmacophore of an accepted atom (none by default) */
    virtual std::span<const AtomIndex> directionAtoms(const PerceptionInput& /*input*/, AtomIndex /*atom*/) const
    {
        return {};
    }
};

/** @brief Atom with hydrogens: one direction per bonded hydrogen, in neighbour order */
class HydrogenDonorRule : public AtomRule
{
protected:
    std::span<const AtomIndex> directionAtoms(const PerceptionInput& input, AtomIndex atom) const override;
};

/** @brief H-bond donor (N, O, S bearing a hydrogen) */
class HBDonor final : public HydrogenDonorRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::HB_DONOR; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

/** @brief Weak H-bond donor (C-H) */
class WeakHBDonor final : public HydrogenDonorRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::WEAK_HB_DONOR; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

class HBAcceptor final : public AtomRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::HB_ACCEPTOR; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

/** @brief Weak H-bond acceptor (neutral S and halogens) */
class WeakHBAcceptor final : public AtomRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::WEAK_HB_ACCEPTOR; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

/** @brief Cationic atom, metals excepted */
class Cation final : public AtomRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::CATION; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
    bool accepts(const PerceptionInput& input, AtomIndex atom) const override;
};

class Anion final : public AtomRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::ANION; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

class Metal final : public AtomRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::METAL; }
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

/**
 * @brief Atom coordinating a metal: an H-bond acceptor, or a nitrogen, oxygen
 * or sulfur with a negative perceived formal charge (e.g. a deprotonated
 * sulfonamide nitrogen, a thiolate)
 */
class MetalAcceptor final : public AtomRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::METAL_ACCEPTOR; }
    void define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const override;
protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
};

/**
 * @brief One hydrophobic pharmacophore per hydrophobic atom. With the
 * environment test, the atom must have strictly more than minPercent
 * hydrophobic atoms among the heavy atoms of its molecule closer than
 * `radius` (itself included).
 */
class HydrophobicAtom final : public AtomRule
{
public:
    HydrophobicAtom() = default;
    HydrophobicAtom(double radius, double minPercent) : environment_(true), radius_(radius), minPercent_(minPercent) {}

    PharmacophoreType type() const override { return PharmacophoreType::HYDROPHOBIC; }
    bool needsEnvironment() const override { return environment_; }

protected:
    std::span<const AtomIndex> candidates(const ICCore::SiteIndex& sites) const override;
    bool accepts(const PerceptionInput& input, AtomIndex atom) const override;

private:
    bool   environment_ = false;
    double radius_      = 4.5;
    double minPercent_  = 50.0;
};

/**
 * @brief Aromatic ring, kept when one of its atoms is in the region.
 * Point: centroid; direction 0: ring normal; direction 1 + k: normal at
 * member k (ICCore::RingGeometry, the legacy Cycle arithmetic).
 */
class AromaticRing final : public PharmacophoreRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::AROMATIC_RING; }
    void define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const override;
    void locate(const PharmacophoreModel& model, PharmacophoreIndex first, PharmacophoreIndex last,
                const ICCore::Conformation& conformation, PharmacophoreSet::Writer& out) const override;
};

/**
 * @brief Halogen bond donor: a neutral chlorine, bromine or iodine bonded to
 * exactly one atom, not a hydrogen (fluorine has no sigma-hole in practice).
 * Direction 0: the bonded atom.
 */
class HalogenDonor final : public PharmacophoreRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::HALOGEN_DONOR; }
    void define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const override;
};

/**
 * @brief Halogen bond acceptor: an H-bond acceptor, or a sulfur with at most
 * two neighbours and no positive charge (thioether, thiol, thiolate, thione;
 * not a sulfoxide or a sulfone). Directions: its heavy-atom neighbours, in
 * neighbour order.
 */
class HalogenAcceptor final : public PharmacophoreRule
{
public:
    PharmacophoreType type() const override { return PharmacophoreType::HALOGEN_ACCEPTOR; }
    void define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const override;
};

}

#endif // ICPHARM_RULES_H
