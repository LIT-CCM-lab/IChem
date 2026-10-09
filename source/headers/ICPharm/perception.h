#ifndef ICPHARM_PERCEPTION_H
#define ICPHARM_PERCEPTION_H

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

#include "headers/ICCore/conformation.h"
#include "headers/ICCore/sites.h"
#include "headers/ICPharm/pharmacophore.h"

namespace ICCore { class NeighborSearch; }

/**
 * @file perception.h
 * @brief Perception of the pharmacophores of a conformation.
 *
 * Each PharmacophoreRule is one definition of one pharmacophore type (e.g.
 * one hydrophobic pharmacophore per hydrophobic atom). A PerceptionRules
 * object lists the definitions used for one partner: two partners of a
 * complex may use different definitions.
 */
namespace ICPharm
{

/** @brief Heavy atoms of a conformation, for the rules looking at the environment of an atom */
class Environment
{
public:
    Environment(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation);
    ~Environment();

    /** @brief Heavy atoms closer than `radius` to `point` (the atom at `point` included), in no given order */
    void neighbours(const Vec3& point, double radius, std::vector<AtomIndex>& atoms) const;

private:
    std::vector<AtomIndex>          atoms_;
    std::unique_ptr<ICCore::NeighborSearch> search_;
};

/** @brief What a rule sees: one conformation, its atom typing, and the atoms allowed as anchors */
struct PerceptionInput
{
    const ICCore::SiteIndex&      sites;
    const ICCore::Conformation&   conformation;
    std::span<const std::uint8_t> region;                 /*!< Non-zero for the atoms of the region; empty: every atom */
    const Environment*            environment = nullptr;  /*!< Set when a rule needs it */

    const ICCore::Topology& topology() const { return sites.topology(); }
    bool inRegion(AtomIndex atom) const { return region.empty() || region[atom] != 0; }
};

/** @brief One definition of one pharmacophore type */
class PharmacophoreRule
{
public:
    virtual ~PharmacophoreRule() = default;

    virtual PharmacophoreType type() const = 0;

    /** @brief True when perceive() needs PerceptionInput::environment */
    virtual bool needsEnvironment() const { return false; }

    /** @brief Appends the pharmacophores of the conformation anchored in the region */
    virtual void perceive(const PerceptionInput& input, PharmacophoreSet::Builder& out) const = 0;
};

/** @brief Options of the default definitions */
struct PerceptionOptions
{
    /** @brief Hydrophobic atoms must have a hydrophobic environment (--newH) */
    bool   hydrophobicEnvironment = false;
    double environmentRadius      = 4.5;   /*!< Angstrom */
    double minHydrophobicPercent  = 50.0;  /*!< Of the heavy atoms within the radius (strictly more) */
};

/** @brief The pharmacophore definitions used for one partner, applied in order */
class PerceptionRules
{
public:
    /** @brief The definitions reproducing the legacy interaction sites (see rules.h) */
    static PerceptionRules defaults(const PerceptionOptions& options = {});

    PerceptionRules& add(std::unique_ptr<PharmacophoreRule> rule);

    std::span<const std::unique_ptr<PharmacophoreRule>> rules() const { return rules_; }

    /**
     * @brief Pharmacophores of one conformation
     * @param region Non-zero for the atoms allowed as anchors (empty: every atom)
     */
    PharmacophoreSet perceive(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                              std::span<const std::uint8_t> region = {}) const;

private:
    std::vector<std::unique_ptr<PharmacophoreRule>> rules_;
};

}

#endif // ICPHARM_PERCEPTION_H
