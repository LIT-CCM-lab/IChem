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
 * @brief Perception of the pharmacophores of a molecule.
 *
 * Each PharmacophoreRule is one definition of one pharmacophore type (e.g.
 * one hydrophobic pharmacophore per hydrophobic atom). It defines the
 * pharmacophores from the topology (define), and gives their coordinates in a
 * conformation (locate). A PerceptionRules object lists the definitions used
 * for one partner: two partners of a complex may use different definitions.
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

/**
 * @brief What a rule sees: the atom typing, the atoms allowed as anchors and,
 * for the rules looking at coordinates (needsEnvironment), one conformation
 */
struct PerceptionInput
{
    const ICCore::SiteIndex&      sites;
    std::span<const std::uint8_t> region;                  /*!< Non-zero for the atoms of the region; empty: every atom */
    const ICCore::Conformation*   conformation = nullptr;  /*!< Set when a rule needs the environment */
    const Environment*            environment  = nullptr;  /*!< Set when a rule needs it */

    const ICCore::Topology& topology() const { return sites.topology(); }
    bool inRegion(AtomIndex atom) const { return region.empty() || region[atom] != 0; }
};

/** @brief One definition of one pharmacophore type */
class PharmacophoreRule
{
public:
    virtual ~PharmacophoreRule() = default;

    virtual PharmacophoreType type() const = 0;

    /**
     * @brief True when define() looks at the coordinates (PerceptionInput
     * conformation and environment): the model is then valid for one
     * conformation only
     */
    virtual bool needsEnvironment() const { return false; }

    /** @brief Appends the pharmacophores of the molecule anchored in the region */
    virtual void define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const = 0;

    /**
     * @brief Points and directions, in one conformation, of the pharmacophores
     * [first, last) that define() appended. By default: the anchor atom, and
     * the atom of each direction.
     */
    virtual void locate(const PharmacophoreModel& model, PharmacophoreIndex first, PharmacophoreIndex last,
                        const ICCore::Conformation& conformation, PharmacophoreSet::Writer& out) const;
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

    PerceptionRules& add(std::shared_ptr<const PharmacophoreRule> rule);

    std::span<const std::shared_ptr<const PharmacophoreRule>> rules() const { return rules_; }

    /** @brief True when the pharmacophores depend on the coordinates (a rule needs the environment) */
    bool dependsOnCoordinates() const;

    /**
     * @brief Pharmacophores of a molecule, without coordinates
     * @param region       Non-zero for the atoms allowed as anchors (empty: every atom)
     * @param conformation Required when dependsOnCoordinates(); the model is then valid for it only
     */
    std::shared_ptr<const PharmacophoreModel> model(const ICCore::SiteIndex& sites,
                                                    std::span<const std::uint8_t> region = {},
                                                    const ICCore::Conformation* conformation = nullptr) const;

    /** @brief Pharmacophores of one conformation, every type located */
    PharmacophoreSet perceive(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                              std::span<const std::uint8_t> region = {}) const;

private:
    std::vector<std::shared_ptr<const PharmacophoreRule>> rules_;
};

}

#endif // ICPHARM_PERCEPTION_H
