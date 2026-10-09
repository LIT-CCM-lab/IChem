#ifndef ICCORE_ENTITY_H
#define ICCORE_ENTITY_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <unordered_map>
#include <vector>

#include "headers/ICCore/conformation.h"
#include "headers/ICCore/topology.h"

namespace ICCore
{

/**
 * @brief One molecular entity (a protein, a ligand...): a topology, perceived
 * once, and all its conformations (structures of an ensemble, docking poses).
 */
class Entity
{
public:
    Entity(std::shared_ptr<const Topology> topology, EntityRole role);

    const Topology& topology() const { return *topology_; }
    const std::shared_ptr<const Topology>& sharedTopology() const { return topology_; }
    EntityRole role() const { return role_; }

    std::size_t numConformations() const { return conformations_.size(); }
    const Conformation& conformation(std::size_t i) const { return conformations_.at(i); }

    /**
     * @return index of the added conformation
     * @throw ICCore::Error 5030201 when the atom count differs from the topology
     */
    std::size_t addConformation(Conformation conformation);

private:
    std::shared_ptr<const Topology> topology_;
    EntityRole                      role_;
    std::vector<Conformation>       conformations_;
};

/** @brief Address of one conformation in an EntityRegistry */
struct ConformationRef
{
    std::size_t entity       = 0;
    std::size_t conformation = 0;

    friend bool operator==(const ConformationRef&, const ConformationRef&) = default;
};

/**
 * @brief All entities of a run, deduplicated by strict topology identity.
 *
 * A record whose topology is identical to an entity of the same role (see
 * Topology::sameIdentity) becomes one more conformation of that entity,
 * whatever file it comes from. Entities are numbered in order of first
 * appearance. References returned by entity() are valid until the next add().
 */
class EntityRegistry
{
public:
    ConformationRef add(std::shared_ptr<const Topology> topology,
                        Conformation conformation,
                        EntityRole role);

    /** @brief Entity with an identical topology and the same role, if any */
    std::optional<std::size_t> find(const Topology& topology, EntityRole role) const;

    std::size_t   numEntities() const { return entities_.size(); }
    const Entity& entity(std::size_t i) const { return entities_.at(i); }

    const Conformation& conformation(const ConformationRef& ref) const
    {
        return entity(ref.entity).conformation(ref.conformation);
    }

    /** @brief Total number of conformations over all entities */
    std::size_t numConformations() const;

private:
    std::vector<Entity>                                  entities_;
    std::unordered_multimap<std::uint64_t, std::size_t>  byIdentity_;
};

}

#endif // ICCORE_ENTITY_H
