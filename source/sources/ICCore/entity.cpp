#include "headers/ICCore/sources.h"

#include "headers/ICMole/moleexcept.h"

using ICMole::MoleExcept;

namespace ICCore
{

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// ENTITY //////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

Entity::Entity(std::shared_ptr<const Topology> topology, EntityRole role)
    : topology_(std::move(topology)), role_(role)
{
    if (!topology_)
        throw MoleExcept(5030101, "ICCore::Entity", "No topology given");
}

std::size_t Entity::addConformation(Conformation conformation)
{
    if (conformation.numAtoms() != topology_->numAtoms())
        throw MoleExcept(5030201, "ICCore::Entity::addConformation",
                         "Conformation of " + std::to_string(conformation.numAtoms())
                         + " atoms for a topology of " + std::to_string(topology_->numAtoms()));

    conformations_.push_back(std::move(conformation));
    return conformations_.size() - 1;
}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////// ENTITY REGISTRY /////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

std::optional<std::size_t> EntityRegistry::find(const Topology& topology, EntityRole role) const
{
    const auto [first, last] = byIdentity_.equal_range(topology.identityHash());
    std::optional<std::size_t> found;
    for (auto it = first; it != last; ++it)
    {
        // equal_range order is unspecified: keep the first entity created
        const Entity& candidate = entities_[it->second];
        if (candidate.role() == role
                && candidate.topology().sameIdentity(topology)
                && (!found || it->second < *found))
            found = it->second;
    }
    return found;
}

ConformationRef EntityRegistry::add(std::shared_ptr<const Topology> topology,
                                    Conformation conformation,
                                    EntityRole role)
{
    if (!topology)
        throw MoleExcept(5030301, "ICCore::EntityRegistry::add", "No topology given");
    // Checked before creating an entity, so that a failure leaves no empty entity
    if (conformation.numAtoms() != topology->numAtoms())
        throw MoleExcept(5030302, "ICCore::EntityRegistry::add",
                         "Conformation of " + std::to_string(conformation.numAtoms())
                         + " atoms for a topology of " + std::to_string(topology->numAtoms()));

    std::optional<std::size_t> entity = find(*topology, role);
    if (!entity)
    {
        const std::uint64_t hash = topology->identityHash();
        entities_.emplace_back(std::move(topology), role);
        entity = entities_.size() - 1;
        byIdentity_.emplace(hash, *entity);
    }

    const std::size_t index = entities_[*entity].addConformation(std::move(conformation));
    return {*entity, index};
}

std::size_t EntityRegistry::numConformations() const
{
    std::size_t n = 0;
    for (const Entity& entity : entities_) n += entity.numConformations();
    return n;
}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// SOURCES /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

std::vector<ConformationRef> loadRecords(RecordSource& source,
                                         EntityRegistry& registry,
                                         EntityRole role)
{
    std::vector<ConformationRef> refs;
    Record record;
    while (source.next(record))
    {
        refs.push_back(registry.add(std::move(record.topology), std::move(record.conformation), role));
        record = Record{};
    }
    return refs;
}

}
