#include "headers/ICPharm/perception.h"

#include <algorithm>
#include <array>

#include "headers/ICCore/neighbor_search.h"
#include "headers/ICPharm/rules.h"

using ICCore::NeighborSearch;

namespace ICPharm
{

Environment::Environment(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation)
    : search_(std::make_unique<NeighborSearch>())
{
    std::vector<std::array<double, 3>> points;
    for (AtomIndex a = 0; a < sites.topology().numAtoms(); ++a)
    {
        if (sites.features(a).has(ICCore::Feature::HYDROGEN)) continue;
        atoms_.push_back(a);
        const Vec3 p = conformation.position(a);
        points.push_back({p.x, p.y, p.z});
    }
    search_->build(points);
}

Environment::~Environment() = default;

void Environment::neighbours(const Vec3& point, double radius, std::vector<AtomIndex>& atoms) const
{
    atoms.clear();
    for (const NeighborSearch::Contact& hit : search_->query({{point.x, point.y, point.z}}, radius))
        atoms.push_back(atoms_[static_cast<std::size_t>(hit.protein_idx)]);
}

PerceptionRules PerceptionRules::defaults(const PerceptionOptions& options)
{
    PerceptionRules rules;
    rules.add(std::make_unique<HBDonor>())
         .add(std::make_unique<HBAcceptor>())
         .add(std::make_unique<WeakHBDonor>())
         .add(std::make_unique<WeakHBAcceptor>())
         .add(std::make_unique<Cation>())
         .add(std::make_unique<Anion>())
         .add(std::make_unique<Metal>())
         .add(std::make_unique<MetalAcceptor>());
    if (options.hydrophobicEnvironment)
        rules.add(std::make_unique<HydrophobicAtom>(options.environmentRadius, options.minHydrophobicPercent));
    else
        rules.add(std::make_unique<HydrophobicAtom>());
    rules.add(std::make_unique<AromaticRing>());
    return rules;
}

PerceptionRules& PerceptionRules::add(std::unique_ptr<PharmacophoreRule> rule)
{
    rules_.push_back(std::move(rule));
    return *this;
}

PharmacophoreSet PerceptionRules::perceive(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                                           std::span<const std::uint8_t> region) const
{
    std::unique_ptr<Environment> environment;
    if (std::any_of(rules_.begin(), rules_.end(), [](const auto& rule) { return rule->needsEnvironment(); }))
        environment = std::make_unique<Environment>(sites, conformation);

    const PerceptionInput input{sites, conformation, region, environment.get()};
    PharmacophoreSet::Builder builder(sites.topology().numAtoms());
    for (const auto& rule : rules_) rule->perceive(input, builder);
    return std::move(builder).build();
}

}
