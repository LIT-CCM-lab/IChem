#include "headers/ICPharm/perception.h"

#include <algorithm>
#include <array>

#include "headers/ICCore/error.h"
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

void PharmacophoreRule::locate(const PharmacophoreModel& model, PharmacophoreIndex first, PharmacophoreIndex last,
                               const ICCore::Conformation& conformation, PharmacophoreSet::Writer& out) const
{
    for (PharmacophoreIndex p = first; p < last; ++p)
    {
        out.setPoint(p, conformation.position(model.anchor(p)));
        for (std::size_t k = 0; k < model.numDirections(p); ++k)
            out.setDirectionEnd(p, k, conformation.position(model.directionAtom(p, k)));
    }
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

PerceptionRules& PerceptionRules::add(std::shared_ptr<const PharmacophoreRule> rule)
{
    rules_.push_back(std::move(rule));
    return *this;
}

bool PerceptionRules::dependsOnCoordinates() const
{
    return std::any_of(rules_.begin(), rules_.end(), [](const auto& rule) { return rule->needsEnvironment(); });
}

std::shared_ptr<const PharmacophoreModel> PerceptionRules::model(const ICCore::SiteIndex& sites,
                                                                 std::span<const std::uint8_t> region,
                                                                 const ICCore::Conformation* conformation) const
{
    std::unique_ptr<Environment> environment;
    if (dependsOnCoordinates())
    {
        if (conformation == nullptr)
            throw ICCore::Error(5070101, "ICPharm::PerceptionRules::model",
                                "The pharmacophore definitions look at the coordinates: a conformation is needed");
        environment = std::make_unique<Environment>(sites, *conformation);
    }

    const PerceptionInput input{sites, region, conformation, environment.get()};
    PharmacophoreModel::Builder builder(sites);
    for (const auto& rule : rules_)
    {
        builder.startRule(rule);
        rule->define(input, builder);
    }
    return std::make_shared<const PharmacophoreModel>(std::move(builder).build());
}

PharmacophoreSet PerceptionRules::perceive(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                                           std::span<const std::uint8_t> region) const
{
    return PharmacophoreSet(model(sites, region, &conformation), conformation);
}

}
