#include "headers/ICInteract/pipeline.h"

#include <algorithm>

namespace ICInteract
{

namespace
{

// Largest distance between a ring centroid and its atoms considered for the interface
constexpr double MAX_RING_RADIUS = 1.5;

}

DetectionPipeline::DetectionPipeline(const DetectionSettings& settings) : settings_(settings)
{
    const DetectionParameters& p = settings.params;

    // Rules in kind order, only those reporting a requested kind
    std::vector<std::unique_ptr<InteractionRule>> all;
    all.push_back(std::make_unique<HydrophobicRule>(p.hydrophobic));
    all.push_back(std::make_unique<StackingRule>(p.stacking));
    all.push_back(std::make_unique<HBondRule>(p.hbond, false));
    all.push_back(std::make_unique<HBondRule>(p.weakHBond, true));
    all.push_back(std::make_unique<IonicRule>(p.ionic));
    all.push_back(std::make_unique<PiCationRule>(p.piCation));
    all.push_back(std::make_unique<MetalRule>(p.metal));
    all.push_back(std::make_unique<HalogenBondRule>(p.halogenBond));
    all.push_back(std::make_unique<HalogenPiRule>(p.halogenBond));
    for (auto& rule : all)
    {
        const std::vector<InteractionKind> kinds = rule->kinds();
        if (std::any_of(kinds.begin(), kinds.end(), [&](InteractionKind k) { return settings.detects(k); }))
            rules_.push_back(std::move(rule));
    }

    if (settings.legacyHydrophobicSelection) filters_.push_back(std::make_unique<LegacyHydrophobicSelection>());
    if (settings.stackMerge != StackMerge::NONE) filters_.push_back(std::make_unique<StackingMerge>(settings.stackMerge));
    if (settings.clusterHydrophobic)         filters_.push_back(std::make_unique<HydrophobicClustering>());

    for (const auto& rule : rules_)     needs_.add(rule->needs());
    for (const auto& filter : filters_) needs_.add(filter->needs());
}

DetectionPipeline::~DetectionPipeline() = default;

double DetectionPipeline::interfaceCutoff() const
{
    double cutoff = 0.0;
    for (const auto& rule : rules_) cutoff = std::max(cutoff, rule->cutoff());
    return cutoff + 2 * MAX_RING_RADIUS;
}

InteractionTable DetectionPipeline::detect(const PartnerFrame& a, const PartnerFrame& b) const
{
    InteractionTable table;
    RuleOutput output;
    for (const auto& rule : rules_)
    {
        rule->detect(a, b, output);
        output.appendTo(table, settings_);
    }
    for (const auto& filter : filters_) table = filter->apply(table, a, b);
    return table;
}

}
