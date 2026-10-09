#ifndef ICINTERACT_PIPELINE_H
#define ICINTERACT_PIPELINE_H

#include <memory>
#include <vector>

#include "headers/ICInteract/filters.h"
#include "headers/ICInteract/partner_frame.h"
#include "headers/ICInteract/rules.h"
#include "headers/ICInteract/settings.h"
#include "headers/ICInteract/table.h"

/**
 * @file pipeline.h
 * @brief Interaction detection between two partner conformations:
 *
 *   PartnerFrame A, PartnerFrame B (pharmacophores perceived per conformation)
 *     -> interaction rules (both directions), rows grouped by rule
 *     -> filters chosen in the settings (none by default)
 *
 * A pipeline is immutable and shared by the threads of a run.
 */
namespace ICInteract
{

class DetectionPipeline
{
public:
    explicit DetectionPipeline(const DetectionSettings& settings);
    ~DetectionPipeline();

    const DetectionSettings& settings() const { return settings_; }

    /**
     * @brief Cutoff for selectInterface: frames restricted to the interface
     * give the same interactions (largest rule cutoff, plus two ring radii)
     */
    double interfaceCutoff() const;

    /** @brief Pharmacophore types whose coordinates the rules and filters read (frames given to detect()) */
    const ICPharm::PharmacophoreNeeds& needs() const { return needs_; }

    InteractionTable detect(const PartnerFrame& a, const PartnerFrame& b) const;

private:
    DetectionSettings                               settings_;
    std::vector<std::unique_ptr<InteractionRule>>   rules_;
    std::vector<std::unique_ptr<InteractionFilter>> filters_;
    ICPharm::PharmacophoreNeeds                     needs_;
};

}

#endif // ICINTERACT_PIPELINE_H
