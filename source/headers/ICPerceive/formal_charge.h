#ifndef ICPERCEIVE_FORMAL_CHARGE_H
#define ICPERCEIVE_FORMAL_CHARGE_H

#include "headers/ICCore/perception.h"

/**
 * @file formal_charge.h
 * @brief Formal charges from the explicit valence (Topology::perceivedCharge).
 *
 * Hydrogens must be explicit: molecules without any hydrogen get no charge.
 * The valence is the sum of the bond orders (single and amide 1, double 2,
 * triple 3); atoms without bond, or with an aromatic, dummy or unknown bond,
 * get no charge.
 *  - nitrogen: valence - 3 (ammonium +1, deprotonated amide / sulfonamide -1);
 *  - oxygen: valence - 2 (alkoxide, phenolate -1);
 *  - sulfur of valence 2 or less: valence - 2 (thiolate -1).
 */
namespace ICPerceive
{

class FormalChargePerceiver final : public ICCore::Perceiver
{
public:
    std::string              name()   const override { return "Formal charges from explicit valence"; }
    ICCore::AnnotationSource source() const override { return ICCore::AnnotationSource::CONNECTIVITY; }

    void perceive(const ICCore::Conformation* reference, const ICCore::PerceptionOptions& options,
                  ICCore::AnnotationWriter& out) const override;

    /** @brief The topology alone */
    bool readsConformation(const ICCore::PerceptionOptions&) const override { return false; }
};

}

#endif // ICPERCEIVE_FORMAL_CHARGE_H
