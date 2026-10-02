#ifndef ICINTERACT_RULE_HELPERS_H
#define ICINTERACT_RULE_HELPERS_H

#include "headers/ICInteract/geometry.h"
#include "headers/ICInteract/rules.h"

/** @file rule_helpers.h @brief Helpers shared by the interaction rules (private) */
namespace ICInteract
{

/** @brief Interaction between pharmacophore pa of A and pb of B, centred between their points */
inline Interaction makeInteraction(InteractionKind kind, Side role,
                                   const PartnerFrame& a, PharmacophoreIndex pa,
                                   const PartnerFrame& b, PharmacophoreIndex pb, double distance)
{
    Interaction it;
    it.kind     = kind;
    it.role     = role;
    it.a        = {SiteKind::PHARMACOPHORE, pa};
    it.b        = {SiteKind::PHARMACOPHORE, pb};
    it.anchorA  = pa;
    it.anchorB  = pb;
    it.distance = distance;
    it.center   = midpoint(b.pharmacophores().point(pb), a.pharmacophores().point(pa));
    return it;
}

/** @brief Row key: direction rank, then B and A pharmacophores in the legacy point order, then sub-index */
inline RuleOutput::Key rowKey(std::uint32_t rank, const PartnerFrame& a, PharmacophoreIndex pa,
                              const PartnerFrame& b, PharmacophoreIndex pb, std::uint32_t sub = 0)
{
    return {rank, b.pharmacophores().orderKey(pb), a.pharmacophores().orderKey(pa), sub};
}

}

#endif // ICINTERACT_RULE_HELPERS_H
