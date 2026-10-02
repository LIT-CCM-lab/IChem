#include "rule_helpers.h"

namespace ICInteract
{

void PiCationRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    std::vector<Contact> contacts;
    for (const Side ringSide : {Side::A, Side::B})
    {
        if (ringSide == Side::A)
            findContacts(a, PharmacophoreType::AROMATIC_RING, b, PharmacophoreType::CATION, params_.distance.max, contacts);
        else
            findContacts(a, PharmacophoreType::CATION, b, PharmacophoreType::AROMATIC_RING, params_.distance.max, contacts);

        const ICPharm::PharmacophoreSet& rings   = (ringSide == Side::A ? a : b).pharmacophores();
        const ICPharm::PharmacophoreSet& cations = (ringSide == Side::A ? b : a).pharmacophores();

        for (const Contact& c : contacts)
        {
            if (c.distance < params_.distance.min || c.distance > params_.distance.max) continue;

            // Angle at the centroid between the ring normal (direction 0) and the cation
            const PharmacophoreIndex ring   = ringSide == Side::A ? c.a : c.b;
            const PharmacophoreIndex cation = ringSide == Side::A ? c.b : c.a;
            const double angle = angleAt(rings.point(ring), rings.directionEnd(ring, 0), cations.point(cation));
            if (!normalAngleWithin(angle, params_.angle, params_.angleTolerance, true)) continue;

            Interaction it = makeInteraction(InteractionKind::PI_CATION, ringSide, a, c.a, b, c.b, c.distance);
            it.angle = angle;
            out.add(rowKey(ringSide == Side::A ? 0 : 1, a, c.a, b, c.b), it);
        }
    }
}

}
