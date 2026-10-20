#include "rule_helpers.h"

namespace ICInteract
{

namespace
{

/** @brief Angle R-X...target at halogen x, R being its direction 0 (the bonded atom) */
double donorAngle(const ICPharm::PharmacophoreSet& halogens, PharmacophoreIndex x, const Vec3& target)
{
    return angleAt(halogens.point(x), halogens.directionEnd(x, 0), target);
}

}

void HalogenBondRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    std::vector<Contact> contacts;
    for (const Side halogenSide : {Side::A, Side::B})
    {
        if (halogenSide == Side::A)
            findContacts(a, PharmacophoreType::HALOGEN_DONOR, b, PharmacophoreType::HALOGEN_ACCEPTOR,
                         params_.distance.max, contacts);
        else
            findContacts(a, PharmacophoreType::HALOGEN_ACCEPTOR, b, PharmacophoreType::HALOGEN_DONOR,
                         params_.distance.max, contacts);

        const ICPharm::PharmacophoreSet& halogens  = (halogenSide == Side::A ? a : b).pharmacophores();
        const ICPharm::PharmacophoreSet& acceptors = (halogenSide == Side::A ? b : a).pharmacophores();

        for (const Contact& c : contacts)
        {
            if (c.distance < params_.distance.min || c.distance > params_.distance.max) continue;

            const PharmacophoreIndex halogen  = halogenSide == Side::A ? c.a : c.b;
            const PharmacophoreIndex acceptor = halogenSide == Side::A ? c.b : c.a;
            const Vec3 pointX = halogens.point(halogen);
            const Vec3 pointA = acceptors.point(acceptor);

            const double angle = donorAngle(halogens, halogen, pointA);
            if (!inWindow(angle, params_.donorAngle, params_.donorTolerance)) continue;

            // Angle X...A-Y for every heavy-atom neighbour Y of the acceptor
            bool accepted = true;
            for (std::size_t k = 0; k < acceptors.numDirections(acceptor) && accepted; ++k)
                accepted = inWindow(angleAt(pointA, pointX, acceptors.directionEnd(acceptor, k)),
                                    params_.acceptorAngle, params_.acceptorTolerance);
            if (!accepted) continue;

            Interaction it = makeInteraction(InteractionKind::HALOGEN_BOND, halogenSide, a, c.a, b, c.b, c.distance);
            it.angle = angle;
            out.add(rowKey(halogenSide == Side::A ? 0 : 1, a, c.a, b, c.b), it);
        }
    }
}

void HalogenPiRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    std::vector<Contact> contacts;
    for (const Side halogenSide : {Side::A, Side::B})
    {
        if (halogenSide == Side::A)
            findContacts(a, PharmacophoreType::HALOGEN_DONOR, b, PharmacophoreType::AROMATIC_RING,
                         params_.piDistance.max, contacts);
        else
            findContacts(a, PharmacophoreType::AROMATIC_RING, b, PharmacophoreType::HALOGEN_DONOR,
                         params_.piDistance.max, contacts);

        const ICPharm::PharmacophoreSet& halogens = (halogenSide == Side::A ? a : b).pharmacophores();
        const ICPharm::PharmacophoreSet& rings    = (halogenSide == Side::A ? b : a).pharmacophores();

        for (const Contact& c : contacts)
        {
            if (c.distance < params_.piDistance.min || c.distance > params_.piDistance.max) continue;

            const PharmacophoreIndex halogen = halogenSide == Side::A ? c.a : c.b;
            const PharmacophoreIndex ring    = halogenSide == Side::A ? c.b : c.a;
            const double angle = donorAngle(halogens, halogen, rings.point(ring));
            if (!inWindow(angle, params_.donorAngle, params_.donorTolerance)) continue;

            Interaction it = makeInteraction(InteractionKind::HALOGEN_PI, halogenSide, a, c.a, b, c.b, c.distance);
            it.angle = angle;
            out.add(rowKey(halogenSide == Side::A ? 0 : 1, a, c.a, b, c.b), it);
        }
    }
}

}
