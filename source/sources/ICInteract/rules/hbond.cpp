#include "rule_helpers.h"

namespace ICInteract
{

namespace
{

struct Pairing
{
    PharmacophoreType donor;
    PharmacophoreType acceptor;
};

constexpr Pairing STRONG[] = {
    {PharmacophoreType::HB_DONOR, PharmacophoreType::HB_ACCEPTOR},
};

// Every donor x acceptor pairing with a weak partner
constexpr Pairing WEAK[] = {
    {PharmacophoreType::HB_DONOR,      PharmacophoreType::WEAK_HB_ACCEPTOR},
    {PharmacophoreType::WEAK_HB_DONOR, PharmacophoreType::HB_ACCEPTOR},
    {PharmacophoreType::WEAK_HB_DONOR, PharmacophoreType::WEAK_HB_ACCEPTOR},
};

}

ICPharm::PharmacophoreNeeds HBondRule::needs() const
{
    ICPharm::PharmacophoreNeeds needs;
    for (const Pairing& pairing : weak_ ? std::span<const Pairing>(WEAK) : std::span<const Pairing>(STRONG))
        needs.add(pairing.donor).add(pairing.acceptor);
    return needs;
}

void HBondRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    const InteractionKind kind = weak_ ? InteractionKind::WEAK_HBOND : InteractionKind::HBOND;
    const std::span<const Pairing> pairings = weak_ ? std::span<const Pairing>(WEAK) : std::span<const Pairing>(STRONG);

    std::vector<Contact> contacts;
    for (const Side donorSide : {Side::A, Side::B})
    {
        const std::uint32_t rank = donorSide == Side::A ? 0 : 1;
        for (const Pairing& pairing : pairings)
        {
            if (donorSide == Side::A)
                findContacts(a, pairing.donor, b, pairing.acceptor, params_.distance.max, contacts);
            else
                findContacts(a, pairing.acceptor, b, pairing.donor, params_.distance.max, contacts);

            for (const Contact& c : contacts)
            {
                if (c.distance > params_.distance.max || c.distance < params_.distance.min) continue;

                const ICPharm::PharmacophoreSet& donorSet = (donorSide == Side::A ? a : b).pharmacophores();
                const PharmacophoreIndex donor = donorSide == Side::A ? c.a : c.b;
                const Vec3 pointA = a.pharmacophores().point(c.a);
                const Vec3 pointB = b.pharmacophores().point(c.b);

                // One interaction per hydrogen within the angle window
                for (std::size_t k = 0; k < donorSet.numDirections(donor); ++k)
                {
                    const double angle = angleAt(donorSet.directionEnd(donor, k), pointA, pointB);
                    if (!inWindow(angle, params_.angle, params_.angleTolerance)) continue;

                    Interaction it = makeInteraction(kind, donorSide, a, c.a, b, c.b, c.distance);
                    it.angle    = angle;
                    it.hydrogen = donorSet.directionAtom(donor, k);
                    out.add(rowKey(rank, a, c.a, b, c.b, static_cast<std::uint32_t>(k)), it);
                }
            }
        }
    }
}

}
