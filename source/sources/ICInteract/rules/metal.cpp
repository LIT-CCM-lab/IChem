#include "rule_helpers.h"

namespace ICInteract
{

void MetalRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    std::vector<Contact> contacts;
    for (const Side metalSide : {Side::A, Side::B})
    {
        if (metalSide == Side::A)
            findContacts(a, PharmacophoreType::METAL, b, PharmacophoreType::METAL_ACCEPTOR, distance_.max, contacts);
        else
            findContacts(a, PharmacophoreType::METAL_ACCEPTOR, b, PharmacophoreType::METAL, distance_.max, contacts);

        for (const Contact& c : contacts)
        {
            if (c.distance > distance_.max || c.distance < distance_.min) continue;
            out.add(rowKey(metalSide == Side::A ? 0 : 1, a, c.a, b, c.b),
                    makeInteraction(InteractionKind::METAL, metalSide, a, c.a, b, c.b, c.distance));
        }
    }
}

}
