#include "rule_helpers.h"

namespace ICInteract
{

void IonicRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    std::vector<Contact> contacts;
    for (const Side cationSide : {Side::A, Side::B})
    {
        if (cationSide == Side::A)
            findContacts(a, PharmacophoreType::CATION, b, PharmacophoreType::ANION, distance_.max, contacts);
        else
            findContacts(a, PharmacophoreType::ANION, b, PharmacophoreType::CATION, distance_.max, contacts);

        for (const Contact& c : contacts)
        {
            if (c.distance > distance_.max || c.distance < distance_.min) continue;
            out.add(rowKey(cationSide == Side::A ? 0 : 1, a, c.a, b, c.b),
                    makeInteraction(InteractionKind::IONIC, cationSide, a, c.a, b, c.b, c.distance));
        }
    }
}

}
