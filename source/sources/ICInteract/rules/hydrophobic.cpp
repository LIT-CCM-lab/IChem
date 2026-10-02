#include "rule_helpers.h"

namespace ICInteract
{

void HydrophobicRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    std::vector<Contact> contacts;
    findContacts(a, PharmacophoreType::HYDROPHOBIC, b, PharmacophoreType::HYDROPHOBIC, distance_.max, contacts);
    for (const Contact& c : contacts)
    {
        if (c.distance < distance_.min || c.distance > distance_.max) continue;
        out.add(rowKey(0, a, c.a, b, c.b),
                makeInteraction(InteractionKind::HYDROPHOBIC, Side::NONE, a, c.a, b, c.b, c.distance));
    }
}

}
