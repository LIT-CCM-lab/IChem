#include <algorithm>
#include <cmath>

#include "rule_helpers.h"

namespace ICInteract
{

void StackingRule::detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const
{
    const ICPharm::PharmacophoreSet& pa = a.pharmacophores();
    const ICPharm::PharmacophoreSet& pb = b.pharmacophores();
    const DistanceWindow& window = params_.distance;

    std::vector<Contact> contacts;
    findContacts(a, PharmacophoreType::AROMATIC_RING, b, PharmacophoreType::AROMATIC_RING, window.max, contacts);
    for (const Contact& c : contacts)
    {
        if (c.distance < window.min) continue;
        const Vec3 centreA = pa.point(c.a);
        const Vec3 centreB = pb.point(c.b);
        const double centreDist = distanceBetween(centreA, centreB);
        if (centreDist > window.max) continue;

        // Ring carbon pairs: direction 1 + k of a ring is the normal at member k
        const auto membersA = pa.members(c.a);
        const auto membersB = pb.members(c.b);
        bool   face = false;
        int    edge = 0;
        double faceAngle = 0.0;
        double edgeAngle = 0.0;

        for (std::size_t i = 0; i < membersB.size(); ++i)
        {
            if (b.topology().atomicNumber(membersB[i]) != 6) continue;
            const Vec3 atomB   = b.conformation().position(membersB[i]);
            const Vec3 normalB = pb.directionEnd(c.b, i + 1);

            for (std::size_t j = 0; j < membersA.size(); ++j)
            {
                if (a.topology().atomicNumber(membersA[j]) != 6) continue;
                const Vec3 atomA = a.conformation().position(membersA[j]);
                const double d = distanceBetween(atomB, atomA);
                if (!(d < window.max && d > window.min)) continue;

                const Vec3 normalA = pa.directionEnd(c.a, j + 1);
                const double cosine = (atomB.x - normalB.x) * (atomA.x - normalA.x) +
                                      (atomB.y - normalB.y) * (atomA.y - normalA.y) +
                                      (atomB.z - normalB.z) * (atomA.z - normalA.z);
                const double angle = std::acos(std::clamp(cosine, -1.0, 1.0));

                if (stackingWindow(angle, params_.faceAngle, params_.faceTolerance))
                {
                    face = true;
                    faceAngle = angle;
                }
                if (stackingWindow(angle, params_.edgeAngle, params_.edgeTolerance))
                {
                    ++edge;
                    edgeAngle = angle;
                }
            }
        }

        // Classified whatever the requested kinds: Face/Face first
        InteractionKind kind;
        double angle;
        if (face)
        {
            kind  = InteractionKind::STACK_FACE_FACE;
            angle = faceAngle;
        }
        else if (edge > 5)
        {
            kind  = InteractionKind::STACK_EDGE_FACE;
            angle = edgeAngle;
        }
        else continue;

        Interaction it = makeInteraction(kind, Side::NONE, a, c.a, b, c.b, centreDist);
        it.angle = angle;
        out.add(rowKey(0, a, c.a, b, c.b), it);
    }
}

}
