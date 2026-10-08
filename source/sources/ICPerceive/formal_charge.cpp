#include "headers/ICPerceive/formal_charge.h"

namespace ICPerceive
{

using ICCore::AtomIndex;
using ICCore::BondOrder;

void FormalChargePerceiver::perceive(const ICCore::Conformation*, const ICCore::PerceptionOptions&,
                                     ICCore::AnnotationWriter& out) const
{
    const ICCore::Topology& top = out.topology();

    for (std::size_t m = 0; m < top.numMolecules(); ++m)
    {
        const AtomIndex begin = top.moleculeBegin(m), end = top.moleculeEnd(m);
        bool hasHydrogens = false;
        for (AtomIndex a = begin; a < end && !hasHydrogens; ++a) hasHydrogens = top.atomicNumber(a) == 1;
        if (!hasHydrogens) continue;

        for (AtomIndex a = begin; a < end; ++a)
        {
            const std::uint8_t z = top.atomicNumber(a);
            if ((z != 7 && z != 8 && z != 16) || top.atomBonds(a).empty()) continue;

            int valence = 0;
            bool known = true;
            for (const ICCore::BondIndex b : top.atomBonds(a))
                switch (top.bond(b).order)
                {
                case BondOrder::SINGLE:
                case BondOrder::AMIDE:  valence += 1; break;
                case BondOrder::DOUBLE: valence += 2; break;
                case BondOrder::TRIPLE: valence += 3; break;
                default:                known = false; break;
                }
            if (!known) continue;

            int charge = 0;
            if (z == 7)                      charge = valence - 3;
            else if (z == 8)                 charge = valence - 2;
            else if (valence <= 2)           charge = valence - 2;
            if (charge != 0) out.setPerceivedCharge(a, static_cast<std::int8_t>(charge));
        }
    }
}

}
