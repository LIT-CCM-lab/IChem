#include "headers/ICPharm/pharmacophore.h"

namespace ICPharm
{

std::string_view typeName(PharmacophoreType type)
{
    switch (type)
    {
    case PharmacophoreType::HB_DONOR:         return "HBDonor";
    case PharmacophoreType::HB_ACCEPTOR:      return "HBAcceptor";
    case PharmacophoreType::WEAK_HB_DONOR:    return "WeakHBDonor";
    case PharmacophoreType::WEAK_HB_ACCEPTOR: return "WeakHBAcceptor";
    case PharmacophoreType::CATION:           return "Cation";
    case PharmacophoreType::ANION:            return "Anion";
    case PharmacophoreType::METAL:            return "Metal";
    case PharmacophoreType::METAL_ACCEPTOR:   return "MetalAcceptor";
    case PharmacophoreType::HYDROPHOBIC:      return "Hydrophobic";
    case PharmacophoreType::AROMATIC_RING:    return "AromaticRing";
    }
    return "Unknown";
}

PharmacophoreIndex PharmacophoreSet::Builder::add(PharmacophoreType type, ResidueIndex residue, const Vec3& point,
                                                  AtomIndex anchor, std::span<const AtomIndex> members,
                                                  std::span<const Direction> directions)
{
    PharmacophoreSet& s = set_;
    const auto index = static_cast<PharmacophoreIndex>(s.type_.size());

    s.type_.push_back(type);
    s.residue_.push_back(residue);
    s.x_.push_back(point.x);
    s.y_.push_back(point.y);
    s.z_.push_back(point.z);
    s.anchor_.push_back(anchor);
    s.orderKey_.push_back(anchor != ICCore::NO_INDEX ? anchor
                                                     : static_cast<std::uint32_t>(numAtoms_) + numUnanchored_++);
    s.members_.appendRow(members);
    for (const Direction& d : directions)
    {
        s.dx_.push_back(d.end.x);
        s.dy_.push_back(d.end.y);
        s.dz_.push_back(d.end.z);
        s.dirAtom_.push_back(d.atom);
    }
    s.dirOffsets_.push_back(static_cast<std::uint32_t>(s.dirAtom_.size()));
    s.byType_[static_cast<std::size_t>(type)].push_back(index);
    return index;
}

PharmacophoreSet PharmacophoreSet::Builder::build() &&
{
    return std::move(set_);
}

}
