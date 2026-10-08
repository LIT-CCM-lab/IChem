#include "headers/ICPharm/rules.h"

#include "headers/ICCore/site_geometry.h"

namespace ICPharm
{

using ICCore::Feature;

void AtomRule::perceive(const PerceptionInput& input, PharmacophoreSet::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    std::vector<Direction> dirs;
    for (const AtomIndex a : candidates(input.sites))
    {
        if (!input.inRegion(a) || !accepts(input, a)) continue;
        dirs.clear();
        directions(input, a, dirs);
        out.add(type(), topology.atomResidue(a), input.conformation.position(a), a, {&a, 1}, dirs);
    }
}

void HydrogenDonorRule::directions(const PerceptionInput& input, AtomIndex atom, std::vector<Direction>& out) const
{
    for (const AtomIndex h : input.sites.hydrogens(atom))
        out.push_back({input.conformation.position(h), h});
}

std::span<const AtomIndex> HBDonor::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::DONOR);
}

std::span<const AtomIndex> WeakHBDonor::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::WEAK_DONOR);
}

std::span<const AtomIndex> HBAcceptor::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::ACCEPTOR);
}

std::span<const AtomIndex> WeakHBAcceptor::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::WEAK_ACCEPTOR);
}

std::span<const AtomIndex> Cation::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::CATION);
}

bool Cation::accepts(const PerceptionInput& input, AtomIndex atom) const
{
    return !input.sites.features(atom).has(Feature::METAL);
}

std::span<const AtomIndex> Anion::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::ANION);
}

std::span<const AtomIndex> Metal::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::METAL);
}

std::span<const AtomIndex> MetalAcceptor::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::ACCEPTOR);
}

void MetalAcceptor::perceive(const PerceptionInput& input, PharmacophoreSet::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a)
    {
        if (!input.inRegion(a)) continue;
        const std::uint8_t z = topology.atomicNumber(a);
        const bool anion = (z == 7 || z == 8 || z == 16) && topology.perceivedCharge(a) < 0;
        if (!input.sites.features(a).has(Feature::ACCEPTOR) && !anion) continue;
        out.add(type(), topology.atomResidue(a), input.conformation.position(a), a, {&a, 1});
    }
}

std::span<const AtomIndex> HydrophobicAtom::candidates(const ICCore::SiteIndex& sites) const
{
    return sites.atoms(Feature::HYDROPHOBIC);
}

bool HydrophobicAtom::accepts(const PerceptionInput& input, AtomIndex atom) const
{
    if (!environment_) return true;

    std::vector<AtomIndex> neighbours;
    input.environment->neighbours(input.conformation.position(atom), radius_, neighbours);
    std::size_t hydrophobic = 0;
    for (const AtomIndex n : neighbours)
        if (input.sites.features(n).has(Feature::HYDROPHOBIC)) ++hydrophobic;
    return !neighbours.empty()
        && 100.0 * static_cast<double>(hydrophobic) / static_cast<double>(neighbours.size()) > minPercent_;
}

void AromaticRing::perceive(const PerceptionInput& input, PharmacophoreSet::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    const ICCore::RingGeometry rings(input.sites, input.conformation);
    const auto groups = input.sites.aromaticRings();

    std::vector<Direction> dirs;
    for (std::size_t r = 0; r < groups.size(); ++r)
    {
        const auto atoms = topology.groupAtoms(groups[r]);
        bool inRegion = false;
        for (const AtomIndex a : atoms) inRegion = inRegion || input.inRegion(a);
        if (!inRegion || atoms.empty()) continue;

        dirs.clear();
        dirs.push_back({rings.normalPoint(r), ICCore::NO_INDEX});
        for (std::size_t k = 0; k < atoms.size(); ++k) dirs.push_back({rings.atomNormalPoint(r, k), atoms[k]});
        out.add(type(), topology.atomResidue(atoms[0]), rings.centroid(r), ICCore::NO_INDEX, atoms, dirs);
    }
}

}
