#include "headers/ICPharm/rules.h"

#include "headers/ICCore/site_geometry.h"

namespace ICPharm
{

using ICCore::Feature;

void AtomRule::define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    for (const AtomIndex a : candidates(input.sites))
    {
        if (!input.inRegion(a) || !accepts(input, a)) continue;
        out.add(type(), topology.atomResidue(a), a, {&a, 1}, directionAtoms(input, a));
    }
}

std::span<const AtomIndex> HydrogenDonorRule::directionAtoms(const PerceptionInput& input, AtomIndex atom) const
{
    return input.sites.hydrogens(atom);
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

void MetalAcceptor::define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a)
    {
        if (!input.inRegion(a)) continue;
        const std::uint8_t z = topology.atomicNumber(a);
        const bool anion = (z == 7 || z == 8 || z == 16) && topology.perceivedCharge(a) < 0;
        if (!input.sites.features(a).has(Feature::ACCEPTOR) && !anion) continue;
        out.add(type(), topology.atomResidue(a), a, {&a, 1});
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
    input.environment->neighbours(input.conformation->position(atom), radius_, neighbours);
    std::size_t hydrophobic = 0;
    for (const AtomIndex n : neighbours)
        if (input.sites.features(n).has(Feature::HYDROPHOBIC)) ++hydrophobic;
    return !neighbours.empty()
        && 100.0 * static_cast<double>(hydrophobic) / static_cast<double>(neighbours.size()) > minPercent_;
}

void AromaticRing::define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    const auto groups = input.sites.aromaticRings();

    std::vector<AtomIndex> dirAtoms;
    for (std::size_t r = 0; r < groups.size(); ++r)
    {
        const auto atoms = topology.groupAtoms(groups[r]);
        bool inRegion = false;
        for (const AtomIndex a : atoms) inRegion = inRegion || input.inRegion(a);
        if (!inRegion || atoms.empty()) continue;

        dirAtoms.assign(1, ICCore::NO_INDEX);
        dirAtoms.insert(dirAtoms.end(), atoms.begin(), atoms.end());
        out.add(type(), topology.atomResidue(atoms[0]), ICCore::NO_INDEX, atoms, dirAtoms, static_cast<std::uint32_t>(r));
    }
}

void AromaticRing::locate(const PharmacophoreModel& model, PharmacophoreIndex first, PharmacophoreIndex last,
                          const ICCore::Conformation& conformation, PharmacophoreSet::Writer& out) const
{
    const ICCore::RingGeometry rings(model.sites(), conformation);
    for (PharmacophoreIndex p = first; p < last; ++p)
    {
        const std::size_t r = model.source(p);
        out.setPoint(p, rings.centroid(r));
        out.setDirectionEnd(p, 0, rings.normalPoint(r));
        for (std::size_t k = 0; k + 1 < model.numDirections(p); ++k) out.setDirectionEnd(p, k + 1, rings.atomNormalPoint(r, k));
    }
}

void HalogenDonor::define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a)
    {
        const std::uint8_t z = topology.atomicNumber(a);
        if ((z != 17 && z != 35 && z != 53) || !input.inRegion(a) || topology.formalCharge(a) != 0) continue;
        const auto neighbours = topology.neighbours(a);
        if (neighbours.size() != 1 || topology.atomicNumber(neighbours[0]) == 1) continue;
        out.add(type(), topology.atomResidue(a), a, {&a, 1}, neighbours);
    }
}

void HalogenAcceptor::define(const PerceptionInput& input, PharmacophoreModel::Builder& out) const
{
    const ICCore::Topology& topology = input.topology();
    std::vector<AtomIndex> heavy;
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a)
    {
        if (!input.inRegion(a)) continue;
        const auto neighbours = topology.neighbours(a);
        const bool sulfur = topology.atomicNumber(a) == 16 && neighbours.size() <= 2
                         && topology.formalCharge(a) <= 0 && topology.perceivedCharge(a) <= 0;
        if (!input.sites.features(a).has(Feature::ACCEPTOR) && !sulfur) continue;

        heavy.clear();
        for (const AtomIndex n : neighbours)
            if (topology.atomicNumber(n) != 1) heavy.push_back(n);
        out.add(type(), topology.atomResidue(a), a, {&a, 1}, heavy);
    }
}

}
