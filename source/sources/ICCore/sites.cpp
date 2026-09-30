#include "headers/ICCore/sites.h"

#include <bit>

namespace ICCore
{

namespace
{

constexpr std::size_t NUM_FEATURES = 12;

std::size_t featureSlot(Feature feature)
{
    return static_cast<std::size_t>(std::countr_zero(static_cast<std::uint32_t>(feature)));
}

}

SiteIndex::SiteIndex(const Topology& topology)
    : topology_(&topology), features_(topology.numAtoms()), byFeature_(NUM_FEATURES)
{
    const std::size_t nAtoms = topology.numAtoms();

    std::vector<std::uint32_t> offsets(nAtoms + 1, 0);
    std::vector<std::uint32_t> hydrogens;

    for (AtomIndex a = 0; a < nAtoms; ++a)
    {
        const AtomFlags flags = topology.atomFlags(a);
        const std::uint8_t element = topology.atomicNumber(a);

        Features f;
        f.set(Feature::DONOR,         flags.has(AtomFlag::DONOR));
        f.set(Feature::ACCEPTOR,      flags.has(AtomFlag::ACCEPTOR));
        f.set(Feature::WEAK_DONOR,    flags.has(AtomFlag::WEAK_DONOR));
        f.set(Feature::WEAK_ACCEPTOR, flags.has(AtomFlag::WEAK_ACCEPTOR));
        f.set(Feature::CATION,        flags.has(AtomFlag::CATION));
        f.set(Feature::ANION,         flags.has(AtomFlag::ANION));
        f.set(Feature::HYDROPHOBIC,   flags.has(AtomFlag::HYDROPHOBIC));
        f.set(Feature::METAL,         flags.has(AtomFlag::METAL));
        f.set(Feature::AROMATIC,      flags.has(AtomFlag::AROMATIC));
        f.set(Feature::HYDROGEN,      element == 1);
        f.set(Feature::CARBON,        element == 6);

        for (const AtomIndex n : topology.neighbours(a))
        {
            if (element == 7 && topology.atomicNumber(n) == 16) f.set(Feature::SULFONAMIDE_N);
            if (topology.atomicNumber(n) == 1) hydrogens.push_back(n);
        }
        offsets[a + 1] = static_cast<std::uint32_t>(hydrogens.size());

        features_[a] = f;
        for (std::size_t slot = 0; slot < NUM_FEATURES; ++slot)
            if ((f.bits() >> slot) & 1u) byFeature_[slot].push_back(a);
    }
    hydrogens_ = IndexTable::fromParts(std::move(offsets), std::move(hydrogens));

    for (GroupIndex g = 0; g < topology.numGroups(); ++g)
    {
        const AtomGroup& group = topology.group(g);
        if (group.kind == GroupKind::RING && group.flags.has(GroupFlag::AROMATIC))
            aromaticRings_.push_back(g);
    }
}

std::span<const AtomIndex> SiteIndex::atoms(Feature feature) const
{
    return byFeature_[featureSlot(feature)];
}

}
