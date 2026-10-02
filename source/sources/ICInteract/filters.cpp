#include "headers/ICInteract/filters.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <tuple>
#include <unordered_map>

#include "headers/ICInteract/geometry.h"

namespace ICInteract
{

using ICCore::Feature;
using ICCore::ResidueIndex;
using ICPharm::PharmacophoreSet;

std::string legacyResidueIdentifier(const ICCore::Topology& topology, ResidueIndex residue)
{
    const ICCore::Residue& res = topology.residue(residue);
    std::ostringstream oss;
    oss.width(3); oss << res.name;
    oss.width(4); oss << res.number;
    oss << "-";
    oss.width(2); oss << topology.chainName(res.chain);
    return oss.str();
}



///////////////////////// LEGACY HYDROPHOBIC SELECTION /////////////////////////

InteractionTable LegacyHydrophobicSelection::apply(const InteractionTable& input, const PartnerFrame& a,
                                                   const PartnerFrame& b) const
{
    const PharmacophoreSet& pa = a.pharmacophores();
    const PharmacophoreSet& pb = b.pharmacophores();
    auto atomA = [&](std::size_t row) { return pa.anchor(input.get(row).a.index); };
    auto atomB = [&](std::size_t row) { return pb.anchor(input.get(row).b.index); };

    // Hydrophobic contacts, in (B atom, A atom) order, and by atom pair
    std::vector<std::size_t> contacts;
    std::unordered_map<std::uint64_t, std::size_t> byPair;
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (input.kind(i) != InteractionKind::HYDROPHOBIC) continue;
        contacts.push_back(i);
        byPair.emplace((static_cast<std::uint64_t>(atomA(i)) << 32) | atomB(i), i);
    }

    std::vector<std::size_t> selected;
    std::vector<std::uint8_t> used(input.size(), 0);

    // 1. Closest A atom of each A residue, for each B atom
    for (std::size_t first = 0; first < contacts.size();)
    {
        const AtomIndex atom = atomB(contacts[first]);
        std::size_t last = first;
        std::map<ResidueIndex, std::size_t> best;
        for (; last < contacts.size() && atomB(contacts[last]) == atom; ++last)
        {
            const std::size_t row = contacts[last];
            if (a.sites().features(atomA(row)).has(Feature::AROMATIC) && b.sites().features(atom).has(Feature::AROMATIC))
                continue;
            const auto [found, inserted] = best.emplace(a.topology().atomResidue(atomA(row)), row);
            if (!inserted && input.distance(row) < input.distance(found->second)) found->second = row;
        }

        const std::string identifier = legacyResidueIdentifier(b.topology(), b.topology().atomResidue(atom));
        for (const auto& [residue, row] : best)
        {
            if (legacyResidueIdentifier(a.topology(), residue) == identifier) continue;
            selected.push_back(row);
            used[row] = 1;
        }
        first = last;
    }

    // 2. Atom pairs of aromatic rings
    for (const PharmacophoreIndex ringB : pb.ofType(PharmacophoreType::AROMATIC_RING))
        for (const PharmacophoreIndex ringA : pa.ofType(PharmacophoreType::AROMATIC_RING))
            for (const AtomIndex atomOfB : pb.members(ringB))
                for (const AtomIndex atomOfA : pa.members(ringA))
                {
                    const auto found = byPair.find((static_cast<std::uint64_t>(atomOfA) << 32) | atomOfB);
                    if (found == byPair.end() || used[found->second]) continue;
                    selected.push_back(found->second);
                    used[found->second] = 1;
                }

    // The selection replaces the hydrophobic contacts, at their place
    InteractionTable output;
    bool placed = false;
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (input.kind(i) == InteractionKind::HYDROPHOBIC)
        {
            if (!placed)
                for (const std::size_t row : selected)
                {
                    const auto source = static_cast<std::uint32_t>(row);
                    output.appendFrom(input, row, {&source, 1});
                }
            placed = true;
            continue;
        }
        const auto source = static_cast<std::uint32_t>(i);
        output.appendFrom(input, i, {&source, 1});
    }
    return output;
}



//////////////////////////////// STACKING MERGE ////////////////////////////////

namespace
{

/** @brief Fused system of each aromatic ring pharmacophore of a set (indexed by pharmacophore) */
std::unordered_map<PharmacophoreIndex, std::size_t> ringSystems(const PharmacophoreSet& set)
{
    const auto rings = set.ofType(PharmacophoreType::AROMATIC_RING);
    std::vector<std::span<const AtomIndex>> members;
    for (const PharmacophoreIndex r : rings) members.push_back(set.members(r));
    const std::vector<std::size_t> system = fusedSystems(members);

    std::unordered_map<PharmacophoreIndex, std::size_t> systems;
    for (std::size_t k = 0; k < rings.size(); ++k) systems.emplace(rings[k], system[k]);
    return systems;
}

bool isStacking(InteractionKind kind)
{
    return kind == InteractionKind::STACK_FACE_FACE || kind == InteractionKind::STACK_EDGE_FACE;
}

}

InteractionTable StackingMerge::apply(const InteractionTable& input, const PartnerFrame& a, const PartnerFrame& b) const
{
    const PharmacophoreSet& pa = a.pharmacophores();
    const PharmacophoreSet& pb = b.pharmacophores();
    const auto systemsA = ringSystems(pa);
    const auto systemsB = ringSystems(pb);

    // Stackings per (kind, A residue, A system, B residue, B system), in table order
    using GroupKey = std::tuple<InteractionKind, ResidueIndex, std::size_t, ResidueIndex, std::size_t>;
    std::map<GroupKey, std::size_t> groupIndex;
    std::vector<std::vector<std::size_t>> groups;
    std::size_t lastStacking = input.size();
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (!isStacking(input.kind(i))) continue;
        lastStacking = i;
        const Interaction it = input.get(i);
        if (it.a.kind != SiteKind::PHARMACOPHORE || it.b.kind != SiteKind::PHARMACOPHORE) continue;

        const GroupKey key{it.kind, pa.residue(it.anchorA), systemsA.at(it.anchorA),
                           pb.residue(it.anchorB), systemsB.at(it.anchorB)};
        const auto [found, inserted] = groupIndex.emplace(key, groups.size());
        if (inserted) groups.emplace_back();
        groups[found->second].push_back(i);
    }

    std::vector<std::uint8_t> hidden(input.size(), 0);
    struct Merged
    {
        Interaction                interaction;
        std::vector<AtomIndex>     atomsA, atomsB;
        std::vector<std::uint32_t> sources;
    };
    std::vector<Merged> merged;

    for (const std::vector<std::size_t>& stack : groups)
    {
        if (stack.size() < 2) continue;

        // Closest ring pair (first one on ties)
        std::size_t best = stack.front();
        for (const std::size_t i : stack)
            if (input.distance(i) < input.distance(best)) best = i;
        const Interaction bestIt = input.get(best);

        if (mode_ == StackMerge::CLOSEST || bestIt.kind == InteractionKind::STACK_EDGE_FACE)
        {
            for (const std::size_t i : stack)
                if (i != best) hidden[i] = 1;
            continue;
        }

        // CENTER, Face/Face: planes fitted on all the stacking rings of each side
        Merged m;
        std::vector<PharmacophoreIndex> ringsA, ringsB;
        for (const std::size_t i : stack)
        {
            const Interaction it = input.get(i);
            if (std::find(ringsB.begin(), ringsB.end(), it.anchorB) == ringsB.end()) ringsB.push_back(it.anchorB);
            if (std::find(ringsA.begin(), ringsA.end(), it.anchorA) == ringsA.end()) ringsA.push_back(it.anchorA);
            hidden[i] = 1;
            m.sources.push_back(static_cast<std::uint32_t>(i));
        }
        for (const PharmacophoreIndex ring : ringsB)
            for (const AtomIndex atom : pb.members(ring))
                if (std::find(m.atomsB.begin(), m.atomsB.end(), atom) == m.atomsB.end()) m.atomsB.push_back(atom);
        for (const PharmacophoreIndex ring : ringsA)
            for (const AtomIndex atom : pa.members(ring))
                if (std::find(m.atomsA.begin(), m.atomsA.end(), atom) == m.atomsA.end()) m.atomsA.push_back(atom);

        std::vector<Vec3> pointsA, pointsB;
        for (const AtomIndex atom : m.atomsB) pointsB.push_back(b.conformation().position(atom));
        for (const AtomIndex atom : m.atomsA) pointsA.push_back(a.conformation().position(atom));
        Vec3 centroidA, centroidB, normalA, normalB;
        fitPlane(pointsB, centroidB, normalB);
        fitPlane(pointsA, centroidA, normalA);

        // Angle between the planes, on the same side of 90 degrees as the closest pair
        const double cosAngle = std::fabs(normalB.x * normalA.x + normalB.y * normalA.y + normalB.z * normalA.z);
        double angle = std::acos(std::min(1.0, cosAngle));
        if (bestIt.angle > M_PI / 2) angle = M_PI - angle;

        m.interaction.kind     = InteractionKind::STACK_FACE_FACE;
        m.interaction.anchorA  = bestIt.anchorA;
        m.interaction.anchorB  = bestIt.anchorB;
        m.interaction.distance = distanceBetween(centroidB, centroidA);
        m.interaction.angle    = angle;
        m.interaction.center   = midpoint(centroidB, centroidA);
        merged.push_back(std::move(m));
    }

    // Kept rows in order, the merged stackings after the last stacking
    InteractionTable output;
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (!hidden[i])
        {
            const auto source = static_cast<std::uint32_t>(i);
            output.appendFrom(input, i, {&source, 1});
        }
        if (i != lastStacking) continue;
        for (Merged& m : merged)
        {
            m.interaction.a = {SiteKind::ATOM_SET, output.addAtomSet(m.atomsA)};
            m.interaction.b = {SiteKind::ATOM_SET, output.addAtomSet(m.atomsB)};
            output.append(m.interaction, m.sources);
        }
    }
    return output;
}



///////////////////////////// HYDROPHOBIC CLUSTERING /////////////////////////////

InteractionTable HydrophobicClustering::apply(const InteractionTable& input, const PartnerFrame& a,
                                              const PartnerFrame& b) const
{
    struct Entry
    {
        Interaction                interaction;
        long                       mergedTo = -1;
        std::vector<std::uint32_t> sources;
    };

    std::vector<Entry> list;
    list.reserve(input.size());
    std::size_t lastHydrophobic = input.size();
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        list.push_back({input.get(i), -1, {static_cast<std::uint32_t>(i)}});
        if (input.kind(i) == InteractionKind::HYDROPHOBIC) lastHydrophobic = i;
    }

    auto pointA = [&](const Entry& e) { return a.pharmacophores().point(e.interaction.a.index); };
    auto pointB = [&](const Entry& e) { return b.pharmacophores().point(e.interaction.b.index); };

    bool modified = true;
    while (modified)
    {
        modified = false;
        std::vector<Entry> fresh;
        const std::size_t origSize = list.size();
        for (std::size_t i = 0; i < list.size(); ++i)
        {
            if (list[i].interaction.kind != InteractionKind::HYDROPHOBIC || list[i].mergedTo != -1) continue;

            const std::size_t sizeList = list.size();
            for (std::size_t j = i + 1; j < sizeList; ++j)
            {
                Entry& pi = list[i];
                Entry& pj = list[j];
                if (pj.interaction.kind != InteractionKind::HYDROPHOBIC || pj.mergedTo != -1) continue;
                if (distanceWithin(pi.interaction.center, pj.interaction.center, 1.1) > 1) continue;

                modified = true;
                const long n = static_cast<long>(origSize + fresh.size());
                const Vec3 centre = midpoint(pj.interaction.center, pi.interaction.center);

                Entry m;
                m.interaction.kind     = InteractionKind::HYDROPHOBIC;
                m.interaction.a        = distanceBetween(centre, pointA(pi)) < distanceBetween(centre, pointA(pj))
                                       ? pi.interaction.a : pj.interaction.a;
                m.interaction.b        = distanceBetween(centre, pointB(pi)) < distanceBetween(centre, pointB(pj))
                                       ? pi.interaction.b : pj.interaction.b;
                m.interaction.anchorA  = m.interaction.a.index;
                m.interaction.anchorB  = m.interaction.b.index;
                m.interaction.center   = centre;
                m.interaction.distance = pi.interaction.distance < pj.interaction.distance
                                       ? pi.interaction.distance : pj.interaction.distance;
                m.sources = pi.sources;
                m.sources.insert(m.sources.end(), pj.sources.begin(), pj.sources.end());
                fresh.push_back(std::move(m));

                // pi may already be merged earlier in this loop: its group follows
                if (pi.mergedTo != -1)
                {
                    const long previous = pi.mergedTo;
                    for (Entry& k : list)
                        if (k.mergedTo == previous) k.mergedTo = n;
                }
                pi.mergedTo = n;
                pj.mergedTo = n;
            }
        }
        for (Entry& e : fresh) list.push_back(std::move(e));
    }

    // Kept rows in order, the merged contacts after the last hydrophobic contact
    InteractionTable output;
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (list[i].mergedTo == -1) output.appendFrom(input, i, list[i].sources);
        if (i != lastHydrophobic) continue;
        for (std::size_t k = input.size(); k < list.size(); ++k)
            if (list[k].mergedTo == -1) output.append(list[k].interaction, list[k].sources);
    }
    return output;
}

}
