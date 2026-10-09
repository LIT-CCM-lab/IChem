#include "headers/ICInteract/filters.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <map>
#include <string_view>
#include <tuple>

#include "headers/ICInteract/geometry.h"

namespace ICInteract
{

using ICCore::Feature;
using ICCore::ResidueIndex;
using ICPharm::PharmacophoreSet;

namespace
{

/** @brief `text` right-aligned in `width` characters, as std::setw pads it */
void appendPadded(std::string& out, std::string_view text, std::size_t width)
{
    if (text.size() < width) out.append(width - text.size(), ' ');
    out.append(text);
}

}

std::string legacyResidueIdentifier(const ICCore::Topology& topology, ResidueIndex residue)
{
    const ICCore::Residue& res = topology.residue(residue);
    std::array<char, 16> number;
    const auto end = std::to_chars(number.data(), number.data() + number.size(), res.number).ptr;

    std::string identifier;
    appendPadded(identifier, res.name, 3);
    appendPadded(identifier, std::string_view(number.data(), static_cast<std::size_t>(end - number.data())), 4);
    identifier += '-';
    appendPadded(identifier, topology.chainName(res.chain), 2);
    return identifier;
}



///////////////////////// LEGACY HYDROPHOBIC SELECTION /////////////////////////

namespace
{

/** @brief Position of an atom among the members of a pharmacophore */
std::uint32_t memberRank(const PharmacophoreSet& set, PharmacophoreIndex p, AtomIndex atom)
{
    const auto members = set.members(p);
    return static_cast<std::uint32_t>(std::find(members.begin(), members.end(), atom) - members.begin());
}

}

InteractionTable LegacyHydrophobicSelection::apply(const InteractionTable& input, const PartnerFrame& a,
                                                   const PartnerFrame& b) const
{
    const PharmacophoreSet& pa = a.pharmacophores();
    const PharmacophoreSet& pb = b.pharmacophores();
    auto atomA = [&](std::size_t row) { return pa.anchor(input.siteA(row).index); };
    auto atomB = [&](std::size_t row) { return pb.anchor(input.siteB(row).index); };

    // Hydrophobic contacts, in (B atom, A atom) order
    std::vector<std::size_t> contacts;
    for (std::size_t i = 0; i < input.size(); ++i)
        if (input.kind(i) == InteractionKind::HYDROPHOBIC) contacts.push_back(i);

    std::vector<std::size_t> selected;
    std::vector<std::uint8_t> used(input.size(), 0);

    // 1. Closest A atom of each A residue, for each B atom
    std::vector<std::pair<ResidueIndex, std::size_t>> best;  // in A residue order
    for (std::size_t first = 0; first < contacts.size();)
    {
        const AtomIndex atom = atomB(contacts[first]);
        std::size_t last = first;
        best.clear();
        for (; last < contacts.size() && atomB(contacts[last]) == atom; ++last)
        {
            const std::size_t row = contacts[last];
            if (a.sites().features(atomA(row)).has(Feature::AROMATIC) && b.sites().features(atom).has(Feature::AROMATIC))
                continue;
            const ResidueIndex residue = a.topology().atomResidue(atomA(row));
            const auto found = std::lower_bound(best.begin(), best.end(), residue,
                                                [](const auto& entry, ResidueIndex r) { return entry.first < r; });
            if (found == best.end() || found->first != residue) best.insert(found, {residue, row});
            else if (input.distance(row) < input.distance(found->second)) found->second = row;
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

    // 2. Atom pairs of aromatic rings: for each B ring, A ring, B ring atom
    // and A ring atom, in this order, the first contact of the two atoms.
    // Only contacts can match: their (ring, ring, atom, atom) positions are
    // listed, then visited in that order.
    struct RingPair
    {
        std::array<std::uint32_t, 4> order;  // B ring, A ring, rank in the B ring, rank in the A ring
        std::size_t                  row;
    };
    std::vector<RingPair> ringPairs;
    for (const std::size_t row : contacts)
    {
        const AtomIndex atomOfA = atomA(row), atomOfB = atomB(row);
        const auto ringsOfB = b.ringsOfAtom(atomOfB);
        const auto ringsOfA = a.ringsOfAtom(atomOfA);
        if (ringsOfB.empty() || ringsOfA.empty()) continue;
        for (const PharmacophoreIndex ringB : ringsOfB)
            for (const PharmacophoreIndex ringA : ringsOfA)
                ringPairs.push_back({{ringB, ringA, memberRank(pb, ringB, atomOfB), memberRank(pa, ringA, atomOfA)}, row});
    }
    // Stable: of two contacts of the same atoms, the first one
    std::stable_sort(ringPairs.begin(), ringPairs.end(),
                     [](const RingPair& x, const RingPair& y) { return x.order < y.order; });
    for (std::size_t k = 0; k < ringPairs.size(); ++k)
    {
        if (k > 0 && ringPairs[k].order == ringPairs[k - 1].order) continue;
        const std::size_t row = ringPairs[k].row;
        if (used[row]) continue;
        selected.push_back(row);
        used[row] = 1;
    }

    // The selection replaces the hydrophobic contacts, at their place
    InteractionTable output;
    output.reserve(input.size() - contacts.size() + selected.size());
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

bool isStacking(InteractionKind kind)
{
    return kind == InteractionKind::STACK_FACE_FACE || kind == InteractionKind::STACK_EDGE_FACE;
}

}

InteractionTable StackingMerge::apply(const InteractionTable& input, const PartnerFrame& a, const PartnerFrame& b) const
{
    const PharmacophoreSet& pa = a.pharmacophores();
    const PharmacophoreSet& pb = b.pharmacophores();
    const auto systemsA = a.ringSystems();
    const auto systemsB = b.ringSystems();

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

        const GroupKey key{it.kind, pa.residue(it.anchorA), systemsA[it.anchorA],
                           pb.residue(it.anchorB), systemsB[it.anchorB]};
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
    output.reserve(input.size() + merged.size());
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
    // Entries: the input rows, then the merged contacts. A merged contact
    // comes from two entries (parents): its sources are theirs, in order.
    constexpr std::uint32_t NONE = ICCore::NO_INDEX;
    struct Entry
    {
        Interaction   interaction;
        long          mergedTo = -1;
        std::uint32_t parentA  = NONE;
        std::uint32_t parentB  = NONE;
    };

    const std::size_t numRows = input.size();
    std::vector<Entry> list(numRows);
    std::vector<std::uint32_t> active;  // hydrophobic entries not merged yet, in entry order
    std::size_t lastHydrophobic = numRows;
    for (std::size_t i = 0; i < numRows; ++i)
    {
        if (input.kind(i) != InteractionKind::HYDROPHOBIC) continue;
        list[i].interaction = input.get(i);
        active.push_back(static_cast<std::uint32_t>(i));
        lastHydrophobic = i;
    }

    auto pointA = [&](const Entry& e) { return a.pharmacophores().point(e.interaction.a.index); };
    auto pointB = [&](const Entry& e) { return b.pharmacophores().point(e.interaction.b.index); };

    // Contacts with centres closer than 1 Angstrom merge, round after round
    // until none does. Pairs (i, j > i) of the entries not merged at the
    // start of the round are tried in entry order (an entry merged in an
    // earlier round never merges again).
    constexpr double MAX_DIFF = 1.1;  // distanceWithin bound
    std::vector<double> cx;
    std::vector<Entry> fresh;
    std::vector<std::uint32_t> next;
    bool modified = true;
    while (modified)
    {
        modified = false;
        fresh.clear();
        const std::size_t origSize = list.size();
        const std::size_t numActive = active.size();
        cx.resize(numActive);
        for (std::size_t k = 0; k < numActive; ++k) cx[k] = list[active[k]].interaction.center.x;

        auto tryMerge = [&](std::uint32_t i, std::uint32_t j) {
            Entry& pi = list[i];
            Entry& pj = list[j];
            if (pj.mergedTo != -1) return;
            if (distanceWithin(pi.interaction.center, pj.interaction.center, MAX_DIFF) > 1) return;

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
            m.parentA = i;
            m.parentB = j;
            fresh.push_back(m);

            // pi may already be merged earlier in this round: its group follows
            if (pi.mergedTo != -1)
            {
                const long previous = pi.mergedTo;
                for (const std::uint32_t k : active)
                    if (list[k].mergedTo == previous) list[k].mergedTo = n;
            }
            pi.mergedTo = n;
            pj.mergedTo = n;
        };

        for (std::size_t hi = 0; hi < numActive; ++hi)
        {
            const std::uint32_t i = active[hi];
            if (list[i].mergedTo != -1) continue;
            const double xi = cx[hi];
            for (std::size_t hj = hi + 1; hj < numActive; ++hj)
            {
                // First test of distanceWithin, on the same difference: no merge
                const double dx = xi - cx[hj];
                if (dx > MAX_DIFF || dx < -MAX_DIFF) continue;
                tryMerge(i, active[hj]);
            }
        }

        // Next round: the entries still single, then the merged ones
        next.clear();
        for (const std::uint32_t e : active)
            if (list[e].mergedTo == -1) next.push_back(e);
        for (const Entry& e : fresh)
        {
            next.push_back(static_cast<std::uint32_t>(list.size()));
            list.push_back(e);
        }
        active.swap(next);
    }

    // Sources of an entry: its row, or those of its parents
    std::vector<std::uint32_t> sources;
    auto collect = [&](auto& self, std::uint32_t e) -> void {
        if (e < numRows)
        {
            sources.push_back(e);
            return;
        }
        self(self, list[e].parentA);
        self(self, list[e].parentB);
    };

    // Kept rows in order, the merged contacts after the last hydrophobic contact
    InteractionTable output;
    output.reserve(list.size());
    for (std::size_t i = 0; i < numRows; ++i)
    {
        if (list[i].mergedTo == -1)
        {
            const auto source = static_cast<std::uint32_t>(i);
            output.appendFrom(input, i, {&source, 1});
        }
        if (i != lastHydrophobic) continue;
        for (std::size_t k = numRows; k < list.size(); ++k)
        {
            if (list[k].mergedTo != -1) continue;
            sources.clear();
            collect(collect, static_cast<std::uint32_t>(k));
            output.append(list[k].interaction, sources);
        }
    }
    return output;
}

}
