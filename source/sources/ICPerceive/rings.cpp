#include "headers/ICPerceive/rings.h"

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "headers/ICCore/error.h"

using ICCore::Error;

namespace ICPerceive
{

using ICCore::AtomFlag;
using ICCore::AtomIndex;
using ICCore::BondOrder;
using ICCore::Topology;

namespace
{

/**
 * @brief The ICMole Graph used by the ring reduction, with the same
 * container semantics: vertices in a list erased in place, edges of a vertex
 * in insertion order, the edges of a deleted vertex removed first to last.
 * Edge labels are kept as sets of vertex numbers (ICMole tokenizes, sorts and
 * de-duplicates them before use).
 */
class ReductionGraph
{
public:
    std::uint32_t addVertex(AtomIndex atom)
    {
        const auto id = static_cast<std::uint32_t>(vertex_.size());
        vertex_.push_back({atom, {}});
        order_.push_back(id);
        return id;
    }

    std::uint32_t addEdge(std::uint32_t a, std::uint32_t b, std::vector<std::uint32_t> label)
    {
        if (a == b)
            throw Error(1040601, "Graph::addEdge", "Vertexs given for the creation of the edge are the same");
        const auto id = static_cast<std::uint32_t>(edge_.size());
        edge_.push_back({a, b, std::move(label)});
        vertex_[a].links.push_back(id);
        vertex_[b].links.push_back(id);
        ++numEdges_;
        return id;
    }

    void delVertex(std::uint32_t v)
    {
        while (!vertex_[v].links.empty())
        {
            const std::uint32_t e = vertex_[v].links.front();
            unlink(edge_[e].v1, e);
            unlink(edge_[e].v2, e);
            --numEdges_;
        }
        order_.erase(std::find(order_.begin(), order_.end(), v));
    }

    std::size_t   numVertex() const { return order_.size(); }
    std::size_t   numEdges()  const { return numEdges_; }
    std::uint32_t vertexAt(std::size_t position) const { return order_[position]; }
    AtomIndex     atom(std::uint32_t v) const { return vertex_[v].atom; }

    std::size_t   degree(std::uint32_t v) const { return vertex_[v].links.size(); }
    std::uint32_t edgeOf(std::uint32_t v, std::size_t i) const { return vertex_[v].links[i]; }
    std::uint32_t neighbourOf(std::uint32_t v, std::size_t i) const { return other(vertex_[v].links[i], v); }
    const std::vector<std::uint32_t>& label(std::uint32_t e) const { return edge_[e].label; }

    bool hasEdgeWith(std::uint32_t a, std::uint32_t b) const
    {
        for (const std::uint32_t e : vertex_[a].links)
            if (edge_[e].v1 == b || edge_[e].v2 == b) return true;
        return false;
    }

    std::optional<std::uint32_t> edgeWith(std::uint32_t a, std::uint32_t b) const
    {
        for (const std::uint32_t e : vertex_[a].links)
            if (other(e, a) == b) return e;
        return std::nullopt;
    }

private:
    struct Vertex
    {
        AtomIndex                  atom;
        std::vector<std::uint32_t> links;
    };
    struct Edge
    {
        std::uint32_t              v1, v2;
        std::vector<std::uint32_t> label;
    };

    std::uint32_t other(std::uint32_t e, std::uint32_t v) const
    {
        if (edge_[e].v1 == v) return edge_[e].v2;
        if (edge_[e].v2 == v) return edge_[e].v1;
        throw Error(1030101, "Edge::getOtherVertex", "Given vertex is not part of this edge");
    }

    void unlink(std::uint32_t v, std::uint32_t e)
    {
        auto& links = vertex_[v].links;
        links.erase(std::find(links.begin(), links.end(), e));
    }

    std::vector<Vertex>        vertex_;
    std::vector<std::uint32_t> order_;
    std::vector<Edge>          edge_;
    std::size_t                numEdges_ = 0;
};

std::vector<std::uint32_t> merged(std::initializer_list<const std::vector<std::uint32_t>*> labels)
{
    std::vector<std::uint32_t> out;
    for (const auto* label : labels) out.insert(out.end(), label->begin(), label->end());
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

bool bonded(const Topology& top, AtomIndex a, AtomIndex b)
{
    const auto n = top.neighbours(a);
    return std::find(n.begin(), n.end(), b) != n.end();
}

// Atom of an sp2 / aromatic pi system: aromatic or sp2 type, or a double /
// aromatic bond (ring or exocyclic)
bool atomIsSp2(const Topology& top, AtomIndex a)
{
    const std::string& t = top.atomType(a);
    if (t.find(".ar") != std::string::npos) return true;
    if (t == "C.2" || t == "N.2" || t == "O.2" || t == "S.2" ||
        t == "C.cat" || t == "O.co2" || t == "N.pl3" || t == "N.am")
        return true;
    for (const ICCore::BondIndex b : top.atomBonds(a))
    {
        const BondOrder order = top.bond(b).order;
        if (order == BondOrder::DOUBLE || order == BondOrder::AROMATIC) return true;
    }
    return false;
}

// sp3 heteroatom whose lone pair can join a ring pi system (thiophene S, furan O, pyrrole N)
bool isLonePairDonor(const Topology& top, AtomIndex a)
{
    const std::string& t = top.atomType(a);
    return t == "S.3" || t == "O.3" || t == "N.3";
}

bool ringNeighboursSp2(const Topology& top, AtomIndex a, const std::vector<AtomIndex>& ring)
{
    for (const AtomIndex b : ring)
        if (b != a && bonded(top, a, b) && !atomIsSp2(top, b)) return false;
    return true;
}

// Every atom within tol of the plane through the centroid, the normal being the
// largest cross product of centroid vectors (ICMole's ringIsPlanar)
bool ringIsPlanar(const ICCore::Conformation& conf, const std::vector<AtomIndex>& ring, double tol = 0.5)
{
    const std::size_t n = ring.size();
    if (n < 3) return false;
    double cx = 0, cy = 0, cz = 0;
    for (const AtomIndex a : ring)
    {
        const ICCore::Vec3 p = conf.position(a);
        cx += p.x; cy += p.y; cz += p.z;
    }
    cx /= static_cast<double>(n); cy /= static_cast<double>(n); cz /= static_cast<double>(n);

    double nx = 0, ny = 0, nz = 0, best = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j)
        {
            const ICCore::Vec3 pi = conf.position(ring[i]), pj = conf.position(ring[j]);
            const double ax = pi.x - cx, ay = pi.y - cy, az = pi.z - cz;
            const double bx = pj.x - cx, by = pj.y - cy, bz = pj.z - cz;
            const double crx = ay * bz - az * by, cry = az * bx - ax * bz, crz = ax * by - ay * bx;
            const double m = crx * crx + cry * cry + crz * crz;
            if (m > best) { best = m; nx = crx; ny = cry; nz = crz; }
        }
    if (best < 1e-9) return false;
    const double norm = std::sqrt(nx * nx + ny * ny + nz * nz);
    nx /= norm; ny /= norm; nz /= norm;
    double maxdev = 0;
    for (const AtomIndex a : ring)
    {
        const ICCore::Vec3 p = conf.position(a);
        const double d = std::fabs((p.x - cx) * nx + (p.y - cy) * ny + (p.z - cz) * nz);
        if (d > maxdev) maxdev = d;
    }
    return maxdev < tol;
}

/** @brief Every ring atom sp2, but one lone pair donor whose ring neighbours are sp2 (topology only) */
bool ringIsSp2(const Topology& top, const std::vector<AtomIndex>& ring)
{
    bool allSp2 = ring.size() >= 3;
    std::size_t numDonors = 0;
    for (std::size_t i = 0; allSp2 && i < ring.size(); ++i)
    {
        if (atomIsSp2(top, ring[i])) continue;
        if (isLonePairDonor(top, ring[i]) && ++numDonors == 1 && ringNeighboursSp2(top, ring[i], ring)) continue;
        allSp2 = false;
    }
    return allSp2;
}

/** @brief Molecule::addCycle: flags, aromaticity and group of one ring (atoms in atom order) */
void addCycle(const std::vector<AtomIndex>& ring, const ICCore::Conformation* reference,
              const ICCore::PerceptionOptions& options, ICCore::AnnotationWriter& out)
{
    const Topology& top = out.topology();
    std::size_t numDouble = 0, numAromatic = 0;
    for (std::size_t i = 0; i < ring.size(); ++i)
    {
        out.setAtomFlag(ring[i], AtomFlag::RING);
        out.setAtomFlag(ring[i], AtomFlag::SCAFFOLD);
        for (std::size_t j = i + 1; j < ring.size(); ++j)
        {
            // First bond between the two atoms
            const auto neighbours = top.neighbours(ring[i]);
            const auto bonds = top.atomBonds(ring[i]);
            for (std::size_t k = 0; k < neighbours.size(); ++k)
            {
                if (neighbours[k] != ring[j]) continue;
                const BondOrder order = top.bond(bonds[k]).order;
                if (order == BondOrder::DOUBLE)        ++numDouble;
                else if (order == BondOrder::AROMATIC) ++numAromatic;
                break;
            }
        }
    }

    const std::size_t n = ring.size();
    bool aromatic = (n == 6 && (numDouble == 3 || numAromatic == 6))
                 || (n == 5 && numDouble == 2 && (numAromatic == 0 || numAromatic == 2))
                 || (n == 5 && numDouble == 0 && numAromatic == 5);

    if (options.aromaticity == ICCore::AromaticityModel::SP2_PLANAR)
    {
        if (reference == nullptr)
            throw Error(5060101, "ICPerceive::LegacyRingPerceiver", "Aromaticity needs the reference conformation");
        aromatic = ringIsSp2(top, ring) && ringIsPlanar(*reference, ring);
    }

    if (aromatic)
        for (const AtomIndex a : ring) out.setAtomFlag(a, AtomFlag::AROMATIC);

    ICCore::AtomGroup group;
    group.kind    = ICCore::GroupKind::RING;
    group.label   = "ring";
    group.source  = ICCore::AnnotationSource::CONNECTIVITY;
    group.residue = top.atomResidue(ring.front());
    for (const AtomIndex a : ring)
        if (top.atomResidue(a) != group.residue) group.residue = ICCore::NO_INDEX;
    group.flags.set(ICCore::GroupFlag::AROMATIC, aromatic);
    out.addGroup(std::move(group), ring);
}

}

bool LegacyRingPerceiver::readsConformation(const ICCore::PerceptionOptions& options) const
{
    return options.aromaticity == ICCore::AromaticityModel::SP2_PLANAR;
}

bool LegacyRingPerceiver::sameResult(const Topology& top, const ICCore::Conformation& conformation,
                                     const ICCore::PerceptionOptions& options) const
{
    if (!readsConformation(options)) return true;

    // The rings come from the graph only; their aromaticity from the sp2
    // test (topology) and the planarity (conformation), as addCycle decides
    std::vector<AtomIndex> ring;
    for (ICCore::GroupIndex g = 0; g < top.numGroups(); ++g)
    {
        const ICCore::AtomGroup& group = top.group(g);
        if (group.kind != ICCore::GroupKind::RING || group.source != ICCore::AnnotationSource::CONNECTIVITY) continue;
        const auto atoms = top.groupAtoms(g);
        ring.assign(atoms.begin(), atoms.end());
        const bool aromatic = ringIsSp2(top, ring) && ringIsPlanar(conformation, ring);
        if (aromatic != group.flags.has(ICCore::GroupFlag::AROMATIC)) return false;
    }
    return true;
}

void LegacyRingPerceiver::perceive(const ICCore::Conformation* reference, const ICCore::PerceptionOptions& options,
                                   ICCore::AnnotationWriter& out) const
{
    const Topology& top = out.topology();

    for (std::size_t m = 0; m < top.numMolecules(); ++m)
    {
        const AtomIndex begin = top.moleculeBegin(m);
        const AtomIndex end   = top.moleculeEnd(m);
        const std::size_t size = end - begin;
        auto local = [&](AtomIndex a) { return a - begin; };

        // Step 1: the 2-core of the heavy-atom graph; the pruned atoms are substituents
        std::vector<int> degree(size, -1);
        std::vector<std::vector<std::uint32_t>> neighbours(size);
        for (AtomIndex a = begin; a < end; ++a)
            if (top.atomicNumber(a) != 1) degree[local(a)] = 0;
        std::vector<ICCore::BondIndex> bonds;
        for (ICCore::BondIndex b = 0; b < top.numBonds(); ++b)
        {
            const ICCore::Bond& bond = top.bond(b);
            if (bond.atom1 < begin || bond.atom1 >= end) continue;
            bonds.push_back(b);
            const std::uint32_t n1 = local(bond.atom1), n2 = local(bond.atom2);
            if (degree[n1] < 0 || degree[n2] < 0) continue;
            ++degree[n1]; ++degree[n2];
            neighbours[n1].push_back(n2);
            neighbours[n2].push_back(n1);
        }

        std::vector<char> pruned(size, 0);
        std::vector<std::uint32_t> toPrune;
        for (std::uint32_t n = 0; n < size; ++n)
            if (degree[n] >= 0 && degree[n] <= 1) toPrune.push_back(n);
        while (!toPrune.empty())
        {
            const std::uint32_t n = toPrune.back();
            toPrune.pop_back();
            if (pruned[n]) continue;
            pruned[n] = 1;
            for (const std::uint32_t k : neighbours[n])
                if (!pruned[k] && --degree[k] == 1) toPrune.push_back(k);
        }

        ReductionGraph graph;
        std::vector<std::optional<std::uint32_t>> vertexOf(size);
        for (std::uint32_t n = 0; n < size; ++n)
        {
            if (degree[n] < 0) continue;
            if (pruned[n])
            {
                out.setAtomFlag(begin + n, AtomFlag::SUBSTITUENT);
                continue;
            }
            vertexOf[n] = graph.addVertex(begin + n);
        }
        for (const ICCore::BondIndex b : bonds)
        {
            const auto v1 = vertexOf[local(top.bond(b).atom1)], v2 = vertexOf[local(top.bond(b).atom2)];
            if (!v1 || !v2) continue;
            graph.addEdge(*v1, *v2, {std::min(*v1, *v2), std::max(*v1, *v2)});
        }

        // Step 2: reduction; a vertex of two (then three) edges closing a triangle gives a ring
        auto cycle = [&](std::uint32_t ed1, std::uint32_t ed2, std::uint32_t ve1, std::uint32_t ve2) {
            const std::optional<std::uint32_t> closing = graph.edgeWith(ve1, ve2);
            if (!closing)
                throw Error(5060102, "ICPerceive::LegacyRingPerceiver", "Ring closed by parallel bonds");
            std::vector<AtomIndex> ring;
            for (const std::uint32_t v : merged({&graph.label(ed1), &graph.label(ed2), &graph.label(*closing)}))
                ring.push_back(graph.atom(v));
            addCycle(ring, reference, options, out);
        };

        for (int pass = 0; pass < 4; ++pass)
        {
            bool done = false;
            while (!done)
            {
                done = true;
                for (std::size_t position = 0; position < graph.numVertex(); ++position)
                {
                    const std::uint32_t ve = graph.vertexAt(position);
                    if (graph.degree(ve) <= 1)
                    {
                        graph.delVertex(ve);
                        done = false;
                    }
                    else if (graph.degree(ve) == 2)
                    {
                        const std::uint32_t ve1 = graph.neighbourOf(ve, 0), ve2 = graph.neighbourOf(ve, 1);
                        const std::uint32_t ed1 = graph.edgeOf(ve, 0), ed2 = graph.edgeOf(ve, 1);
                        if (graph.hasEdgeWith(ve1, ve2))
                            cycle(ed1, ed2, ve1, ve2);
                        else
                            graph.addEdge(ve1, ve2, merged({&graph.label(ed1), &graph.label(ed2)}));
                        graph.delVertex(ve);
                        done = false;
                    }
                }
            }

            done = false;
            while (!done)
            {
                done = true;
                for (std::size_t position = 0; position < graph.numVertex(); ++position)
                {
                    const std::uint32_t ve = graph.vertexAt(position);
                    if (graph.degree(ve) != 3) continue;
                    for (std::size_t i1 = 0; i1 < 3; ++i1)
                    {
                        const std::uint32_t ve1 = graph.neighbourOf(ve, i1), ed1 = graph.edgeOf(ve, i1);
                        for (std::size_t i2 = i1 + 1; i2 < 3; ++i2)
                        {
                            const std::uint32_t ve2 = graph.neighbourOf(ve, i2), ed2 = graph.edgeOf(ve, i2);
                            if (graph.hasEdgeWith(ve1, ve2))
                                cycle(ed1, ed2, ve1, ve2);
                            else
                                graph.addEdge(ve1, ve2, merged({&graph.label(ed1), &graph.label(ed2)}));
                        }
                    }
                    done = false;
                    graph.delVertex(ve);
                }
            }
        }

        if (graph.numEdges() >= 1 && diagnostics_ != nullptr)
            diagnostics_->warning("ring perception", "unable to find all the rings of molecule " + std::to_string(m + 1));

        // Linkers, then hydrogens as their first neighbour
        for (AtomIndex a = begin; a < end; ++a)
        {
            if (top.atomicNumber(a) == 1) continue;
            const ICCore::AtomFlags f = top.atomFlags(a);
            if (!f.has(AtomFlag::SCAFFOLD) && !f.has(AtomFlag::SUBSTITUENT)) out.setAtomFlag(a, AtomFlag::LINKER);
        }
        for (AtomIndex a = begin; a < end; ++a)
        {
            if (top.atomicNumber(a) != 1 || top.atomFlags(a).has(AtomFlag::DUMMY) || top.neighbours(a).empty()) continue;
            const ICCore::AtomFlags f = top.atomFlags(top.neighbours(a)[0]);
            if (f.has(AtomFlag::SCAFFOLD))         out.setAtomFlag(a, AtomFlag::SCAFFOLD);
            else if (f.has(AtomFlag::LINKER))      out.setAtomFlag(a, AtomFlag::LINKER);
            else if (f.has(AtomFlag::SUBSTITUENT)) out.setAtomFlag(a, AtomFlag::SUBSTITUENT);
        }
    }
}

}
