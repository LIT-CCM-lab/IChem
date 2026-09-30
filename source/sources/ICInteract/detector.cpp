#include "headers/ICInteract/detector.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <sstream>
#include <tuple>

namespace ICInteract
{

using ICCore::Feature;
using ICCore::Features;
using ICCore::GroupIndex;
using ICCore::ResidueIndex;

namespace
{

constexpr double NO_ANGLE = std::numeric_limits<double>::quiet_NaN();

// The helpers below repeat the arithmetic of ICMole (Coords) operation by
// operation, so that the decisions at the thresholds are the same.

// Coords::calcDist
double distanceBetween(const Vec3& a, const Vec3& b)
{
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// Coords::calcDist(other, max): max as soon as one axis differs by more
double distanceWithin(const Vec3& a, const Vec3& b, double max)
{
    double diff = a.x - b.x;
    if (diff > max || diff < -max) return max;
    double dist = diff * diff;
    diff = a.y - b.y;
    if (diff > max || diff < -max) return max;
    dist += diff * diff;
    diff = a.z - b.z;
    if (diff > max || diff < -max) return max;
    dist += diff * diff;
    return std::sqrt(dist);
}

// Coords::calcAngle: angle at `o` between the directions to c1 and c2
double angleAt(const Vec3& o, const Vec3& c1, const Vec3& c2)
{
    const double a1 = std::sqrt((o.x - c1.x) * (o.x - c1.x) + (o.y - c1.y) * (o.y - c1.y) + (o.z - c1.z) * (o.z - c1.z))
                    * std::sqrt((o.x - c2.x) * (o.x - c2.x) + (o.y - c2.y) * (o.y - c2.y) + (o.z - c2.z) * (o.z - c2.z));
    const double cosine = ((c1.x - o.x) * (c2.x - o.x) + (c1.y - o.y) * (c2.y - o.y) + (c1.z - o.z) * (c2.z - o.z)) / a1;
    return std::acos(std::clamp(cosine, -1.0, 1.0));
}

// (a + b) / 2
Vec3 midpoint(const Vec3& a, const Vec3& b)
{
    return {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
}

// Legacy angle test "reject when angle <= median - tol || angle >= median + tol"
bool inWindow(double angle, double median, double tolerance)
{
    return !(angle <= median - tolerance || angle >= median + tolerance);
}

// Angle to a ring normal: the angle and its supplement describe the same geometry
bool normalAngleWithin(double angle, double median, double tolerance, bool inclusive)
{
    const auto within = [&](double a) {
        return inclusive ? (a >= median - tolerance && a <= median + tolerance)
                         : (a >  median - tolerance && a <  median + tolerance);
    };
    return within(angle) || within(M_PI - angle);
}

// Face/Face and Edge/Face angle windows between two ring atom normals
bool stackingWindow(double ang, double median, double tolerance)
{
    return (ang > median - tolerance && ang < median + tolerance) ||
           (ang > M_PI + median - tolerance && ang < M_PI + median + tolerance) ||
           (ang > median - tolerance - M_PI && ang < median + tolerance - M_PI);
}

// Rings sharing at least two atoms belong to the same fused system,
// transitively; one system id per ring (union-find, as the legacy fusedSystems)
std::vector<std::size_t> fusedSystems(const std::vector<std::span<const AtomIndex>>& rings)
{
    std::vector<std::size_t> parent(rings.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](std::size_t i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
    };

    for (std::size_t i = 0; i < rings.size(); ++i)
        for (std::size_t j = i + 1; j < rings.size(); ++j)
        {
            std::size_t shared = 0;
            for (const AtomIndex a : rings[i])
                if (std::find(rings[j].begin(), rings[j].end(), a) != rings[j].end()) ++shared;
            if (shared >= 2) parent[find(i)] = find(j);
        }

    std::vector<std::size_t> system(rings.size());
    for (std::size_t i = 0; i < rings.size(); ++i) system[i] = find(i);
    return system;
}

// Least-squares plane: centroid and unit normal (smallest eigenvector of the
// covariance, cyclic Jacobi), as the legacy fitPlane
void fitPlane(const std::vector<Vec3>& points, Vec3& centroid, Vec3& normal)
{
    double cx = 0, cy = 0, cz = 0;
    for (const Vec3& p : points) { cx += p.x; cy += p.y; cz += p.z; }
    const double n = static_cast<double>(points.size());
    cx /= n; cy /= n; cz /= n;
    centroid = {cx, cy, cz};

    double m[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (const Vec3& p : points)
    {
        const double d[3] = {p.x - cx, p.y - cy, p.z - cz};
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) m[r][c] += d[r] * d[c];
    }

    double v[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
    for (int sweep = 0; sweep < 50; ++sweep)
    {
        if (m[0][1]*m[0][1] + m[0][2]*m[0][2] + m[1][2]*m[1][2] < 1e-24) break;
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q)
            {
                if (std::fabs(m[p][q]) < 1e-30) continue;
                const double theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta*theta + 1.0));
                const double c = 1.0 / std::sqrt(t*t + 1.0), s = t * c;
                for (int k = 0; k < 3; ++k)
                {
                    const double mkp = m[k][p], mkq = m[k][q];
                    m[k][p] = c*mkp - s*mkq; m[k][q] = s*mkp + c*mkq;
                }
                for (int k = 0; k < 3; ++k)
                {
                    const double mpk = m[p][k], mqk = m[q][k];
                    m[p][k] = c*mpk - s*mqk; m[q][k] = s*mpk + c*mqk;
                }
                for (int k = 0; k < 3; ++k)
                {
                    const double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c*vkp - s*vkq; v[k][q] = s*vkp + c*vkq;
                }
            }
    }

    int low = 0;
    for (int k = 1; k < 3; ++k) if (m[k][k] < m[low][low]) low = k;
    normal = {v[0][low], v[1][low], v[2][low]};
}

std::span<const AtomIndex> ringAtoms(const ICCore::SiteIndex& sites, std::size_t ring)
{
    return sites.topology().groupAtoms(sites.aromaticRings()[ring]);
}

// Largest distance between the centroid of a ring and its atoms
double ringRadius(const ICCore::SiteIndex& sites, const ICCore::RingGeometry& rings,
                  const ICCore::Conformation& conformation, std::size_t ring)
{
    double radius = 0.0;
    for (const AtomIndex a : ringAtoms(sites, ring))
        radius = std::max(radius, distanceBetween(rings.centroid(ring), conformation.position(a)));
    return radius;
}

}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// FRAMES //////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

ReceptorFrame::ReceptorFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation)
    : sites_(&sites), conformation_(&conformation), rings_(sites, conformation),
      search_(std::make_unique<NeighborSearch>())
{
    const ICCore::Topology& topology = sites.topology();
    std::vector<std::array<double, 3>> points;
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a)
    {
        if (sites.features(a).has(Feature::HYDROGEN)) continue;
        atoms_.push_back(a);
        const Vec3 p = conformation.position(a);
        points.push_back({p.x, p.y, p.z});
    }
    for (std::size_t r = 0; r < rings_.numRings(); ++r)
    {
        const Vec3 c = rings_.centroid(r);
        points.push_back({c.x, c.y, c.z});
    }
    search_->build(points);
}

LigandFrame::LigandFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation)
    : sites_(&sites), conformation_(&conformation), rings_(sites, conformation)
{
    const ICCore::Topology& topology = sites.topology();
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a)
    {
        if (sites.features(a).has(Feature::HYDROGEN)) continue;
        atoms_.push_back(a);
        const Vec3 p = conformation.position(a);
        points_.push_back({p.x, p.y, p.z});
    }
}



////////////////////////////////////////////////////////////////////////////////
////////////////////////////////// DETECTION ////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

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

InteractionTable detectRaw(const ReceptorFrame& receptor, const LigandFrame& ligand,
                           const DetectionSettings& settings)
{
    const DetectionParameters& p = settings.params;
    const ICCore::Topology&     recTop   = receptor.topology();
    const ICCore::Topology&     ligTop   = ligand.topology();
    const ICCore::SiteIndex&    recSites = receptor.sites();
    const ICCore::SiteIndex&    ligSites = ligand.sites();
    const ICCore::Conformation& recConf  = receptor.conformation();
    const ICCore::Conformation& ligConf  = ligand.conformation();

    const double maxAllowed = std::max({p.Dist_H, p.Dist_Hyd, p.Dist_Ionic, p.Dist_Metal,
                                        p.Dist_Arom, p.Dist_PiCation, p.Dist_WHBond});
    const double minAllowed = p.dist_Arom;

    InteractionTable table;

    auto atomPair = [&](InteractionKind kind, AtomIndex r, AtomIndex l, double dist,
                        double angle = NO_ANGLE, AtomIndex hydrogen = ICCore::NO_INDEX) {
        Interaction it;
        it.kind           = kind;
        it.receptor       = {SiteKind::ATOM, r};
        it.ligand         = {SiteKind::ATOM, l};
        it.receptorAnchor = it.receptor;
        it.ligandAnchor   = it.ligand;
        it.distance       = dist;
        it.angle          = angle;
        it.hydrogen       = hydrogen;
        it.center         = midpoint(ligConf.position(l), recConf.position(r));
        table.append(it);
    };

    // Angles at the hydrogens of `donor`, recorded when inside the window
    auto hydrogenBonds = [&](InteractionKind kind, AtomIndex donor, const ICCore::Topology& donorTop,
                             const ICCore::Conformation& donorConf, AtomIndex r, AtomIndex l, double dist,
                             double median, double tolerance) {
        const Vec3 recPos = recConf.position(r);
        const Vec3 ligPos = ligConf.position(l);
        for (const AtomIndex h : donorTop.neighbours(donor))
        {
            if (donorTop.atomicNumber(h) != 1) continue;
            const double angle = angleAt(donorConf.position(h), recPos, ligPos);
            if (!inWindow(angle, median, tolerance)) continue;
            atomPair(kind, r, l, dist, angle, h);
        }
    };

    ////////////////////// Atom pairs, canonical order //////////////////////
    auto pairs = receptor.search().query(ligand.points(), maxAllowed);
    std::sort(pairs.begin(), pairs.end(), [](const NeighborSearch::Contact& a, const NeighborSearch::Contact& b) {
        return a.ligand_idx != b.ligand_idx ? a.ligand_idx < b.ligand_idx : a.protein_idx < b.protein_idx;
    });

    // Best hydrophobic contact per receptor residue for the current ligand
    // atom, appended after its other interactions (receptor residue order)
    struct Best { AtomIndex receptor; AtomIndex ligand; double dist; };
    std::map<ResidueIndex, Best> hydrophobics;
    auto flushHydrophobics = [&]() {
        for (const auto& [residue, best] : hydrophobics)
        {
            if (legacyResidueIdentifier(ligTop, ligTop.atomResidue(best.ligand))
                    == legacyResidueIdentifier(recTop, residue))
                continue;
            atomPair(InteractionKind::HYDROPHOBIC, best.receptor, best.ligand, best.dist);
        }
        hydrophobics.clear();
    };

    int currentLigand = -1;
    for (const NeighborSearch::Contact& pair : pairs)
    {
        if (pair.ligand_idx != currentLigand)
        {
            flushHydrophobics();
            currentLigand = pair.ligand_idx;
        }

        const AtomIndex l = ligand.pointAtom(static_cast<std::size_t>(pair.ligand_idx));
        const Features lf = ligSites.features(l);
        const double dist = std::sqrt(pair.distance_squared);
        if (dist > maxAllowed) continue;

        const std::size_t point = static_cast<std::size_t>(pair.protein_idx);
        if (receptor.isRingPoint(point))
        {
            // Receptor ring centre: only the pi-cation with a ligand cation
            if (!lf.has(Feature::CATION) || !settings.detects(InteractionKind::PI_CATION)) continue;
            if (dist < p.dist_PiCation || dist > p.Dist_PiCation) continue;

            const std::size_t ring = receptor.pointRing(point);
            const Vec3 centre = receptor.rings().centroid(ring);
            const double angle = angleAt(centre, receptor.rings().normalPoint(ring), ligConf.position(l));
            if (!normalAngleWithin(angle, p.Angl_PiCation, p.AngT_PiCation, false)) continue;

            Interaction it;
            it.kind           = InteractionKind::PI_CATION;
            it.receptor       = {SiteKind::RING, static_cast<std::uint32_t>(ring)};
            it.ligand         = {SiteKind::ATOM, l};
            it.receptorAnchor = it.receptor;
            it.ligandAnchor   = it.ligand;
            it.distance       = dist;
            it.angle          = angle;
            it.center         = midpoint(ligConf.position(l), centre);
            table.append(it);
            continue;
        }

        const AtomIndex r = receptor.pointAtom(point);
        const Features rf = recSites.features(r);

        // Metal: sulfonamide nitrogen, then any ligand acceptor
        if (settings.detects(InteractionKind::METAL) && rf.has(Feature::METAL))
        {
            if (lf.has(Feature::SULFONAMIDE_N) && dist < p.Dist_Metal)
                atomPair(InteractionKind::METAL, r, l, dist);
            if (lf.has(Feature::ACCEPTOR) && dist <= p.Dist_Metal && dist >= p.dist_Metal)
                atomPair(InteractionKind::METAL, r, l, dist);
        }

        const bool whbondRange = !(dist < p.dist_WHBond || dist > p.Dist_WHBond);

        if (lf.has(Feature::ACCEPTOR))
        {
            if (settings.detects(InteractionKind::HBOND_PROT) && rf.has(Feature::DONOR)
                    && dist <= p.Dist_H && dist >= p.dist_H)
                hydrogenBonds(InteractionKind::HBOND_PROT, r, recTop, recConf, r, l, dist, p.Angl_H, p.AngT_H);
            if (settings.detects(InteractionKind::WHBOND_PROT) && rf.has(Feature::WEAK_DONOR) && whbondRange)
                hydrogenBonds(InteractionKind::WHBOND_PROT, r, recTop, recConf, r, l, dist, p.Angl_WHBond, p.AngT_WHBond);
        }
        if (lf.has(Feature::WEAK_ACCEPTOR) && settings.detects(InteractionKind::WHBOND_PROT)
                && (rf.has(Feature::WEAK_DONOR) || rf.has(Feature::DONOR)) && whbondRange)
            hydrogenBonds(InteractionKind::WHBOND_PROT, r, recTop, recConf, r, l, dist, p.Angl_WHBond, p.AngT_WHBond);

        if (lf.has(Feature::DONOR))
        {
            if (settings.detects(InteractionKind::HBOND_LIG) && rf.has(Feature::ACCEPTOR)
                    && dist <= p.Dist_H && dist >= p.dist_H)
                hydrogenBonds(InteractionKind::HBOND_LIG, l, ligTop, ligConf, r, l, dist, p.Angl_H, p.AngT_H);
            if (settings.detects(InteractionKind::WHBOND_LIG) && rf.has(Feature::WEAK_ACCEPTOR) && whbondRange)
                hydrogenBonds(InteractionKind::WHBOND_LIG, l, ligTop, ligConf, r, l, dist, p.Angl_WHBond, p.AngT_WHBond);
        }
        if (lf.has(Feature::WEAK_DONOR) && settings.detects(InteractionKind::WHBOND_LIG)
                && (rf.has(Feature::ACCEPTOR) || rf.has(Feature::WEAK_ACCEPTOR)) && whbondRange)
            hydrogenBonds(InteractionKind::WHBOND_LIG, l, ligTop, ligConf, r, l, dist, p.Angl_WHBond, p.AngT_WHBond);

        const bool ionicRange = !(dist > p.Dist_Ionic || dist < p.dist_Ionic);
        if (settings.detects(InteractionKind::IONIC_PROT) && lf.has(Feature::ANION)
                && rf.has(Feature::CATION) && !rf.has(Feature::METAL) && ionicRange)
            atomPair(InteractionKind::IONIC_PROT, r, l, dist);
        if (lf.has(Feature::CATION) && settings.detects(InteractionKind::IONIC_LIG)
                && rf.has(Feature::ANION) && ionicRange)
            atomPair(InteractionKind::IONIC_LIG, r, l, dist);

        // Hydrophobic candidate: best one per receptor residue
        if (!settings.detects(InteractionKind::HYDROPHOBIC)) continue;
        if (!lf.has(Feature::HYDROPHOBIC) || !rf.has(Feature::HYDROPHOBIC)) continue;
        if (lf.has(Feature::AROMATIC) && rf.has(Feature::AROMATIC)) continue;
        if (dist < p.dist_Hyd || dist > p.Dist_Hyd) continue;

        if (settings.densityFilter)
        {
            // More than half of the receptor search points within 4.5 A are
            // hydrophobic atoms (ring centres count as non-hydrophobic points)
            const Vec3 pos = recConf.position(r);
            const auto neighbours = receptor.search().query({{pos.x, pos.y, pos.z}}, 4.5);
            int nbatm = 0, nbhyd = 0;
            for (const NeighborSearch::Contact& hit : neighbours)
            {
                ++nbatm;
                const std::size_t nb = static_cast<std::size_t>(hit.protein_idx);
                if (!receptor.isRingPoint(nb) && recSites.features(receptor.pointAtom(nb)).has(Feature::HYDROPHOBIC))
                    ++nbhyd;
            }
            if (nbatm == 0 || (100.0 * nbhyd / nbatm) <= 50.0) continue;
        }

        const ResidueIndex residue = recTop.atomResidue(r);
        const auto found = hydrophobics.find(residue);
        if (found == hydrophobics.end()) hydrophobics.emplace(residue, Best{r, l, dist});
        else if (dist < found->second.dist) found->second = Best{r, l, dist};
    }
    flushHydrophobics();

    ////////////// Hydrophobic contacts between aromatic ring atoms //////////////
    if (settings.detects(InteractionKind::HYDROPHOBIC))
    {
        for (std::size_t lr = 0; lr < ligand.rings().numRings(); ++lr)
        {
            const Vec3 ligCentre = ligand.rings().centroid(lr);
            const double ligRadius = ringRadius(ligSites, ligand.rings(), ligConf, lr);

            for (std::size_t rr = 0; rr < receptor.rings().numRings(); ++rr)
            {
                if (distanceBetween(ligCentre, receptor.rings().centroid(rr))
                        > p.Dist_Hyd + ligRadius + ringRadius(recSites, receptor.rings(), recConf, rr))
                    continue;

                for (const AtomIndex l : ringAtoms(ligSites, lr))
                {
                    if (!ligSites.features(l).has(Feature::HYDROPHOBIC)) continue;
                    for (const AtomIndex r : ringAtoms(recSites, rr))
                    {
                        if (!recSites.features(r).has(Feature::HYDROPHOBIC)) continue;
                        const double d = distanceBetween(ligConf.position(l), recConf.position(r));
                        if (d >= p.dist_Hyd && d <= p.Dist_Hyd) atomPair(InteractionKind::HYDROPHOBIC, r, l, d);
                    }
                }
            }
        }
    }

    /////////////////// Ligand rings: pi-cation and stackings ///////////////////
    for (std::size_t lr = 0; lr < ligand.rings().numRings(); ++lr)
    {
        const Vec3 ligCentre = ligand.rings().centroid(lr);
        const Vec3 ligNormal = ligand.rings().normalPoint(lr);

        auto hits = receptor.search().query({{ligCentre.x, ligCentre.y, ligCentre.z}},
                                            std::max(1.5 * maxAllowed, 10.0));
        std::sort(hits.begin(), hits.end(), [](const NeighborSearch::Contact& a, const NeighborSearch::Contact& b) {
            return a.protein_idx < b.protein_idx;
        });

        std::vector<std::size_t> receptorRings;
        for (const NeighborSearch::Contact& hit : hits)
        {
            const std::size_t point = static_cast<std::size_t>(hit.protein_idx);
            const double dist = std::sqrt(hit.distance_squared);

            if (receptor.isRingPoint(point))
            {
                if (dist >= minAllowed && dist <= 10.0) receptorRings.push_back(receptor.pointRing(point));
                continue;
            }

            const AtomIndex r = receptor.pointAtom(point);
            if (settings.detects(InteractionKind::PI_CATION) && recSites.features(r).has(Feature::CATION)
                    && dist <= p.Dist_PiCation && dist >= minAllowed)
            {
                const double angle = angleAt(ligCentre, ligNormal, recConf.position(r));
                if (normalAngleWithin(angle, p.Angl_PiCation, p.AngT_PiCation, true))
                {
                    Interaction it;
                    it.kind           = InteractionKind::PI_CATION;
                    it.receptor       = {SiteKind::ATOM, r};
                    it.ligand         = {SiteKind::RING, static_cast<std::uint32_t>(lr)};
                    it.receptorAnchor = it.receptor;
                    it.ligandAnchor   = it.ligand;
                    it.distance       = dist;
                    it.angle          = angle;
                    it.center         = midpoint(ligCentre, recConf.position(r));
                    table.append(it);
                }
            }
        }
        std::sort(receptorRings.begin(), receptorRings.end());
        receptorRings.erase(std::unique(receptorRings.begin(), receptorRings.end()), receptorRings.end());

        const auto ligAtoms = ringAtoms(ligSites, lr);
        for (const std::size_t rr : receptorRings)
        {
            const Vec3 recCentre = receptor.rings().centroid(rr);
            const double centreDist = distanceBetween(recCentre, ligCentre);
            if (centreDist > maxAllowed) continue;

            const auto recAtoms = ringAtoms(recSites, rr);
            bool face = false;
            int edge = 0;
            bool abort = false;
            double faceAngle = -10000.0;
            double edgeAngle = -10000.0;

            for (std::size_t i = 0; i < ligAtoms.size() && !abort; ++i)
            {
                if (!ligSites.features(ligAtoms[i]).has(Feature::CARBON)) continue;
                const Vec3 aL = ligConf.position(ligAtoms[i]);
                const Vec3 nL = ligand.rings().atomNormalPoint(lr, i);

                for (std::size_t j = 0; j < recAtoms.size(); ++j)
                {
                    if (!recSites.features(recAtoms[j]).has(Feature::CARBON)) continue;
                    const Vec3 aP = recConf.position(recAtoms[j]);
                    const double d = distanceBetween(aL, aP);
                    if (d > p.Dist_Arom * 3)
                    {
                        abort = true;
                        break;
                    }

                    const Vec3 nP = receptor.rings().atomNormalPoint(rr, j);
                    const double cosine = (aL.x - nL.x) * (aP.x - nP.x) +
                                          (aL.y - nL.y) * (aP.y - nP.y) +
                                          (aL.z - nL.z) * (aP.z - nP.z);
                    const double ang = std::acos(std::clamp(cosine, -1.0, 1.0));

                    if (d < p.Dist_Arom && d > p.dist_Arom)
                    {
                        if (stackingWindow(ang, p.Angl_AromFF, p.AngT_AromFF))
                        {
                            face = true;
                            faceAngle = ang;
                        }
                        if (stackingWindow(ang, p.Angl_AromEF, p.AngT_AromEF))
                        {
                            ++edge;
                            edgeAngle = ang;
                        }
                    }
                }
            }

            InteractionKind kind;
            double angle;
            if (face && settings.detects(InteractionKind::AR_FACE_FACE))
            {
                kind = InteractionKind::AR_FACE_FACE;
                angle = faceAngle;
            }
            else if (edge > 5 && settings.detects(InteractionKind::AR_EDGE_FACE))
            {
                kind = InteractionKind::AR_EDGE_FACE;
                angle = edgeAngle;
            }
            else continue;

            Interaction it;
            it.kind           = kind;
            it.receptor       = {SiteKind::RING, static_cast<std::uint32_t>(rr)};
            it.ligand         = {SiteKind::RING, static_cast<std::uint32_t>(lr)};
            it.receptorAnchor = it.receptor;
            it.ligandAnchor   = it.ligand;
            it.distance       = centreDist;
            it.angle          = angle;
            it.center         = midpoint(ligCentre, recCentre);
            table.append(it);
        }
    }

    return table;
}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// FILTERS /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

InteractionTable mergeStackings(const InteractionTable& input, const ReceptorFrame& receptor,
                                const LigandFrame& ligand, StackMerge mode)
{
    const ICCore::SiteIndex& recSites = receptor.sites();
    const ICCore::SiteIndex& ligSites = ligand.sites();

    // Ligand fused systems over all ligand aromatic rings
    std::vector<std::span<const AtomIndex>> ligRings;
    for (std::size_t r = 0; r < ligand.rings().numRings(); ++r) ligRings.push_back(ringAtoms(ligSites, r));
    const std::vector<std::size_t> ligSystem = fusedSystems(ligRings);

    // Stackings per (ligand system, receptor residue, kind), in table order
    std::map<std::tuple<std::size_t, ResidueIndex, InteractionKind>, std::size_t> groupIndex;
    std::vector<std::vector<std::size_t>> groups;
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        const Interaction it = input.get(i);
        if (it.kind != InteractionKind::AR_FACE_FACE && it.kind != InteractionKind::AR_EDGE_FACE) continue;
        if (it.receptorAnchor.kind != SiteKind::RING || it.ligandAnchor.kind != SiteKind::RING) continue;

        const ResidueIndex residue = recSites.topology().atomResidue(ringAtoms(recSites, it.receptorAnchor.index)[0]);
        const auto key = std::make_tuple(ligSystem[it.ligandAnchor.index], residue, it.kind);
        const auto found = groupIndex.emplace(key, groups.size());
        if (found.second) groups.emplace_back();
        groups[found.first->second].push_back(i);
    }

    std::vector<bool> hidden(input.size(), false);
    struct Merged { Interaction interaction; std::vector<AtomIndex> recAtoms, ligAtoms; std::vector<std::uint32_t> sources; };
    std::vector<Merged> merged;

    for (const std::vector<std::size_t>& members : groups)
    {
        if (members.size() < 2) continue;

        // Receptor side split into fused systems
        std::vector<std::uint32_t> protRings;
        for (const std::size_t idx : members)
        {
            const std::uint32_t ring = input.get(idx).receptorAnchor.index;
            if (std::find(protRings.begin(), protRings.end(), ring) == protRings.end()) protRings.push_back(ring);
        }
        std::vector<std::span<const AtomIndex>> protRingAtoms;
        for (const std::uint32_t ring : protRings) protRingAtoms.push_back(ringAtoms(recSites, ring));
        const std::vector<std::size_t> protSystem = fusedSystems(protRingAtoms);

        std::map<std::size_t, std::vector<std::size_t>> subGroups;
        for (const std::size_t idx : members)
        {
            const std::uint32_t ring = input.get(idx).receptorAnchor.index;
            const std::size_t pos = static_cast<std::size_t>(std::find(protRings.begin(), protRings.end(), ring) - protRings.begin());
            subGroups[protSystem[pos]].push_back(idx);
        }

        for (const auto& sub : subGroups)
        {
            const std::vector<std::size_t>& stack = sub.second;
            if (stack.size() < 2) continue;

            // Closest ring pair (first one on ties)
            std::size_t best = stack.front();
            for (const std::size_t idx : stack)
                if (input.distance(idx) < input.distance(best)) best = idx;
            const Interaction bestIt = input.get(best);

            if (mode == StackMerge::CLOSEST || bestIt.kind == InteractionKind::AR_EDGE_FACE)
            {
                for (const std::size_t idx : stack)
                    if (idx != best) hidden[idx] = true;
                continue;
            }

            // CENTER, Face/Face: planes fitted on all the stacking rings of each side
            std::vector<std::uint32_t> ringsL, ringsP;
            for (const std::size_t idx : stack)
            {
                const Interaction it = input.get(idx);
                if (std::find(ringsL.begin(), ringsL.end(), it.ligandAnchor.index) == ringsL.end()) ringsL.push_back(it.ligandAnchor.index);
                if (std::find(ringsP.begin(), ringsP.end(), it.receptorAnchor.index) == ringsP.end()) ringsP.push_back(it.receptorAnchor.index);
            }
            Merged m;
            for (const std::uint32_t ring : ringsL)
                for (const AtomIndex a : ringAtoms(ligSites, ring))
                    if (std::find(m.ligAtoms.begin(), m.ligAtoms.end(), a) == m.ligAtoms.end()) m.ligAtoms.push_back(a);
            for (const std::uint32_t ring : ringsP)
                for (const AtomIndex a : ringAtoms(recSites, ring))
                    if (std::find(m.recAtoms.begin(), m.recAtoms.end(), a) == m.recAtoms.end()) m.recAtoms.push_back(a);

            std::vector<Vec3> ligPoints, recPoints;
            for (const AtomIndex a : m.ligAtoms) ligPoints.push_back(ligand.conformation().position(a));
            for (const AtomIndex a : m.recAtoms) recPoints.push_back(receptor.conformation().position(a));
            Vec3 centroidL, centroidP, normalL, normalP;
            fitPlane(ligPoints, centroidL, normalL);
            fitPlane(recPoints, centroidP, normalP);

            // Angle between the planes, on the same side of 90 degrees as the closest pair
            const double cosAng = std::fabs(normalL.x*normalP.x + normalL.y*normalP.y + normalL.z*normalP.z);
            double angle = std::acos(std::min(1.0, cosAng));
            if (bestIt.angle > M_PI / 2) angle = M_PI - angle;

            m.interaction.kind           = InteractionKind::AR_FACE_FACE;
            m.interaction.receptorAnchor = bestIt.receptorAnchor;
            m.interaction.ligandAnchor   = bestIt.ligandAnchor;
            m.interaction.distance       = distanceBetween(centroidL, centroidP);
            m.interaction.angle          = angle;
            m.interaction.center         = midpoint(centroidL, centroidP);
            for (const std::size_t idx : stack)
            {
                hidden[idx] = true;
                m.sources.push_back(static_cast<std::uint32_t>(idx));
            }
            merged.push_back(std::move(m));
        }
    }

    InteractionTable output;
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        if (hidden[i]) continue;
        Interaction it = input.get(i);
        if (it.receptor.kind == SiteKind::ATOM_SET) it.receptor.index = output.addAtomSet(input.atomSet(it.receptor.index));
        if (it.ligand.kind == SiteKind::ATOM_SET)   it.ligand.index   = output.addAtomSet(input.atomSet(it.ligand.index));
        const std::uint32_t source = static_cast<std::uint32_t>(i);
        output.append(it, {&source, 1});
    }
    for (Merged& m : merged)
    {
        m.interaction.receptor = {SiteKind::ATOM_SET, output.addAtomSet(m.recAtoms)};
        m.interaction.ligand   = {SiteKind::ATOM_SET, output.addAtomSet(m.ligAtoms)};
        output.append(m.interaction, m.sources);
    }
    return output;
}

InteractionTable clusterHydrophobic(const InteractionTable& input, const ReceptorFrame& receptor,
                                    const LigandFrame& ligand)
{
    struct Entry
    {
        Interaction                interaction;
        long                       point;
        long                       mergedTo = -1;
        std::vector<std::uint32_t> sources;
    };

    std::vector<Entry> list;
    list.reserve(input.size());
    for (std::size_t i = 0; i < input.size(); ++i)
        list.push_back({input.get(i), static_cast<long>(i), -1, {static_cast<std::uint32_t>(i)}});

    auto recPos = [&](const Entry& e) { return receptor.conformation().position(e.interaction.receptor.index); };
    auto ligPos = [&](const Entry& e) { return ligand.conformation().position(e.interaction.ligand.index); };

    // Greedy pairwise merging of hydrophobic contacts whose midpoints are
    // closer than 1 A, repeated until stable (the legacy mergeInteractions)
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
                if (pj.interaction.kind != InteractionKind::HYDROPHOBIC || pj.mergedTo != -1 || pi.point == pj.point) continue;
                if (distanceWithin(pi.interaction.center, pj.interaction.center, 1.1) > 1) continue;

                modified = true;
                const long n = static_cast<long>(origSize + fresh.size());
                const Vec3 centre = midpoint(pj.interaction.center, pi.interaction.center);

                Entry m;
                m.interaction.kind     = InteractionKind::HYDROPHOBIC;
                m.interaction.receptor = distanceBetween(centre, recPos(pi)) < distanceBetween(centre, recPos(pj))
                                       ? pi.interaction.receptor : pj.interaction.receptor;
                m.interaction.ligand   = distanceBetween(centre, ligPos(pi)) < distanceBetween(centre, ligPos(pj))
                                       ? pi.interaction.ligand : pj.interaction.ligand;
                m.interaction.receptorAnchor = m.interaction.receptor;
                m.interaction.ligandAnchor   = m.interaction.ligand;
                m.interaction.center   = centre;
                m.interaction.distance = pi.interaction.distance < pj.interaction.distance
                                       ? pi.interaction.distance : pj.interaction.distance;
                m.point = n;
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

    InteractionTable output;
    for (const Entry& e : list)
    {
        if (e.mergedTo != -1) continue;
        Interaction it = e.interaction;
        if (it.receptor.kind == SiteKind::ATOM_SET) it.receptor.index = output.addAtomSet(input.atomSet(it.receptor.index));
        if (it.ligand.kind == SiteKind::ATOM_SET)   it.ligand.index   = output.addAtomSet(input.atomSet(it.ligand.index));
        output.append(it, e.sources);
    }
    return output;
}

InteractionTable detect(const ReceptorFrame& receptor, const LigandFrame& ligand,
                        const DetectionSettings& settings)
{
    InteractionTable table = detectRaw(receptor, ligand, settings);
    if (settings.stackMerge != StackMerge::NONE)
        table = mergeStackings(table, receptor, ligand, settings.stackMerge);
    if (settings.clusterHydrophobic)
        table = clusterHydrophobic(table, receptor, ligand);
    return table;
}

std::vector<AtomIndex> siteAtoms(const InteractionTable& table, const SiteRef& site,
                                 const ICCore::SiteIndex& sites)
{
    switch (site.kind)
    {
    case SiteKind::ATOM:
        return {site.index};
    case SiteKind::RING:
    {
        const auto atoms = ringAtoms(sites, site.index);
        return {atoms.begin(), atoms.end()};
    }
    case SiteKind::ATOM_SET:
    {
        const auto atoms = table.atomSet(site.index);
        return {atoms.begin(), atoms.end()};
    }
    }
    return {};
}

}
