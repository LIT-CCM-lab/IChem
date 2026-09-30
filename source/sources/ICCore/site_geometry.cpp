#include "headers/ICCore/site_geometry.h"

#include <cmath>

namespace ICCore
{

Vec3 normalPointAt(const Vec3& origin, const Vec3& b, const Vec3& c)
{
    // Same operations, in the same order, as ICMole's Coords::getNormal
    const Vec3 v1{b.x - origin.x, b.y - origin.y, b.z - origin.z};
    const Vec3 v2{c.x - origin.x, c.y - origin.y, c.z - origin.z};
    const Vec3 cross{v1.y * v2.z - v1.z * v2.y,
                     v1.z * v2.x - v1.x * v2.z,
                     v1.x * v2.y - v1.y * v2.x};
    const double norm = std::sqrt(cross.x * cross.x + cross.y * cross.y + cross.z * cross.z);
    return {cross.x / norm + origin.x, cross.y / norm + origin.y, cross.z / norm + origin.z};
}

RingGeometry::RingGeometry(const SiteIndex& sites, const Conformation& conformation)
{
    const Topology& topology = sites.topology();
    const auto rings = sites.aromaticRings();

    cx_.reserve(rings.size()); cy_.reserve(rings.size()); cz_.reserve(rings.size());
    nx_.reserve(rings.size()); ny_.reserve(rings.size()); nz_.reserve(rings.size());
    atomOffsets_.reserve(rings.size() + 1);
    atomOffsets_.push_back(0);

    for (const GroupIndex g : rings)
    {
        const auto atoms = topology.groupAtoms(g);

        // Centroid: ICMole Cycle::getFixpos (sum in ring order, then divide)
        Vec3 centre;
        for (const AtomIndex a : atoms)
        {
            const Vec3 p = conformation.position(a);
            centre.x += p.x;
            centre.y += p.y;
            centre.z += p.z;
        }
        const double n = static_cast<double>(atoms.size());
        centre = {centre.x / n, centre.y / n, centre.z / n};
        cx_.push_back(centre.x); cy_.push_back(centre.y); cz_.push_back(centre.z);

        // Atom normals: ICMole Cycle::calcVector
        for (const AtomIndex a : atoms)
        {
            const auto nbrs = topology.neighbours(a);
            Vec3 point;  // (0, 0, 0) for an atom with fewer than two bonds
            if (nbrs.size() >= 2)
                point = normalPointAt(conformation.position(a),
                                      conformation.position(nbrs[0]),
                                      conformation.position(nbrs[1]));
            ax_.push_back(point.x); ay_.push_back(point.y); az_.push_back(point.z);
        }
        atomOffsets_.push_back(static_cast<std::uint32_t>(ax_.size()));

        // Ring normal from the centroid and the first two ring atoms
        Vec3 normal;
        if (atoms.size() >= 2)
            normal = normalPointAt(centre, conformation.position(atoms[0]), conformation.position(atoms[1]));
        nx_.push_back(normal.x); ny_.push_back(normal.y); nz_.push_back(normal.z);
    }
}

}
