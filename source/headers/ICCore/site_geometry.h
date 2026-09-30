#ifndef ICCORE_SITE_GEOMETRY_H
#define ICCORE_SITE_GEOMETRY_H

#include <cstddef>
#include <cstdint>
#include <vector>

#include "headers/ICCore/aligned.h"
#include "headers/ICCore/conformation.h"
#include "headers/ICCore/sites.h"

namespace ICCore
{

/**
 * @brief Geometry of the aromatic rings of a site index in one conformation.
 *
 * Computed with the arithmetic of ICMole's Cycle (getFixpos, calcVector), so
 * that the native interaction detection reproduces the legacy decisions
 * exactly:
 *  - centroid: mean of the ring atoms, summed in ring atom order;
 *  - ring normal: unit normal of (atom 0 - centroid) x (atom 1 - centroid);
 *  - atom normals: for each ring atom, unit normal of the vectors to its first
 *    two bonded atoms (neighbour order), (0, 0, 0) when it has fewer.
 * Normals are stored as points (origin + unit normal), as ICMole does.
 * Storage is a structure of arrays.
 */
class RingGeometry
{
public:
    RingGeometry(const SiteIndex& sites, const Conformation& conformation);

    /** @brief Number of aromatic rings (same order as SiteIndex::aromaticRings) */
    std::size_t numRings() const { return cx_.size(); }

    Vec3 centroid(std::size_t ring) const { return {cx_[ring], cy_[ring], cz_[ring]}; }

    /** @brief Centroid + unit ring normal */
    Vec3 normalPoint(std::size_t ring) const { return {nx_[ring], ny_[ring], nz_[ring]}; }

    /** @brief Ring atom k + its unit normal (k in the ring atom order) */
    Vec3 atomNormalPoint(std::size_t ring, std::size_t k) const
    {
        const std::size_t i = atomOffsets_[ring] + k;
        return {ax_[i], ay_[i], az_[i]};
    }

private:
    AlignedVector<double>      cx_, cy_, cz_;
    AlignedVector<double>      nx_, ny_, nz_;
    std::vector<std::uint32_t> atomOffsets_;
    AlignedVector<double>      ax_, ay_, az_;
};

/** @brief Unit normal of (b - origin) x (c - origin), as a point (origin + normal): ICMole Coords::getNormal */
Vec3 normalPointAt(const Vec3& origin, const Vec3& b, const Vec3& c);

}

#endif // ICCORE_SITE_GEOMETRY_H
