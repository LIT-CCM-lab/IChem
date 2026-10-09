#ifndef ICCORE_POINT_GRID_H
#define ICCORE_POINT_GRID_H

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

#include "headers/ICCore/aligned.h"
#include "headers/ICCore/core_types.h"

/**
 * @file point_grid.h
 * @brief Radius search among 3D points binned in cubic cells.
 *
 * Distances are those of the nanoflann KD-tree (ICCore::NeighborSearch):
 * d² = (q.x - p.x)² + (q.y - p.y)² + (q.z - p.z)², summed in this order
 * without fused multiply-add, and a point is found when d² < radius². The
 * same points and the same d² values, bit for bit, whatever the search.
 */
namespace ICCore
{

/** @brief Cubic cells of points: built once, then searched by any number of threads */
class PointGrid
{
public:
    struct Hit
    {
        std::uint32_t point;            /*!< Index of the point in the build order */
        std::uint32_t query;            /*!< Index given with the query */
        double        distanceSquared;
    };

    PointGrid() = default;

    /** @param cellSize Edge of the cells (Angstrom), enlarged when the points are too spread */
    PointGrid(std::span<const Vec3> points, double cellSize);

    std::size_t size() const { return index_.size(); }

    /** @brief Appends the points closer than `radius` to `point`, in no given order */
    void search(const Vec3& point, double radius, std::uint32_t query, std::vector<Hit>& hits) const;

private:
    double                     cell_ = 1.0;
    double                     inverse_ = 1.0;
    Vec3                       origin_;
    long                       nx_ = 0, ny_ = 0, nz_ = 0;
    std::vector<std::uint32_t> cellStart_;  /*!< Points of cell c: [cellStart_[c], cellStart_[c + 1]) */
    AlignedVector<double>      xs_, ys_, zs_;  /*!< Points sorted by cell (cell index = x + nx (y + ny z)) */
    std::vector<std::uint32_t> index_;         /*!< Build order index of each sorted point */
};

namespace simd
{

/**
 * @brief Points i of [0, n) with d² < radiusSquared from (qx, qy, qz): writes
 * i and d² to `found` / `squared` (room for n each), returns their number.
 * In increasing i.
 */
using WithinFunction = std::size_t (*)(double qx, double qy, double qz, double radiusSquared,
                                       const double* xs, const double* ys, const double* zs, std::size_t n,
                                       std::uint32_t* found, double* squared);

std::size_t withinScalar(double qx, double qy, double qz, double radiusSquared,
                         const double* xs, const double* ys, const double* zs, std::size_t n,
                         std::uint32_t* found, double* squared);

/** @brief AVX2 version; nullptr when the build or the processor has no AVX2 */
WithinFunction withinAvx2();

/**
 * @brief The version used: AVX2 when the processor has it, unless the
 * environment variable ICHEM_SIMD is "scalar"
 */
WithinFunction within();

/** @brief "avx2" or "scalar" */
std::string_view withinName();

}

}

#endif // ICCORE_POINT_GRID_H
