#include "headers/ICCore/point_grid.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace ICCore
{

namespace
{

/** @brief Points per kernel call: room for the found points on the stack */
constexpr std::size_t CHUNK = 256;

/** @brief Margin of the cell range of a query: points at the radius are always in it, whatever the rounding */
constexpr double CELL_MARGIN = 1e-6;

}

PointGrid::PointGrid(std::span<const Vec3> points, double cellSize)
{
    if (points.empty()) return;

    Vec3 lo = points[0], hi = points[0];
    for (const Vec3& p : points)
    {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }

    // Cells of the bounding box; larger cells when the points are spread
    // over far more cells than there are points
    double cell = cellSize > 0 ? cellSize : 1.0;
    const double maxCells = 8.0 * static_cast<double>(points.size()) + 64.0;
    while (true)
    {
        const double cx = std::floor((hi.x - lo.x) / cell) + 1;
        const double cy = std::floor((hi.y - lo.y) / cell) + 1;
        const double cz = std::floor((hi.z - lo.z) / cell) + 1;
        if (cx * cy * cz <= maxCells)
        {
            nx_ = static_cast<long>(cx);
            ny_ = static_cast<long>(cy);
            nz_ = static_cast<long>(cz);
            break;
        }
        cell *= 2;
    }
    cell_    = cell;
    inverse_ = 1.0 / cell;
    origin_  = lo;

    auto cellIndex = [&](const Vec3& p) {
        const auto axis = [&](double c, double o, long n) {
            const long i = static_cast<long>(std::floor((c - o) * inverse_));
            return std::clamp(i, 0L, n - 1);
        };
        return static_cast<std::size_t>(axis(p.x, origin_.x, nx_)
                                         + nx_ * (axis(p.y, origin_.y, ny_) + ny_ * axis(p.z, origin_.z, nz_)));
    };

    // Counting sort of the points by cell
    std::vector<std::size_t> cellOf(points.size());
    cellStart_.assign(static_cast<std::size_t>(nx_ * ny_ * nz_) + 1, 0);
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        cellOf[i] = cellIndex(points[i]);
        ++cellStart_[cellOf[i] + 1];
    }
    for (std::size_t c = 1; c < cellStart_.size(); ++c) cellStart_[c] += cellStart_[c - 1];

    std::vector<std::uint32_t> next(cellStart_.begin(), cellStart_.end() - 1);
    xs_.resize(points.size());
    ys_.resize(points.size());
    zs_.resize(points.size());
    index_.resize(points.size());
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        const std::uint32_t k = next[cellOf[i]]++;
        xs_[k]    = points[i].x;
        ys_[k]    = points[i].y;
        zs_[k]    = points[i].z;
        index_[k] = static_cast<std::uint32_t>(i);
    }
}

void PointGrid::search(const Vec3& point, double radius, std::uint32_t query, std::vector<Hit>& hits) const
{
    if (index_.empty()) return;

    // Cells along one axis within reach of the point, clamped to the grid
    const double reach = radius + CELL_MARGIN;
    auto range = [&](double c, double o, long n, long& first, long& last) {
        const double a = std::floor((c - reach - o) * inverse_);
        const double b = std::floor((c + reach - o) * inverse_);
        if (!(b >= 0) || !(a <= static_cast<double>(n - 1))) return false;
        first = a < 0 ? 0 : static_cast<long>(a);
        last  = b > static_cast<double>(n - 1) ? n - 1 : static_cast<long>(b);
        return true;
    };
    long x0, x1, y0, y1, z0, z1;
    if (!range(point.x, origin_.x, nx_, x0, x1) || !range(point.y, origin_.y, ny_, y0, y1)
        || !range(point.z, origin_.z, nz_, z0, z1))
        return;

    const double radiusSquared = radius * radius;
    const simd::WithinFunction within = simd::within();
    std::array<std::uint32_t, CHUNK> found;
    std::array<double, CHUNK>        squared;

    // Cells along x are contiguous: one range of points per (y, z) row
    for (long z = z0; z <= z1; ++z)
        for (long y = y0; y <= y1; ++y)
        {
            const auto row   = static_cast<std::size_t>(nx_ * (y + ny_ * z));
            const std::uint32_t begin = cellStart_[row + static_cast<std::size_t>(x0)];
            const std::uint32_t end   = cellStart_[row + static_cast<std::size_t>(x1) + 1];
            for (std::uint32_t start = begin; start < end; start += CHUNK)
            {
                const std::size_t n = std::min<std::size_t>(CHUNK, end - start);
                const std::size_t k = within(point.x, point.y, point.z, radiusSquared,
                                             xs_.data() + start, ys_.data() + start, zs_.data() + start, n,
                                             found.data(), squared.data());
                for (std::size_t j = 0; j < k; ++j) hits.push_back({index_[start + found[j]], query, squared[j]});
            }
        }
}

}
