// Unit tests of ICCore::PointGrid and its distance kernels: the same points
// and the same squared distances, bit for bit, as a brute-force search and as
// the nanoflann KD-tree (ICCore::NeighborSearch).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include "headers/ICCore/neighbor_search.h"
#include "headers/ICCore/point_grid.h"

using ICCore::PointGrid;
using ICCore::Vec3;

namespace
{

int failures = 0;

#define CHECK(...)                                                                     \
    do {                                                                               \
        if (!(__VA_ARGS__)) {                                                          \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #__VA_ARGS__ \
                      << std::endl;                                                    \
            ++failures;                                                                \
        }                                                                              \
    } while (0)

using Found = std::tuple<std::uint32_t, std::uint32_t, double>;  // query, point, d²

std::vector<Found> sorted(const std::vector<PointGrid::Hit>& hits)
{
    std::vector<Found> found;
    for (const PointGrid::Hit& h : hits) found.emplace_back(h.query, h.point, h.distanceSquared);
    std::sort(found.begin(), found.end());
    return found;
}

/** @brief Every (query, point) with d² < r², d² as nanoflann sums it */
std::vector<Found> bruteForce(const std::vector<Vec3>& points, const std::vector<Vec3>& queries, double radius)
{
    std::vector<Found> found;
    const double r2 = radius * radius;
    for (std::uint32_t q = 0; q < queries.size(); ++q)
        for (std::uint32_t p = 0; p < points.size(); ++p)
        {
            const double d[3] = {queries[q].x - points[p].x, queries[q].y - points[p].y, queries[q].z - points[p].z};
            double d2 = 0.0;
            for (const double di : d) d2 += di * di;  // file compiled without fused multiply-add
            if (d2 < r2) found.emplace_back(q, p, d2);
        }
    std::sort(found.begin(), found.end());
    return found;
}

std::vector<Found> kdTree(const std::vector<Vec3>& points, const std::vector<Vec3>& queries, double radius)
{
    std::vector<std::array<double, 3>> cloud, asked;
    for (const Vec3& p : points)  cloud.push_back({p.x, p.y, p.z});
    for (const Vec3& q : queries) asked.push_back({q.x, q.y, q.z});
    ICCore::NeighborSearch search;
    search.build(cloud);
    std::vector<Found> found;
    for (const auto& c : search.query(asked, radius))
        found.emplace_back(static_cast<std::uint32_t>(c.ligand_idx), static_cast<std::uint32_t>(c.protein_idx),
                           c.distance_squared);
    std::sort(found.begin(), found.end());
    return found;
}

void compareSearches(const std::vector<Vec3>& points, const std::vector<Vec3>& queries, double radius,
                     double cellSize, const char* what)
{
    const PointGrid grid(points, cellSize);
    CHECK(grid.size() == points.size());
    std::vector<PointGrid::Hit> hits;
    for (std::uint32_t q = 0; q < queries.size(); ++q) grid.search(queries[q], radius, q, hits);
    const std::vector<Found> actual = sorted(hits);
    const std::vector<Found> expected = bruteForce(points, queries, radius);
    if (actual != expected)
        std::cerr << what << ": " << actual.size() << " found, " << expected.size() << " expected" << std::endl;
    CHECK(actual == expected);
    if (!points.empty()) CHECK(kdTree(points, queries, radius) == expected);
}

/** @brief Uniform, clustered, flat, degenerate and very spread clouds, several radii and cell sizes */
void testClouds()
{
    std::mt19937_64 random(20261009);
    std::uniform_real_distribution<double> box(-25.0, 25.0), unit(-1.0, 1.0);

    std::vector<std::vector<Vec3>> clouds(6);
    for (int i = 0; i < 3000; ++i) clouds[0].push_back({box(random), box(random), box(random)});
    for (int c = 0; c < 20; ++c)
    {
        const Vec3 centre{box(random), box(random), box(random)};
        for (int i = 0; i < 80; ++i)
            clouds[1].push_back({centre.x + 2 * unit(random), centre.y + 2 * unit(random), centre.z + 2 * unit(random)});
    }
    for (int i = 0; i < 500; ++i) clouds[2].push_back({box(random), box(random), 3.0});
    for (int i = 0; i < 50; ++i)  clouds[3].push_back({1.5, -2.5, 7.0});
    for (int i = 0; i < 400; ++i) clouds[4].push_back({box(random), box(random), box(random)});
    clouds[4].push_back({1e4, -1e4, 5e3});  // far outlier: larger cells
    // Coordinates on a 0.5 Angstrom lattice: many distances equal to the radius
    for (int i = 0; i < 1000; ++i)
        clouds[5].push_back({0.5 * std::floor(box(random)), 0.5 * std::floor(box(random)), 0.5 * std::floor(box(random))});

    std::vector<Vec3> queries;
    for (int i = 0; i < 200; ++i) queries.push_back({1.2 * box(random), 1.2 * box(random), 1.2 * box(random)});
    for (int i = 0; i < 50; ++i)  queries.push_back(clouds[5][static_cast<std::size_t>(i)]);
    queries.push_back({1e6, 1e6, 1e6});
    queries.push_back({-1e6, 0, 0});

    for (std::size_t c = 0; c < clouds.size(); ++c)
        for (const double radius : {0.5, 1.5, 2.8, 4.0, 4.500001, 6.0})
            for (const double cell : {1.0, 4.0, 7.5})
                compareSearches(clouds[c], queries, radius, cell, ("cloud " + std::to_string(c)).c_str());

    compareSearches({}, queries, 4.0, 4.0, "empty");
}

/** @brief A point exactly at the radius is not found, one just inside is */
void testBoundary()
{
    const double r = 4.5;
    const std::vector<Vec3> points{{r, 0, 0}, {std::nextafter(r, 0.0), 0, 0}, {0, -r, 0}, {0, 0, std::nextafter(-r, 0.0)}};
    const PointGrid grid(points, 4.0);
    std::vector<PointGrid::Hit> hits;
    grid.search({0, 0, 0}, r, 0, hits);
    const std::vector<Found> found = sorted(hits);
    CHECK(found.size() == 2);
    CHECK(found.size() == 2 && std::get<1>(found[0]) == 1 && std::get<1>(found[1]) == 3);
}

/** @brief The AVX2 kernel gives the scalar kernel's points and squared distances */
void testKernels()
{
    namespace simd = ICCore::simd;
    const simd::WithinFunction avx2 = simd::withinAvx2();
    std::cout << "distance kernel used: " << simd::withinName() << (avx2 ? " (AVX2 available)" : " (no AVX2)")
              << std::endl;
    if (avx2 == nullptr) return;

    std::mt19937_64 random(7);
    std::uniform_real_distribution<double> coordinate(-10.0, 10.0), radius(0.1, 9.0);
    for (int trial = 0; trial < 2000; ++trial)
    {
        const std::size_t n = static_cast<std::size_t>(trial % 41);
        std::vector<double> xs(n), ys(n), zs(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            xs[i] = coordinate(random);
            ys[i] = coordinate(random);
            zs[i] = coordinate(random);
        }
        const double qx = coordinate(random), qy = coordinate(random), qz = coordinate(random);
        const double r2 = radius(random) * radius(random);

        std::vector<std::uint32_t> f1(n + 1), f2(n + 1);
        std::vector<double> d1(n + 1), d2(n + 1);
        const std::size_t k1 = simd::withinScalar(qx, qy, qz, r2, xs.data(), ys.data(), zs.data(), n, f1.data(), d1.data());
        const std::size_t k2 = avx2(qx, qy, qz, r2, xs.data(), ys.data(), zs.data(), n, f2.data(), d2.data());
        CHECK(k1 == k2);
        for (std::size_t j = 0; j < std::min(k1, k2); ++j)
        {
            CHECK(f1[j] == f2[j]);
            CHECK(std::memcmp(&d1[j], &d2[j], sizeof(double)) == 0);
        }
    }
}

}

int main()
{
    testClouds();
    testBoundary();
    testKernels();

    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " check(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] point grid, distance kernels" << std::endl;
    return EXIT_SUCCESS;
}
