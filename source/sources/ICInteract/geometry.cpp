#include "headers/ICInteract/geometry.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace ICInteract
{

double distanceBetween(const Vec3& a, const Vec3& b)
{
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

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

double angleAt(const Vec3& o, const Vec3& c1, const Vec3& c2)
{
    const double a1 = std::sqrt((o.x - c1.x) * (o.x - c1.x) + (o.y - c1.y) * (o.y - c1.y) + (o.z - c1.z) * (o.z - c1.z))
                    * std::sqrt((o.x - c2.x) * (o.x - c2.x) + (o.y - c2.y) * (o.y - c2.y) + (o.z - c2.z) * (o.z - c2.z));
    const double cosine = ((c1.x - o.x) * (c2.x - o.x) + (c1.y - o.y) * (c2.y - o.y) + (c1.z - o.z) * (c2.z - o.z)) / a1;
    return std::acos(std::clamp(cosine, -1.0, 1.0));
}

Vec3 midpoint(const Vec3& a, const Vec3& b)
{
    return {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
}

bool inWindow(double angle, double median, double tolerance)
{
    return !(angle <= median - tolerance || angle >= median + tolerance);
}

bool normalAngleWithin(double angle, double median, double tolerance, bool inclusive)
{
    const auto within = [&](double a) {
        return inclusive ? (a >= median - tolerance && a <= median + tolerance)
                         : (a >  median - tolerance && a <  median + tolerance);
    };
    return within(angle) || within(M_PI - angle);
}

bool stackingWindow(double angle, double median, double tolerance)
{
    return (angle > median - tolerance && angle < median + tolerance) ||
           (angle > M_PI + median - tolerance && angle < M_PI + median + tolerance) ||
           (angle > median - tolerance - M_PI && angle < median + tolerance - M_PI);
}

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

}
