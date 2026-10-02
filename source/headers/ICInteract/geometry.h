#ifndef ICINTERACT_GEOMETRY_H
#define ICINTERACT_GEOMETRY_H

#include <cstddef>
#include <span>
#include <vector>

#include "headers/ICCore/core_types.h"

/**
 * @file geometry.h
 * @brief Geometric helpers of the interaction rules.
 *
 * They repeat the arithmetic of ICMole (Coords, Cycle, Interactions)
 * operation by operation, so that the decisions taken at the thresholds are
 * the same as the legacy ones.
 */
namespace ICInteract
{

using ICCore::AtomIndex;
using ICCore::Vec3;

/** @brief Distance between two points (Coords::calcDist) */
double distanceBetween(const Vec3& a, const Vec3& b);

/** @brief Distance, or `max` as soon as one axis differs by more than `max` (Coords::calcDist(other, max)) */
double distanceWithin(const Vec3& a, const Vec3& b, double max);

/** @brief Angle at `o` between the directions to c1 and c2, in radian (Coords::calcAngle) */
double angleAt(const Vec3& o, const Vec3& c1, const Vec3& c2);

/** @brief (a + b) / 2 */
Vec3 midpoint(const Vec3& a, const Vec3& b);

/** @brief Legacy angle test: rejected when angle <= median - tolerance or angle >= median + tolerance */
bool inWindow(double angle, double median, double tolerance);

/** @brief Angle to a ring normal: the angle or its supplement within median +/- tolerance */
bool normalAngleWithin(double angle, double median, double tolerance, bool inclusive);

/** @brief Face/Face and Edge/Face window on the angle between two ring atom normals */
bool stackingWindow(double angle, double median, double tolerance);

/**
 * @brief Fused ring systems: rings sharing at least two atoms belong to the
 * same system, transitively. Returns one system id per ring.
 */
std::vector<std::size_t> fusedSystems(const std::vector<std::span<const AtomIndex>>& rings);

/**
 * @brief Least-squares plane through points: centroid and unit normal (the
 * eigenvector of the smallest eigenvalue of the covariance, cyclic Jacobi)
 */
void fitPlane(const std::vector<Vec3>& points, Vec3& centroid, Vec3& normal);

}

#endif // ICINTERACT_GEOMETRY_H
