#ifndef ICCORE_CONFORMATION_H
#define ICCORE_CONFORMATION_H

#include <cstddef>
#include <span>
#include <string>
#include <utility>

#include "headers/ICCore/aligned.h"
#include "headers/ICCore/core_types.h"

namespace ICCore
{

/** @brief Where a conformation comes from */
struct ConformationInfo
{
    std::string source;      /*!< Input file */
    std::size_t record = 0;  /*!< Record index in the file (0 = first) */
    std::string name;        /*!< Molecule name given by the record */
};

/**
 * @brief One set of coordinates for the atoms of a topology.
 *
 * Coordinates are stored as a structure of arrays (x[], y[], z[], 64-byte
 * aligned), in the atom order of the topology, so that distance kernels can
 * be vectorised. A docking pose, a protein structure of an ensemble or (later)
 * an MD frame are all conformations.
 */
class Conformation
{
public:
    Conformation() = default;
    explicit Conformation(std::size_t numAtoms, ConformationInfo info = {})
        : x_(numAtoms, 0.0), y_(numAtoms, 0.0), z_(numAtoms, 0.0), info_(std::move(info)) {}

    std::size_t numAtoms() const { return x_.size(); }

    Vec3 position(AtomIndex atom) const { return {x_[atom], y_[atom], z_[atom]}; }

    void setPosition(AtomIndex atom, const Vec3& position)
    {
        x_[atom] = position.x;
        y_[atom] = position.y;
        z_[atom] = position.z;
    }

    /** @brief Coordinates along one axis, one value per atom */
    std::span<const double> xs() const { return x_; }
    std::span<const double> ys() const { return y_; }
    std::span<const double> zs() const { return z_; }

    const ConformationInfo& info() const { return info_; }
    ConformationInfo&       info()       { return info_; }

private:
    AlignedVector<double> x_;
    AlignedVector<double> y_;
    AlignedVector<double> z_;
    ConformationInfo      info_;
};

}

#endif // ICCORE_CONFORMATION_H
