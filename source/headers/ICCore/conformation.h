#ifndef ICCORE_CONFORMATION_H
#define ICCORE_CONFORMATION_H

#include <cstddef>
#include <span>
#include <string>
#include <utility>
#include <vector>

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
 * Coordinates are stored contiguously (x0 y0 z0 x1 y1 z1 ...), in the atom
 * order of the topology. A docking pose, a protein structure of an ensemble or
 * (later) an MD frame are all conformations.
 */
class Conformation
{
public:
    Conformation() = default;
    explicit Conformation(std::size_t numAtoms, ConformationInfo info = {})
        : xyz_(3 * numAtoms, 0.0), info_(std::move(info)) {}

    std::size_t numAtoms() const { return xyz_.size() / 3; }

    Vec3 position(AtomIndex atom) const
    {
        const std::size_t i = 3 * static_cast<std::size_t>(atom);
        return {xyz_[i], xyz_[i + 1], xyz_[i + 2]};
    }

    void setPosition(AtomIndex atom, const Vec3& position)
    {
        const std::size_t i = 3 * static_cast<std::size_t>(atom);
        xyz_[i]     = position.x;
        xyz_[i + 1] = position.y;
        xyz_[i + 2] = position.z;
    }

    /** @brief All coordinates, 3 values per atom */
    std::span<const double> coordinates() const { return xyz_; }

    const ConformationInfo& info() const { return info_; }
    ConformationInfo&       info()       { return info_; }

private:
    std::vector<double> xyz_;
    ConformationInfo    info_;
};

}

#endif // ICCORE_CONFORMATION_H
