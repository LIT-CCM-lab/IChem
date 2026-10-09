#ifndef ICPERCEIVE_RINGS_H
#define ICPERCEIVE_RINGS_H

#include "headers/ICCore/diagnostics.h"
#include "headers/ICCore/perception.h"

/**
 * @file rings.h
 * @brief Rings and aromaticity, as ICMole's Molecule::ringPerception and
 * addCycle find them, molecule by molecule (Topology::numMolecules):
 *  - heavy atoms outside the 2-core of the bond graph are substituents;
 *  - rings come from the reduction of the 2-core graph (vertices with two or
 *    three edges replaced by edges labelled with the atoms they stand for),
 *    in the order the reduction finds them, their atoms in atom order;
 *  - a ring is aromatic when all its atoms are sp2 (aromatic or sp2 type,
 *    double or aromatic bond; one S.3 / O.3 / N.3 lone pair donor allowed
 *    between sp2 neighbours) and it is planar (0.5 A), or with
 *    AromaticityModel::BOND_COUNT when its double / aromatic bond count is
 *    that of a benzene or 5-membered aromatic ring;
 *  - ring atoms are ring / scaffold atoms (aromatic for an aromatic ring),
 *    other heavy atoms linkers, and hydrogens follow their first neighbour.
 * The aromaticity test needs the reference conformation.
 */
namespace ICPerceive
{

class LegacyRingPerceiver final : public ICCore::Perceiver
{
public:
    explicit LegacyRingPerceiver(ICCore::Diagnostics* diagnostics = nullptr) : diagnostics_(diagnostics) {}

    std::string              name()   const override { return "Ring perception (graph reduction) and aromaticity"; }
    ICCore::AnnotationSource source() const override { return ICCore::AnnotationSource::CONNECTIVITY; }

    void perceive(const ICCore::Conformation* reference, const ICCore::PerceptionOptions& options,
                  ICCore::AnnotationWriter& out) const override;

    /** @brief The planarity of the rings, with the sp2 / planar aromaticity model */
    bool readsConformation(const ICCore::PerceptionOptions& options) const override;

    /** @brief Same aromatic rings: each ring's sp2 and planarity decision is the one of `topology` */
    bool sameResult(const ICCore::Topology& topology, const ICCore::Conformation& conformation,
                    const ICCore::PerceptionOptions& options) const override;

private:
    ICCore::Diagnostics* diagnostics_;
};

}

#endif // ICPERCEIVE_RINGS_H
