#ifndef ICCORE_PERCEPTION_H
#define ICCORE_PERCEPTION_H

#include <memory>
#include <span>
#include <string>
#include <vector>

#include "headers/ICCore/conformation.h"
#include "headers/ICCore/topology.h"

namespace ICCore
{

enum class AromaticityModel : std::uint8_t
{
    SP2_PLANAR, /*!< Every ring atom sp2 / conjugated and ring planar (default) */
    BOND_COUNT  /*!< Legacy: count ring double / aromatic bonds */
};

/** @brief Options of the perception steps, passed explicitly (no global state) */
struct PerceptionOptions
{
    AromaticityModel aromaticity = AromaticityModel::SP2_PLANAR;
};

/**
 * @brief Write access to the annotations of a topology under construction.
 * Given to each Perceiver by TopologyBuilder::build; the structure (atoms,
 * bonds, residues) and its graph view are already final.
 */
class AnnotationWriter
{
public:
    const Topology& topology() const { return topology_; }

    void       setAtomFlag(AtomIndex atom, AtomFlag flag, bool on = true);
    void       setPerceivedCharge(AtomIndex atom, std::int8_t charge);
    void       setResidueClass(ResidueIndex residue, ResidueClass residueClass, AnnotationSource source);
    GroupIndex addGroup(AtomGroup group, std::span<const AtomIndex> atoms);

private:
    friend class TopologyBuilder;
    explicit AnnotationWriter(Topology& topology) : topology_(topology) {}

    Topology& topology_;
};

/**
 * @brief One perception step: atom typing, rings / aromaticity, residue
 * classification, motif detection...
 *
 * Perceivers run once per topology, in pipeline order, so a step can read
 * the annotations of the previous ones.
 */
class Perceiver
{
public:
    virtual ~Perceiver() = default;

    virtual std::string      name()   const = 0;
    virtual AnnotationSource source() const = 0;

    /**
     * @param reference : reference conformation (first one of the entity),
     *        nullptr when none is given. Perceivers needing geometry must throw.
     */
    virtual void perceive(const Conformation* reference,
                          const PerceptionOptions& options,
                          AnnotationWriter& out) const = 0;
};

class PerceptionPipeline
{
public:
    PerceptionPipeline& add(std::shared_ptr<const Perceiver> perceiver);

    const std::vector<std::shared_ptr<const Perceiver>>& perceivers() const { return perceivers_; }

private:
    std::vector<std::shared_ptr<const Perceiver>> perceivers_;
};

}

#endif // ICCORE_PERCEPTION_H
