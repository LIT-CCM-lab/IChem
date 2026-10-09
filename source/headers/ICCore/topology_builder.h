#ifndef ICCORE_TOPOLOGY_BUILDER_H
#define ICCORE_TOPOLOGY_BUILDER_H

#include <memory>
#include <span>
#include <string>

#include "headers/ICCore/perception.h"

namespace ICCore
{

/** @brief One atom as given by an input file */
struct AtomInput
{
    std::string  name;
    std::string  type;                 /*!< Atom type from the file (SYBYL MOL2 type), may be empty */
    std::uint8_t atomicNumber  = 0;
    std::int32_t serial        = 0;    /*!< Atom id from the file */
    double       partialCharge = 0.0;
    double       formalCharge  = 0.0;
    ResidueIndex residue       = NO_INDEX;
};

/**
 * @brief Mutable construction of a Topology.
 *
 * Readers add chains, residues, atoms and bonds; importers that already know
 * annotations (legacy ICMole perception) may set them directly. build()
 * freezes the result, after running the perception pipeline.
 */
class TopologyBuilder
{
public:
    TopologyBuilder();

    ChainIndex   addChain(std::string name);
    /** @param placeholder Residue of the atoms the file puts in no residue (not classified) */
    ResidueIndex addResidue(std::string name, std::int32_t number, ChainIndex chain, bool placeholder = false);
    AtomIndex    addAtom(AtomInput atom);
    BondIndex    addBond(AtomIndex atom1, AtomIndex atom2, BondOrder order);

    /** @brief The atoms added from now on form a new molecule (see Topology::numMolecules) */
    void startMolecule();

    std::size_t numAtoms()    const;
    std::size_t numResidues() const;
    std::size_t numChains()   const;

    //////////////////// ANNOTATIONS KNOWN BY THE IMPORTER /////////////////////
    void       setAtomFlags(AtomIndex atom, AtomFlags flags);
    void       setResidueClass(ResidueIndex residue, ResidueClass residueClass, AnnotationSource source);
    GroupIndex addGroup(AtomGroup group, std::span<const AtomIndex> atoms);
    void       logStep(std::string name, AnnotationSource source);

    /**
     * @brief Build the indexes (graph, residues, chains), run the perception
     * pipeline and return the immutable topology. The builder is reset.
     * @param reference : reference conformation given to the perceivers (may be nullptr)
     * @throw ICCore::Error 5010501 when the reference does not match the atom count
     */
    std::shared_ptr<const Topology> build(const PerceptionPipeline& pipeline,
                                          const Conformation* reference,
                                          const PerceptionOptions& options);

    /** @brief Build without perception step */
    std::shared_ptr<const Topology> build();

private:
    std::unique_ptr<Topology> topology_;
};

}

#endif // ICCORE_TOPOLOGY_BUILDER_H
