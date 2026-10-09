#ifndef ICCORE_TOPOLOGY_H
#define ICCORE_TOPOLOGY_H

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

#include "headers/ICCore/core_types.h"

namespace ICCore
{

class AtomView;

/** @brief A residue as given by the input file, plus its perceived class */
struct Residue
{
    std::string      name;
    std::int32_t     number = 0;          /*!< Residue number given by the file */
    ChainIndex       chain  = NO_INDEX;
    ResidueClass     residueClass = ResidueClass::UNKNOWN;
    AnnotationSource classSource  = AnnotationSource::INPUT_NAME;
    bool             placeholder  = false;  /*!< Created by the reader for atoms the file puts in no residue */
};

struct Bond
{
    AtomIndex atom1 = NO_INDEX;
    AtomIndex atom2 = NO_INDEX;
    BondOrder order = BondOrder::UNKNOWN;
};

/** @brief Perceived set of atoms: a ring now, a motif (indole...) later */
struct AtomGroup
{
    GroupKind        kind    = GroupKind::RING;
    std::string      label;
    ResidueIndex     residue = NO_INDEX;  /*!< NO_INDEX when the atoms span several residues */
    AnnotationSource source  = AnnotationSource::CONNECTIVITY;
    GroupFlags       flags;
};

/** @brief One perception step that produced the annotations of a topology */
struct PerceptionStep
{
    std::string      name;
    AnnotationSource source = AnnotationSource::CONNECTIVITY;
};

/** @brief Differences between the perceived annotations of two topologies of the same identity */
struct AnnotationDifferences
{
    std::size_t atoms    = 0;  /*!< Atoms with other flags */
    std::size_t groups   = 0;  /*!< Groups (rings...) missing, or with other atoms or flags */
    std::size_t residues = 0;  /*!< Residues with another class */

    bool any() const { return atoms + groups + residues != 0; }
};

/** @brief Rows of indices stored contiguously (compressed sparse rows) */
class IndexTable
{
public:
    std::size_t numRows() const { return offsets_.size() - 1; }

    std::span<const std::uint32_t> row(std::size_t r) const
    {
        return {values_.data() + offsets_[r], values_.data() + offsets_[r + 1]};
    }

    void appendRow(std::span<const std::uint32_t> values);

    /** @brief Room for `rows` rows holding `values` values in all */
    void reserve(std::size_t rows, std::size_t values)
    {
        offsets_.reserve(rows + 1);
        values_.reserve(values);
    }

    /** @brief Rows listing the items of each row, in item order (itemRow[i] = row of item i) */
    static IndexTable fromItemRows(std::span<const std::uint32_t> itemRow, std::size_t numRows);

    /** @brief Table from its raw arrays: row r = values[offsets[r] .. offsets[r+1]) */
    static IndexTable fromParts(std::vector<std::uint32_t> offsets, std::vector<std::uint32_t> values);

private:
    std::vector<std::uint32_t> offsets_{0};
    std::vector<std::uint32_t> values_;
};

/**
 * @brief Immutable description of a molecule: atoms, bonds, residues, chains,
 * and the annotations perceived on it (atom flags, residue classes, rings).
 *
 * Built by TopologyBuilder and shared (std::shared_ptr<const Topology>) by
 * every conformation of an entity. Atom data are stored as parallel arrays
 * indexed by AtomIndex, in the input order.
 */
class Topology
{
public:
    ////////////////////////////////// SIZES ///////////////////////////////////
    std::size_t numAtoms()    const { return atomicNumber_.size(); }
    std::size_t numBonds()    const { return bonds_.size(); }
    std::size_t numResidues() const { return residues_.size(); }
    std::size_t numChains()   const { return chainNames_.size(); }
    std::size_t numGroups()   const { return groups_.size(); }

    ////////////////////////////////// ATOMS ///////////////////////////////////
    std::uint8_t       atomicNumber (AtomIndex a) const { return atomicNumber_[a]; }
    const std::string& atomName     (AtomIndex a) const { return atomName_[a]; }
    const std::string& atomType     (AtomIndex a) const { return atomType_[a]; }
    std::int32_t       atomSerial   (AtomIndex a) const { return atomSerial_[a]; }
    double             partialCharge(AtomIndex a) const { return partialCharge_[a]; }
    double             formalCharge (AtomIndex a) const { return formalCharge_[a]; }
    ResidueIndex       atomResidue  (AtomIndex a) const { return atomResidue_[a]; }
    AtomFlags          atomFlags    (AtomIndex a) const { return atomFlags_[a]; }

    /** @brief Formal charge perceived from the structure (0 when not perceived); formalCharge() is the input one */
    std::int8_t        perceivedCharge(AtomIndex a) const { return perceivedCharge_[a]; }

    AtomView atom(AtomIndex a) const;

    ////////////////////////////// BONDS / GRAPH ///////////////////////////////
    const Bond& bond(BondIndex b) const { return bonds_[b]; }

    /** @brief Bonded atoms, in bond order */
    std::span<const AtomIndex> neighbours(AtomIndex a) const { return neighbours_.row(a); }

    /** @brief Bonds of an atom, parallel to neighbours() */
    std::span<const BondIndex> atomBonds(AtomIndex a) const { return atomBonds_.row(a); }

    /** @brief Bond between two atoms, NO_INDEX when they are not bonded */
    BondIndex bondBetween(AtomIndex a, AtomIndex b) const;

    ///////////////////////////// RESIDUES / CHAINS ////////////////////////////
    const Residue& residue(ResidueIndex r) const { return residues_[r]; }
    std::span<const AtomIndex> residueAtoms(ResidueIndex r) const { return residueAtoms_.row(r); }

    const std::string& chainName(ChainIndex c) const { return chainNames_[c]; }
    std::span<const ResidueIndex> chainResidues(ChainIndex c) const { return chainResidues_.row(c); }

    ////////////////////////////////// GROUPS //////////////////////////////////
    const AtomGroup& group(GroupIndex g) const { return groups_[g]; }
    std::span<const AtomIndex>  groupAtoms(GroupIndex g) const { return groupAtoms_.row(g); }
    std::span<const GroupIndex> atomGroups(AtomIndex a)  const { return atomGroups_.row(a); }

    const std::vector<PerceptionStep>& perceptionLog() const { return perceptionLog_; }

    //////////////////////////////// MOLECULES /////////////////////////////////
    /**
     * @brief Molecules the topology was read from (e.g. the records of a
     * receptor file): contiguous atom ranges, in atom order. Perception steps
     * working per molecule (rings) use them. One molecule by default.
     */
    std::size_t numMolecules() const { return moleculeStart_.size(); }
    AtomIndex   moleculeBegin(std::size_t m) const { return moleculeStart_[m]; }
    AtomIndex   moleculeEnd(std::size_t m) const
    {
        return m + 1 < moleculeStart_.size() ? moleculeStart_[m + 1] : static_cast<AtomIndex>(numAtoms());
    }

    ///////////////////////////////// IDENTITY /////////////////////////////////
    /**
     * @brief Hash of the input description: atoms (order, element, name,
     * type, serial, charges, residue), residues, chains, bonds and molecules.
     *
     * Perceived annotations are not part of the identity: they derive from it
     * (and from the reference conformation, which is frozen).
     */
    std::uint64_t identityHash() const { return identityHash_; }

    /** @brief Strict comparison of the input descriptions (see identityHash) */
    bool sameIdentity(const Topology& other) const;

    /**
     * @brief Compare the perceived annotations with those of a topology of the
     * same identity (e.g. perceived on another conformation)
     * @throw ICCore::Error 5010801 when the identities differ
     */
    AnnotationDifferences annotationDifferences(const Topology& other) const;

private:
    friend class TopologyBuilder;
    friend class AnnotationWriter;

    Topology() = default;

    void buildIndexes();
    void buildGroupIndex();
    std::uint64_t computeIdentityHash() const;
    std::vector<Bond> canonicalBonds() const;

    void       setResidueClass(ResidueIndex r, ResidueClass residueClass, AnnotationSource source);
    GroupIndex addGroup(AtomGroup group, std::span<const AtomIndex> atoms);

    // Atoms
    std::vector<std::uint8_t> atomicNumber_;
    std::vector<std::string>  atomName_;
    std::vector<std::string>  atomType_;
    std::vector<std::int32_t> atomSerial_;
    std::vector<double>       partialCharge_;
    std::vector<double>       formalCharge_;
    std::vector<ResidueIndex> atomResidue_;
    std::vector<AtomFlags>    atomFlags_;
    std::vector<std::int8_t>  perceivedCharge_;

    std::vector<Bond>         bonds_;
    std::vector<Residue>      residues_;
    std::vector<std::string>  chainNames_;

    std::vector<AtomIndex>      moleculeStart_;
    std::vector<AtomGroup>      groups_;
    IndexTable                  groupAtoms_;
    std::vector<PerceptionStep> perceptionLog_;

    // Indexes built by TopologyBuilder::build
    IndexTable    neighbours_;
    IndexTable    atomBonds_;
    IndexTable    residueAtoms_;
    IndexTable    chainResidues_;
    IndexTable    atomGroups_;
    std::uint64_t identityHash_ = 0;
};

/** @brief Lightweight handle on one atom of a topology */
class AtomView
{
public:
    AtomView(const Topology& topology, AtomIndex index) : topology_(&topology), index_(index) {}

    AtomIndex          index()        const { return index_; }
    std::uint8_t       atomicNumber() const { return topology_->atomicNumber(index_); }
    const std::string& name()         const { return topology_->atomName(index_); }
    const std::string& type()         const { return topology_->atomType(index_); }
    AtomFlags          flags()        const { return topology_->atomFlags(index_); }
    const Residue&     residue()      const { return topology_->residue(topology_->atomResidue(index_)); }
    std::span<const AtomIndex> neighbours() const { return topology_->neighbours(index_); }

private:
    const Topology* topology_;
    AtomIndex       index_;
};

inline AtomView Topology::atom(AtomIndex a) const { return {*this, a}; }

}

#endif // ICCORE_TOPOLOGY_H
