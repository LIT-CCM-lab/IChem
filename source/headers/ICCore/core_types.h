#ifndef ICCORE_CORE_TYPES_H
#define ICCORE_CORE_TYPES_H

#include <cstdint>
#include <limits>
#include <string_view>

/**
 * @file core_types.h
 * @brief Index types and enumerations of the ICCore molecular model.
 *
 * ICCore separates what a molecule is (its Topology: atoms, bonds, residues
 * and perceived annotations) from where its atoms are (one or several
 * Conformations). Atoms, bonds, residues... are plain indices into the
 * topology arrays: iteration order is the input order and never depends on
 * memory addresses.
 */
namespace ICCore
{

using AtomIndex    = std::uint32_t;
using BondIndex    = std::uint32_t;
using ResidueIndex = std::uint32_t;
using ChainIndex   = std::uint32_t;
using GroupIndex   = std::uint32_t;

/** @brief Missing index, e.g. the residue of a ring spanning several residues */
inline constexpr std::uint32_t NO_INDEX = std::numeric_limits<std::uint32_t>::max();

struct Vec3
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

enum class BondOrder : std::uint8_t
{
    SINGLE,
    DOUBLE,
    TRIPLE,
    AROMATIC,
    AMIDE,
    DUMMY,
    UNKNOWN
};

/**
 * @brief What an annotation was derived from.
 *
 * Input labels (atom/residue names, atom types) are not trusted by design:
 * each annotation records its source, so a perceiver based on names can later
 * be replaced by a structure-based one without changing its consumers.
 */
enum class AnnotationSource : std::uint8_t
{
    INPUT_NAME,   /*!< Atom or residue names given by the input file */
    INPUT_TYPE,   /*!< Atom types / bond orders given by the input file */
    CONNECTIVITY, /*!< Bond graph only */
    GEOMETRY,     /*!< Needs coordinates (reference conformation) */
    TEMPLATE      /*!< Matched against reference structures */
};

/** @brief Perceived atom properties, used as bit flags (AtomFlags) */
enum class AtomFlag : std::uint32_t
{
    AROMATIC       = 1u << 0,
    ACCEPTOR       = 1u << 1,
    DONOR          = 1u << 2,
    CATION         = 1u << 3,
    ANION          = 1u << 4,
    HYDROPHOBIC    = 1u << 5,
    APOLAR         = 1u << 6,
    METAL_ACCEPTOR = 1u << 7,
    METAL          = 1u << 8,
    DUMMY          = 1u << 9,
    RING           = 1u << 10,
    SUBSTITUENT    = 1u << 11,
    SCAFFOLD       = 1u << 12,
    LINKER         = 1u << 13,
    WEAK_DONOR     = 1u << 14,
    WEAK_ACCEPTOR  = 1u << 15
};

/** @brief Properties of an atom group (GroupFlags) */
enum class GroupFlag : std::uint32_t
{
    AROMATIC = 1u << 0
};

/** @brief Set of flags of one enumeration */
template <class Flag>
class FlagSet
{
public:
    constexpr FlagSet() = default;
    constexpr explicit FlagSet(std::uint32_t bits) : bits_(bits) {}

    constexpr bool has(Flag flag) const { return (bits_ & static_cast<std::uint32_t>(flag)) != 0u; }

    constexpr void set(Flag flag, bool on = true)
    {
        if (on) bits_ |= static_cast<std::uint32_t>(flag);
        else    bits_ &= ~static_cast<std::uint32_t>(flag);
    }

    constexpr std::uint32_t bits() const { return bits_; }

    friend constexpr bool operator==(FlagSet, FlagSet) = default;

private:
    std::uint32_t bits_ = 0;
};

using AtomFlags  = FlagSet<AtomFlag>;
using GroupFlags = FlagSet<GroupFlag>;

enum class ResidueClass : std::uint8_t
{
    STANDARD_AMINO_ACID,
    MODIFIED_AMINO_ACID,
    NUCLEIC,
    COFACTOR,
    METAL,
    ION,
    WATER,
    LIGAND,
    PROSTHETIC,
    ORGANOMETALLIC,
    SUGAR,
    UNWANTED,
    UNKNOWN
};

/** @brief Kind of an atom group: rings now, motifs and pharmacophore features later */
enum class GroupKind : std::uint8_t
{
    RING,
    MOTIF,
    FEATURE
};

/** @brief Role of an entity in a run. Entities of different roles are never merged */
enum class EntityRole : std::uint8_t
{
    RECEPTOR,
    LIGAND,
    OTHER
};

std::string_view toString(AnnotationSource source);
std::string_view toString(ResidueClass residueClass);
std::string_view toString(EntityRole role);

}

#endif // ICCORE_CORE_TYPES_H
