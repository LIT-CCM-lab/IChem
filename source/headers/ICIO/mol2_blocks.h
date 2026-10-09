#ifndef ICIO_MOL2_BLOCKS_H
#define ICIO_MOL2_BLOCKS_H

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "headers/ICCore/core_types.h"

/**
 * @file mol2_blocks.h
 * @brief The blocks of a SYBYL MOL2 record, one class each ("@<TRIPOS>MOLECULE",
 * "ATOM", "BOND", "SUBSTRUCTURE"): the data of the block as written in the
 * file, and how the block is read.
 *
 * The blocks read their lines as ICMole's MOL2 parser does: fields separated
 * by spaces and tabs, numbers converted with atoi / atof, coordinates rounded
 * to 3 decimals, lines starting with '#' skipped, an "END" line ending the
 * block, and the same error codes (ICCore::Error). How the data are
 * interpreted (residues, elements) is in mol2_conventions.h.
 */
namespace ICIO
{

/** @brief std::atof of a field (a plain decimal is converted directly, to the same value) */
double mol2Real(std::string_view field);

/** @brief std::atoi of a field (a plain integer is converted directly) */
int mol2Integer(std::string_view field);

/** @brief A line containing "@<TRIPOS>" starts a section */
bool isMol2Marker(std::string_view line);

/** @brief Tag of a marker line: the letters, digits and underscores following "@<TRIPOS>" (empty when none) */
std::string_view mol2MarkerTag(std::string_view line);

/** @brief A section of a record: its marker line "@<TRIPOS>TAG" and the lines up to the next marker */
class Mol2Section
{
public:
    /**
     * @param tag        Word following "@<TRIPOS>" on the marker line
     * @param lines      Lines following the marker line
     * @param markerLine Line number of the marker in the file (from 1)
     */
    Mol2Section(std::string_view tag, std::span<const std::string_view> lines, std::size_t markerLine)
        : tag_(tag), lines_(lines), markerLine_(markerLine) {}

    std::string_view             tag()   const { return tag_; }
    std::span<const std::string_view> lines() const { return lines_; }

    /** @brief Line number in the file of the line i of the section */
    std::size_t lineNumber(std::size_t i) const { return markerLine_ + 1 + i; }

private:
    std::string_view                  tag_;
    std::span<const std::string_view> lines_;
    std::size_t                       markerLine_;
};

/** @brief "@<TRIPOS>MOLECULE": name, counts and molecule type */
struct Mol2MoleculeBlock
{
    std::string  name;                  /*!< Trimmed */
    unsigned int numAtoms         = 0;
    unsigned int numBonds         = 0;
    unsigned int numSubstructures = 0;  /*!< 0 when not given */
    unsigned int numSets          = 0;  /*!< 0 when not given */
    std::string  moleculeType;          /*!< As written */
    std::string  chargeType;            /*!< As written, empty when absent */

    /**
     * @brief Reads the name, counts, molecule type and charge type lines
     * @throw ICCore::Error 2010402 (no atom and bond counts), 2010403 (no
     * molecule type line), 2020400 (name longer than 200 characters)
     */
    void read(const Mol2Section& section);
};

/** @brief Block with one item per line (ATOM, BOND, SUBSTRUCTURE), in file order */
template <class Line>
class Mol2LineBlock
{
public:
    std::size_t size()  const { return lines_.size(); }
    bool        empty() const { return lines_.empty(); }

    const Line& operator[](std::size_t i) const { return lines_[i]; }
    Line&       operator[](std::size_t i)       { return lines_[i]; }

    auto begin() const { return lines_.begin(); }
    auto end()   const { return lines_.end(); }
    auto begin()       { return lines_.begin(); }
    auto end()         { return lines_.end(); }

protected:
    std::vector<Line> lines_;
};

/** @brief A line of the ATOM block */
struct Mol2AtomLine
{
    std::int32_t  id = 0;
    std::string   name;
    ICCore::Vec3  position;              /*!< Rounded to 3 decimals */
    std::string   type;                  /*!< MOL2 type as written */
    std::uint32_t substructureId = 0;    /*!< 0 when absent */
    std::string   substructureName;      /*!< Empty when absent */
    double        charge = 0.0;          /*!< 0 when absent */
};

/** @brief "@<TRIPOS>ATOM" */
class Mol2AtomBlock : public Mol2LineBlock<Mol2AtomLine>
{
public:
    /**
     * @brief Reads `count` atoms. The first line after them, if any, must be
     * empty or contain '#'.
     * @throw ICCore::Error 2020601 (fewer atoms than `count`), 2020602 (fewer
     * than 6 fields), 2020408 (more atoms than `count`)
     */
    void read(const Mol2Section& section, std::size_t count);
};

/** @brief A line of the BOND block */
struct Mol2BondLine
{
    std::uint32_t     atom1 = 0;  /*!< Index in the ATOM block (from 0) */
    std::uint32_t     atom2 = 0;
    /** @brief From the bond type, as ICMole reads it: a type containing "1",
     * "2", "3", "ar" or "am" (in this order), else dummy */
    ICCore::BondOrder order = ICCore::BondOrder::UNKNOWN;
};

/** @brief "@<TRIPOS>BOND" */
class Mol2BondBlock : public Mol2LineBlock<Mol2BondLine>
{
public:
    /**
     * @brief Reads `count` bonds between the `numAtoms` atoms of the record.
     * The first line after them, if any, must be empty or contain '#'.
     * @throw ICCore::Error 2020701 (fewer bonds than `count`), 2020703 (atom
     * above `numAtoms`), 1040601 (bond of an atom with itself), 2020409
     * (more bonds than `count`)
     */
    void read(const Mol2Section& section, std::size_t count, std::size_t numAtoms);
};

/** @brief A line of the SUBSTRUCTURE block, as written ("****" kept) */
struct Mol2SubstructureLine
{
    std::uint32_t id = 0;
    std::string   name;
    std::int32_t  rootAtom = 0;
    std::string   type;          /*!< Empty when absent */
    std::string   chain;         /*!< Empty when absent */
    std::string   subType;       /*!< Empty when absent */
    std::string   line;          /*!< The whole line, for messages */
};

/** @brief "@<TRIPOS>SUBSTRUCTURE"; lines after the counted ones are ignored */
class Mol2SubstructureBlock : public Mol2LineBlock<Mol2SubstructureLine>
{
public:
    /**
     * @brief Reads `count` substructures
     * @throw ICCore::Error 2020501 (fewer substructures than `count`), 2020502
     * (fewer than 3 fields)
     */
    void read(const Mol2Section& section, std::size_t count);
};

}

#endif // ICIO_MOL2_BLOCKS_H
