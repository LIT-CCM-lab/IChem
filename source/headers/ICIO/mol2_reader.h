#ifndef ICIO_MOL2_READER_H
#define ICIO_MOL2_READER_H

#include <cstddef>
#include <fstream>
#include <functional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "headers/ICIO/mol2_blocks.h"

/**
 * @file mol2_reader.h
 * @brief Records of a MOL2 file, read block by block.
 *
 * A record starts at a "@<TRIPOS>MOLECULE" line and runs up to the next one;
 * lines before the first record are ignored. After the MOLECULE block, the
 * blocks may come in any order. Each block is read by the reader that the
 * Mol2Format associates with its tag; blocks without reader are skipped.
 */
namespace ICIO
{

/** @brief One MOL2 record: its blocks as written in the file */
struct Mol2Record
{
    Mol2MoleculeBlock        molecule;
    Mol2AtomBlock            atoms;
    Mol2BondBlock            bonds;
    Mol2SubstructureBlock    substructures;
    std::vector<std::string> sections;  /*!< Tags of the blocks after MOLECULE, in file order (read or not) */
};

/**
 * @brief Which blocks are read, and how: block tag -> reader. A block met
 * again in the same record is read again (the last one wins).
 */
class Mol2Format
{
public:
    using BlockReader = std::function<void(const Mol2Section&, Mol2Record&)>;

    /** @brief ATOM, BOND and SUBSTRUCTURE, read by their block classes */
    static Mol2Format standard();

    /** @brief Reader of the blocks of this tag (replaces the current one) */
    Mol2Format& set(std::string tag, BlockReader reader);

    /** @brief The blocks of this tag are skipped */
    Mol2Format& remove(std::string_view tag);

    /** @brief nullptr when the blocks of this tag are skipped */
    const BlockReader* find(std::string_view tag) const;

private:
    std::vector<std::pair<std::string, BlockReader>> readers_;
};

/**
 * @brief The text of one record: its lines, from its MOLECULE line up to the
 * next one, carriage returns removed as MoleReader::getLine does
 */
struct Mol2Text
{
    std::string                                       text;       /*!< The lines, one after the other */
    std::vector<std::pair<std::size_t, std::size_t>> lines;      /*!< Offset and length of each line in text */
    std::size_t                                       firstLine = 0;  /*!< Line number of the MOLECULE line (from 1) */
};

/**
 * @brief The records of a MOL2 file, one by one. Only the lines of the
 * current record are held in memory.
 *
 * Besides the errors of the blocks (mol2_blocks.h), a record is rejected
 * (ICCore::Error) when it has no ATOM block (2010405), no BOND block
 * while it declares bonds (2010406), or no SET block while it declares sets
 * (2010407). A file without any record is rejected (2010405).
 */
class Mol2Reader
{
public:
    /** @throw ICCore::Error 2010303 when the file cannot be opened */
    explicit Mol2Reader(const std::string& path, Mol2Format format = Mol2Format::standard());

    /**
     * @brief Next record (it may have no atom): nextText then parse
     * @return false when the file has no record left
     */
    bool next(Mol2Record& record);

    /**
     * @brief Text of the next record, without reading its blocks
     * @return false when the file has no record left
     * @throw ICCore::Error 2010405 when the file has no record at all
     */
    bool nextText(Mol2Text& text);

    /**
     * @brief Blocks of a record text (independent of the reading position:
     * texts may be parsed in any order, by any thread). Errors carry the
     * record line and the file in their trace.
     */
    void parse(const Mol2Text& text, Mol2Record& record) const;

    const std::string& path() const { return path_; }

private:
    /** @brief Next line of the file appended to `out`; false at the end of the file */
    bool appendLine(std::string& out);

    /** @brief Next block of the file in the buffer; false at its end */
    bool fill();

    void readRecord(std::span<const std::string_view> lines, std::size_t firstLine, Mol2Record& record) const;

    std::ifstream     input_;
    std::string       path_;
    Mol2Format        format_;
    std::vector<char> buffer_;
    std::size_t       position_ = 0;          // next character of buffer_
    std::size_t       end_      = 0;          // characters in buffer_
    Mol2Text          current_;               // text of the record read by next()
    std::string       nextMolecule_;          // MOLECULE line of the next record, when already read
    bool              hasNextMolecule_ = false;
    std::size_t       nextMoleculeLine_ = 0;
    std::size_t       lineNumber_ = 0;        // lines read from the file
    std::size_t       numRecords_ = 0;        // texts read
};

}

#endif // ICIO_MOL2_READER_H
