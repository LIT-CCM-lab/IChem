#ifndef ICIO_MOL2_READER_H
#define ICIO_MOL2_READER_H

#include <cstddef>
#include <fstream>
#include <functional>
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
 * @brief The records of a MOL2 file, one by one. Only the lines of the
 * current record are held in memory.
 *
 * Besides the errors of the blocks (mol2_blocks.h), a record is rejected
 * (ICMole::MoleExcept) when it has no ATOM block (2010405), no BOND block
 * while it declares bonds (2010406), or no SET block while it declares sets
 * (2010407). A file without any record is rejected (2010405).
 */
class Mol2Reader
{
public:
    /** @throw MoleExcept 2010303 when the file cannot be opened */
    explicit Mol2Reader(const std::string& path, Mol2Format format = Mol2Format::standard());

    /**
     * @brief Next record (it may have no atom)
     * @return false when the file has no record left
     */
    bool next(Mol2Record& record);

private:
    /** @brief Next line of the file, carriage returns removed as MoleReader::getLine does */
    bool readLine(std::string& line);

    /** @brief Line i of the current record (buffers are reused) */
    std::string& line(std::size_t i);

    void readRecord(Mol2Record& record);

    std::ifstream            input_;
    std::string              path_;
    Mol2Format               format_;
    std::vector<std::string> lines_;              // lines of the current record, from its MOLECULE line
    std::size_t              numLines_   = 0;
    std::size_t              lineNumber_ = 0;     // lines read from the file
    std::size_t              recordLine_ = 0;     // line number of lines_[0]
    std::size_t              nextRecordLine_ = 0;
    bool                     nextRecord_ = false; // lines_[numLines_] is the MOLECULE line of the next record
    std::size_t              numRecords_ = 0;
};

}

#endif // ICIO_MOL2_READER_H
