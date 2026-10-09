#include "headers/ICIO/mol2_reader.h"

#include <cstring>
#include <span>

#include "headers/ICCore/error.h"

using ICCore::Error;

namespace ICIO
{

namespace
{

bool isMoleculeMarker(std::string_view line)
{
    return mol2MarkerTag(line) == "MOLECULE";
}

}

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// FORMAT /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

Mol2Format Mol2Format::standard()
{
    Mol2Format format;
    format.set("ATOM", [](const Mol2Section& section, Mol2Record& record) {
        record.atoms.read(section, record.molecule.numAtoms);
    });
    format.set("BOND", [](const Mol2Section& section, Mol2Record& record) {
        record.bonds.read(section, record.molecule.numBonds, record.molecule.numAtoms);
    });
    format.set("SUBSTRUCTURE", [](const Mol2Section& section, Mol2Record& record) {
        record.substructures.read(section, record.molecule.numSubstructures);
    });
    return format;
}

Mol2Format& Mol2Format::set(std::string tag, BlockReader reader)
{
    remove(tag);
    readers_.emplace_back(std::move(tag), std::move(reader));
    return *this;
}

Mol2Format& Mol2Format::remove(std::string_view tag)
{
    std::erase_if(readers_, [tag](const auto& entry) { return entry.first == tag; });
    return *this;
}

const Mol2Format::BlockReader* Mol2Format::find(std::string_view tag) const
{
    for (const auto& [name, reader] : readers_)
        if (name == tag) return &reader;
    return nullptr;
}

////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// READER /////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

namespace
{

/** @brief Characters read from the file at once */
constexpr std::size_t BUFFER_SIZE = 1 << 16;

/**
 * @brief Carriage returns of text[begin, end) removed as MoleReader::getLine
 * does (erasing each '\r' met, the character following an erased one being
 * skipped: of two consecutive carriage returns, the second is kept), in one
 * pass; returns the new end
 */
std::size_t removeCarriageReturns(std::string& text, std::size_t begin, std::size_t end)
{
    std::size_t write = begin;
    for (std::size_t read = begin; read < end;)
    {
        if (text[read] == '\r')
        {
            ++read;                                       // erased
            if (read < end) text[write++] = text[read++];  // kept unexamined
        }
        else
        {
            text[write++] = text[read++];
        }
    }
    return write;
}

}

Mol2Reader::Mol2Reader(const std::string& path, Mol2Format format)
    : input_(path, std::ios::binary), path_(path), format_(std::move(format)), buffer_(BUFFER_SIZE)
{
    if (!input_.is_open()) throw Error(2010303, "Mol2Reader", "Unable to open " + path);
}

bool Mol2Reader::fill()
{
    input_.read(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    end_      = static_cast<std::size_t>(input_.gcount());
    position_ = 0;
    return end_ > 0;
}

bool Mol2Reader::appendLine(std::string& out)
{
    // As std::getline: up to '\n' (not kept); a last line without '\n' counts
    const std::size_t begin = out.size();
    bool read = false;
    while (true)
    {
        if (position_ == end_ && !fill()) break;
        const char* start = buffer_.data() + position_;
        const std::size_t available = end_ - position_;
        const void* newline = std::memchr(start, '\n', available);
        if (newline != nullptr)
        {
            const auto length = static_cast<std::size_t>(static_cast<const char*>(newline) - start);
            out.append(start, length);
            position_ += length + 1;
            read = true;
            break;
        }
        out.append(start, available);
        position_ = end_;
        read = true;
    }
    if (!read) return false;

    ++lineNumber_;
    // Nothing changes before the first carriage return (often the last character)
    if (const void* cr = std::memchr(out.data() + begin, '\r', out.size() - begin))
    {
        const auto first = static_cast<std::size_t>(static_cast<const char*>(cr) - out.data());
        out.resize(removeCarriageReturns(out, first, out.size()));
    }
    return true;
}

bool Mol2Reader::nextText(Mol2Text& text)
{
    text.text.clear();
    text.lines.clear();

    // The MOLECULE line starting the record: met at the end of the previous
    // record, or searched
    if (hasNextMolecule_)
    {
        text.text      = nextMolecule_;
        text.firstLine = nextMoleculeLine_;
        hasNextMolecule_ = false;
    }
    else
    {
        bool found = false;
        while (!found)
        {
            text.text.clear();
            if (!appendLine(text.text)) break;
            found = isMoleculeMarker(text.text);
        }
        if (!found)
        {
            if (numRecords_ == 0)
                throw Error(2010405, "Mol2Reader::next", "No @<TRIPOS>MOLECULE record in " + path_);
            return false;
        }
        text.firstLine = lineNumber_;
    }
    text.lines.emplace_back(0, text.text.size());

    // Its lines, up to the next MOLECULE line
    while (true)
    {
        const std::size_t begin = text.text.size();
        if (!appendLine(text.text)) break;
        const std::string_view line(text.text.data() + begin, text.text.size() - begin);
        if (isMoleculeMarker(line))
        {
            nextMolecule_.assign(line);
            nextMoleculeLine_ = lineNumber_;
            hasNextMolecule_  = true;
            text.text.resize(begin);
            break;
        }
        text.lines.emplace_back(begin, line.size());
    }
    ++numRecords_;
    return true;
}

void Mol2Reader::parse(const Mol2Text& text, Mol2Record& record) const
{
    std::vector<std::string_view> lines;
    lines.reserve(text.lines.size());
    for (const auto& [offset, length] : text.lines) lines.emplace_back(text.text.data() + offset, length);

    record = Mol2Record{};
    try
    {
        readRecord(lines, text.firstLine, record);
    }
    catch (Error& e)
    {
        e.addTrace("Mol2Reader: record at line " + std::to_string(text.firstLine) + " of " + path_);
        throw;
    }
}

bool Mol2Reader::next(Mol2Record& record)
{
    if (!nextText(current_)) return false;
    parse(current_, record);
    return true;
}

void Mol2Reader::readRecord(std::span<const std::string_view> lines, std::size_t firstLine, Mol2Record& record) const
{
    auto section = [&](std::size_t marker) {
        std::size_t end = marker + 1;
        while (end < lines.size() && !isMol2Marker(lines[end])) ++end;
        return Mol2Section(mol2MarkerTag(lines[marker]), lines.subspan(marker + 1, end - marker - 1),
                           firstLine + marker);
    };

    // The MOLECULE block, then the others in file order
    Mol2Section molecule = section(0);
    record.molecule.read(molecule);
    bool hasAtoms = false, hasBonds = false, hasSets = false;
    for (std::size_t marker = 1 + molecule.lines().size(); marker < lines.size();)
    {
        const Mol2Section block = section(marker);
        record.sections.emplace_back(block.tag());
        hasAtoms = hasAtoms || block.tag() == "ATOM";
        hasBonds = hasBonds || block.tag() == "BOND";
        hasSets  = hasSets  || block.tag() == "SET";
        if (const Mol2Format::BlockReader* reader = format_.find(block.tag())) (*reader)(block, record);
        marker += 1 + block.lines().size();
    }

    constexpr const char* ORIGIN = "Mol2Reader::next";
    if (!hasAtoms) throw Error(2010405, ORIGIN, "No ATOM Block found");
    if (!hasBonds && record.molecule.numBonds != 0) throw Error(2010406, ORIGIN, "No BOND Block found");
    if (!hasSets && record.molecule.numSets != 0)   throw Error(2010407, ORIGIN, "No SET Block found");
}

}
