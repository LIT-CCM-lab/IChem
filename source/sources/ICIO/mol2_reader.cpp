#include "headers/ICIO/mol2_reader.h"

#include <span>

#include "headers/ICMole/moleexcept.h"

using ICMole::MoleExcept;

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

Mol2Reader::Mol2Reader(const std::string& path, Mol2Format format)
    : input_(path), path_(path), format_(std::move(format))
{
    if (!input_.is_open()) throw MoleExcept(2010303, "Mol2Reader", "Unable to open " + path);
}

bool Mol2Reader::readLine(std::string& line)
{
    if (!std::getline(input_, line)) return false;
    ++lineNumber_;
    // As MoleReader::getLine: of two consecutive carriage returns, the second is kept
    if (line.find('\r') != std::string::npos)
    {
        const std::size_t length = line.length();
        for (std::size_t i = 0; i < length && i < line.length(); ++i)
            if (line[i] == '\r') line.replace(i, 1, "");
    }
    return true;
}

std::string& Mol2Reader::line(std::size_t i)
{
    if (i == lines_.size()) lines_.emplace_back();
    return lines_[i];
}

bool Mol2Reader::next(Mol2Record& record)
{
    // The MOLECULE line starting the record: met at the end of the previous
    // record, or searched
    if (nextRecord_)
    {
        std::swap(lines_[0], lines_[numLines_]);
        recordLine_ = nextRecordLine_;
        nextRecord_ = false;
    }
    else
    {
        bool found = false;
        while (!found && readLine(line(0))) found = isMoleculeMarker(lines_[0]);
        if (!found)
        {
            if (numRecords_ == 0)
                throw MoleExcept(2010405, "Mol2Reader::next", "No @<TRIPOS>MOLECULE record in " + path_);
            return false;
        }
        recordLine_ = lineNumber_;
    }

    // Its lines, up to the next MOLECULE line
    numLines_ = 1;
    while (readLine(line(numLines_)))
    {
        if (isMoleculeMarker(lines_[numLines_]))
        {
            nextRecord_     = true;
            nextRecordLine_ = lineNumber_;
            break;
        }
        ++numLines_;
    }

    record = Mol2Record{};
    try
    {
        readRecord(record);
    }
    catch (MoleExcept& e)
    {
        e.addTrace("Mol2Reader: record at line " + std::to_string(recordLine_) + " of " + path_);
        throw;
    }
    ++numRecords_;
    return true;
}

void Mol2Reader::readRecord(Mol2Record& record)
{
    const std::span<const std::string> lines(lines_.data(), numLines_);
    auto section = [&](std::size_t marker) {
        std::size_t end = marker + 1;
        while (end < lines.size() && !isMol2Marker(lines[end])) ++end;
        return Mol2Section(mol2MarkerTag(lines[marker]), lines.subspan(marker + 1, end - marker - 1),
                           recordLine_ + marker);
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
    if (!hasAtoms) throw MoleExcept(2010405, ORIGIN, "No ATOM Block found");
    if (!hasBonds && record.molecule.numBonds != 0) throw MoleExcept(2010406, ORIGIN, "No BOND Block found");
    if (!hasSets && record.molecule.numSets != 0)   throw MoleExcept(2010407, ORIGIN, "No SET Block found");
}

}
