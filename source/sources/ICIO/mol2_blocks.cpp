#include "headers/ICIO/mol2_blocks.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "headers/ICMole/moleexcept.h"

using ICMole::MoleExcept;

namespace ICIO
{

namespace
{

constexpr std::string_view MARKER = "@<TRIPOS>";

/** @brief Conversion of a null-terminated copy of a field (exactly the legacy atoi / atof result) */
template <class F>
auto convert(std::string_view field, F f)
{
    std::array<char, 64> buffer;
    if (field.size() < buffer.size())
    {
        std::memcpy(buffer.data(), field.data(), field.size());
        buffer[field.size()] = '\0';
        return f(buffer.data());
    }
    return f(std::string(field).c_str());
}

/** @brief Fields of a line, separated by spaces and tabs (no copy) */
class Fields
{
public:
    explicit Fields(std::string_view line)
    {
        const auto separator = [](char c) { return c == ' ' || c == '\t'; };
        std::size_t i = 0;
        while (true)
        {
            while (i < line.size() && separator(line[i])) ++i;
            if (i == line.size()) break;
            const std::size_t start = i;
            while (i < line.size() && !separator(line[i])) ++i;
            if (count_ < fields_.size()) fields_[count_] = line.substr(start, i - start);
            ++count_;
        }
    }

    std::size_t size() const { return count_; }

    /** @brief Field i, empty when the line has fewer fields */
    std::string_view view(std::size_t i) const { return i < count_ ? fields_[i] : std::string_view(); }

    std::string text(std::size_t i) const { return std::string(view(i)); }

    /** @brief As std::atoi; `absent` when the line has fewer fields */
    int integer(std::size_t i, int absent = 0) const
    {
        return i < count_ ? convert(fields_[i], [](const char* s) { return std::atoi(s); }) : absent;
    }

    /** @brief As std::atof; `absent` when the line has fewer fields */
    double real(std::size_t i, double absent = 0.0) const
    {
        return i < count_ ? convert(fields_[i], [](const char* s) { return std::atof(s); }) : absent;
    }

    /** @brief Coordinate rounded to 3 decimals, as MOL2Parser reads it */
    double coordinate(std::size_t i) const { return std::round(1000 * real(i)) / 1000; }

private:
    std::array<std::string_view, 10> fields_;
    std::size_t                      count_ = 0;
};

/** @brief " (line N)" for the line i of a section */
std::string lineOf(const Mol2Section& section, std::size_t i)
{
    return " (line " + std::to_string(section.lineNumber(i)) + ")";
}

/**
 * @brief The counted lines of a block: lines starting with '#' are skipped,
 * an "END" line or the end of the section ends them
 */
class CountedLines
{
public:
    explicit CountedLines(const Mol2Section& section) : section_(section) {}

    /** @brief Next line; nullptr at an "END" line or at the end of the section */
    const std::string* next()
    {
        const std::span<const std::string> lines = section_.lines();
        while (next_ < lines.size() && !lines[next_].empty() && lines[next_][0] == '#') ++next_;
        if (next_ == lines.size() || lines[next_] == "END") return nullptr;
        current_ = next_++;
        return &lines[current_];
    }

    /** @brief The first line after those read is empty or contains '#' (or there is none) */
    bool endsCleanly() const
    {
        const std::span<const std::string> lines = section_.lines();
        return next_ == lines.size() || lines[next_].empty() || lines[next_].find('#') != std::string::npos;
    }

    /** @brief " (line N)" for the last line read */
    std::string where() const { return lineOf(section_, current_); }

    /** @brief " (line N)" for the first line after those read */
    std::string whereNext() const { return lineOf(section_, next_); }

    const std::string& following() const { return section_.lines()[next_]; }

private:
    const Mol2Section& section_;
    std::size_t        next_    = 0;
    std::size_t        current_ = 0;
};

std::string trimWhitespace(const std::string& s)
{
    constexpr char whitespace[] = " \t\r\n";
    const auto first = s.find_first_not_of(whitespace);
    if (first == std::string::npos) return "";
    const auto last = s.find_last_not_of(whitespace);
    return s.substr(first, last - first + 1);
}

}

bool isMol2Marker(std::string_view line)
{
    return line.find(MARKER) != std::string_view::npos;
}

std::string_view mol2MarkerTag(std::string_view line)
{
    const std::size_t marker = line.find(MARKER);
    if (marker == std::string_view::npos) return {};
    // Letters, digits and underscores: "@<TRIPOS>ATOM\r" is an ATOM marker
    const std::string_view rest = line.substr(marker + MARKER.size());
    std::size_t end = 0;
    while (end < rest.size() && (std::isalnum(static_cast<unsigned char>(rest[end])) || rest[end] == '_')) ++end;
    return rest.substr(0, end);
}

void Mol2MoleculeBlock::read(const Mol2Section& section)
{
    constexpr const char* ORIGIN = "Mol2MoleculeBlock::read";
    const std::span<const std::string> lines = section.lines();

    int counts[5] = {100000, 0, 0, 0, 0};
    const int nscan = lines.size() < 2 ? EOF
                    : std::sscanf(lines[1].c_str(), "%d %d %d %d %d",
                                  &counts[0], &counts[1], &counts[2], &counts[3], &counts[4]);
    if (nscan == EOF || nscan < 2)
        throw MoleExcept(2010402, ORIGIN, "Missing second data line" + lineOf(section, 1));
    numAtoms         = static_cast<unsigned int>(counts[0]);
    numBonds         = static_cast<unsigned int>(counts[1]);
    numSubstructures = nscan >= 3 ? static_cast<unsigned int>(counts[2]) : 0;
    numSets          = nscan >= 5 ? static_cast<unsigned int>(counts[4]) : 0;

    if (lines.size() < 3)
        throw MoleExcept(2010403, ORIGIN, "Unexpected end of @<TRIPOS>MOLECULE block" + lineOf(section, 2));
    moleculeType = lines[2];
    chargeType   = lines.size() > 3 ? lines[3] : std::string();

    name = trimWhitespace(lines[0]);
    if (name.size() > 200)
        throw MoleExcept(2020400, ORIGIN,
                         "Invalid MOL2: molecule name longer than 200 characters" + lineOf(section, 0));
}

void Mol2AtomBlock::read(const Mol2Section& section, std::size_t count)
{
    constexpr const char* ORIGIN = "Mol2AtomBlock::read";
    lines_.clear();
    lines_.reserve(std::min(count, section.lines().size()));

    CountedLines lines(section);
    for (std::size_t n = 0; n < count; ++n)
    {
        const std::string* line = lines.next();
        if (line == nullptr)
            throw MoleExcept(2020601, ORIGIN, "Unexpected end of atom block. Expecting " + std::to_string(count)
                                              + " atoms. Found " + std::to_string(n) + " atoms" + lines.whereNext());
        const Fields f(*line);
        if (f.size() < 6)
            throw MoleExcept(2020602, ORIGIN, "Not enough descriptors for atom : " + *line + lines.where());

        Mol2AtomLine& atom = lines_.emplace_back();
        atom.id               = f.integer(0);
        atom.name             = f.text(1);
        atom.position         = {f.coordinate(2), f.coordinate(3), f.coordinate(4)};
        atom.type             = f.text(5);
        atom.substructureId   = static_cast<std::uint32_t>(f.integer(6));
        atom.substructureName = f.text(7);
        atom.charge           = f.real(8);
    }
    if (!lines.endsCleanly())
        throw MoleExcept(2020408, ORIGIN, "Number of atoms count differs from actual atoms : " + lines.following()
                                          + lines.whereNext());
}

void Mol2BondBlock::read(const Mol2Section& section, std::size_t count, std::size_t numAtoms)
{
    constexpr const char* ORIGIN = "Mol2BondBlock::read";
    lines_.clear();
    lines_.reserve(std::min(count, section.lines().size()));

    CountedLines lines(section);
    for (std::size_t n = 0; n < count; ++n)
    {
        const std::string* line = lines.next();
        if (line == nullptr) throw MoleExcept(2020701, ORIGIN, "Unexpected end of bond block" + lines.whereNext());

        const Fields f(*line);
        // A missing atom field gives the first atom, as in MOL2Parser
        const std::uint32_t atom1 = f.size() > 1 ? static_cast<std::uint32_t>(f.integer(1)) - 1 : 0u;
        const std::uint32_t atom2 = f.size() > 2 ? static_cast<std::uint32_t>(f.integer(2)) - 1 : 0u;
        if (atom1 >= numAtoms || atom2 >= numAtoms)
            throw MoleExcept(2020703, ORIGIN, "Atom above the atom count on line : " + *line + lines.where());
        if (atom1 == atom2)
            throw MoleExcept(1040601, ORIGIN, "Atoms given for the creation of the Bond are the same" + lines.where());

        const std::string_view type = f.view(3);
        ICCore::BondOrder order = ICCore::BondOrder::DUMMY;
        if (type.find('1') != std::string_view::npos)       order = ICCore::BondOrder::SINGLE;
        else if (type.find('2') != std::string_view::npos)  order = ICCore::BondOrder::DOUBLE;
        else if (type.find('3') != std::string_view::npos)  order = ICCore::BondOrder::TRIPLE;
        else if (type.find("ar") != std::string_view::npos) order = ICCore::BondOrder::AROMATIC;
        else if (type.find("am") != std::string_view::npos) order = ICCore::BondOrder::AMIDE;
        lines_.push_back({atom1, atom2, order});
    }
    if (!lines.endsCleanly())
        throw MoleExcept(2020409, ORIGIN, "Premature end of bond block" + lines.whereNext());
}

void Mol2SubstructureBlock::read(const Mol2Section& section, std::size_t count)
{
    constexpr const char* ORIGIN = "Mol2SubstructureBlock::read";
    lines_.clear();

    CountedLines lines(section);
    for (std::size_t n = 0; n < count; ++n)
    {
        const std::string* line = lines.next();
        if (line == nullptr)
            throw MoleExcept(2020501, ORIGIN, "Unexpected end of substructure block" + lines.whereNext());
        const Fields f(*line);
        if (f.size() < 3)
            throw MoleExcept(2020502, ORIGIN, "Not enough descriptors for substructure : " + *line + lines.where());

        Mol2SubstructureLine& substructure = lines_.emplace_back();
        substructure.id       = static_cast<std::uint32_t>(f.integer(0));
        substructure.name     = f.text(1);
        substructure.rootAtom = f.integer(2);
        substructure.type     = f.text(3);
        substructure.chain    = f.text(5);
        substructure.subType  = f.text(6);
        substructure.line     = *line;
    }
}

}
