#include "headers/ICIO/mol2_blocks.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "headers/ICCore/error.h"

using ICCore::Error;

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

/** @brief Powers of ten exactly representable as doubles */
constexpr double EXACT_POWERS_OF_TEN[] = {1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
                                          1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};

/**
 * @brief A plain decimal "[+-]digits[.digits]" with at most 15 significant
 * digits and 22 decimals, as mantissa / 10^decimals: both are exact doubles,
 * so the one rounding of the division gives the correctly rounded value that
 * strtod returns (Clinger's fast path). False for any other text.
 */
bool plainDecimal(std::string_view text, double& value)
{
    std::size_t i = 0;
    bool negative = false;
    if (i < text.size() && (text[i] == '-' || text[i] == '+')) negative = text[i++] == '-';

    std::uint64_t mantissa = 0;
    int significant = 0, decimals = 0, digits = 0;
    bool point = false;
    for (; i < text.size(); ++i)
    {
        const char c = text[i];
        if (c == '.' && !point)
        {
            point = true;
            continue;
        }
        if (c < '0' || c > '9') return false;
        ++digits;
        if (point) ++decimals;
        if (mantissa == 0 && c == '0') continue;  // leading zero
        if (++significant > 15) return false;
        mantissa = 10 * mantissa + static_cast<std::uint64_t>(c - '0');
    }
    if (digits == 0 || decimals > 22) return false;

    const double magnitude = static_cast<double>(mantissa) / EXACT_POWERS_OF_TEN[decimals];
    value = negative ? -magnitude : magnitude;
    return true;
}

/** @brief A plain integer "[+-]digits" of at most 9 digits */
bool plainInteger(std::string_view text, int& value)
{
    std::size_t i = 0;
    bool negative = false;
    if (i < text.size() && (text[i] == '-' || text[i] == '+')) negative = text[i++] == '-';
    if (i == text.size() || text.size() - i > 9) return false;
    int magnitude = 0;
    for (; i < text.size(); ++i)
    {
        const char c = text[i];
        if (c < '0' || c > '9') return false;
        magnitude = 10 * magnitude + (c - '0');
    }
    value = negative ? -magnitude : magnitude;
    return true;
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
    int integer(std::size_t i, int absent = 0) const { return i < count_ ? mol2Integer(fields_[i]) : absent; }

    /** @brief As std::atof; `absent` when the line has fewer fields */
    double real(std::size_t i, double absent = 0.0) const { return i < count_ ? mol2Real(fields_[i]) : absent; }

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
    const std::string_view* next()
    {
        const std::span<const std::string_view> lines = section_.lines();
        while (next_ < lines.size() && !lines[next_].empty() && lines[next_][0] == '#') ++next_;
        if (next_ == lines.size() || lines[next_] == "END") return nullptr;
        current_ = next_++;
        return &lines[current_];
    }

    /** @brief The first line after those read is empty or contains '#' (or there is none) */
    bool endsCleanly() const
    {
        const std::span<const std::string_view> lines = section_.lines();
        return next_ == lines.size() || lines[next_].empty() || lines[next_].find('#') != std::string_view::npos;
    }

    /** @brief " (line N)" for the last line read */
    std::string where() const { return lineOf(section_, current_); }

    /** @brief " (line N)" for the first line after those read */
    std::string whereNext() const { return lineOf(section_, next_); }

    std::string following() const { return std::string(section_.lines()[next_]); }

private:
    const Mol2Section& section_;
    std::size_t        next_    = 0;
    std::size_t        current_ = 0;
};

std::string trimWhitespace(std::string_view s)
{
    constexpr char whitespace[] = " \t\r\n";
    const auto first = s.find_first_not_of(whitespace);
    if (first == std::string_view::npos) return "";
    const auto last = s.find_last_not_of(whitespace);
    return std::string(s.substr(first, last - first + 1));
}

}

double mol2Real(std::string_view field)
{
    double value;
    if (plainDecimal(field, value)) return value;
    return convert(field, [](const char* s) { return std::atof(s); });
}

int mol2Integer(std::string_view field)
{
    int value;
    if (plainInteger(field, value)) return value;
    return convert(field, [](const char* s) { return std::atoi(s); });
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
    const std::span<const std::string_view> lines = section.lines();

    int counts[5] = {100000, 0, 0, 0, 0};
    const int nscan = lines.size() < 2 ? EOF
                    : std::sscanf(std::string(lines[1]).c_str(), "%d %d %d %d %d",
                                  &counts[0], &counts[1], &counts[2], &counts[3], &counts[4]);
    if (nscan == EOF || nscan < 2)
        throw Error(2010402, ORIGIN, "Missing second data line" + lineOf(section, 1));
    numAtoms         = static_cast<unsigned int>(counts[0]);
    numBonds         = static_cast<unsigned int>(counts[1]);
    numSubstructures = nscan >= 3 ? static_cast<unsigned int>(counts[2]) : 0;
    numSets          = nscan >= 5 ? static_cast<unsigned int>(counts[4]) : 0;

    if (lines.size() < 3)
        throw Error(2010403, ORIGIN, "Unexpected end of @<TRIPOS>MOLECULE block" + lineOf(section, 2));
    moleculeType = std::string(lines[2]);
    chargeType   = lines.size() > 3 ? std::string(lines[3]) : std::string();

    name = trimWhitespace(lines[0]);
    if (name.size() > 200)
        throw Error(2020400, ORIGIN,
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
        const std::string_view* line = lines.next();
        if (line == nullptr)
            throw Error(2020601, ORIGIN, "Unexpected end of atom block. Expecting " + std::to_string(count)
                                              + " atoms. Found " + std::to_string(n) + " atoms" + lines.whereNext());
        const Fields f(*line);
        if (f.size() < 6)
            throw Error(2020602, ORIGIN, "Not enough descriptors for atom : " + std::string(*line) + lines.where());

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
        throw Error(2020408, ORIGIN, "Number of atoms count differs from actual atoms : " + lines.following()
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
        const std::string_view* line = lines.next();
        if (line == nullptr) throw Error(2020701, ORIGIN, "Unexpected end of bond block" + lines.whereNext());

        const Fields f(*line);
        // A missing atom field gives the first atom, as in MOL2Parser
        const std::uint32_t atom1 = f.size() > 1 ? static_cast<std::uint32_t>(f.integer(1)) - 1 : 0u;
        const std::uint32_t atom2 = f.size() > 2 ? static_cast<std::uint32_t>(f.integer(2)) - 1 : 0u;
        if (atom1 >= numAtoms || atom2 >= numAtoms)
            throw Error(2020703, ORIGIN, "Atom above the atom count on line : " + std::string(*line) + lines.where());
        if (atom1 == atom2)
            throw Error(1040601, ORIGIN, "Atoms given for the creation of the Bond are the same" + lines.where());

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
        throw Error(2020409, ORIGIN, "Premature end of bond block" + lines.whereNext());
}

void Mol2SubstructureBlock::read(const Mol2Section& section, std::size_t count)
{
    constexpr const char* ORIGIN = "Mol2SubstructureBlock::read";
    lines_.clear();

    CountedLines lines(section);
    for (std::size_t n = 0; n < count; ++n)
    {
        const std::string_view* line = lines.next();
        if (line == nullptr)
            throw Error(2020501, ORIGIN, "Unexpected end of substructure block" + lines.whereNext());
        const Fields f(*line);
        if (f.size() < 3)
            throw Error(2020502, ORIGIN, "Not enough descriptors for substructure : " + std::string(*line) + lines.where());

        Mol2SubstructureLine& substructure = lines_.emplace_back();
        substructure.id       = static_cast<std::uint32_t>(f.integer(0));
        substructure.name     = f.text(1);
        substructure.rootAtom = f.integer(2);
        substructure.type     = f.text(3);
        substructure.chain    = f.text(5);
        substructure.subType  = f.text(6);
        substructure.line     = std::string(*line);
    }
}

}
