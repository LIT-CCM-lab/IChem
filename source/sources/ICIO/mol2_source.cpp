#include "headers/ICIO/mol2_source.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <tuple>
#include <unordered_map>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICCore/topology_builder.h"
#include "headers/ICMole/moleexcept.h"

using ICMole::MoleExcept;

namespace ICIO
{

namespace
{

constexpr std::string_view ORIGIN = "MOL2 reader";

bool contains(const std::string& line, std::string_view what)
{
    return line.find(what) != std::string::npos;
}

/** @brief Tokens separated by spaces and tabs (the MOL2Parser tokenizer) */
std::vector<std::string> tokens(const std::string& line)
{
    std::vector<std::string> out;
    std::string::size_type last = line.find_first_not_of(" \t", 0);
    std::string::size_type pos  = line.find_first_of(" \t", last);
    while (pos != std::string::npos || last != std::string::npos)
    {
        out.push_back(line.substr(last, pos - last));
        last = line.find_first_not_of(" \t", pos);
        pos  = line.find_first_of(" \t", last);
    }
    return out;
}

std::string trimWhitespace(const std::string& s)
{
    constexpr char whitespace[] = " \t\r\n";
    const auto first = s.find_first_not_of(whitespace);
    if (first == std::string::npos) return "";
    const auto last = s.find_last_not_of(whitespace);
    return s.substr(first, last - first + 1);
}

/** @brief Coordinate as MOL2Parser reads it: rounded to 3 decimals */
double coordinate(const std::string& token)
{
    return std::round(1000 * std::atof(token.c_str())) / 1000;
}

/** @brief Residue placeholder of the atoms whose substructure is not found */
constexpr std::uint32_t PLACEHOLDER = ICCore::NO_INDEX;

}

/**
 * @brief The lines of the file and the state of the legacy input stream:
 * getline stripping carriage returns, end of file seen on the last line when
 * it has no newline, end of file flag of MoleReader
 */
struct Mol2Reader::Cursor
{
    std::vector<std::string> lines;
    bool                     trailingNewline = true;
    std::size_t              next = 0;
    bool                     eofbit = false;   // std::ifstream::eof()
    bool                     endOfFile = false;  // MoleReader::EOFile

    std::string getLine()
    {
        if (next < lines.size())
        {
            std::string line = lines[next++];
            if (next == lines.size() && !trailingNewline) eofbit = true;
            return line;
        }
        eofbit    = true;
        endOfFile = true;
        return "";
    }

    void seek(std::size_t line)
    {
        next   = line;
        eofbit = false;
    }
};

Mol2Reader::Mol2Reader(const std::string& path, ICCore::Diagnostics* diagnostics)
    : cursor_(std::make_unique<Cursor>()), diagnostics_(diagnostics)
{
    std::ifstream input(path, std::ios::binary);
    if (!input.is_open()) throw MoleExcept(2010303, "MoleReader::loadNewFile", "Unable to open " + path);

    std::ostringstream content;
    content << input.rdbuf();
    const std::string text = content.str();

    std::size_t start = 0;
    while (start < text.size())
    {
        const std::size_t end = text.find('\n', start);
        std::string line = text.substr(start, end == std::string::npos ? std::string::npos : end - start);
        // Carriage returns removed as MoleReader::getLine does
        const std::size_t length = line.length();
        for (std::size_t i = 0; i < length && i < line.length(); ++i)
            if (line[i] == char(13)) line.replace(i, 1, "");
        cursor_->lines.push_back(std::move(line));
        if (end == std::string::npos)
        {
            cursor_->trailingNewline = false;
            break;
        }
        start = end + 1;
    }
}

Mol2Reader::~Mol2Reader() = default;

bool Mol2Reader::next(Mol2Molecule& molecule)
{
    Cursor& c = *cursor_;
    if (c.endOfFile) return false;
    molecule = Mol2Molecule{};
    if (c.eofbit)
    {
        c.endOfFile = true;
        return false;
    }

    // Header: name and counts
    unsigned int numAtoms = 100000, numBonds = 0, numSubst = 0, numSets = 0;
    std::string line;
    while (!c.endOfFile)
    {
        line = c.getLine();
        if (c.endOfFile) break;
        if (!contains(line, "@<TRIPOS>MOLECULE")) continue;

        const std::string name = c.getLine();
        line = c.getLine();
        int counts[5] = {100000, 0, 0, 0, 0};
        const int nscan = std::sscanf(line.c_str(), "%d %d %d %d %d",
                                      &counts[0], &counts[1], &counts[2], &counts[3], &counts[4]);
        if (nscan == EOF || nscan < 2)
            throw MoleExcept(2010402, "MoleReader::READ_MOL2", "Missing second data line");
        numAtoms = static_cast<unsigned int>(counts[0]);
        numBonds = static_cast<unsigned int>(counts[1]);
        if (nscan >= 3) numSubst = static_cast<unsigned int>(counts[2]);
        if (nscan >= 5) numSets  = static_cast<unsigned int>(counts[4]);

        line = c.getLine();
        if (contains(line, "@<TRIPOS>"))
            throw MoleExcept(2010403, "MoleReader::READ_MOL2", "Unexpected end of @<TRIPOS>MOLECULE block");

        molecule.name = trimWhitespace(name);
        if (molecule.name.size() > 200)
            throw MoleExcept(2020400, "MoleReader::loadNextMolecule",
                             "Invalid MOL2: molecule name longer than 200 characters'");
        break;
    }

    // Section positions; the substructures are read when found
    std::map<std::string, std::uint32_t> residueOf;  // "<substructure id><name>" -> residue
    std::map<std::tuple<std::uint32_t, std::int32_t, std::string>, std::uint32_t> residueIndex;
    bool hasAtoms = false, hasBonds = false, hasSets = false, hasNext = false;
    std::size_t atomLine = 0, bondLine = 0, nextLine = 0;

    auto addResidue = [&](const std::string& chainName, std::int32_t number, const std::string& name) {
        std::uint32_t chain = 0;
        while (chain < molecule.chains.size() && molecule.chains[chain] != chainName) ++chain;
        if (chain == molecule.chains.size()) molecule.chains.push_back(chainName);
        const auto [found, inserted] = residueIndex.emplace(std::make_tuple(chain, number, name),
                                                            static_cast<std::uint32_t>(molecule.residues.size()));
        if (inserted) molecule.residues.push_back({name, number, chain});
        return found->second;
    };

    auto readSubstructures = [&]() {
        residueOf.clear();
        residueOf.emplace("100000TMP", PLACEHOLDER);
        for (unsigned int n = 1; n <= numSubst; ++n)
        {
            line = c.getLine();
            if (line.substr(0, 1) == "#") { --n; continue; }
            if (line == "END" || contains(line, "@<TRIPOS>"))
                throw MoleExcept(2020501, "MoleReader::readMOL2Substruct", "Unexpected end of substucture block");

            const std::vector<std::string> t = tokens(line);
            if (t.size() < 3)
                throw MoleExcept(2020502, "MoleReader::readMOL2Substruct", "Not enough descriptors for substructure : " + line);
            const unsigned int position = static_cast<unsigned int>(std::atoi(t[0].c_str()));
            std::string name    = t[1];
            std::string chain   = t.size() > 5 ? t[5] : "";
            std::string subType = t.size() > 6 ? t[6] : "";
            int number = 0;

            if (name == "****" || name.empty()) name = "TMP";
            if (chain == "****" || chain.empty()) chain = "XX";
            if (!subType.empty() && subType != "****")
            {
                if (name.length() > subType.length())
                {
                    number = std::atoi(name.substr(subType.length()).c_str());
                    if (name.find(subType) == std::string::npos && diagnostics_ != nullptr)
                        diagnostics_->warning(ORIGIN, "substructure name differs from its type: " + line);
                }
                else
                {
                    // Nucleic acid: G12, C3...
                    if ((name[0] == 'G' || name[0] == 'C' || name[0] == 'A' || name[0] == 'T')
                            && std::isdigit(static_cast<unsigned char>(name[1])))
                        subType = name.substr(0, 1);
                    number = std::atoi(name.substr(1).c_str());
                }
            }
            else
            {
                // Residue type from the amino acid names (the last match wins)
                bool found = false;
                for (const ICCore::AminoAcidEntry& aa : ICCore::AMINO_ACIDS)
                {
                    if (name.find(aa.name) == std::string::npos) continue;
                    found = true;
                    if (name.length() > aa.name.length()) number = std::atoi(name.substr(aa.name.length()).c_str());
                    subType = std::string(aa.name);
                }
                if (!found) subType = name.length() > 3 ? name.substr(0, 3) : name;
            }

            const std::uint32_t residue = addResidue(chain, number, subType);
            residueOf.emplace(std::to_string(position) + name, residue);
        }
    };

    while (!c.endOfFile)
    {
        line = c.getLine();
        if (c.eofbit)
        {
            c.endOfFile = true;
            break;
        }
        if (contains(line, "@<TRIPOS>ATOM"))         { hasAtoms = true; atomLine = c.next; }
        if (contains(line, "@<TRIPOS>BOND"))         { hasBonds = true; bondLine = c.next; }
        if (contains(line, "@<TRIPOS>SET"))          { hasSets  = true; }
        if (contains(line, "@<TRIPOS>SUBSTRUCTURE")) readSubstructures();
        if (contains(line, "@<TRIPOS>MOLECULE") && hasAtoms && hasBonds)
        {
            hasNext  = true;
            nextLine = c.next - 1;
            break;
        }
    }

    if (!hasAtoms)                  throw MoleExcept(2010405, "MoleReader::READ_MOL2", "No ATOM Block found");
    if (!hasBonds && numBonds != 0) throw MoleExcept(2010406, "MoleReader::READ_MOL2", "No BOND Block found");
    if (!hasSets && numSets != 0)   throw MoleExcept(2010407, "MoleReader::READ_MOL2", "No SET Block found");
    if (c.eofbit) c.endOfFile = true;

    // Atoms
    c.seek(atomLine);
    for (unsigned int n = 1; n <= numAtoms; ++n)
    {
        line = c.getLine();
        if (line.substr(0, 1) == "#") { --n; continue; }
        if (line == "END" || contains(line, "@<TRIPOS>"))
        {
            std::ostringstream oss;
            oss << "Unexpected end of atom block. Expecting " << numAtoms << " atoms. Found " << n - 1 << " atoms" << std::endl;
            throw MoleExcept(2020601, "MoleReader::readMOL2Atom", oss.str());
        }

        const std::vector<std::string> t = tokens(line);
        if (t.size() < 6)
            throw MoleExcept(2020602, "MoleReader::readMOL2Atom", "Not enough descriptors for atom : " + line);

        Mol2Molecule::Atom atom;
        atom.serial   = static_cast<std::int32_t>(static_cast<unsigned int>(std::atoi(t[0].c_str())));
        atom.name     = t[1];
        atom.position = {coordinate(t[2]), coordinate(t[3]), coordinate(t[4])};
        atom.type     = t[5];
        unsigned int residueId = t.size() > 6 ? static_cast<unsigned int>(std::atoi(t[6].c_str())) : 0;
        std::string residueName = t.size() > 7 ? t[7] : "";
        atom.charge   = t.size() > 8 ? std::atof(t[8].c_str()) : 0.0;

        // Element from the MOL2 type (Atom::checkMOL2type), 0 when unknown
        if (atom.type.length() <= 5)
        {
            if (atom.type == "Co") atom.type = "Co.oh";
            if (const ICCore::Mol2TypeEntry* entry = ICCore::findMol2Type(atom.type))
                atom.atomicNumber = entry->atomicNumber;
        }
        if (atom.atomicNumber == 0 && diagnostics_ != nullptr)
            diagnostics_->warning(ORIGIN, "unknown MOL2 type " + atom.type + " of atom " + atom.name);

        // Substructure of the atom
        if (residueName.substr(0, 1) == "<" && residueName.substr(residueName.length() - 1) == ">")
        {
            residueName = "TMP";
            residueId   = 1;
        }
        else if (residueId == 0 && residueName.empty())
        {
            residueName = "TMP";
            residueId   = 100000;
        }
        const auto found = residueOf.find(std::to_string(residueId) + residueName);
        atom.residue = found != residueOf.end() ? found->second : PLACEHOLDER;

        molecule.atoms.push_back(std::move(atom));
    }

    line = c.getLine();
    if (!contains(line, "@<TRIPOS>BOND"))
        throw MoleExcept(2020408, "MoleReader::READ_MOL2", "Number of atoms count differs from actual atoms : " + line);

    // Bonds
    c.seek(hasBonds ? bondLine : 0);
    for (unsigned int n = 1; n <= numBonds; ++n)
    {
        line = c.getLine();
        if (line.substr(0, 1) == "#") { --n; continue; }
        if (line == "END" || contains(line, "@<TRIPOS>"))
            throw MoleExcept(2020701, "MoleReader::readMOL2Bond", "Unexpected end of bond block");

        const std::vector<std::string> t = tokens(line);
        // A missing atom field stays 0, as in MOL2Parser
        const unsigned int atom1 = t.size() > 1 ? static_cast<unsigned int>(std::atoi(t[1].c_str())) - 1 : 0u;
        const unsigned int atom2 = t.size() > 2 ? static_cast<unsigned int>(std::atoi(t[2].c_str())) - 1 : 0u;
        const std::string type   = t.size() > 3 ? t[3] : "";
        if (atom1 >= molecule.atoms.size() || atom2 >= molecule.atoms.size())
            throw MoleExcept(2020703, "MoleReader::readMOL2Bond", "Atom above the atom count on line : " + line);
        if (atom1 == atom2)
            throw MoleExcept(1040601, "Molecule::addBond", "Atoms given for the creation of the Bond are the same");

        ICCore::BondOrder order;
        if (contains(type, "1"))       order = ICCore::BondOrder::SINGLE;
        else if (contains(type, "2"))  order = ICCore::BondOrder::DOUBLE;
        else if (contains(type, "3"))  order = ICCore::BondOrder::TRIPLE;
        else if (contains(type, "ar")) order = ICCore::BondOrder::AROMATIC;
        else if (contains(type, "am")) order = ICCore::BondOrder::AMIDE;
        else
        {
            order = ICCore::BondOrder::DUMMY;
            if (diagnostics_ != nullptr)
                diagnostics_->warning(ORIGIN, "dummy bond between atoms " + molecule.atoms[atom1].name + " and "
                                              + molecule.atoms[atom2].name);
        }
        molecule.bonds.push_back({atom1, atom2, order});
    }

    line = c.getLine();
    if (!contains(line, "@<TRIPOS>") && !contains(line, "#") && !line.empty())
        throw MoleExcept(2020409, "MoleReader::READ_MOL2", "Premature end of bond block");

    if (hasNext) c.seek(nextLine);
    return true;
}



////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////// RECORDS ////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

ICCore::Record buildRecord(std::span<const Mol2Molecule> molecules, ICCore::ConformationInfo info,
                           const ICCore::PerceptionPipeline* pipeline, const ICCore::PerceptionOptions& options)
{
    ICCore::TopologyBuilder builder;

    // Chains, then residues, of each molecule
    std::vector<std::vector<ICCore::ResidueIndex>> residues(molecules.size());
    std::size_t numAtoms = 0;
    for (std::size_t m = 0; m < molecules.size(); ++m)
    {
        std::vector<ICCore::ChainIndex> chains;
        for (const std::string& chain : molecules[m].chains) chains.push_back(builder.addChain(chain));
        for (const Mol2Molecule::Residue& residue : molecules[m].residues)
            residues[m].push_back(builder.addResidue(residue.name, residue.number, chains[residue.chain]));
        numAtoms += molecules[m].atoms.size();
    }

    // Atoms; the placeholder residue of a molecule is created when first used
    ICCore::Conformation conformation(numAtoms, std::move(info));
    std::vector<std::size_t> offsets;
    ICCore::AtomIndex a = 0;
    for (std::size_t m = 0; m < molecules.size(); ++m)
    {
        offsets.push_back(a);
        builder.startMolecule();
        ICCore::ResidueIndex placeholder = ICCore::NO_INDEX;
        for (const Mol2Molecule::Atom& atom : molecules[m].atoms)
        {
            ICCore::ResidueIndex residue;
            if (atom.residue != PLACEHOLDER)
            {
                residue = residues[m][atom.residue];
            }
            else
            {
                if (placeholder == ICCore::NO_INDEX)
                    placeholder = builder.addResidue("UNK", 1000, builder.addChain("XX"), true);
                residue = placeholder;
            }

            ICCore::AtomInput input;
            input.name          = atom.name;
            input.type          = atom.type;
            input.atomicNumber  = atom.atomicNumber;
            input.serial        = atom.serial;
            input.partialCharge = atom.charge;
            input.residue       = residue;
            builder.addAtom(std::move(input));
            conformation.setPosition(a++, atom.position);
        }
    }

    for (std::size_t m = 0; m < molecules.size(); ++m)
        for (const Mol2Molecule::Bond& bond : molecules[m].bonds)
            builder.addBond(static_cast<ICCore::AtomIndex>(offsets[m] + bond.atom1),
                            static_cast<ICCore::AtomIndex>(offsets[m] + bond.atom2), bond.order);

    ICCore::Record record;
    record.topology = pipeline != nullptr ? builder.build(*pipeline, &conformation, options) : builder.build();
    record.conformation = std::move(conformation);
    return record;
}

Mol2Source::Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline,
                       ICCore::PerceptionOptions options, ICCore::Diagnostics* diagnostics)
    : reader_(path, diagnostics), path_(path), pipeline_(std::move(pipeline)), options_(options)
{
}

bool Mol2Source::next(ICCore::Record& record)
{
    Mol2Molecule molecule;
    while (reader_.next(molecule))
    {
        if (molecule.atoms.empty()) continue;
        record = buildRecord({&molecule, 1}, {path_, numRecords_, molecule.name}, pipeline_.get(), options_);
        ++numRecords_;
        return true;
    }
    return false;
}

ICCore::Record readMol2Receptor(const std::string& path, const ICCore::PerceptionPipeline* pipeline,
                                const ICCore::PerceptionOptions& options, ICCore::Diagnostics* diagnostics)
{
    Mol2Reader reader(path, diagnostics);
    std::vector<Mol2Molecule> molecules;
    Mol2Molecule molecule;
    while (reader.next(molecule))
        if (!molecule.atoms.empty()) molecules.push_back(std::move(molecule));

    const std::string name = molecules.empty() ? std::string() : molecules.front().name;
    return buildRecord(molecules, {path, 0, name}, pipeline, options);
}

}
