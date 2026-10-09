#include "headers/ICIO/mol2_conventions.h"

#include <cctype>
#include <cstdlib>
#include <functional>
#include <map>
#include <tuple>
#include <unordered_map>
#include <utility>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICMole/moleexcept.h"

using ICMole::MoleExcept;

namespace ICIO
{

namespace
{

constexpr std::string_view ORIGIN = "MOL2 reader";

/** @brief Residue placeholder of the atoms whose substructure is not found */
constexpr std::uint32_t PLACEHOLDER = ICCore::NO_INDEX;

/** @brief Substructure id and name */
using SubstructureKey = std::pair<std::uint32_t, std::string>;

struct SubstructureKeyHash
{
    std::size_t operator()(const SubstructureKey& key) const
    {
        return std::hash<std::string>()(key.second) ^ (std::hash<std::uint32_t>()(key.first) * 0x9e3779b97f4a7c15ULL);
    }
};

/** @brief Residues of the substructures, and the residue of each substructure (id, name) */
class Residues
{
public:
    Residues(Mol2Molecule& molecule, ICCore::Diagnostics* diagnostics)
        : molecule_(molecule), diagnostics_(diagnostics)
    {
        residueOf_.emplace(SubstructureKey(100000, "TMP"), PLACEHOLDER);
    }

    void add(const Mol2SubstructureLine& substructure)
    {
        std::string name    = substructure.name;
        std::string chain   = substructure.chain;
        std::string subType = substructure.subType;
        int number = 0;

        if (name == "****" || name.empty()) name = "TMP";
        if (chain == "****" || chain.empty()) chain = "XX";
        if (!subType.empty() && subType != "****")
        {
            if (name.length() > subType.length())
            {
                number = std::atoi(name.substr(subType.length()).c_str());
                if (name.find(subType) == std::string::npos && diagnostics_ != nullptr)
                    diagnostics_->warning(ORIGIN, "substructure name differs from its type: " + substructure.line);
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
            // Residue name from the amino acid names (the last match wins)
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
        residueOf_.emplace(SubstructureKey(substructure.id, std::move(name)), residue);
    }

    /** @brief Residue of an atom (PLACEHOLDER when its substructure is not found) */
    std::uint32_t of(const Mol2AtomLine& atom)
    {
        const std::string& name = atom.substructureName;
        if (name.size() >= 2 && name.front() == '<' && name.back() == '>')
        {
            key_.first = 1;
            key_.second = "TMP";
        }
        else if (atom.substructureId == 0 && name.empty())
        {
            key_.first = 100000;
            key_.second = "TMP";
        }
        else
        {
            key_.first = atom.substructureId;
            key_.second = name;
        }
        const auto found = residueOf_.find(key_);
        return found != residueOf_.end() ? found->second : PLACEHOLDER;
    }

private:
    /** @brief Residue of this chain, number and name, added when new (Molecule::addResidu) */
    std::uint32_t addResidue(const std::string& chainName, std::int32_t number, const std::string& name)
    {
        std::uint32_t chain = 0;
        while (chain < molecule_.chains.size() && molecule_.chains[chain] != chainName) ++chain;
        if (chain == molecule_.chains.size()) molecule_.chains.push_back(chainName);
        const auto [found, inserted] = residueIndex_.emplace(std::make_tuple(chain, number, name),
                                                             static_cast<std::uint32_t>(molecule_.residues.size()));
        if (inserted) molecule_.residues.push_back({name, number, chain});
        return found->second;
    }

    Mol2Molecule&        molecule_;
    ICCore::Diagnostics* diagnostics_;
    std::map<std::tuple<std::uint32_t, std::int32_t, std::string>, std::uint32_t> residueIndex_;
    std::unordered_map<SubstructureKey, std::uint32_t, SubstructureKeyHash>    residueOf_;
    SubstructureKey key_;
};

}

Mol2Molecule applyLegacyConventions(Mol2Record&& record, ICCore::Diagnostics* diagnostics)
{
    Mol2Molecule molecule;
    molecule.name = std::move(record.molecule.name);

    Residues residues(molecule, diagnostics);
    for (const Mol2SubstructureLine& substructure : record.substructures) residues.add(substructure);

    molecule.atoms.reserve(record.atoms.size());
    for (Mol2AtomLine& line : record.atoms)
    {
        Mol2Molecule::Atom& atom = molecule.atoms.emplace_back();
        atom.name     = std::move(line.name);
        atom.type     = std::move(line.type);
        atom.serial   = line.id;
        atom.position = line.position;
        atom.charge   = line.charge;
        atom.residue  = residues.of(line);

        // Element from the MOL2 type (Atom::checkMOL2type), 0 when unknown
        if (atom.type.length() <= 5)
        {
            if (atom.type == "Co") atom.type = "Co.oh";
            if (const ICCore::Mol2TypeEntry* entry = ICCore::findMol2Type(atom.type))
                atom.atomicNumber = entry->atomicNumber;
        }
        if (atom.atomicNumber == 0 && diagnostics != nullptr)
            diagnostics->warning(ORIGIN, "unknown MOL2 type " + atom.type + " of atom " + atom.name);
    }

    molecule.bonds.reserve(record.bonds.size());
    for (const Mol2BondLine& bond : record.bonds)
    {
        if (bond.atom1 >= molecule.atoms.size() || bond.atom2 >= molecule.atoms.size())
            throw MoleExcept(2020703, "applyLegacyConventions", "Bond of an atom that was not read");
        if (bond.order == ICCore::BondOrder::DUMMY && diagnostics != nullptr)
            diagnostics->warning(ORIGIN, "dummy bond between atoms " + molecule.atoms[bond.atom1].name + " and "
                                         + molecule.atoms[bond.atom2].name);
        molecule.bonds.push_back({bond.atom1, bond.atom2, bond.order});
    }
    return molecule;
}

}
