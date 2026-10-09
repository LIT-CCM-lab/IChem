#ifndef ICIO_MOL2_CONVENTIONS_H
#define ICIO_MOL2_CONVENTIONS_H

#include <cstdint>
#include <string>
#include <vector>

#include "headers/ICCore/core_types.h"
#include "headers/ICCore/diagnostics.h"
#include "headers/ICIO/mol2_reader.h"

/**
 * @file mol2_conventions.h
 * @brief How ICMole interprets a MOL2 record (MOL2Parser.cpp, Molecule::addResidu,
 * Atom::checkMOL2type): residues, chains and elements.
 */
namespace ICIO
{

/** @brief One MOL2 record as ICMole interprets it, before any perception */
struct Mol2Molecule
{
    struct Residue
    {
        std::string   name;
        std::int32_t  number = 0;
        std::uint32_t chain  = 0;  /*!< Index in chains */
    };

    struct Atom
    {
        std::string   name;
        std::string   type;           /*!< MOL2 type ("Co" read as "Co.oh") */
        std::uint8_t  atomicNumber = 0;  /*!< From the MOL2 type, 0 when unknown */
        std::int32_t  serial = 0;
        ICCore::Vec3  position;       /*!< Rounded to 3 decimals */
        double        charge = 0.0;
        std::uint32_t residue = ICCore::NO_INDEX;  /*!< NO_INDEX: no substructure (the "UNK 1000" placeholder) */
    };

    struct Bond
    {
        std::uint32_t     atom1 = 0;
        std::uint32_t     atom2 = 0;
        ICCore::BondOrder order = ICCore::BondOrder::UNKNOWN;
    };

    std::string              name;
    std::vector<std::string> chains;    /*!< In order of first appearance */
    std::vector<Residue>     residues;  /*!< In substructure order */
    std::vector<Atom>        atoms;
    std::vector<Bond>        bonds;
};

/**
 * @brief A record as ICMole reads it.
 *  - Residues, from the substructures: a "****" or missing name is "TMP",
 *    a "****" or missing chain "XX". The residue name is the substructure
 *    sub-type and its number the substructure name without the sub-type
 *    ("ALA12" of sub-type "ALA": ALA 12). Without sub-type: one-letter
 *    nucleic acid names ("G12": G 12), else the last amino acid name found
 *    in the substructure name (ICCore::AMINO_ACIDS), else its first three
 *    characters. Residues of the same chain, number and name are one.
 *  - Atom residue: the substructure of the same id and name. "<...>" names
 *    are substructure 1 "TMP"; atoms without substructure, or whose
 *    substructure is not found, get the placeholder residue (NO_INDEX).
 *  - MOL2 type "Co" read as "Co.oh"; element from ICCore::MOL2_TYPES.
 *
 * Warnings (in this order): substructure names that do not contain their
 * sub-type, unknown MOL2 types, dummy bonds.
 *
 * @throw ICCore::Error 2020703 when a bond refers to an atom that was not read
 */
Mol2Molecule applyLegacyConventions(Mol2Record&& record, ICCore::Diagnostics* diagnostics = nullptr);

}

#endif // ICIO_MOL2_CONVENTIONS_H
