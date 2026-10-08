#ifndef ICCORE_CHEM_TABLES_H
#define ICCORE_CHEM_TABLES_H

#include <array>
#include <cstdint>
#include <string_view>

#include "headers/ICCore/core_types.h"

/**
 * @file chem_tables.h
 * @brief Reference tables used by the readers and the perceivers. They are
 * the ICMole tables (moledata.h), in the same order: lookups that keep the
 * first or the last match give the same results (checked by a unit test).
 */
namespace ICCore
{

/** @brief A SYBYL MOL2 atom type: its pharmacophoric property string and element */
struct Mol2TypeEntry
{
    std::string_view type;
    std::string_view properties;  /*!< "Ar", "H", "A", "D", "np", "PLUS", "MOINS", "NOP" tokens */
    std::uint8_t     atomicNumber;
};

inline constexpr std::array<Mol2TypeEntry, 51> MOL2_TYPES = {{
    {"H",     "NOP",         1},
    {"C.3",   "H, np, ",     6},
    {"C.2",   "np",          6},
    {"O.2",   "A",           8},
    {"N.am",  "D",           7},
    {"C.ar",  "Ar, np, ",    6},
    {"O.3",   "A, D, ",      8},
    {"O.co2", "A, MOINS, ",  8},
    {"N.pl3", "D",           7},
    {"S.3",   "H, A, np, ", 16},
    {"N.4",   "D, PLUS, ",   7},
    {"N.2",   "A",           7},
    {"C.cat", "PLUS, np, ",  6},
    {"P.3",   "NOP",        15},
    {"N.ar",  "Ar, A, D, ",  7},
    {"F",     "H",           9},
    {"Mg",    "D, PLUS, ",  12},
    {"S.o2",  "NOP",        16},
    {"Cl",    "H, np, ",    17},
    {"I",     "H, np, ",    53},
    {"Zn",    "D, PLUS, ",  30},
    {"N.3",   "D",           7},
    {"C.1",   "H, np, ",     6},
    {"Mn",    "D, PLUS, ",  25},
    {"K",     "",           19},
    {"Br",    "H, np, ",    35},
    {"Ca",    "D, PLUS, ",  20},
    {"S.2",   "",           16},
    {"N.1",   "A",           7},
    {"Fe",    "D, PLUS, ",  26},
    {"S.o",   "NOP",        16},
    {"Du",    "",            1},
    {"S",     "",           16},
    {"P",     "",           15},
    {"Na",    "PLUS",       11},
    {"Li",    "",            3},
    {"Al",    "",           13},
    {"Cu",    "D, PLUS, ",  29},
    {"LP",    "",            1},
    {"Du.C",  "",            1},
    {"O.spc", "A, D, ",      8},
    {"O.t3p", "A, D, ",      8},
    {"H.spc", "NOP",         1},
    {"H.t3p", "NOP",         1},
    {"Si",    "",           14},
    {"Cr.oh", "",           24},
    {"Cr.th", "",           24},
    {"Se",    "",           34},
    {"Sn",    "",           50},
    {"Mo",    "",           42},
    {"Co.oh", "",           27},
}};

/** @brief Entry of a MOL2 type (exact match), nullptr when unknown */
inline const Mol2TypeEntry* findMol2Type(std::string_view type)
{
    for (const Mol2TypeEntry& entry : MOL2_TYPES)
        if (entry.type == type) return &entry;
    return nullptr;
}

/** @brief A residue name known without dictionary: amino acids and waters */
struct AminoAcidEntry
{
    std::string_view code;  /*!< One-letter code, empty when none */
    std::string_view name;
    ResidueClass     residueClass;
};

inline constexpr std::array<AminoAcidEntry, 29> AMINO_ACIDS = {{
    {"A", "ALA", ResidueClass::STANDARD_AMINO_ACID},
    {"C", "CYS", ResidueClass::STANDARD_AMINO_ACID},
    {"D", "ASP", ResidueClass::STANDARD_AMINO_ACID},
    {"E", "GLU", ResidueClass::STANDARD_AMINO_ACID},
    {"F", "PHE", ResidueClass::STANDARD_AMINO_ACID},
    {"G", "GLY", ResidueClass::STANDARD_AMINO_ACID},
    {"H", "HIS", ResidueClass::STANDARD_AMINO_ACID},
    {"I", "ILE", ResidueClass::STANDARD_AMINO_ACID},
    {"K", "LYS", ResidueClass::STANDARD_AMINO_ACID},
    {"L", "LEU", ResidueClass::STANDARD_AMINO_ACID},
    {"M", "MET", ResidueClass::STANDARD_AMINO_ACID},
    {"N", "ASN", ResidueClass::STANDARD_AMINO_ACID},
    {"O", "PYL", ResidueClass::STANDARD_AMINO_ACID},
    {"P", "PRO", ResidueClass::STANDARD_AMINO_ACID},
    {"Q", "GLN", ResidueClass::STANDARD_AMINO_ACID},
    {"R", "ARG", ResidueClass::STANDARD_AMINO_ACID},
    {"S", "SER", ResidueClass::STANDARD_AMINO_ACID},
    {"T", "THR", ResidueClass::STANDARD_AMINO_ACID},
    {"U", "SEC", ResidueClass::STANDARD_AMINO_ACID},
    {"V", "VAL", ResidueClass::STANDARD_AMINO_ACID},
    {"W", "TRP", ResidueClass::STANDARD_AMINO_ACID},
    {"Y", "TYR", ResidueClass::STANDARD_AMINO_ACID},
    {"",  "HIE", ResidueClass::STANDARD_AMINO_ACID},
    {"",  "HID", ResidueClass::STANDARD_AMINO_ACID},
    {"",  "HOH", ResidueClass::WATER},
    {"",  "WAT", ResidueClass::WATER},
    {"",  "WTR", ResidueClass::WATER},
    {"",  "MTO", ResidueClass::WATER},
    {"",  "DOD", ResidueClass::WATER},
}};

}

#endif // ICCORE_CHEM_TABLES_H
