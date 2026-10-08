#include "headers/ICPerceive/mol2_typing.h"

#include <algorithm>
#include <array>
#include <string_view>

#include "headers/ICCore/chem_tables.h"

namespace ICPerceive
{

using ICCore::AtomFlag;
using ICCore::AtomIndex;

namespace
{

// Neighbour types that make an atom polar (Atom::Hyd_Db)
constexpr std::array<std::string_view, 6> POLAR_NEIGHBOURS = {"N.4", "N.2", "O.2", "N.ar", "N.1", "N.am"};

// Nitrogen types that are never acceptors (Atom::A_Atm)
constexpr std::array<std::string_view, 3> NON_ACCEPTOR_N = {"N.pl3", "N.am", "N.4"};

// Metal types (Atom::Met_list)
constexpr std::array<std::string_view, 20> METAL_TYPES = {
    "Ca", "Cd", "Co", "Cu", "Fe", "Mg", "Mn", "Ni", "Zn", "Na",
    "CA", "CD", "CO", "CU", "FE", "MG", "MN", "NI", "ZN", "NA"};

template <std::size_t N>
bool among(const std::array<std::string_view, N>& list, std::string_view value)
{
    return std::find(list.begin(), list.end(), value) != list.end();
}

// Property tokens are looked up as substrings, as ICMole does ("A" is found in "Ar")
bool has(std::string_view properties, std::string_view token)
{
    return properties.find(token) != std::string_view::npos;
}

}

void Mol2AtomTyper::perceive(const ICCore::Conformation*, const ICCore::PerceptionOptions&,
                             ICCore::AnnotationWriter& out) const
{
    const ICCore::Topology& top = out.topology();

    for (AtomIndex a = 0; a < top.numAtoms(); ++a)
    {
        std::string_view type = top.atomType(a);
        if (type.empty() || type.size() > 5) continue;
        if (type == "Co") type = "Co.oh";
        const ICCore::Mol2TypeEntry* entry = ICCore::findMol2Type(type);
        if (entry == nullptr) continue;

        const std::string_view prop = entry->properties;
        const std::uint8_t z = entry->atomicNumber;
        const double formal = top.formalCharge(a);
        const auto neighbours = top.neighbours(a);
        const auto bonds = top.atomBonds(a);
        const bool bondedToH = std::any_of(neighbours.begin(), neighbours.end(),
                                           [&](AtomIndex n) { return top.atomicNumber(n) == 1; });

        const bool aromatic = has(prop, "Ar");
        out.setAtomFlag(a, AtomFlag::AROMATIC, aromatic);

        if (has(prop, "H") || (aromatic && z == 6))
        {
            bool polar = false;
            unsigned int aromaticNpl3 = 0;
            for (std::size_t k = 0; k < neighbours.size(); ++k)
            {
                const std::string_view other = top.atomType(neighbours[k]);
                const bool aromaticBond = top.bond(bonds[k]).order == ICCore::BondOrder::AROMATIC;
                if (z == 6)
                {
                    if (among(POLAR_NEIGHBOURS, other) || (aromaticBond && other == "O.co2")) polar = true;
                    else if (aromaticBond && other == "N.pl3") ++aromaticNpl3;
                }
                else if (among(POLAR_NEIGHBOURS, other))
                {
                    polar = true;
                }
            }
            if (!polar && aromaticNpl3 < 2) out.setAtomFlag(a, AtomFlag::HYDROPHOBIC);
        }

        if (has(prop, "np"))    out.setAtomFlag(a, AtomFlag::APOLAR);
        if (has(prop, "PLUS"))  out.setAtomFlag(a, AtomFlag::CATION);
        if (has(prop, "MOINS")) out.setAtomFlag(a, AtomFlag::ANION);
        if (has(prop, "NOP"))   out.setAtomFlag(a, AtomFlag::DUMMY);
        if (among(METAL_TYPES, type)) out.setAtomFlag(a, AtomFlag::METAL);

        bool acceptor = false;
        if (has(prop, "A"))
        {
            if (formal < 0)                                    acceptor = true;
            else if (formal == 0 && z == 8)                    acceptor = true;
            else if (formal == 0 && z == 7 && !among(NON_ACCEPTOR_N, type)) acceptor = !bondedToH;
        }

        if (has(prop, "D") && (z == 7 || z == 8 || z == 16) && bondedToH)
            out.setAtomFlag(a, AtomFlag::DONOR);

        if (aromatic)
        {
            // Aromatic nitrogen with an aromatic bond
            if (z == 7)
                for (const ICCore::BondIndex b : bonds)
                    if (top.bond(b).order == ICCore::BondOrder::AROMATIC) acceptor = true;
        }
        else if ((z == 16 || z == 9 || z == 35 || z == 17 || z == 53) && formal == 0)
        {
            out.setAtomFlag(a, AtomFlag::WEAK_ACCEPTOR);
        }
        out.setAtomFlag(a, AtomFlag::ACCEPTOR, acceptor);

        if (z == 6 && bondedToH && (aromatic || neighbours.size() == 3 || neighbours.size() == 2))
            out.setAtomFlag(a, AtomFlag::WEAK_DONOR);
    }
}

}
