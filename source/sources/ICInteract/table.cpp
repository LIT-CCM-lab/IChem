#include "headers/ICInteract/table.h"

namespace ICInteract
{

std::string_view kindName(InteractionKind kind)
{
    switch (kind)
    {
    case InteractionKind::HYDROPHOBIC:     return "Hydrophobic";
    case InteractionKind::STACK_FACE_FACE: return "Aromatic_Face/Face";
    case InteractionKind::STACK_EDGE_FACE: return "Aromatic_Edge/Face";
    case InteractionKind::HBOND:           return "HBond";
    case InteractionKind::WEAK_HBOND:      return "Weak_HBond";
    case InteractionKind::IONIC:           return "Ionic";
    case InteractionKind::PI_CATION:       return "Pi/Cation";
    case InteractionKind::METAL:           return "Metal_Acceptor";
    case InteractionKind::HALOGEN_BOND:    return "Halogen_Bond";
    case InteractionKind::HALOGEN_PI:      return "Halogen_Pi";
    }
    return "Unknown";
}

Interaction InteractionTable::get(std::size_t i) const
{
    Interaction interaction;
    interaction.kind     = kind_[i];
    interaction.role     = role_[i];
    interaction.a        = a_[i];
    interaction.b        = b_[i];
    interaction.anchorA  = anchorA_[i];
    interaction.anchorB  = anchorB_[i];
    interaction.distance = distance_[i];
    interaction.angle    = angle_[i];
    interaction.hydrogen = hydrogen_[i];
    interaction.center   = {cx_[i], cy_[i], cz_[i]};
    return interaction;
}

void InteractionTable::reserve(std::size_t rows)
{
    kind_.reserve(rows);
    role_.reserve(rows);
    a_.reserve(rows);
    b_.reserve(rows);
    anchorA_.reserve(rows);
    anchorB_.reserve(rows);
    distance_.reserve(rows);
    angle_.reserve(rows);
    hydrogen_.reserve(rows);
    cx_.reserve(rows);
    cy_.reserve(rows);
    cz_.reserve(rows);
    sources_.reserve(rows, rows);
}

std::uint32_t InteractionTable::addAtomSet(std::span<const AtomIndex> atoms)
{
    atomSets_.appendRow(atoms);
    return static_cast<std::uint32_t>(atomSets_.numRows() - 1);
}

std::size_t InteractionTable::append(const Interaction& interaction, std::span<const std::uint32_t> sources)
{
    kind_.push_back(interaction.kind);
    role_.push_back(interaction.role);
    a_.push_back(interaction.a);
    b_.push_back(interaction.b);
    anchorA_.push_back(interaction.anchorA);
    anchorB_.push_back(interaction.anchorB);
    distance_.push_back(interaction.distance);
    angle_.push_back(interaction.angle);
    hydrogen_.push_back(interaction.hydrogen);
    cx_.push_back(interaction.center.x);
    cy_.push_back(interaction.center.y);
    cz_.push_back(interaction.center.z);
    sources_.appendRow(sources);
    return kind_.size() - 1;
}

std::size_t InteractionTable::appendFrom(const InteractionTable& other, std::size_t i,
                                         std::span<const std::uint32_t> sources)
{
    SiteRef a = other.a_[i];
    SiteRef b = other.b_[i];
    if (a.kind == SiteKind::ATOM_SET) a.index = addAtomSet(other.atomSet(a.index));
    if (b.kind == SiteKind::ATOM_SET) b.index = addAtomSet(other.atomSet(b.index));

    kind_.push_back(other.kind_[i]);
    role_.push_back(other.role_[i]);
    a_.push_back(a);
    b_.push_back(b);
    anchorA_.push_back(other.anchorA_[i]);
    anchorB_.push_back(other.anchorB_[i]);
    distance_.push_back(other.distance_[i]);
    angle_.push_back(other.angle_[i]);
    hydrogen_.push_back(other.hydrogen_[i]);
    cx_.push_back(other.cx_[i]);
    cy_.push_back(other.cy_[i]);
    cz_.push_back(other.cz_[i]);
    sources_.appendRow(sources);
    return kind_.size() - 1;
}

std::span<const AtomIndex> siteAtoms(const InteractionTable& table, const SiteRef& site,
                                     const ICPharm::PharmacophoreSet& pharmacophores)
{
    return site.kind == SiteKind::ATOM_SET ? table.atomSet(site.index) : pharmacophores.members(site.index);
}

int legacyBit(InteractionKind kind, Side role, Side reference)
{
    const bool onReference = role == reference;
    switch (kind)
    {
    case InteractionKind::HYDROPHOBIC:     return 0;
    case InteractionKind::STACK_FACE_FACE: return 1;
    case InteractionKind::STACK_EDGE_FACE: return 2;
    case InteractionKind::HBOND:           return onReference ? 3 : 4;
    case InteractionKind::IONIC:           return onReference ? 5 : 6;
    case InteractionKind::PI_CATION:       return 7;
    case InteractionKind::METAL:           return 8;
    case InteractionKind::WEAK_HBOND:      return onReference ? 9 : 10;
    case InteractionKind::HALOGEN_BOND:    return 11;
    case InteractionKind::HALOGEN_PI:      return 12;
    }
    return -1;
}

InteractionKind legacyBitKind(int bit)
{
    switch (bit)
    {
    case 0:  return InteractionKind::HYDROPHOBIC;
    case 1:  return InteractionKind::STACK_FACE_FACE;
    case 2:  return InteractionKind::STACK_EDGE_FACE;
    case 3:
    case 4:  return InteractionKind::HBOND;
    case 5:
    case 6:  return InteractionKind::IONIC;
    case 7:  return InteractionKind::PI_CATION;
    case 8:  return InteractionKind::METAL;
    case 11: return InteractionKind::HALOGEN_BOND;
    case 12: return InteractionKind::HALOGEN_PI;
    default: return InteractionKind::WEAK_HBOND;
    }
}

std::string_view legacyBitName(int bit)
{
    switch (bit)
    {
    case 0:  return "Hydrophobic";
    case 1:  return "Aromatic_Face/Face";
    case 2:  return "Aromatic_Edge/Face";
    case 3:  return "HBond_PROT";
    case 4:  return "HBond_LIG";
    case 5:  return "Ionic_PROT";
    case 6:  return "Ionic_LIG";
    case 7:  return "Pi/Cation";
    case 8:  return "Metal_Acceptor";
    case 9:  return "Weak_HBond_PROT";
    case 10: return "Weak_HBond_LIG";
    case 11: return "Halogen_Bond";
    case 12: return "Halogen_Pi";
    default: return "Unknown";
    }
}

}
