#include "headers/ICInteract/table.h"

namespace ICInteract
{

std::string_view kindName(InteractionKind kind)
{
    switch (kind)
    {
    case InteractionKind::HYDROPHOBIC:  return "Hydrophobic";
    case InteractionKind::AR_FACE_FACE: return "Aromatic_Face/Face";
    case InteractionKind::AR_EDGE_FACE: return "Aromatic_Edge/Face";
    case InteractionKind::HBOND_PROT:   return "HBond_PROT";
    case InteractionKind::HBOND_LIG:    return "HBond_LIG";
    case InteractionKind::IONIC_PROT:   return "Ionic_PROT";
    case InteractionKind::IONIC_LIG:    return "Ionic_LIG";
    case InteractionKind::PI_CATION:    return "Pi/Cation";
    case InteractionKind::METAL:        return "Metal_Acceptor";
    case InteractionKind::WHBOND_PROT:  return "Weak_HBond_PROT";
    case InteractionKind::WHBOND_LIG:   return "Weak_HBond_LIG";
    }
    return "Unknown";
}

Interaction InteractionTable::get(std::size_t i) const
{
    Interaction interaction;
    interaction.kind           = kind_[i];
    interaction.receptor       = receptor_[i];
    interaction.ligand         = ligand_[i];
    interaction.receptorAnchor = receptorAnchor_[i];
    interaction.ligandAnchor   = ligandAnchor_[i];
    interaction.distance       = distance_[i];
    interaction.angle          = angle_[i];
    interaction.hydrogen       = hydrogen_[i];
    interaction.center         = {cx_[i], cy_[i], cz_[i]};
    return interaction;
}

std::uint32_t InteractionTable::addAtomSet(std::span<const AtomIndex> atoms)
{
    atomSets_.appendRow(atoms);
    return static_cast<std::uint32_t>(atomSets_.numRows() - 1);
}

std::size_t InteractionTable::append(const Interaction& interaction, std::span<const std::uint32_t> sources)
{
    kind_.push_back(interaction.kind);
    receptor_.push_back(interaction.receptor);
    ligand_.push_back(interaction.ligand);
    receptorAnchor_.push_back(interaction.receptorAnchor);
    ligandAnchor_.push_back(interaction.ligandAnchor);
    distance_.push_back(interaction.distance);
    angle_.push_back(interaction.angle);
    hydrogen_.push_back(interaction.hydrogen);
    cx_.push_back(interaction.center.x);
    cy_.push_back(interaction.center.y);
    cz_.push_back(interaction.center.z);
    sources_.appendRow(sources);
    return kind_.size() - 1;
}

}
