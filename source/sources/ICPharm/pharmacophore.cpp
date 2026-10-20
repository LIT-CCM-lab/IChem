#include "headers/ICPharm/pharmacophore.h"

#include <limits>
#include <string>

#include "headers/ICCore/conformation.h"
#include "headers/ICCore/error.h"
#include "headers/ICCore/sites.h"
#include "headers/ICPharm/perception.h"

namespace ICPharm
{

std::string_view typeName(PharmacophoreType type)
{
    switch (type)
    {
    case PharmacophoreType::HB_DONOR:         return "HBDonor";
    case PharmacophoreType::HB_ACCEPTOR:      return "HBAcceptor";
    case PharmacophoreType::WEAK_HB_DONOR:    return "WeakHBDonor";
    case PharmacophoreType::WEAK_HB_ACCEPTOR: return "WeakHBAcceptor";
    case PharmacophoreType::CATION:           return "Cation";
    case PharmacophoreType::ANION:            return "Anion";
    case PharmacophoreType::METAL:            return "Metal";
    case PharmacophoreType::METAL_ACCEPTOR:   return "MetalAcceptor";
    case PharmacophoreType::HYDROPHOBIC:      return "Hydrophobic";
    case PharmacophoreType::AROMATIC_RING:    return "AromaticRing";
    case PharmacophoreType::HALOGEN_DONOR:    return "HalogenDonor";
    case PharmacophoreType::HALOGEN_ACCEPTOR: return "HalogenAcceptor";
    }
    return "Unknown";
}

////////////////////////////////// MODEL ///////////////////////////////////////

PharmacophoreModel::Builder::Builder(const ICCore::SiteIndex& sites) : numAtoms_(sites.topology().numAtoms())
{
    model_.sites_ = &sites;
}

void PharmacophoreModel::Builder::closeRule()
{
    if (!model_.parts_.empty()) model_.parts_.back().last = static_cast<PharmacophoreIndex>(model_.size());
}

void PharmacophoreModel::Builder::startRule(std::shared_ptr<const PharmacophoreRule> rule)
{
    closeRule();
    const auto first = static_cast<PharmacophoreIndex>(model_.size());
    model_.parts_.push_back({std::move(rule), first, first});
}

PharmacophoreIndex PharmacophoreModel::Builder::add(PharmacophoreType type, ResidueIndex residue, AtomIndex anchor,
                                                    std::span<const AtomIndex> members,
                                                    std::span<const AtomIndex> directionAtoms, std::uint32_t source)
{
    PharmacophoreModel& m = model_;
    const auto index = static_cast<PharmacophoreIndex>(m.type_.size());

    m.type_.push_back(type);
    m.residue_.push_back(residue);
    m.anchor_.push_back(anchor);
    m.orderKey_.push_back(anchor != ICCore::NO_INDEX ? anchor
                                                     : static_cast<std::uint32_t>(numAtoms_) + numUnanchored_++);
    m.source_.push_back(source);
    m.members_.appendRow(members);
    m.dirAtom_.insert(m.dirAtom_.end(), directionAtoms.begin(), directionAtoms.end());
    m.dirOffsets_.push_back(static_cast<std::uint32_t>(m.dirAtom_.size()));
    m.byType_[static_cast<std::size_t>(type)].push_back(index);
    return index;
}

PharmacophoreModel PharmacophoreModel::Builder::build() &&
{
    closeRule();
    return std::move(model_);
}



/////////////////////////////////// SET ////////////////////////////////////////

PharmacophoreSet::PharmacophoreSet(std::shared_ptr<const PharmacophoreModel> model,
                                   const ICCore::Conformation& conformation, const PharmacophoreNeeds& needs)
    : model_(std::move(model)), located_(needs)
{
    if (conformation.numAtoms() != model_->sites().topology().numAtoms())
        throw ICCore::Error(5070201, "ICPharm::PharmacophoreSet",
                            "Conformation of " + std::to_string(conformation.numAtoms()) + " atoms for a topology of "
                            + std::to_string(model_->sites().topology().numAtoms()));

    constexpr double NOT_LOCATED = std::numeric_limits<double>::quiet_NaN();
    x_.assign(model_->size(), NOT_LOCATED);
    y_.assign(model_->size(), NOT_LOCATED);
    z_.assign(model_->size(), NOT_LOCATED);
    dx_.assign(model_->totalDirections(), NOT_LOCATED);
    dy_.assign(model_->totalDirections(), NOT_LOCATED);
    dz_.assign(model_->totalDirections(), NOT_LOCATED);

    Writer writer(*this);
    for (const PharmacophoreModel::RulePart& part : model_->parts())
        if (part.first != part.last && needs.has(part.rule->type()))
            part.rule->locate(*model_, part.first, part.last, conformation, writer);
}

}
