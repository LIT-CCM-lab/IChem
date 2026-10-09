#ifndef ICINTERACT_FILTERS_H
#define ICINTERACT_FILTERS_H

#include <string>

#include "headers/ICInteract/partner_frame.h"
#include "headers/ICInteract/settings.h"
#include "headers/ICInteract/table.h"

/**
 * @file filters.h
 * @brief Optional reductions of an interaction table, chosen by the user.
 * A filter builds a new table; each of its rows lists the input rows it
 * comes from.
 */
namespace ICInteract
{

class InteractionFilter
{
public:
    virtual ~InteractionFilter() = default;
    virtual InteractionTable apply(const InteractionTable& input, const PartnerFrame& a, const PartnerFrame& b) const = 0;

    /** @brief Pharmacophore types whose points and directions apply() reads (none by default) */
    virtual ICPharm::PharmacophoreNeeds needs() const { return {}; }
};

/**
 * @brief Hydrophobic contacts selected as the legacy detection does, B being
 * the ligand and A the receptor:
 *  1. for each B atom, the closest A atom of each A residue, except pairs of
 *     aromatic atoms and residues with the same legacy identifier as the B
 *     atom's (in A residue order);
 *  2. then every pair of atoms of aromatic rings (B rings, A rings, ring
 *     atom order), each pair once.
 */
class LegacyHydrophobicSelection final : public InteractionFilter
{
public:
    InteractionTable apply(const InteractionTable& input, const PartnerFrame& a, const PartnerFrame& b) const override;
};

/**
 * @brief Stackings of the same kind between the same fused ring systems (and
 * residues) of A and B: the closest one is kept, or for Face/Face with
 * StackMerge::CENTER, one stacking between the planes fitted on all their
 * rings (after the other stackings)
 */
class StackingMerge final : public InteractionFilter
{
public:
    explicit StackingMerge(StackMerge mode) : mode_(mode) {}
    InteractionTable apply(const InteractionTable& input, const PartnerFrame& a, const PartnerFrame& b) const override;

private:
    StackMerge mode_;
};

/**
 * @brief Hydrophobic contacts whose centres are closer than 1 Angstrom,
 * merged greedily in table order until stable (the legacy mergeInteractions):
 * each side of a merged contact is the one closest to the new centre
 */
class HydrophobicClustering final : public InteractionFilter
{
public:
    InteractionTable apply(const InteractionTable& input, const PartnerFrame& a, const PartnerFrame& b) const override;
    ICPharm::PharmacophoreNeeds needs() const override
    {
        return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::HYDROPHOBIC);
    }
};

/** @brief Residue identifier as written by ICMole ("NAM1234-CH", padded) */
std::string legacyResidueIdentifier(const ICCore::Topology& topology, ICCore::ResidueIndex residue);

}

#endif // ICINTERACT_FILTERS_H
