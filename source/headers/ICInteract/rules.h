#ifndef ICINTERACT_RULES_H
#define ICINTERACT_RULES_H

#include <array>
#include <cstdint>
#include <span>
#include <vector>

#include "headers/ICInteract/partner_frame.h"
#include "headers/ICInteract/settings.h"
#include "headers/ICInteract/table.h"

/**
 * @file rules.h
 * @brief Interaction rules: each one finds the interactions of one or two
 * kinds between the pharmacophores of two partners, in both directions.
 *
 * The rules keep the legacy arithmetic (geometry.h) and threshold tests, so
 * that they retrieve the legacy interactions.
 */
namespace ICInteract
{

/** @brief Pharmacophore pair closer than a cutoff: a on partner A, b on partner B */
struct Contact
{
    PharmacophoreIndex a;
    PharmacophoreIndex b;
    double             distance;
};

/**
 * @brief Pharmacophores of type `typeA` on A and `typeB` on B whose points
 * are closer than `cutoff` (included). The KD-tree of A is queried with the
 * points of B; distances are those of the KD-tree, as in the legacy
 * detection.
 */
void findContacts(const PartnerFrame& a, PharmacophoreType typeA,
                  const PartnerFrame& b, PharmacophoreType typeB,
                  double cutoff, std::vector<Contact>& contacts);

/**
 * @brief Interactions found by one rule, appended to the table in the order
 * of their keys (whatever the order in which the rule found them)
 */
class RuleOutput
{
public:
    /** @brief Sort key: (direction rank, B order key, A order key, sub-index) */
    using Key = std::array<std::uint32_t, 4>;

    void add(const Key& key, const Interaction& interaction) { rows_.push_back({key, interaction}); }

    /** @brief Appends the rows of the requested kinds to the table, in key order (stable) */
    void appendTo(InteractionTable& table, const DetectionSettings& settings);

private:
    struct Row
    {
        Key         key;
        Interaction interaction;
    };
    std::vector<Row> rows_;
};

class InteractionRule
{
public:
    virtual ~InteractionRule() = default;

    /** @brief Kinds the rule can report */
    virtual std::vector<InteractionKind> kinds() const = 0;

    /** @brief Largest distance between the points of two pharmacophores of an interaction */
    virtual double cutoff() const = 0;

    /** @brief Pharmacophore types whose points and directions detect() reads, on both partners */
    virtual ICPharm::PharmacophoreNeeds needs() const = 0;

    virtual void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const = 0;
};

/**
 * @brief Hydrophobic contact: two hydrophobic pharmacophores within the
 * distance window. Every pair is reported (see LegacyHydrophobicSelection).
 */
class HydrophobicRule final : public InteractionRule
{
public:
    explicit HydrophobicRule(const DistanceWindow& distance) : distance_(distance) {}
    std::vector<InteractionKind> kinds() const override { return {InteractionKind::HYDROPHOBIC}; }
    double cutoff() const override { return distance_.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::HYDROPHOBIC); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    DistanceWindow distance_;
};

/**
 * @brief Aromatic stacking of two rings whose centroids are within the
 * distance window. The ring carbon pairs closer than the window maximum (and
 * farther than its minimum) are tested: Face/Face if one pair has its atom
 * normals within the face window, otherwise Edge/Face if more than five pairs
 * are within the edge window. The reported angle is that of the last
 * matching pair, B ring atoms being the outer loop (legacy definition).
 */
class StackingRule final : public InteractionRule
{
public:
    explicit StackingRule(const StackingParameters& params) : params_(params) {}
    std::vector<InteractionKind> kinds() const override
    {
        return {InteractionKind::STACK_FACE_FACE, InteractionKind::STACK_EDGE_FACE};
    }
    double cutoff() const override { return params_.distance.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::AROMATIC_RING); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    StackingParameters params_;
};

/**
 * @brief Hydrogen bond: donor and acceptor within the distance window, and
 * the angle donor-H...acceptor at one of the donor hydrogens within the
 * angle window (one interaction per such hydrogen).
 *
 * Strong: H-bond donor x H-bond acceptor. Weak: {H-bond donor, weak donor} x
 * {H-bond acceptor, weak acceptor}, except H-bond donor x H-bond acceptor.
 */
class HBondRule final : public InteractionRule
{
public:
    HBondRule(const HBondParameters& params, bool weak) : params_(params), weak_(weak) {}
    std::vector<InteractionKind> kinds() const override
    {
        return {weak_ ? InteractionKind::WEAK_HBOND : InteractionKind::HBOND};
    }
    double cutoff() const override { return params_.distance.max; }
    ICPharm::PharmacophoreNeeds needs() const override;
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    HBondParameters params_;
    bool            weak_;
};

/** @brief Ionic interaction: cation and anion within the distance window */
class IonicRule final : public InteractionRule
{
public:
    explicit IonicRule(const DistanceWindow& distance) : distance_(distance) {}
    std::vector<InteractionKind> kinds() const override { return {InteractionKind::IONIC}; }
    double cutoff() const override { return distance_.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::CATION).add(PharmacophoreType::ANION); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    DistanceWindow distance_;
};

/**
 * @brief Pi-cation: ring centroid and cation within the distance window, and
 * the angle between the ring normal and the cation direction (or its
 * supplement) within the angle window, bounds included. The same thresholds
 * apply whichever partner holds the ring.
 */
class PiCationRule final : public InteractionRule
{
public:
    explicit PiCationRule(const PiCationParameters& params) : params_(params) {}
    std::vector<InteractionKind> kinds() const override { return {InteractionKind::PI_CATION}; }
    double cutoff() const override { return params_.distance.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::AROMATIC_RING).add(PharmacophoreType::CATION); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    PiCationParameters params_;
};

/** @brief Metal coordination: metal and metal acceptor within the distance window */
class MetalRule final : public InteractionRule
{
public:
    explicit MetalRule(const DistanceWindow& distance) : distance_(distance) {}
    std::vector<InteractionKind> kinds() const override { return {InteractionKind::METAL}; }
    double cutoff() const override { return distance_.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::METAL).add(PharmacophoreType::METAL_ACCEPTOR); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    DistanceWindow distance_;
};

/**
 * @brief Halogen bond: halogen and acceptor within the distance window, the
 * angle R-X...A at the halogen within the donor window, and the angle X...A-Y
 * within the acceptor window for every heavy-atom neighbour Y of the acceptor
 * (no test for an acceptor without one, e.g. a water oxygen). Reported angle:
 * R-X...A.
 */
class HalogenBondRule final : public InteractionRule
{
public:
    explicit HalogenBondRule(const HalogenBondParameters& params) : params_(params) {}
    std::vector<InteractionKind> kinds() const override { return {InteractionKind::HALOGEN_BOND}; }
    double cutoff() const override { return params_.distance.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::HALOGEN_DONOR).add(PharmacophoreType::HALOGEN_ACCEPTOR); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    HalogenBondParameters params_;
};

/**
 * @brief Halogen-pi: halogen and aromatic ring centroid within the pi distance
 * window, and the angle R-X...centroid at the halogen within the donor window.
 * Reported angle: R-X...centroid.
 */
class HalogenPiRule final : public InteractionRule
{
public:
    explicit HalogenPiRule(const HalogenBondParameters& params) : params_(params) {}
    std::vector<InteractionKind> kinds() const override { return {InteractionKind::HALOGEN_PI}; }
    double cutoff() const override { return params_.piDistance.max; }
    ICPharm::PharmacophoreNeeds needs() const override { return ICPharm::PharmacophoreNeeds().add(PharmacophoreType::HALOGEN_DONOR).add(PharmacophoreType::AROMATIC_RING); }
    void detect(const PartnerFrame& a, const PartnerFrame& b, RuleOutput& out) const override;

private:
    HalogenBondParameters params_;
};

}

#endif // ICINTERACT_RULES_H
