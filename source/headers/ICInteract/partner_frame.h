#ifndef ICINTERACT_PARTNER_FRAME_H
#define ICINTERACT_PARTNER_FRAME_H

#include <array>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <vector>

#include "headers/ICCore/conformation.h"
#include "headers/ICCore/point_grid.h"
#include "headers/ICCore/sites.h"
#include "headers/ICPharm/perception.h"
#include "headers/ICPharm/pharmacophore.h"


namespace ICInteract
{

using ICPharm::PharmacophoreType;

/**
 * @brief One partner conformation prepared for detection: its pharmacophores
 * and, for each located pharmacophore type, a cell grid of their points.
 *
 * A frame is immutable once built (the grids are built on first use, in a
 * thread-safe way): a receptor conformation paired with many ligand
 * conformations is prepared once and shared by the threads.
 */
class PartnerFrame
{
public:
    /** @brief Edge of the grid cells (Angstrom) */
    static constexpr double CELL_SIZE = 4.0;

    /**
     * @param model Pharmacophores of the molecule (PerceptionRules::model), valid for this conformation
     * @param needs Types whose points and directions are computed (DetectionPipeline::needs)
     */
    PartnerFrame(std::shared_ptr<const ICPharm::PharmacophoreModel> model, const ICCore::Conformation& conformation,
                 const ICPharm::PharmacophoreNeeds& needs = ICPharm::PharmacophoreNeeds::all());

    /**
     * @brief Frame perceiving the pharmacophores of the conformation, every type located
     * @param region Non-zero for the atoms allowed as pharmacophore anchors
     *        (see selectInterface); empty: every atom
     */
    PartnerFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                 const ICPharm::PerceptionRules& rules, std::span<const std::uint8_t> region = {});
    ~PartnerFrame();

    PartnerFrame(const PartnerFrame&) = delete;
    PartnerFrame& operator=(const PartnerFrame&) = delete;

    const ICCore::SiteIndex&         sites()          const { return *sites_; }
    const ICCore::Topology&          topology()       const { return sites_->topology(); }
    const ICCore::Conformation&      conformation()   const { return *conformation_; }
    const ICPharm::PharmacophoreSet& pharmacophores() const { return pharmacophores_; }

    /** @brief Throws when the points of a type were not computed (not in the needs of the frame) */
    void requireLocated(PharmacophoreType type) const;

    /**
     * @brief Grid of the points of the pharmacophores of a located type; the
     * point indices are positions in PharmacophoreSet::ofType(type)
     */
    const ICCore::PointGrid& grid(PharmacophoreType type) const;

    /**
     * @brief Fused ring system of each pharmacophore (rings sharing two atoms,
     * transitively, over all the aromatic rings of the frame), NO_INDEX for
     * the pharmacophores that are not rings. Computed on first use.
     */
    std::span<const std::uint32_t> ringSystems() const;

    /**
     * @brief Aromatic ring pharmacophores having the atom as a member, in
     * ring order (increasing pharmacophore index). Computed on first use.
     */
    std::span<const ICPharm::PharmacophoreIndex> ringsOfAtom(ICCore::AtomIndex atom) const;

private:
    static std::size_t slot(PharmacophoreType type) { return static_cast<std::size_t>(type); }

    const ICCore::SiteIndex*    sites_;
    const ICCore::Conformation* conformation_;
    ICPharm::PharmacophoreSet   pharmacophores_;

    mutable std::array<std::once_flag, ICPharm::NUM_PHARMACOPHORE_TYPES>   built_;
    mutable std::array<ICCore::PointGrid, ICPharm::NUM_PHARMACOPHORE_TYPES> grids_;
    mutable std::once_flag              systemsBuilt_;
    mutable std::vector<std::uint32_t>  ringSystems_;
    mutable std::once_flag              ringsOfAtomBuilt_;
    mutable ICCore::IndexTable          ringsOfAtom_;
};

/** @brief Atoms of each partner of a pair taking part in its interface */
struct InterfaceRegions
{
    std::vector<std::uint8_t> a;
    std::vector<std::uint8_t> b;
};

/**
 * @brief Heavy atoms of each partner closer than `cutoff` to a heavy atom of
 * the other one, expanded to their whole residues.
 *
 * With a cutoff of DetectionPipeline::interfaceCutoff(), frames restricted to
 * these regions give the same interactions as the whole partners.
 */
InterfaceRegions selectInterface(const ICCore::SiteIndex& a, const ICCore::Conformation& conformationA,
                                 const ICCore::SiteIndex& b, const ICCore::Conformation& conformationB,
                                 double cutoff);

}

#endif // ICINTERACT_PARTNER_FRAME_H
