#ifndef ICINTERACT_DETECTOR_H
#define ICINTERACT_DETECTOR_H

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "headers/ICCalcs/neighborsearch.hpp"
#include "headers/ICCore/site_geometry.h"
#include "headers/ICCore/sites.h"
#include "headers/ICInteract/table.h"

/**
 * @file detector.h
 * @brief Native interaction detection on ICCore topologies and conformations.
 *
 * It reproduces the legacy ICMole detection (Interactions::detectInteractions
 * with the canonical order, mergeStackings, mergeInteractions) exactly, with
 * the same arithmetic, so that the two can be compared interaction by
 * interaction.
 */
namespace ICInteract
{

/**
 * @brief One receptor conformation prepared for detection, once for every
 * ligand conformation it is paired with: aromatic ring geometry and the
 * search points (heavy atoms in atom order, then aromatic ring centroids)
 * with their KD-tree.
 */
class ReceptorFrame
{
public:
    ReceptorFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation);

    const ICCore::SiteIndex&    sites()        const { return *sites_; }
    const ICCore::Topology&     topology()     const { return sites_->topology(); }
    const ICCore::Conformation& conformation() const { return *conformation_; }
    const ICCore::RingGeometry& rings()        const { return rings_; }

    /** @brief Search points 0 .. numAtomPoints()-1 are atoms, the next ones ring centroids */
    std::size_t numAtomPoints() const { return atoms_.size(); }
    AtomIndex   pointAtom(std::size_t point) const { return atoms_[point]; }
    std::size_t pointRing(std::size_t point) const { return point - atoms_.size(); }
    bool        isRingPoint(std::size_t point) const { return point >= atoms_.size(); }

    const NeighborSearch& search() const { return *search_; }

private:
    const ICCore::SiteIndex*        sites_;
    const ICCore::Conformation*     conformation_;
    ICCore::RingGeometry            rings_;
    std::vector<AtomIndex>          atoms_;
    std::unique_ptr<NeighborSearch> search_;
};

/** @brief One ligand conformation: aromatic ring geometry and heavy atoms (query points) */
class LigandFrame
{
public:
    LigandFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation);

    const ICCore::SiteIndex&    sites()        const { return *sites_; }
    const ICCore::Topology&     topology()     const { return sites_->topology(); }
    const ICCore::Conformation& conformation() const { return *conformation_; }
    const ICCore::RingGeometry& rings()        const { return rings_; }

    AtomIndex pointAtom(std::size_t point) const { return atoms_[point]; }
    const std::vector<std::array<double, 3>>& points() const { return points_; }

private:
    const ICCore::SiteIndex*           sites_;
    const ICCore::Conformation*        conformation_;
    ICCore::RingGeometry               rings_;
    std::vector<AtomIndex>             atoms_;
    std::vector<std::array<double, 3>> points_;
};

/**
 * @brief Interactions of the requested kinds, before the merging filters:
 * atom pair checks (in (ligand atom, receptor point) order; the hydrophobic
 * contacts of a ligand atom follow its other interactions, best one per
 * receptor residue), aromatic ring atom hydrophobic contacts, then ligand ring
 * pi-cations and stackings
 */
InteractionTable detectRaw(const ReceptorFrame& receptor, const LigandFrame& ligand,
                           const DetectionSettings& settings);

/**
 * @brief Stackings between the same ligand and receptor fused ring systems
 * (per receptor residue and kind): closest one kept, or for Face/Face with
 * StackMerge::CENTER one stacking between the fitted planes (appended last)
 */
InteractionTable mergeStackings(const InteractionTable& input, const ReceptorFrame& receptor,
                                const LigandFrame& ligand, StackMerge mode);

/** @brief Hydrophobic contacts whose midpoints are closer than 1 Angstrom, merged (greedy, in table order) */
InteractionTable clusterHydrophobic(const InteractionTable& input, const ReceptorFrame& receptor,
                                    const LigandFrame& ligand);

/** @brief detectRaw, then mergeStackings and clusterHydrophobic as requested by the settings */
InteractionTable detect(const ReceptorFrame& receptor, const LigandFrame& ligand,
                        const DetectionSettings& settings);

/** @brief Atoms of one side of an interaction (atom, ring atoms or atom set), in site order */
std::vector<AtomIndex> siteAtoms(const InteractionTable& table, const SiteRef& site,
                                 const ICCore::SiteIndex& sites);

/** @brief Residue identifier as written by ICMole ("NAM1234-CH", padded) */
std::string legacyResidueIdentifier(const ICCore::Topology& topology, ICCore::ResidueIndex residue);

}

#endif // ICINTERACT_DETECTOR_H
