#include "headers/ICInteract/partner_frame.h"

#include "headers/ICCore/error.h"
#include "headers/ICInteract/geometry.h"

namespace ICInteract
{

using ICCore::AtomIndex;
using ICCore::Feature;

PartnerFrame::PartnerFrame(std::shared_ptr<const ICPharm::PharmacophoreModel> model,
                           const ICCore::Conformation& conformation, const ICPharm::PharmacophoreNeeds& needs)
    : sites_(&model->sites()), conformation_(&conformation), pharmacophores_(std::move(model), conformation, needs)
{
}

PartnerFrame::PartnerFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                           const ICPharm::PerceptionRules& rules, std::span<const std::uint8_t> region)
    : PartnerFrame(rules.model(sites, region, &conformation), conformation)
{
}

PartnerFrame::~PartnerFrame() = default;

void PartnerFrame::requireLocated(PharmacophoreType type) const
{
    if (!pharmacophores_.located().has(type))
        throw ICCore::Error(5080101, "ICInteract::PartnerFrame",
                            "Points of " + std::string(ICPharm::typeName(type)) + " pharmacophores not computed");
}

const ICCore::PointGrid& PartnerFrame::grid(PharmacophoreType type) const
{
    requireLocated(type);
    const std::size_t t = slot(type);
    std::call_once(built_[t], [&]() {
        std::vector<ICCore::Vec3> points;
        for (const ICPharm::PharmacophoreIndex p : pharmacophores_.ofType(type)) points.push_back(pharmacophores_.point(p));
        grids_[t] = ICCore::PointGrid(points, CELL_SIZE);
    });
    return grids_[t];
}

std::span<const std::uint32_t> PartnerFrame::ringSystems() const
{
    std::call_once(systemsBuilt_, [&]() {
        ringSystems_.assign(pharmacophores_.size(), ICCore::NO_INDEX);
        const auto rings = pharmacophores_.ofType(PharmacophoreType::AROMATIC_RING);
        std::vector<std::span<const AtomIndex>> members;
        for (const ICPharm::PharmacophoreIndex r : rings) members.push_back(pharmacophores_.members(r));
        const std::vector<std::size_t> system = fusedSystems(members);
        for (std::size_t k = 0; k < rings.size(); ++k) ringSystems_[rings[k]] = static_cast<std::uint32_t>(system[k]);
    });
    return ringSystems_;
}

std::span<const ICPharm::PharmacophoreIndex> PartnerFrame::ringsOfAtom(AtomIndex atom) const
{
    std::call_once(ringsOfAtomBuilt_, [&]() {
        // Ring of each (atom, ring) membership, grouped by atom in ring order
        std::vector<std::uint32_t> offsets(topology().numAtoms() + 1, 0);
        const auto rings = pharmacophores_.ofType(PharmacophoreType::AROMATIC_RING);
        for (const ICPharm::PharmacophoreIndex r : rings)
            for (const AtomIndex a : pharmacophores_.members(r)) ++offsets[a + 1];
        for (std::size_t k = 1; k < offsets.size(); ++k) offsets[k] += offsets[k - 1];
        std::vector<std::uint32_t> values(offsets.back());
        std::vector<std::uint32_t> next(offsets.begin(), offsets.end() - 1);
        for (const ICPharm::PharmacophoreIndex r : rings)
            for (const AtomIndex a : pharmacophores_.members(r)) values[next[a]++] = r;
        ringsOfAtom_ = ICCore::IndexTable::fromParts(std::move(offsets), std::move(values));
    });
    return ringsOfAtom_.row(atom);
}

namespace
{

/** @brief Heavy atoms of a conformation, and their points */
void heavyAtoms(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                std::vector<AtomIndex>& atoms, std::vector<ICCore::Vec3>& points)
{
    for (AtomIndex a = 0; a < sites.topology().numAtoms(); ++a)
    {
        if (sites.features(a).has(Feature::HYDROGEN)) continue;
        atoms.push_back(a);
        points.push_back(conformation.position(a));
    }
}

/** @brief Every atom of the residues of the marked atoms */
std::vector<std::uint8_t> wholeResidues(const ICCore::Topology& topology, const std::vector<AtomIndex>& atoms)
{
    std::vector<std::uint8_t> residues(topology.numResidues(), 0);
    for (const AtomIndex a : atoms) residues[topology.atomResidue(a)] = 1;
    std::vector<std::uint8_t> region(topology.numAtoms(), 0);
    for (AtomIndex a = 0; a < topology.numAtoms(); ++a) region[a] = residues[topology.atomResidue(a)];
    return region;
}

}

InterfaceRegions selectInterface(const ICCore::SiteIndex& a, const ICCore::Conformation& conformationA,
                                 const ICCore::SiteIndex& b, const ICCore::Conformation& conformationB,
                                 double cutoff)
{
    std::vector<AtomIndex> atomsA, atomsB;
    std::vector<ICCore::Vec3> pointsA, pointsB;
    heavyAtoms(a, conformationA, atomsA, pointsA);
    heavyAtoms(b, conformationB, atomsB, pointsB);

    const ICCore::PointGrid grid(pointsA, PartnerFrame::CELL_SIZE);
    std::vector<ICCore::PointGrid::Hit> hits;
    for (std::size_t k = 0; k < pointsB.size(); ++k) grid.search(pointsB[k], cutoff, static_cast<std::uint32_t>(k), hits);
    std::vector<AtomIndex> contactA, contactB;
    for (const ICCore::PointGrid::Hit& hit : hits)
    {
        contactA.push_back(atomsA[hit.point]);
        contactB.push_back(atomsB[hit.query]);
    }
    return {wholeResidues(a.topology(), contactA), wholeResidues(b.topology(), contactB)};
}

}
