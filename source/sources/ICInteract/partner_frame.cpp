#include "headers/ICInteract/partner_frame.h"

#include "headers/ICCore/error.h"
#include "headers/ICCore/neighbor_search.h"
#include "headers/ICInteract/geometry.h"

using ICCore::NeighborSearch;

namespace ICInteract
{

using ICCore::AtomIndex;
using ICCore::Feature;

PartnerFrame::PartnerFrame(std::shared_ptr<const ICPharm::PharmacophoreModel> model,
                           const ICCore::Conformation& conformation, const ICPharm::PharmacophoreNeeds& needs)
    : sites_(&model->sites()), conformation_(&conformation), pharmacophores_(std::move(model), conformation, needs)
{
    for (std::size_t t = 0; t < ICPharm::NUM_PHARMACOPHORE_TYPES; ++t)
    {
        const auto type = static_cast<PharmacophoreType>(t);
        if (!needs.has(type)) continue;
        const auto ofType = pharmacophores_.ofType(type);
        points_[t].reserve(ofType.size());
        for (const ICPharm::PharmacophoreIndex p : ofType)
        {
            const ICCore::Vec3 point = pharmacophores_.point(p);
            points_[t].push_back({point.x, point.y, point.z});
        }
    }
}

PartnerFrame::PartnerFrame(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                           const ICPharm::PerceptionRules& rules, std::span<const std::uint8_t> region)
    : PartnerFrame(rules.model(sites, region, &conformation), conformation)
{
}

PartnerFrame::~PartnerFrame() = default;

const std::vector<PartnerFrame::Point>& PartnerFrame::points(PharmacophoreType type) const
{
    if (!pharmacophores_.located().has(type))
        throw ICCore::Error(5080101, "ICInteract::PartnerFrame",
                            "Points of " + std::string(ICPharm::typeName(type)) + " pharmacophores not computed");
    return points_[slot(type)];
}

const NeighborSearch& PartnerFrame::search(PharmacophoreType type) const
{
    const std::size_t t = slot(type);
    points(type);
    std::call_once(built_[t], [&]() {
        search_[t] = std::make_unique<NeighborSearch>();
        search_[t]->build(points_[t]);
    });
    return *search_[t];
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

namespace
{

/** @brief Heavy atoms of a conformation, and their points */
void heavyAtoms(const ICCore::SiteIndex& sites, const ICCore::Conformation& conformation,
                std::vector<AtomIndex>& atoms, std::vector<std::array<double, 3>>& points)
{
    for (AtomIndex a = 0; a < sites.topology().numAtoms(); ++a)
    {
        if (sites.features(a).has(Feature::HYDROGEN)) continue;
        atoms.push_back(a);
        const ICCore::Vec3 p = conformation.position(a);
        points.push_back({p.x, p.y, p.z});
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
    std::vector<std::array<double, 3>> pointsA, pointsB;
    heavyAtoms(a, conformationA, atomsA, pointsA);
    heavyAtoms(b, conformationB, atomsB, pointsB);

    NeighborSearch search;
    search.build(pointsA);
    std::vector<AtomIndex> contactA, contactB;
    for (const NeighborSearch::Contact& c : search.query(pointsB, cutoff))
    {
        contactA.push_back(atomsA[static_cast<std::size_t>(c.protein_idx)]);
        contactB.push_back(atomsB[static_cast<std::size_t>(c.ligand_idx)]);
    }
    return {wholeResidues(a.topology(), contactA), wholeResidues(b.topology(), contactB)};
}

}
