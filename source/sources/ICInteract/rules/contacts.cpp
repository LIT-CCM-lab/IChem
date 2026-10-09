#include <algorithm>
#include <cmath>

#include "headers/ICInteract/rules.h"


namespace ICInteract
{

void findContacts(const PartnerFrame& a, PharmacophoreType typeA,
                  const PartnerFrame& b, PharmacophoreType typeB,
                  double cutoff, std::vector<Contact>& contacts)
{
    contacts.clear();
    a.requireLocated(typeA);
    b.requireLocated(typeB);
    const auto ofA = a.pharmacophores().ofType(typeA);
    const auto ofB = b.pharmacophores().ofType(typeB);
    if (ofA.empty() || ofB.empty()) return;

    // The search keeps the points strictly closer than its radius; the
    // cutoff itself is included
    thread_local std::vector<ICCore::PointGrid::Hit> hits;
    hits.clear();
    const ICCore::PointGrid& grid = a.grid(typeA);
    const double radius = cutoff + 1e-6;
    for (std::size_t k = 0; k < ofB.size(); ++k)
        grid.search(b.pharmacophores().point(ofB[k]), radius, static_cast<std::uint32_t>(k), hits);

    for (const ICCore::PointGrid::Hit& hit : hits)
    {
        const double distance = std::sqrt(hit.distanceSquared);
        if (distance > cutoff) continue;
        contacts.push_back({ofA[hit.point], ofB[hit.query], distance});
    }
}

void RuleOutput::appendTo(InteractionTable& table, const DetectionSettings& settings)
{
    std::stable_sort(rows_.begin(), rows_.end(), [](const Row& x, const Row& y) { return x.key < y.key; });
    for (const Row& row : rows_)
        if (settings.detects(row.interaction.kind)) table.append(row.interaction);
    rows_.clear();
}

}
