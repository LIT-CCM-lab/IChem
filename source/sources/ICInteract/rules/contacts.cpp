#include <algorithm>
#include <cmath>

#include "headers/ICCore/neighbor_search.h"
#include "headers/ICInteract/rules.h"

using ICCore::NeighborSearch;

namespace ICInteract
{

void findContacts(const PartnerFrame& a, PharmacophoreType typeA,
                  const PartnerFrame& b, PharmacophoreType typeB,
                  double cutoff, std::vector<Contact>& contacts)
{
    contacts.clear();
    const std::vector<PartnerFrame::Point>& queries = b.points(typeB);
    if (queries.empty() || a.points(typeA).empty()) return;

    const auto ofA = a.pharmacophores().ofType(typeA);
    const auto ofB = b.pharmacophores().ofType(typeB);

    // The KD-tree keeps the points strictly closer than its radius; the
    // cutoff itself is included
    for (const NeighborSearch::Contact& hit : a.search(typeA).query(queries, cutoff + 1e-6))
    {
        const double distance = std::sqrt(hit.distance_squared);
        if (distance > cutoff) continue;
        contacts.push_back({ofA[static_cast<std::size_t>(hit.protein_idx)],
                            ofB[static_cast<std::size_t>(hit.ligand_idx)], distance});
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
