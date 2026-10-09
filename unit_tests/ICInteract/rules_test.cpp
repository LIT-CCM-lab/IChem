// Unit tests of the symmetric interaction detection (ICInteract):
//  - each rule on small synthetic partners, in both directions;
//  - swapping the partners of real complexes swaps the interactions;
//  - frames restricted to the interface give the same interactions.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "headers/ICLegacyBridge/legacy_bridge.h"
#include "headers/ICCore/error.h"
#include "headers/ICCore/topology_builder.h"
#include "headers/ICInteract/pipeline.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/molecule.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"

using namespace ICInteract;
using ICCore::AtomFlag;
using ICCore::AtomFlags;

namespace
{

int failures = 0;

#define CHECK(...)                                                                     \
    do {                                                                               \
        if (!(__VA_ARGS__)) {                                                          \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #__VA_ARGS__ \
                      << std::endl;                                                    \
            ++failures;                                                                \
        }                                                                              \
    } while (0)

/////////////////////////////// SYNTHETIC PARTNERS ///////////////////////////////

AtomFlags flags(std::initializer_list<AtomFlag> list)
{
    AtomFlags f;
    for (const AtomFlag flag : list) f.set(flag);
    return f;
}

/** @brief A one-residue partner built atom by atom */
class Partner
{
public:
    Partner()
    {
        chain_   = builder_.addChain("A");
        residue_ = builder_.addResidue("MOL", 1, chain_);
    }

    AtomIndex atom(std::uint8_t element, const Vec3& position, AtomFlags atomFlags = {})
    {
        const AtomIndex a = builder_.addAtom({"X" + std::to_string(positions_.size()), "", element,
                                              static_cast<std::int32_t>(positions_.size() + 1), 0.0, 0.0, residue_});
        builder_.setAtomFlags(a, atomFlags);
        positions_.push_back(position);
        return a;
    }

    void bond(AtomIndex a, AtomIndex b) { builder_.addBond(a, b, ICCore::BondOrder::SINGLE); }

    /** @brief Aromatic carbon ring of radius 1.39 around `centre`, in the plane z = centre.z */
    std::vector<AtomIndex> benzene(const Vec3& centre, AtomFlags extra = {})
    {
        std::vector<AtomIndex> ring;
        for (int k = 0; k < 6; ++k)
        {
            AtomFlags f = extra;
            f.set(AtomFlag::AROMATIC);
            const double t = k * M_PI / 3;
            ring.push_back(atom(6, {centre.x + 1.39 * std::cos(t), centre.y + 1.39 * std::sin(t), centre.z}, f));
        }
        for (int k = 0; k < 6; ++k) bond(ring[k], ring[(k + 1) % 6]);
        ICCore::AtomGroup group;
        group.kind    = ICCore::GroupKind::RING;
        group.residue = residue_;
        group.flags.set(ICCore::GroupFlag::AROMATIC);
        builder_.addGroup(group, ring);
        return ring;
    }

    void build()
    {
        topology_ = builder_.build();
        conformation_ = ICCore::Conformation(positions_.size());
        for (AtomIndex a = 0; a < positions_.size(); ++a) conformation_.setPosition(a, positions_[a]);
        sites_ = std::make_unique<ICCore::SiteIndex>(*topology_);
        frame_ = std::make_unique<PartnerFrame>(*sites_, conformation_, rules_);
    }

    const PartnerFrame& frame() const { return *frame_; }
    const ICCore::SiteIndex& sites() const { return *sites_; }
    const ICCore::Conformation& conformation() const { return conformation_; }

private:
    ICCore::TopologyBuilder                  builder_;
    ICCore::ChainIndex                       chain_;
    ICCore::ResidueIndex                     residue_;
    std::vector<Vec3>                        positions_;
    std::shared_ptr<const ICCore::Topology>  topology_;
    ICCore::Conformation                     conformation_;
    std::unique_ptr<ICCore::SiteIndex>       sites_;
    ICPharm::PerceptionRules                 rules_ = ICPharm::PerceptionRules::defaults();
    std::unique_ptr<PartnerFrame>            frame_;
};

/** @brief Rows of one kind */
std::vector<Interaction> ofKind(const InteractionTable& table, InteractionKind kind)
{
    std::vector<Interaction> rows;
    for (std::size_t i = 0; i < table.size(); ++i)
        if (table.kind(i) == kind) rows.push_back(table.get(i));
    return rows;
}

bool near(double x, double y) { return std::fabs(x - y) < 1e-9; }

void testHBonds()
{
    const DetectionPipeline pipeline{DetectionSettings{}};

    // Donor O-H on A, acceptor O on B, aligned
    Partner a, b, bent;
    const AtomIndex o = a.atom(8, {0, 0, 0}, flags({AtomFlag::DONOR}));
    const AtomIndex h = a.atom(1, {0.96, 0, 0});
    a.bond(o, h);
    a.build();
    b.atom(8, {2.9, 0, 0}, flags({AtomFlag::ACCEPTOR}));
    b.build();

    auto rows = ofKind(pipeline.detect(a.frame(), b.frame()), InteractionKind::HBOND);
    CHECK(rows.size() == 1);
    if (rows.size() == 1)
    {
        CHECK(rows[0].role == Side::A);
        CHECK(rows[0].hydrogen == h);
        CHECK(near(rows[0].distance, 2.9));
        CHECK(near(rows[0].angle, M_PI));
    }
    CHECK(ofKind(pipeline.detect(a.frame(), b.frame()), InteractionKind::WEAK_HBOND).empty());

    // Same pair, partners swapped: donor on B
    rows = ofKind(pipeline.detect(b.frame(), a.frame()), InteractionKind::HBOND);
    CHECK(rows.size() == 1 && rows[0].role == Side::B && rows[0].hydrogen == h);

    // Hydrogen 70 degrees off the donor-acceptor axis: angle at H about 91 degrees
    const AtomIndex o2 = bent.atom(8, {0, 0, 0}, flags({AtomFlag::DONOR}));
    const AtomIndex h2 = bent.atom(1, {0.96 * std::cos(70 * M_PI / 180), 0.96 * std::sin(70 * M_PI / 180), 0});
    bent.bond(o2, h2);
    bent.build();
    CHECK(ofKind(pipeline.detect(bent.frame(), b.frame()), InteractionKind::HBOND).empty());

    // Weak donor C-H on A
    Partner weak;
    const AtomIndex c = weak.atom(6, {0, 0, 0}, flags({AtomFlag::WEAK_DONOR}));
    const AtomIndex hc = weak.atom(1, {1.09, 0, 0});
    weak.bond(c, hc);
    weak.build();
    rows = ofKind(pipeline.detect(weak.frame(), b.frame()), InteractionKind::WEAK_HBOND);
    CHECK(rows.size() == 1 && rows[0].role == Side::A && rows[0].hydrogen == hc);
    CHECK(ofKind(pipeline.detect(weak.frame(), b.frame()), InteractionKind::HBOND).empty());
}

void testIonicAndMetal()
{
    const DetectionPipeline pipeline{DetectionSettings{}};

    // A: cation N and zinc (metal, typed cation too); B: carboxylate oxygen
    Partner a, b;
    a.atom(7, {0, 0, 0}, flags({AtomFlag::CATION}));
    const AtomIndex zn = a.atom(30, {3.0, 2.5, 0}, flags({AtomFlag::METAL, AtomFlag::CATION}));
    a.build();
    const AtomIndex ox = b.atom(8, {3.0, 0, 0}, flags({AtomFlag::ANION, AtomFlag::ACCEPTOR}));
    b.build();

    const InteractionTable table = pipeline.detect(a.frame(), b.frame());
    const auto ionic = ofKind(table, InteractionKind::IONIC);
    CHECK(ionic.size() == 1);  // the metal is not a cation
    CHECK(ionic.size() == 1 && ionic[0].role == Side::A && near(ionic[0].distance, 3.0));

    const auto metal = ofKind(table, InteractionKind::METAL);
    CHECK(metal.size() == 1 && metal[0].role == Side::A && near(metal[0].distance, 2.5));
    CHECK(metal.size() == 1 && a.frame().pharmacophores().anchor(metal[0].anchorA) == zn);
    CHECK(metal.size() == 1 && b.frame().pharmacophores().anchor(metal[0].anchorB) == ox);

    // The metal on B coordinated by an acceptor of A
    const auto swapped = ofKind(pipeline.detect(b.frame(), a.frame()), InteractionKind::METAL);
    CHECK(swapped.size() == 1 && swapped[0].role == Side::B);
}

void testPiCation()
{
    const DetectionPipeline pipeline{DetectionSettings{}};

    // Cation 2.5 A above the ring centroid: below the legacy 3.2 A minimum of
    // the ligand-ring case, now the same window in both directions
    Partner ring, cation;
    ring.benzene({0, 0, 0});
    ring.build();
    cation.atom(7, {0, 0, 2.5}, flags({AtomFlag::CATION}));
    cation.build();

    const auto direct = ofKind(pipeline.detect(ring.frame(), cation.frame()), InteractionKind::PI_CATION);
    const auto swapped = ofKind(pipeline.detect(cation.frame(), ring.frame()), InteractionKind::PI_CATION);
    CHECK(direct.size() == 1 && direct[0].role == Side::A);
    CHECK(swapped.size() == 1 && swapped[0].role == Side::B);
    CHECK(direct.size() == 1 && swapped.size() == 1 && direct[0].distance == swapped[0].distance
          && direct[0].angle == swapped[0].angle);
}

void testStacking()
{
    // Parallel rings 3.7 A apart: Face/Face
    Partner a, b;
    a.benzene({0, 0, 0}, flags({AtomFlag::HYDROPHOBIC}));
    a.build();
    b.benzene({0, 0, 3.7}, flags({AtomFlag::HYDROPHOBIC}));
    b.build();

    const auto rows = ofKind(DetectionPipeline{DetectionSettings{}}.detect(a.frame(), b.frame()),
                             InteractionKind::STACK_FACE_FACE);
    CHECK(rows.size() == 1 && near(rows[0].distance, 3.7) && rows[0].role == Side::NONE);

    // Classified before the kind selection: only Edge/Face requested, nothing reported
    DetectionSettings edgeOnly;
    edgeOnly.kinds = 1u << static_cast<unsigned>(InteractionKind::STACK_EDGE_FACE);
    CHECK(DetectionPipeline{edgeOnly}.detect(a.frame(), b.frame()).empty());
}

void testHydrophobic()
{
    Partner a, b, far;
    a.atom(6, {0, 0, 0}, flags({AtomFlag::HYDROPHOBIC}));
    a.build();
    b.atom(6, {4.0, 0, 0}, flags({AtomFlag::HYDROPHOBIC}));
    b.build();
    far.atom(6, {4.6, 0, 0}, flags({AtomFlag::HYDROPHOBIC}));
    far.build();

    const DetectionPipeline pipeline{DetectionSettings{}};
    const auto rows = ofKind(pipeline.detect(a.frame(), b.frame()), InteractionKind::HYDROPHOBIC);
    CHECK(rows.size() == 1 && near(rows[0].distance, 4.0));
    CHECK(pipeline.detect(a.frame(), far.frame()).empty());
}

////////////////////////////////// REAL COMPLEXES //////////////////////////////////

ICCore::Record readReceptor(const std::string& path)
{
    ICMole::Complex complex;
    ICMole::MoleReader reader;
    reader.loadNewFile(path);
    reader.loadInComplex(complex, MoleType::PROTEIN);
    const std::vector<const ICMole::Molecule*> molecules(complex.firstMole(), complex.lastMole());
    return ICLegacyBridge::recordFromLegacy(molecules, {path, 0, ""});
}

/** @brief One interaction, sides as sorted atoms (stacking angles left out on request) */
/** @brief Pharmacophore types located for each set of kinds and filters */
void testNeeds()
{
    using ICPharm::PharmacophoreNeeds;
    auto needsOf = [](std::initializer_list<InteractionKind> kinds, bool cluster) {
        DetectionSettings settings;
        settings.kinds = 0;
        for (const InteractionKind kind : kinds) settings.kinds |= 1u << static_cast<unsigned>(kind);
        settings.clusterHydrophobic = cluster;
        return DetectionPipeline(settings).needs();
    };

    CHECK(DetectionPipeline{DetectionSettings{}}.needs() == PharmacophoreNeeds::all());
    CHECK(needsOf({InteractionKind::HYDROPHOBIC}, false) == PharmacophoreNeeds().add(PharmacophoreType::HYDROPHOBIC));
    CHECK(needsOf({InteractionKind::HBOND}, false)
          == PharmacophoreNeeds().add(PharmacophoreType::HB_DONOR).add(PharmacophoreType::HB_ACCEPTOR));
    CHECK(needsOf({InteractionKind::WEAK_HBOND}, false)
          == PharmacophoreNeeds().add(PharmacophoreType::HB_DONOR).add(PharmacophoreType::HB_ACCEPTOR)
                                 .add(PharmacophoreType::WEAK_HB_DONOR).add(PharmacophoreType::WEAK_HB_ACCEPTOR));
    CHECK(needsOf({InteractionKind::HBOND}, true)
          == PharmacophoreNeeds().add(PharmacophoreType::HB_DONOR).add(PharmacophoreType::HB_ACCEPTOR)
                                 .add(PharmacophoreType::HYDROPHOBIC));
    CHECK(needsOf({InteractionKind::PI_CATION}, false)
          == PharmacophoreNeeds().add(PharmacophoreType::AROMATIC_RING).add(PharmacophoreType::CATION));
    CHECK(needsOf({InteractionKind::METAL, InteractionKind::IONIC}, false)
          == PharmacophoreNeeds().add(PharmacophoreType::METAL).add(PharmacophoreType::METAL_ACCEPTOR)
                                 .add(PharmacophoreType::CATION).add(PharmacophoreType::ANION));

    // Reading the points of a type that was not located is an error
    Partner a;
    a.atom(8, {0, 0, 0}, flags({AtomFlag::DONOR}));
    a.build();
    const ICPharm::PerceptionRules rules = ICPharm::PerceptionRules::defaults();
    const PartnerFrame frame(rules.model(a.sites()), a.conformation(),
                             PharmacophoreNeeds().add(PharmacophoreType::HYDROPHOBIC));
    CHECK(frame.points(PharmacophoreType::HYDROPHOBIC).empty());
    unsigned int code = 0;
    try
    {
        frame.points(PharmacophoreType::HB_DONOR);
    }
    catch (ICCore::Error& e)
    {
        code = e.getCode();
    }
    CHECK(code == 5080101);
}

using Signature = std::tuple<InteractionKind, Side, std::vector<AtomIndex>, std::vector<AtomIndex>, double, double, AtomIndex>;

std::vector<Signature> signatures(const InteractionTable& table, const PartnerFrame& first, const PartnerFrame& second,
                                  bool swapped)
{
    std::vector<Signature> rows;
    for (std::size_t i = 0; i < table.size(); ++i)
    {
        const Interaction it = table.get(i);
        const auto sa = siteAtoms(table, it.a, first.pharmacophores());
        const auto sb = siteAtoms(table, it.b, second.pharmacophores());
        std::vector<AtomIndex> a(sa.begin(), sa.end()), b(sb.begin(), sb.end());
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        Side role = it.role;
        if (swapped)
        {
            std::swap(a, b);
            role = role == Side::A ? Side::B : role == Side::B ? Side::A : Side::NONE;
        }
        const bool stacking = it.kind == InteractionKind::STACK_FACE_FACE || it.kind == InteractionKind::STACK_EDGE_FACE;
        const double angle = stacking || !it.hasAngle() ? 0.0 : it.angle;
        rows.emplace_back(it.kind, role, a, b, it.distance, angle, it.hydrogen);
    }
    return rows;
}

void testComplexes()
{
    const std::string protlig = std::string(ICHEM_SOURCE_DIR) + "/test/dataset/protlig/";
    const ICPharm::PerceptionRules rules = ICPharm::PerceptionRules::defaults();

    DetectionSettings filtered;
    filtered.legacyHydrophobicSelection = true;
    filtered.stackMerge = StackMerge::CENTER;
    filtered.clusterHydrophobic = true;
    const DetectionPipeline raw{DetectionSettings{}};
    const DetectionPipeline legacyLike{filtered};

    for (const char* entry : {"1eou", "2rh1", "4d3j"})
    {
        const ICCore::Record receptor = readReceptor(protlig + entry + "/protein.mol2");
        const ICCore::SiteIndex recSites(*receptor.topology);
        const PartnerFrame recFrame(recSites, receptor.conformation, rules);

        ICLegacyBridge::LegacyFileSource source(protlig + entry + "/redocked.mol2", MoleType::LIGAND);
        ICCore::Record ligand;
        std::size_t records = 0;
        while (source.next(ligand) && records++ < 5)
        {
            const ICCore::SiteIndex ligSites(*ligand.topology);
            const PartnerFrame ligFrame(ligSites, ligand.conformation, rules);

            // Swapping the partners swaps the interactions
            auto direct  = signatures(raw.detect(recFrame, ligFrame), recFrame, ligFrame, false);
            auto swapped = signatures(raw.detect(ligFrame, recFrame), ligFrame, recFrame, true);
            CHECK(!direct.empty());
            std::sort(direct.begin(), direct.end());
            std::sort(swapped.begin(), swapped.end());
            CHECK(direct == swapped);

            // Frames locating only the types the pipeline reads, from models: same interactions
            const auto recModel = rules.model(recSites);
            const auto ligModel = rules.model(ligSites);
            for (const DetectionPipeline* pipeline : {&raw, &legacyLike})
            {
                const PartnerFrame recNeeded(recModel, receptor.conformation, pipeline->needs());
                const PartnerFrame ligNeeded(ligModel, ligand.conformation, pipeline->needs());
                CHECK(signatures(pipeline->detect(recFrame, ligFrame), recFrame, ligFrame, false)
                      == signatures(pipeline->detect(recNeeded, ligNeeded), recNeeded, ligNeeded, false));
            }

            // Frames restricted to the interface: same interactions, same order
            for (const DetectionPipeline* pipeline : {&raw, &legacyLike})
            {
                const InterfaceRegions regions = selectInterface(recSites, receptor.conformation, ligSites,
                                                                 ligand.conformation, pipeline->interfaceCutoff());
                const PartnerFrame recPart(recSites, receptor.conformation, rules, regions.a);
                const PartnerFrame ligPart(ligSites, ligand.conformation, rules, regions.b);
                CHECK(recPart.pharmacophores().size() < recFrame.pharmacophores().size());
                CHECK(signatures(pipeline->detect(recFrame, ligFrame), recFrame, ligFrame, false)
                      == signatures(pipeline->detect(recPart, ligPart), recPart, ligPart, false));
            }
            ligand = ICCore::Record{};
        }
    }
}

}

int main()
{
    setenv("ICHEM_LIB", ICHEM_SOURCE_DIR, 1);
    ICMole::Residu::loadRules();
    ICMole::Molecule::loadRules();

    try
    {
        testHBonds();
        testIonicAndMetal();
        testPiCation();
        testStacking();
        testHydrophobic();
        testNeeds();
        testComplexes();
    }
    catch (ICMole::MoleExcept& e)
    {
        std::cerr << "Unexpected exception: " << e.getData() << std::endl;
        ++failures;
    }

    if (failures != 0)
    {
        std::cerr << "[FAILED] " << failures << " check(s)" << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "[OK] interaction rules, symmetry, interface regions" << std::endl;
    return EXIT_SUCCESS;
}
