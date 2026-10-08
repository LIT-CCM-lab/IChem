#ifndef IFP_CORE_HPP
#define IFP_CORE_HPP

#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "headers/ICCore/entity.h"
#include "headers/ICCore/sites.h"
#include "headers/ICInteract/pipeline.h"
#include "headers/ICMole/fingerprint.h"
#include "headers/ICPharm/perception.h"
#include "headers/ICTools/ifp_engine.hpp"

namespace ICMole {
class Complex;
class Residu;
}

/**
 * @file ifp_core.hpp
 * @brief IFP computation shared by every IFP entry point: the ensemble mode
 * (-r / -l), the Tanimoto forms (protein ligand ligand_ref, 4 files) and the
 * Python API. Receptors and ligands are ICCore entities; interactions come
 * from the symmetric detection (ICInteract), seen from the receptor.
 */
namespace IFPInternal {

inline constexpr std::size_t NO_POSITION = std::numeric_limits<std::size_t>::max();

// Receptor entity: its interaction sites, and the legacy complex of its first
// structure for the IFP residue layout (residue rules, fingerprint order)
struct ReceptorEntity {
    std::size_t                        entity = 0;  // index in the registry
    std::unique_ptr<ICMole::Complex>   complex;
    std::unique_ptr<ICCore::SiteIndex> sites;
    // Topology residue of each legacy residue of the complex
    std::unordered_map<const ICMole::Residu*, ICCore::ResidueIndex> residueIndex;
    // Position in the common layout of each topology residue (NO_POSITION if none)
    std::vector<std::size_t>           layoutPosition;

    ReceptorEntity();
    ReceptorEntity(ReceptorEntity&&) noexcept;
    ReceptorEntity& operator=(ReceptorEntity&&) noexcept;
    ~ReceptorEntity();
};

struct LigandEntity {
    std::size_t                        entity = 0;
    std::unique_ptr<ICCore::SiteIndex> sites;
};

// IFP residues of all receptors: same bit layout for every file of a run
struct Layout {
    short       bitsPerResidue = 11;
    std::size_t numResidues    = 0;
    std::string definition;
};

/** @brief Receptor files, one structure each, merged by topology into entities */
void loadReceptors(const std::vector<std::string>& files,
                   ICCore::EntityRegistry& registry,
                   std::vector<ReceptorEntity>& receptors,
                   std::vector<ICCore::ConformationRef>& refs);

/** @brief Ligand files, one conformation per record, merged by topology into entities */
void loadLigands(const std::vector<std::string>& files,
                 ICCore::EntityRegistry& registry,
                 std::vector<LigandEntity>& ligands,
                 std::vector<ICCore::ConformationRef>& refs);

/**
 * @brief IFP residues of the receptors, in input order: a residue is new when
 * its (chain, number, name, occurrence) was not seen in a previous receptor.
 * With one receptor this is the protein + ligand layout.
 */
Layout buildLayout(std::vector<ReceptorEntity>& receptors, unsigned int bitMask);

/** @brief One interaction in the IFP view: legacy bit (receptor = reference) and site atoms in site order */
struct IFPRow {
    int                            bit = 0;
    std::vector<ICCore::AtomIndex> receptorAtoms;
    std::vector<ICCore::AtomIndex> ligandAtoms;
    double                         distance = 0.0;
    double                         angle;  // radian, NaN when none
};

/** @brief Interactions and fingerprint of one (receptor conformation, ligand conformation) pair */
struct IFPResult {
    std::vector<IFPRow> rows;
    ICMole::Fingerprint fp;
};

/**
 * @brief Detection of the IFP options: pharmacophore definitions of the
 * receptor (--newH) and of the ligands, detection pipeline (profile, filters,
 * thresholds). Immutable, shared by the threads of a run.
 */
class IFPCalculator {
public:
    explicit IFPCalculator(const IFPOptions& options);

    const IFPOptions& options() const { return options_; }

    /** @brief Receptor conformation prepared once for all the ligand conformations it meets */
    std::unique_ptr<ICInteract::PartnerFrame> receptorFrame(const ICCore::SiteIndex& sites,
                                                            const ICCore::Conformation& conformation) const;

    /** @brief Interactions of the profile, and the fingerprint over the layout */
    IFPResult compute(const ReceptorEntity& receptor, const ICInteract::PartnerFrame& receptorFrame,
                      const ICCore::SiteIndex& ligandSites, const ICCore::Conformation& ligandConformation,
                      const Layout& layout) const;

private:
    IFPOptions                    options_;
    ICPharm::PerceptionRules      receptorRules_;
    ICPharm::PerceptionRules      ligandRules_;
    ICInteract::DetectionPipeline pipeline_;
};

/** @brief One ligand record against a receptor file */
struct LigandIFP {
    std::string                             name;      // molecule name of the record
    std::shared_ptr<const ICCore::Topology> topology;
    IFPResult                               result;
};

/**
 * @brief One receptor file (all its records form the receptor) prepared for
 * the fingerprints of ligand files: Tanimoto forms and Python API
 */
class ReceptorFile {
public:
    ReceptorFile(const std::string& path, const IFPOptions& options);
    ~ReceptorFile();

    /** @brief IFP definition (residue labels) */
    const std::string& definition() const { return layout_.definition; }

    const ICCore::Topology& topology() const;

    /** @brief Every ligand record of a file, in record order */
    std::vector<LigandIFP> fingerprints(const std::string& ligandFile) const;

private:
    ICCore::EntityRegistry                    registry_;
    std::vector<ReceptorEntity>               receptors_;
    Layout                                    layout_;
    IFPCalculator                             calculator_;
    std::unique_ptr<ICInteract::PartnerFrame> frame_;
};

} // namespace IFPInternal

#endif // IFP_CORE_HPP
