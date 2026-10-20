#ifndef ICIFP_CALCULATOR_H
#define ICIFP_CALCULATOR_H

#include <cstddef>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "headers/ICCore/diagnostics.h"
#include "headers/ICCore/entity.h"
#include "headers/ICCore/perception.h"
#include "headers/ICCore/sites.h"
#include "headers/ICCore/sources.h"
#include "headers/ICInteract/pipeline.h"
#include "headers/ICPharm/perception.h"
#include "headers/ICIFP/options.h"

/**
 * @file calculator.h
 * @brief IFP computation shared by every IFP entry point: the ensemble mode
 * (-r / -l), the Tanimoto forms (protein ligand ligand_ref, 4 files) and the
 * Python API. Receptors and ligands are ICCore entities; interactions come
 * from the symmetric detection (ICInteract), seen from the receptor.
 */
namespace ICPerceive { class ResidueDictionary; }

namespace ICIFP {

inline constexpr std::size_t NO_POSITION = std::numeric_limits<std::size_t>::max();

// Receptor entity: its interaction sites and the IFP position of its residues
struct ReceptorEntity {
    std::size_t                        entity = 0;  // index in the registry
    std::unique_ptr<ICCore::SiteIndex> sites;
    // Position in the common layout of each topology residue (NO_POSITION if none)
    std::vector<std::size_t>           layoutPosition;
    // Pharmacophores of the topology (IFPCalculator::prepare); none when they
    // depend on the coordinates (--newH): made for each conformation
    std::shared_ptr<const ICPharm::PharmacophoreModel> model;
};

struct LigandEntity {
    std::size_t                        entity = 0;
    std::unique_ptr<ICCore::SiteIndex> sites;
    std::shared_ptr<const ICPharm::PharmacophoreModel> model;  // IFPCalculator::prepare
};

// IFP residues of all receptors: same bit layout for every file of a run
struct Layout {
    short       bitsPerResidue = 11;  // bitsPerResidue(IFPOptions::bitMask)
    std::size_t numResidues    = 0;
    std::string definition;
};

/** @brief Warnings of the readers on stderr, each one once */
class StderrDiagnostics final : public ICCore::Diagnostics {
public:
    void warning(std::string_view origin, const std::string& message) override;
private:
    std::set<std::string> printed_;
};

/**
 * @brief Reader of the IFP inputs: MOL2 files natively (ICIO reader and
 * ICPerceive perception: atom typing, rings and aromaticity, residue
 * classes), other formats by ICMole through ICLegacyBridge (no perception)
 */
class InputReader {
public:
    /** @param threads Threads reading the records of a ligand file (ICIO::Mol2Source) */
    explicit InputReader(ICCore::AromaticityModel aromaticity, unsigned threads = 1);
    ~InputReader();

    /**
     * @brief Every record of a receptor file as one record
     * @param diagnostics Where its warnings go (nullptr: the reader's, on stderr)
     * @throw MoleExcept 9020102 when the file has no atom
     */
    ICCore::Record receptor(const std::string& path, ICCore::Diagnostics* diagnostics = nullptr) const;

    /** @brief The records of a ligand file, one conformation each */
    std::unique_ptr<ICCore::RecordSource> ligands(const std::string& path) const;

    /** @brief The warnings of the inputs, each one once on stderr */
    ICCore::Diagnostics* diagnostics() const { return diagnostics_.get(); }

    unsigned threads() const { return threads_; }

private:
    std::unique_ptr<StderrDiagnostics>                     diagnostics_;
    std::shared_ptr<const ICPerceive::ResidueDictionary>   dictionary_;
    ICCore::PerceptionOptions                              options_;
    unsigned                                               threads_;
};

/**
 * @brief Receptor files, one structure each, merged by topology into
 * entities. MOL2 files are read by several threads (InputReader::threads),
 * then added in file order, with their warnings and errors.
 */
void loadReceptors(const InputReader& reader,
                   const std::vector<std::string>& files,
                   ICCore::EntityRegistry& registry,
                   std::vector<ReceptorEntity>& receptors,
                   std::vector<ICCore::ConformationRef>& refs);

/** @brief Ligand files, one conformation per record, merged by topology into entities */
void loadLigands(const InputReader& reader,
                 const std::vector<std::string>& files,
                 ICCore::EntityRegistry& registry,
                 std::vector<LigandEntity>& ligands,
                 std::vector<ICCore::ConformationRef>& refs);

/**
 * @brief IFP residues of the receptors, in input order (residues in
 * topology order, selected by class): a residue is new when its (chain,
 * number, name, occurrence) was not seen in a previous receptor. With one
 * receptor this is the protein + ligand layout.
 */
Layout buildLayout(std::vector<ReceptorEntity>& receptors, const IFPOptions& options);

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
    std::string         bits;  // '0' / '1' characters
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

    /** @brief Pharmacophores of the entity's topology, once for all its conformations */
    void prepare(ReceptorEntity& receptor) const;
    void prepare(LigandEntity& ligand) const;

    /** @brief Pharmacophores of a ligand topology */
    std::shared_ptr<const ICPharm::PharmacophoreModel> ligandModel(const ICCore::SiteIndex& sites) const;

    /** @brief Receptor conformation prepared once for all the ligand conformations it meets */
    std::unique_ptr<ICInteract::PartnerFrame> receptorFrame(const ReceptorEntity& receptor,
                                                            const ICCore::Conformation& conformation) const;

    /**
     * @brief Interactions of the profile, and the fingerprint over the layout
     * @param ligandModel Pharmacophores of the ligand topology (ligandModel, prepare)
     */
    IFPResult compute(const ReceptorEntity& receptor, const ICInteract::PartnerFrame& receptorFrame,
                      std::shared_ptr<const ICPharm::PharmacophoreModel> ligandModel,
                      const ICCore::Conformation& ligandConformation, const Layout& layout) const;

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
    InputReader                               reader_;
    ICCore::EntityRegistry                    registry_;
    std::vector<ReceptorEntity>               receptors_;
    Layout                                    layout_;
    IFPCalculator                             calculator_;
    std::unique_ptr<ICInteract::PartnerFrame> frame_;
};

// One ligand IFP result
struct IFPEntry {
    std::string name;
    std::string residues;  // IFP definition of the receptor
    std::string bits;      // '0' / '1' characters
};

// Fingerprints of every ligand record of a file against a receptor file
// (Tanimoto forms and API)
std::vector<IFPEntry> computeIFPsFromFiles(const std::string& proteinFile, const std::string& ligandFile, const IFPOptions&  options);

/**
 * @brief Tanimoto coefficient of two bitstrings ('0' / '1'): bits set in
 * both over bits set in either, 0 when none is set
 * @throw ICCore::Error 1140201 when the sizes differ
 */
double tanimoto(const std::string& reference, const std::string& compared);

} // namespace ICIFP

#endif // ICIFP_CALCULATOR_H
