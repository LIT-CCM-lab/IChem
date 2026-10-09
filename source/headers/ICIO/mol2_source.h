#ifndef ICIO_MOL2_SOURCE_H
#define ICIO_MOL2_SOURCE_H

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "headers/ICCore/core_types.h"
#include "headers/ICCore/diagnostics.h"
#include "headers/ICCore/perception.h"
#include "headers/ICCore/sources.h"
#include "headers/ICIO/mol2_conventions.h"
#include "headers/ICIO/mol2_reader.h"

/**
 * @file mol2_source.h
 * @brief Native reader of SYBYL MOL2 files: records of ICCore topologies and
 * conformations.
 *
 * The files are read block by block (mol2_reader.h) and interpreted as ICMole
 * does (mol2_conventions.h), so that a record gives the topology and
 * conformation that ICLegacyBridge::recordFromLegacy builds from the legacy molecule:
 * same atoms, residues, chains, bonds, coordinates rounded to 3 decimals, and
 * the same error codes on malformed files.
 */
namespace ICIO
{

/**
 * @brief Topology and conformation of molecules read together: one record,
 * or every record of a receptor file. Chains and residues of each molecule
 * come first (molecule order), then atoms, then bonds; the residue of atoms
 * without substructure ("UNK" 1000, in its own chain "XX") is created when
 * first used, as ICLegacyBridge::recordFromLegacy does.
 *
 * @param pipeline Perception steps run on the topology (nullptr: none)
 */
ICCore::Record buildRecord(std::span<const Mol2Molecule> molecules, ICCore::ConformationInfo info,
                           const ICCore::PerceptionPipeline* pipeline = nullptr,
                           const ICCore::PerceptionOptions& options = {});

/** @brief A perception pipeline whose perceivers report to the given diagnostics */
using PipelineFactory = std::function<std::shared_ptr<const ICCore::PerceptionPipeline>(ICCore::Diagnostics*)>;

/** @brief One record per MOL2 record with atoms (as ICLegacyBridge::LegacyFileSource) */
class Mol2Source final : public ICCore::RecordSource
{
public:
    /** @brief Every record perceived by `pipeline` (nullptr: none) */
    Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline = nullptr,
               ICCore::PerceptionOptions options = {}, ICCore::Diagnostics* diagnostics = nullptr);

    /**
     * @brief Records perceived by a pipeline made by `factory`. A record of the
     * same structure as the previous one (atoms, types, charges, residues,
     * bonds: docked poses) shares its topology when perceiving it would give
     * the same annotations (PerceptionPipeline::validFor); the warnings of that
     * perception are given again.
     *
     * With several threads, records are read ahead by chunks: their blocks,
     * conventions and perception are done in parallel, then they are given in
     * file order, each with its warnings and errors at the place a reading on
     * one thread gives them (same records, same diagnostics).
     */
    Mol2Source(const std::string& path, const PipelineFactory& factory, ICCore::PerceptionOptions options = {},
               ICCore::Diagnostics* diagnostics = nullptr, unsigned threads = 1);

    ~Mol2Source() override;

    bool next(ICCore::Record& record) override;

private:
    class Recorder;
    struct Pending;

    /** @brief Next chunk of records, read ahead; false at the end of the file */
    bool readChunk();

    /** @brief Topology and conformation of a record; perception warnings kept with it */
    void perceive(Pending& pending) const;

    Mol2Reader                                        reader_;
    std::string                                       path_;
    ICCore::Diagnostics*                              diagnostics_;
    std::unique_ptr<Recorder>                         recorder_;  // perception warnings, made with a factory
    std::shared_ptr<const ICCore::PerceptionPipeline> pipeline_;
    ICCore::PerceptionOptions                         options_;
    unsigned                                          threads_    = 1;
    std::size_t                                       numRecords_ = 0;

    // Records read ahead (made with a factory)
    std::vector<Pending>                              pending_;
    std::size_t                                       position_ = 0;

    // Last record given, whose topology the next records of its structure may share
    Mol2Molecule                                      previous_;
    bool                                              hasPrevious_ = false;
    std::shared_ptr<const ICCore::Topology>           previousTopology_;
    ICCore::WarningList                               previousPerception_;
};

/**
 * @brief Every record with atoms of a file as one record: a receptor file
 * (as MoleReader::loadInComplex then ICLegacyBridge::recordFromLegacy)
 * @return a record without atoms when the file has none
 */
ICCore::Record readMol2Receptor(const std::string& path,
                                const ICCore::PerceptionPipeline* pipeline = nullptr,
                                const ICCore::PerceptionOptions& options = {},
                                ICCore::Diagnostics* diagnostics = nullptr);

}

#endif // ICIO_MOL2_SOURCE_H
