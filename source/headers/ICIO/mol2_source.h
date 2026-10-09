#ifndef ICIO_MOL2_SOURCE_H
#define ICIO_MOL2_SOURCE_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <string>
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

/** @brief One record per MOL2 record with atoms (as ICLegacyBridge::LegacyFileSource) */
class Mol2Source final : public ICCore::RecordSource
{
public:
    Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline = nullptr,
               ICCore::PerceptionOptions options = {}, ICCore::Diagnostics* diagnostics = nullptr);

    bool next(ICCore::Record& record) override;

private:
    Mol2Reader                                        reader_;
    std::string                                       path_;
    ICCore::Diagnostics*                              diagnostics_;
    std::shared_ptr<const ICCore::PerceptionPipeline> pipeline_;
    ICCore::PerceptionOptions                         options_;
    std::size_t                                       numRecords_ = 0;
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
