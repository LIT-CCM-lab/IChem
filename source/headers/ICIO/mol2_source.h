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

/**
 * @file mol2_source.h
 * @brief Native reader of SYBYL MOL2 files.
 *
 * It reads the files as ICMole's MOL2 parser does (MoleReader,
 * MOL2Parser.cpp), so that a record gives the topology and conformation that
 * ICCore::recordFromLegacy builds from the legacy molecule: same atoms,
 * residues (numbers taken from the substructure names, residues of the same
 * chain, number and name merged), chains, bonds, coordinates rounded to 3
 * decimals, and the same error codes on malformed files.
 */
namespace ICIO
{

/** @brief One MOL2 record as read, before any perception */
struct Mol2Molecule
{
    struct Residue
    {
        std::string   name;
        std::int32_t  number = 0;
        std::uint32_t chain  = 0;  /*!< Index in chains */
    };

    struct Atom
    {
        std::string   name;
        std::string   type;           /*!< MOL2 type ("Co" read as "Co.oh") */
        std::uint8_t  atomicNumber = 0;  /*!< From the MOL2 type, 0 when unknown */
        std::int32_t  serial = 0;
        ICCore::Vec3  position;       /*!< Rounded to 3 decimals */
        double        charge = 0.0;
        std::uint32_t residue = ICCore::NO_INDEX;  /*!< NO_INDEX: no substructure (the "UNK 1000" placeholder) */
    };

    struct Bond
    {
        std::uint32_t     atom1 = 0;
        std::uint32_t     atom2 = 0;
        ICCore::BondOrder order = ICCore::BondOrder::UNKNOWN;
    };

    std::string              name;
    std::vector<std::string> chains;    /*!< In order of first appearance */
    std::vector<Residue>     residues;  /*!< In substructure order */
    std::vector<Atom>        atoms;
    std::vector<Bond>        bonds;
};

/** @brief The records of a MOL2 file, one by one */
class Mol2Reader
{
public:
    /** @throw MoleExcept 2010303 when the file cannot be opened */
    explicit Mol2Reader(const std::string& path, ICCore::Diagnostics* diagnostics = nullptr);
    ~Mol2Reader();

    /**
     * @brief Next record (it may have no atom)
     * @return false when the file has no record left
     * @throw MoleExcept on a malformed record (legacy codes)
     */
    bool next(Mol2Molecule& molecule);

private:
    struct Cursor;
    std::unique_ptr<Cursor> cursor_;
    ICCore::Diagnostics*    diagnostics_;
};

/**
 * @brief Topology and conformation of molecules read together: one record,
 * or every record of a receptor file. Chains and residues of each molecule
 * come first (molecule order), then atoms, then bonds; the residue of atoms
 * without substructure ("UNK" 1000, in its own chain "XX") is created when
 * first used, as ICCore::recordFromLegacy does.
 *
 * @param pipeline Perception steps run on the topology (nullptr: none)
 */
ICCore::Record buildRecord(std::span<const Mol2Molecule> molecules, ICCore::ConformationInfo info,
                           const ICCore::PerceptionPipeline* pipeline = nullptr,
                           const ICCore::PerceptionOptions& options = {});

/** @brief One record per MOL2 record with atoms (as ICCore::LegacyFileSource) */
class Mol2Source final : public ICCore::RecordSource
{
public:
    Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline = nullptr,
               ICCore::PerceptionOptions options = {}, ICCore::Diagnostics* diagnostics = nullptr);

    bool next(ICCore::Record& record) override;

private:
    Mol2Reader                                        reader_;
    std::string                                       path_;
    std::shared_ptr<const ICCore::PerceptionPipeline> pipeline_;
    ICCore::PerceptionOptions                         options_;
    std::size_t                                       numRecords_ = 0;
};

/**
 * @brief Every record with atoms of a file as one record: a receptor file
 * (as MoleReader::loadInComplex then ICCore::recordFromLegacy)
 * @return a record without atoms when the file has none
 */
ICCore::Record readMol2Receptor(const std::string& path,
                                const ICCore::PerceptionPipeline* pipeline = nullptr,
                                const ICCore::PerceptionOptions& options = {},
                                ICCore::Diagnostics* diagnostics = nullptr);

}

#endif // ICIO_MOL2_SOURCE_H
