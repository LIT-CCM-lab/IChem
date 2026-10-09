#ifndef ICLEGACYBRIDGE_LEGACY_BRIDGE_H
#define ICLEGACYBRIDGE_LEGACY_BRIDGE_H

#include <memory>
#include <optional>
#include <span>
#include <string>

#include "headers/ICCore/sources.h"

namespace ICMole
{
class Molecule;
class MoleReader;
}

/**
 * @file legacy_bridge.h
 * @brief Conversion from the legacy ICMole model to ICCore records, used
 * while the tools are migrated: formats without a native reader (PDB) are
 * read and perceived by ICMole, then converted. The only module that sees
 * both the legacy model and the IChem 6 one.
 */
namespace ICLegacyBridge
{

/** @brief ICMole perception steps a legacy molecule went through */
struct LegacyPreparation
{
    bool atomTypes    = true;  /*!< Atom properties from MOL2 types (Molecule::checkMOL2) */
    bool residueTypes = true;  /*!< Residue types from residue names (MOL2 reader) */
    bool rings        = true;  /*!< Rings and aromaticity (Molecule::ringPerception) */
};

/**
 * @brief Convert a legacy molecule into a record.
 *
 * The annotations ICMole already perceived (atom properties, residue types,
 * rings and aromaticity) are copied, not recomputed; `prepared` tells which
 * ones are meaningful and is recorded in the perception log. Atoms without a
 * residue in the file (ICMole "UNK" placeholder) get a residue of their own.
 */
ICCore::Record recordFromLegacy(const ICMole::Molecule& molecule,
                                ICCore::ConformationInfo info,
                                const LegacyPreparation& prepared = {});

/**
 * @brief Convert several legacy molecules into one record (e.g. every record
 * of a receptor file, loaded together by MoleReader::loadInComplex): atoms,
 * residues, chains, bonds and rings are concatenated in molecule order.
 */
ICCore::Record recordFromLegacy(std::span<const ICMole::Molecule* const> molecules,
                                ICCore::ConformationInfo info,
                                const LegacyPreparation& prepared = {});

/**
 * @brief Move the atoms of legacy molecules to a conformation of their record
 * (same molecules, in the same order as for recordFromLegacy)
 * @throw MoleExcept 5040301 when the atom counts differ
 */
void applyConformation(const ICCore::Conformation& conformation,
                       std::span<ICMole::Molecule* const> molecules);

/** @brief Entity role of a legacy MoleType */
ICCore::EntityRole roleFromMoleType(unsigned int moleType);

/**
 * @brief Records of a MOL2 or PDB file, read and perceived by ICMole exactly
 * like MoleReader::loadInComplex does: MOL2 records get MOL2 type checking and
 * ring perception, PDB files are read as they are (no perception).
 */
class LegacyFileSource final : public ICCore::RecordSource
{
public:
    /**
     * @param moleType : legacy MoleType used to read the file (residue rules)
     * @throw MoleExcept 5040201 when the format is neither MOL2 nor PDB
     */
    LegacyFileSource(const std::string& path, unsigned int moleType);
    ~LegacyFileSource() override;

    bool next(ICCore::Record& record) override;

    /**
     * @brief Legacy molecule of the record returned by the last next() call,
     * nullptr when already taken
     */
    std::unique_ptr<ICMole::Molecule> takeLastMolecule();

private:
    std::unique_ptr<ICMole::MoleReader> reader_;
    std::string                         path_;
    unsigned int                        moleType_;
    std::size_t                         numRecords_ = 0;
    std::unique_ptr<ICMole::Molecule>   lastMolecule_;
};

/**
 * @brief Every record of a receptor file read by ICMole (formats without
 * native reader, i.e. PDB), as MoleReader::loadInComplex, without perception
 * @return std::nullopt when the file has no protein molecule
 */
std::optional<ICCore::Record> readLegacyReceptor(const std::string& path);

/** @brief Ligand records of a file read by ICMole (formats without native reader, i.e. PDB) */
std::unique_ptr<ICCore::RecordSource> openLegacyLigands(const std::string& path);

}

#endif // ICLEGACYBRIDGE_LEGACY_BRIDGE_H
