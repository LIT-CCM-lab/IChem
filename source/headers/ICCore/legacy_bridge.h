#ifndef ICCORE_LEGACY_BRIDGE_H
#define ICCORE_LEGACY_BRIDGE_H

#include <memory>
#include <string>

#include "headers/ICCore/sources.h"

namespace ICMole
{
class Molecule;
class MoleReader;
}

/**
 * @file legacy_bridge.h
 * @brief Conversion from the legacy ICMole model, used while the tools are
 * migrated: files are still read and perceived by ICMole, then converted.
 */
namespace ICCore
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
Record recordFromLegacy(const ICMole::Molecule& molecule,
                        ConformationInfo info,
                        const LegacyPreparation& prepared = {});

/** @brief Entity role of a legacy MoleType */
EntityRole roleFromMoleType(unsigned int moleType);

/**
 * @brief Records of a MOL2 or PDB file, read and perceived by ICMole exactly
 * like MoleReader::loadInComplex does: MOL2 records get MOL2 type checking and
 * ring perception, PDB files are read as they are (no perception).
 */
class LegacyFileSource final : public RecordSource
{
public:
    /**
     * @param moleType : legacy MoleType used to read the file (residue rules)
     * @throw MoleExcept 5040201 when the format is neither MOL2 nor PDB
     */
    LegacyFileSource(const std::string& path, unsigned int moleType);
    ~LegacyFileSource() override;

    bool next(Record& record) override;

private:
    std::unique_ptr<ICMole::MoleReader> reader_;
    std::string                         path_;
    unsigned int                        moleType_;
    std::size_t                         numRecords_ = 0;
};

}

#endif // ICCORE_LEGACY_BRIDGE_H
