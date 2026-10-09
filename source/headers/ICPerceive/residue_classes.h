#ifndef ICPERCEIVE_RESIDUE_CLASSES_H
#define ICPERCEIVE_RESIDUE_CLASSES_H

#include <map>
#include <memory>
#include <string>

#include "headers/ICCore/core_types.h"
#include "headers/ICCore/diagnostics.h"
#include "headers/ICCore/perception.h"

/**
 * @file residue_classes.h
 * @brief Residue classes from the residue names, as ICMole's MOL2 reader
 * gives them (Residu::applyResiduType, checkResidu).
 */
namespace ICPerceive
{

/**
 * @brief Classes of residue names (datas/HETLIST: name, template flag,
 * replacement name or "/", molecular weight, class), first entry of a name kept
 */
class ResidueDictionary
{
public:
    struct Entry
    {
        std::string          replacement;  /*!< Empty when none */
        ICCore::ResidueClass residueClass = ICCore::ResidueClass::UNKNOWN;
    };

    /** @throw ICCore::Error 1100102 when the file cannot be read */
    static std::shared_ptr<const ResidueDictionary> fromFile(const std::string& path);

    /** @brief $ICHEM_LIB/datas/HETLIST (read once per process), nullptr when ICHEM_LIB is not set or the file cannot be read */
    static std::shared_ptr<const ResidueDictionary> fromInstallation();

    const Entry* find(const std::string& name) const;

private:
    std::map<std::string, Entry> entries_;
};

/**
 * @brief Class of each residue (placeholders excepted): the dictionary class
 * of its name, or of its replacement name when it is in the dictionary;
 * without dictionary, the class of the amino acid / water names
 * (ICCore::AMINO_ACIDS). A name missing from the dictionary is reported once
 * per topology and its residues stay UNKNOWN.
 */
class ResidueClassifier final : public ICCore::Perceiver
{
public:
    ResidueClassifier(std::shared_ptr<const ResidueDictionary> dictionary, ICCore::Diagnostics* diagnostics = nullptr)
        : dictionary_(std::move(dictionary)), diagnostics_(diagnostics) {}

    std::string              name()   const override { return "Residue classes from residue names"; }
    ICCore::AnnotationSource source() const override { return ICCore::AnnotationSource::INPUT_NAME; }

    void perceive(const ICCore::Conformation* reference, const ICCore::PerceptionOptions& options,
                  ICCore::AnnotationWriter& out) const override;

    /** @brief The topology alone */
    bool readsConformation(const ICCore::PerceptionOptions&) const override { return false; }

private:
    std::shared_ptr<const ResidueDictionary> dictionary_;
    ICCore::Diagnostics*                     diagnostics_;
};

}

#endif // ICPERCEIVE_RESIDUE_CLASSES_H
