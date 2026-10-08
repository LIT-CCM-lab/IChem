#ifndef ICPERCEIVE_PIPELINE_H
#define ICPERCEIVE_PIPELINE_H

#include <memory>

#include "headers/ICCore/diagnostics.h"
#include "headers/ICCore/perception.h"
#include "headers/ICPerceive/residue_classes.h"

/**
 * @file pipeline.h
 * @brief Perception steps of the native readers, reproducing ICMole's
 * reading of MOL2 files.
 */
namespace ICPerceive
{

/**
 * @brief MOL2 perception: atom typing, formal charges, rings and
 * aromaticity, residue classes
 * @param dictionary Residue classes (nullptr: amino acid and water names only)
 */
std::shared_ptr<const ICCore::PerceptionPipeline> mol2Pipeline(
    ICCore::Diagnostics* diagnostics = nullptr,
    std::shared_ptr<const ResidueDictionary> dictionary = ResidueDictionary::fromInstallation());

}

#endif // ICPERCEIVE_PIPELINE_H
