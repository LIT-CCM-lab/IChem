#ifndef ICPERCEIVE_PIPELINE_H
#define ICPERCEIVE_PIPELINE_H

#include <memory>

#include "headers/ICCore/diagnostics.h"
#include "headers/ICCore/perception.h"

/**
 * @file pipeline.h
 * @brief Perception steps of the native readers, reproducing ICMole's
 * reading of MOL2 files.
 */
namespace ICPerceive
{

/** @brief MOL2 perception: atom typing, rings and aromaticity */
std::shared_ptr<const ICCore::PerceptionPipeline> mol2Pipeline(ICCore::Diagnostics* diagnostics = nullptr);

}

#endif // ICPERCEIVE_PIPELINE_H
