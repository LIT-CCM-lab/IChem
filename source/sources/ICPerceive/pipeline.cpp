#include "headers/ICPerceive/pipeline.h"

#include "headers/ICPerceive/mol2_typing.h"
#include "headers/ICPerceive/rings.h"

namespace ICPerceive
{

std::shared_ptr<const ICCore::PerceptionPipeline> mol2Pipeline(ICCore::Diagnostics* diagnostics)
{
    auto pipeline = std::make_shared<ICCore::PerceptionPipeline>();
    pipeline->add(std::make_shared<Mol2AtomTyper>());
    pipeline->add(std::make_shared<LegacyRingPerceiver>(diagnostics));
    return pipeline;
}

}
