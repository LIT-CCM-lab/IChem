#include "headers/ICPerceive/pipeline.h"

#include "headers/ICPerceive/mol2_typing.h"

namespace ICPerceive
{

std::shared_ptr<const ICCore::PerceptionPipeline> mol2Pipeline()
{
    auto pipeline = std::make_shared<ICCore::PerceptionPipeline>();
    pipeline->add(std::make_shared<Mol2AtomTyper>());
    return pipeline;
}

}
