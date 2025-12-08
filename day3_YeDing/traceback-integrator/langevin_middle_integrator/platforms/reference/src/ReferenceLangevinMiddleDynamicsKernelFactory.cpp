#include "LangevinMiddleIntegratorKernel.h"
#include "ReferenceLangevinMiddleDynamicsKernelFactory.h"
#include "ReferenceLangevinMiddleDynamicsKernels.h"
#include "openmm/reference/ReferencePlatform.h"
#include "openmm/internal/ContextImpl.h"
#include "openmm/OpenMMException.h"

using namespace OpenMM;
using namespace OpenMMTracebackIntegrators;

extern "C" OPENMM_EXPORT void registerPlatforms() {
}

extern "C" OPENMM_EXPORT void registerKernelFactories() {
    for (int i = 0; i < Platform::getNumPlatforms(); i++) {
        Platform& platform = Platform::getPlatform(i);
        if (dynamic_cast<ReferencePlatform*>(&platform) != NULL) {
            ReferenceLangevinMiddleDynamicsKernelFactory* factory = new ReferenceLangevinMiddleDynamicsKernelFactory();
            platform.registerKernelFactory(IntegrateLangevinMiddleStepKernel::Name(), factory);
        }
    }
}

extern "C" OPENMM_EXPORT void registerLangevinMiddleDynamicsReferenceKernelFactories() {
    registerKernelFactories();
}

KernelImpl* ReferenceLangevinMiddleDynamicsKernelFactory::createKernelImpl(std::string name, const Platform& platform, ContextImpl& context) const {
    ReferencePlatform::PlatformData& data = *static_cast<ReferencePlatform::PlatformData*>(context.getPlatformData());
    if (name == IntegrateLangevinMiddleStepKernel::Name())
        return new ReferenceIntegrateLangevinMiddleStepKernel(name, platform, data);
    throw OpenMMException((std::string("Tried to create kernel with illegal kernel name '")+name+"'").c_str());
}
