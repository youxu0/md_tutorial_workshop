#ifdef WIN32
  #define _USE_MATH_DEFINES // Needed to get M_PI
#endif
#include "openmm/cuda/CudaPlatform.h"
#include "LangevinMiddleIntegratorKernel.h"
#include "CudaLangevinMiddleIntegratorKernelFactory.h"
#include <string>
#include <iostream>

extern "C" OPENMM_EXPORT void registerLangevinMiddleIntegratorCudaKernelFactories();
OpenMM::CudaPlatform platform;

using namespace std;
void initializeTests(int argc, char* argv[]) {
    CudaLangevinMiddleIntegratorKernelFactory* factory = new CudaLangevinMiddleIntegratorKernelFactory();
    platform.registerKernelFactory(OpenMMTracebackIntegrators::IntegrateLangevinMiddleStepKernel::Name(), factory);
    
    if (argc > 1)
        platform.setPropertyDefaultValue("Precision", std::string(argv[1]));
    if (argc > 2)
        platform.setPropertyDefaultValue("DeviceIndex", std::string(argv[2]));
}