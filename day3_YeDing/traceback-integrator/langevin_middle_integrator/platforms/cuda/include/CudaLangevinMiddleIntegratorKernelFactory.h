#ifndef OPENMM_CUDA_LANGEVINMIDDLEINTEGRATOR_KERNEL_FACTORY_H_
#define OPENMM_CUDA_LANGEVINMIDDLEINTEGRATOR_KERNEL_FACTORY_H_

#include "openmm/KernelFactory.h"

namespace OpenMM {

/**
 * This KernelFactory creates kernels for the CUDA implementation of the Langevin Middle Integrator.
 */

class CudaLangevinMiddleIntegratorKernelFactory : public KernelFactory {
public:
    KernelImpl* createKernelImpl(std::string name, const Platform& platform, ContextImpl& context) const;
};

} // namespace OpenMM

#endif /*OPENMM_CUDA_LANGEVINMIDDLEINTEGRATOR_KERNEL_FACTORY_H_*/