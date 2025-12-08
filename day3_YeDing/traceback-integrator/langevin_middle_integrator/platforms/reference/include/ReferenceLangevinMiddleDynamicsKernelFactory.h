#ifndef OPENMM_REFERENCE_LANGEVINMIDDLEINTEGRATOR_KERNELFACTORY_H_
#define OPENMM_REFERENCE_LANGEVINMIDDLEINTEGRATOR_KERNELFACTORY_H_


#include "openmm/KernelFactory.h"

namespace OpenMM {

/**
 * This KernelFactory creates kernels for the reference implementation of the LangevinMiddleIntegrator traceback version plugin.
 */

class ReferenceLangevinMiddleDynamicsKernelFactory : public KernelFactory {
public:
    KernelImpl* createKernelImpl(std::string name, const Platform& platform, ContextImpl& context) const;
};

} // namespace OpenMM

#endif /*OPENMM_REFERENCE_LANGEVINMIDDLEINTEGRATOR_KERNELFACTORY_H_*/
