#ifndef OPENMM_LANGEVINMIDDLEINTEGRATOR_TRACEBACK_KERNELS_H_
#define OPENMM_LANGEVINMIDDLEINTEGRATOR_TRACEBACK_KERNELS_H_

#include "LangevinMiddleIntegrator.h"
#include "openmm/Kernel.h"
#include "openmm/Platform.h"
#include "openmm/System.h"
#include "openmm/Vec3.h"
#include <iosfwd>
#include <set>
#include <string>
#include <vector>

using namespace std;

namespace OpenMMTracebackIntegrators{

/**
 * This kernel is invoked by LangevinMiddleIntegrator to take one time step.
 */
class IntegrateLangevinMiddleStepKernel : public OpenMM::KernelImpl {
    public:
        static std::string Name() {
            return "IntegrateLangevinMiddleStepTraceback";
        }
        IntegrateLangevinMiddleStepKernel(std::string name, const OpenMM::Platform& platform) : OpenMM::KernelImpl(name, platform) {
        }
        /**
         * Initialize the kernel.
         * 
         * @param system     the System this kernel will be applied to
         * @param integrator the LangevinMiddleIntegrator this kernel will be used for
         */
        virtual void initialize(const OpenMM::System& system, const LangevinMiddleIntegrator& integrator) = 0;
        /**
         * Execute the kernel.
         * 
         * @param context    the context in which to execute this kernel
         * @param integrator the LangevinMiddleIntegrator this kernel is being used for
         */
        virtual void execute(OpenMM::ContextImpl& context, const LangevinMiddleIntegrator& integrator) = 0;
        /**
         * Execute the kernel with half stepsize.
         * 
         * @param context    the context in which to execute this kernel
         * @param integrator the LangevinMiddleIntegrator this kernel is being used for
         */
        virtual void execute_half_stepsize(OpenMM::ContextImpl& context, const LangevinMiddleIntegrator& integrator) = 0;
        /**
         * Compute the kinetic energy.
         * 
         * @param context    the context in which to execute this kernel
         * @param integrator the LangevinMiddleIntegrator this kernel is being used for
         */
        virtual double computeKineticEnergy(OpenMM::ContextImpl& context, const LangevinMiddleIntegrator& integrator) = 0;
    
        virtual const vector<OpenMM::Vec3>& getCrashedFrame(OpenMM::ContextImpl& context, const LangevinMiddleIntegrator& integrator, int frameBufferIndex) const = 0;
    };
}
#endif  //  OPENMM_LANGEVINMIDDLEINTEGRATOR_TRACEBACK_KERNELS_H_