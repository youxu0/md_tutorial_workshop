#ifndef OPENMM_LANGEVINMIDDLE_INTEGRATOR_PROXY_H_
#define OPENMM_LANGEVINMIDDLE_INTEGRATOR_PROXY_H_

#include "internal/windowsExportLangevinMiddleIntegrator.h"
#include "openmm/serialization/SerializationProxy.h"

namespace OpenMM {

/**
 * This is a proxy for serializing LangevinMiddleIntegrators objects.
 */

class OPENMM_EXPORT_TRACEBACKINTEGRATORS LangevinMiddleIntegratorProxy : public SerializationProxy {
public:
    LangevinMiddleIntegratorProxy();
    void serialize(const void* object, SerializationNode& node) const;
    void* deserialize(const SerializationNode& node) const;
};

} // namespace OpenMM

#endif /*OPENMM_LANGEVINMIDDLE_INTEGRATOR_PROXY_H_*/
