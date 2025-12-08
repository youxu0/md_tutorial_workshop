#ifdef WIN32
#include <windows.h>
#include <sstream>
#else
#include <dlfcn.h>
#include <dirent.h>
#include <cstdlib>
#endif

#include "LangevinMiddleIntegrator.h"
#include "LangevinMiddleIntegratorProxy.h"
#include "openmm/serialization/SerializationProxy.h"

#if defined(WIN32)
    #include <windows.h>
    extern "C" OPENMM_EXPORT_TRACEBACKINTEGRATORS void registerLangevinMiddleIntegratorSerializationProxies();
    BOOL WINAPI DllMain(HANDLE hModule, DWORD  ul_reason_for_call, LPVOID lpReserved) {
        if (ul_reason_for_call == DLL_PROCESS_ATTACH)
            registerLangevinMiddleIntegratorSerializationProxies();
        return TRUE;
    }
#else
    extern "C" void __attribute__((constructor)) registerLangevinMiddleIntegratorSerializationProxies();
#endif

using namespace OpenMMTracebackIntegrators;
using namespace OpenMM;

extern "C" OPENMM_EXPORT_TRACEBACKINTEGRATORS void registerLangevinMiddleIntegratorSerializationProxies() {
    SerializationProxy::registerProxy(typeid(LangevinMiddleIntegrator), new LangevinMiddleIntegratorProxy());
}
