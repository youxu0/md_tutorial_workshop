from setuptools import setup
from setuptools import Extension
import os
import platform

openmm_dir = '@OPENMM_DIR@'
TracebackIntegrators_dir = '@TracebackIntegrators_DIR@'
TracebackIntegrators_header_dir = '@TRACEBACK_INTEGRATORS_HEADER_DIR@'
TracebackIntegrators_library_dir = '@TRACEBACK_INTEGRATORS_LIBRARY_DIR@'

os.environ["CC"] = "@CMAKE_C_COMPILER@"
os.environ["CXX"] = "@CMAKE_CXX_COMPILER@"

extra_compile_args = []
extra_link_args = []


# setup extra compile and link arguments on Mac
if platform.system() == 'Darwin':
    extra_compile_args += ['-stdlib=libc++', '-mmacosx-version-min=10.7']
    extra_link_args += ['-stdlib=libc++', '-mmacosx-version-min=10.7', '-Wl', '-rpath', openmm_dir+'/lib']

extension = Extension(name='OpenMMTracebackIntegrators._OpenMMTracebackIntegrators',
                      sources=['OpenMMTracebackIntegratorsWrapper.cpp'],
                      libraries=['OpenMM', 'OpenMMTracebackIntegrators'],
                      include_dirs=[os.path.join(openmm_dir, 'include'), os.path.join(TracebackIntegrators_dir, 'include'), TracebackIntegrators_header_dir],
                      library_dirs=[os.path.join(openmm_dir, 'lib'), os.path.join(TracebackIntegrators_dir, 'lib'), TracebackIntegrators_header_dir],
                      extra_compile_args=extra_compile_args,
                      extra_link_args=extra_link_args
                     )



setup(name='OpenMMTracebackIntegrators',
      version="0.0.8",
      ext_modules=[extension],
      packages=['OpenMMTracebackIntegrators'],
     )
