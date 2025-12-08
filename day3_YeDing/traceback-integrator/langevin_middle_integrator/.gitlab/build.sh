#!/bin/bash

mkdir build
cd build

# The library is stored in local machine.
cmake -DCMAKE_BUILD_TYPE=Release -DOPENMM_DIR=${PREFIX} ..
export LD_LIBRARY_PATH=${PREFIX}:${LD_LIBRARY_PATH}

make
make install
make PythonInstall
