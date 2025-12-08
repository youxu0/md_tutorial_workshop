set(WRAP_FILE OpenMMTracebackIntegratorsWrapper.cpp)
set(MODULE_NAME OpenMMTracebackIntegrators)

# Execute SWIG to generate source code for the Python module.
add_custom_command(
    OUTPUT "${WRAP_FILE}"
    COMMAND "${SWIG_EXECUTABLE}"
        -python -c++
        -o "${WRAP_FILE}"
        "-I${OPENMM_DIR}/include"
        "-I{TracebackIntegrators_DIR}/include"
        "${CMAKE_CURRENT_SOURCE_DIR}/OpenMMTracebackIntegrators.i"
    DEPENDS 
        "${CMAKE_CURRENT_SOURCE_DIR}/OpenMMTracebackIntegrators.i"
        "${CMAKE_CURRENT_SOURCE_DIR}/header.i"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Set up the git version name
# Get the latest abbreviated commit hash of the working branch
execute_process(
    COMMAND git log -1 --format=%h
    WORKING_DIRECTORY ${CMAKE_CURRENT_LIST_DIR}
    OUTPUT_VARIABLE GIT_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE
    )

# Compile the Python module.
add_custom_target(PythonInstall DEPENDS "${WRAP_FILE}")
set(TRACEBACK_INTEGRATORS_HEADER_DIR "${CMAKE_SOURCE_DIR}/openmmapi/include")
set(TRACEBACK_INTEGRATORS_LIBRARY_DIR "${CMAKE_BINARY_DIR}")
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/OpenMMTracebackIntegrators DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/setup.py ${CMAKE_CURRENT_BINARY_DIR}/setup.py)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/OpenMMTracebackIntegrators/__init__.py ${CMAKE_CURRENT_BINARY_DIR}/OpenMMTracebackIntegrators/__init__.py)
add_custom_command(TARGET PythonInstall
    #COMMAND "${PYTHON_EXECUTABLE}" -m build
    COMMAND cp ${CMAKE_CURRENT_BINARY_DIR}/OpenMMTracebackIntegrators.py ${CMAKE_CURRENT_BINARY_DIR}/OpenMMTracebackIntegrators/
    COMMAND "${PYTHON_EXECUTABLE}" -m pip install .
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

