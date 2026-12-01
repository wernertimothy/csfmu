
#==============================================================================
# 1. Project Setup
#==============================================================================

cmake_minimum_required(VERSION 3.21)

# Build type (User can override with -DCMAKE_BUILD_TYPE=<type>)
# The FMU is what gets shipped, so a single-config build (Makefiles, Ninja) is
# optimized unless another type is asked for. The default must be set before
# project(): project() fills in the platform's own default, which is none for
# GCC and Clang (no optimization flags, so the compilers default to -O0) and
# Debug for MSVC (CMAKE_BUILD_TYPE_INIT in CMake's Windows-MSVC.cmake), which
# also links the debug C runtime that only machines with Visual Studio have.
# The environment variable CMAKE_BUILD_TYPE (CMake >= 3.22) chooses the type
# as well, e.g. Debug for coverage; project() applies it. Multi-config
# generators (Visual Studio, Xcode) choose the configuration at build time
# (--config).
get_property(CSFMU_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT CSFMU_MULTI_CONFIG AND NOT DEFINED CMAKE_BUILD_TYPE AND NOT DEFINED ENV{CMAKE_BUILD_TYPE})
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING
        "Build type: Release (default), Debug, RelWithDebInfo or MinSizeRel")
endif()

project(csfmu VERSION 1.0.0 LANGUAGES C CXX)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# An empty build type left in the cache of an older build folder becomes
# Release as well
if(NOT CSFMU_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING
        "Build type: Release (default), Debug, RelWithDebInfo or MinSizeRel" FORCE)
endif()
if(NOT CSFMU_MULTI_CONFIG)
    message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
endif()

include(CTest)
enable_testing()

#==============================================================================
# 2. Build Configuration
#==============================================================================

# Platform detection for FMU binaries
if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64|ARM64")
    set(FMI_ARCH "aarch64")
else()
    set(FMI_ARCH "x86_64")
endif()

if(WIN32)
    set(FMI_PLATFORM "${FMI_ARCH}-windows")
elseif(APPLE)
    set(FMI_PLATFORM "${FMI_ARCH}-darwin")
else()
    set(FMI_PLATFORM "${FMI_ARCH}-linux")
endif()
message(STATUS "Build platform: ${FMI_PLATFORM}")

# Model selection (User can override with -DMODEL=<model_name>)
if(NOT DEFINED MODEL)
    set(MODEL "first_order")
    message(STATUS "No model specified, defaulting to: ${MODEL}")
else()
    message(STATUS "Building model: ${MODEL}")
endif()

# Library name matches the model name (produces first_order.dylib/.so/.dll)
set(LIB_NAME "${MODEL}")

# Output directory for packaged FMU (User can override with -DFMU_OUTPUT_DIR=<path>)
set(FMU_OUTPUT_DIR "${CMAKE_BINARY_DIR}" CACHE PATH "Directory where the packaged .fmu file is placed")

# Warnings as errors (User can override with -DCSFMU_WARNINGS_AS_ERRORS=ON)
# The default comes from the environment variable of the same name, because
# "csfmu build" and "csfmu test" pass no options to CMake; CI sets it there.
if(DEFINED ENV{CSFMU_WARNINGS_AS_ERRORS})
    set(CSFMU_WARNINGS_AS_ERRORS_DEFAULT "$ENV{CSFMU_WARNINGS_AS_ERRORS}")
else()
    set(CSFMU_WARNINGS_AS_ERRORS_DEFAULT OFF)
endif()
option(CSFMU_WARNINGS_AS_ERRORS "Treat compiler warnings of the project's targets as errors"
       ${CSFMU_WARNINGS_AS_ERRORS_DEFAULT})

# Compiler warnings of a target of this project: csfmu_enable_warnings(<target>)
# Every target built from the project's own code calls it, also the tests and
# examples of a model; the code in external/ (Unity) keeps the compiler's
# default warnings. MSVC deprecates standard C functions such as fopen() in
# favor of its own _s variants, which are not portable C, so that warning is
# switched off (_CRT_SECURE_NO_WARNINGS).
function(csfmu_enable_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
        if(CSFMU_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        if(CSFMU_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE -Werror)
        endif()
    endif()
    if(WIN32)
        target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
    endif()
endfunction()

#==============================================================================
# 3. Source Files
#==============================================================================

# Core FMU
set(FMU_SOURCES
    src/fmi2Functions.c
)

# Model core (FMU-agnostic and model-agnostic)
set(CORE_SOURCES
    src/model.c
    src/integrator.c
    src/evaluate.c
    src/simulation.c
    src/linalg.c
)

# Selected model (FMU-agnostic)
# Auto-detect C or C++ model equations
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/models/${MODEL}/equations.cpp")
    set(MODEL_EQUATIONS "src/models/${MODEL}/equations.cpp")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/models/${MODEL}/equations.c")
    set(MODEL_EQUATIONS "src/models/${MODEL}/equations.c")
else()
    message(FATAL_ERROR "No equations.c or equations.cpp found for model '${MODEL}'")
endif()

if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/models/${MODEL}/variables.c")
    message(FATAL_ERROR "No variables.c found for model '${MODEL}'")
endif()

# The model is selected at link time: variables.c defines MODEL_DEFINITION
set(MODEL_SOURCES
    ${CORE_SOURCES}
    src/models/${MODEL}/variables.c
    ${MODEL_EQUATIONS}
)

#==============================================================================
# 4. FMU Shared Library
#==============================================================================

# Build the FMU as a shared library (DLL/SO)
add_library(${LIB_NAME} SHARED
    ${FMU_SOURCES}
    ${MODEL_SOURCES}
)

target_include_directories(${LIB_NAME} PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/external/fmi2/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/models
)

# Set the output name to match FMI requirements
# Only the fmi2* functions are exported (marked by FMI2_Export in the FMI
# header). Everything else is hidden, otherwise two FMUs of this template
# loaded into one process could bind to each other's MODEL_DEFINITION.
set_target_properties(${LIB_NAME} PROPERTIES
    PREFIX ""
    POSITION_INDEPENDENT_CODE ON
    C_VISIBILITY_PRESET hidden
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)

# Bind the library's own calls to fmi2* functions to itself (ELF only), so
# they cannot be redirected to another FMU loaded with RTLD_GLOBAL
if(UNIX AND NOT APPLE)
    target_link_options(${LIB_NAME} PRIVATE -Wl,-Bsymbolic-functions)
endif()

# Math library (not part of the C library on Linux)
if(UNIX)
    target_link_libraries(${LIB_NAME} PRIVATE m)
endif()

csfmu_enable_warnings(${LIB_NAME})

#==============================================================================
# 5. FMU Static Library for examples/test
#==============================================================================

add_library(${LIB_NAME}_static STATIC
    ${FMU_SOURCES}
    ${MODEL_SOURCES}
)

target_include_directories(${LIB_NAME}_static PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/external/fmi2/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/models
)

if(UNIX)
    target_link_libraries(${LIB_NAME}_static PUBLIC m)
endif()

csfmu_enable_warnings(${LIB_NAME}_static)

#==============================================================================
# 6. Model core static library for unit tests (no model, no FMI)
#==============================================================================

add_library(model_core STATIC
    ${CORE_SOURCES}
)

target_include_directories(model_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# Math library (not part of the C library on Linux, does not exist for MSVC)
if(UNIX)
    target_link_libraries(model_core PUBLIC m)
endif()

csfmu_enable_warnings(model_core)

#==============================================================================
# 7. Subdirectories
#==============================================================================

add_subdirectory(examples)
add_subdirectory(tests/unit)

# Model-specific C tests (optional): tests/models/<model>/CMakeLists.txt
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/models/${MODEL}/CMakeLists.txt")
    add_subdirectory(tests/models/${MODEL})
endif()

#==============================================================================
# 8. modelDescription.xml generation
#==============================================================================

# The generator is linked against the selected model and writes the
# modelDescription.xml from its MODEL_DEFINITION. It runs on the build
# machine, so cross-compiling is not supported.
add_executable(generate_model_description
    src/fmi2ModelDescription.c
)

target_link_libraries(generate_model_description PRIVATE ${LIB_NAME}_static)
csfmu_enable_warnings(generate_model_description)

set(MODEL_DESCRIPTION_XML "${CMAKE_BINARY_DIR}/modelDescription.xml")

add_custom_command(
    OUTPUT ${MODEL_DESCRIPTION_XML}
    COMMAND generate_model_description ${MODEL_DESCRIPTION_XML} ${LIB_NAME}
    DEPENDS generate_model_description
    COMMENT "Generating modelDescription.xml for model '${MODEL}' ..."
    VERBATIM
)

add_custom_target(model_description DEPENDS ${MODEL_DESCRIPTION_XML})

# The FMU can only be packaged once the modelDescription.xml exists
add_dependencies(${LIB_NAME} model_description)

#==============================================================================
# 9. FMU packaging
#==============================================================================

# Install shared library to FMU binaries direction
install(TARGETS ${LIB_NAME}
    LIBRARY DESTINATION binaries/${FMI_PLATFORM}
    RUNTIME DESTINATION binaries/${FMI_PLATFORM}
)

# Find python
if(WIN32)
    set(VENV_PYTHON "${CMAKE_CURRENT_SOURCE_DIR}/.venv/Scripts/python.exe")
else()
    set(VENV_PYTHON "${CMAKE_CURRENT_SOURCE_DIR}/.venv/bin/python3")
endif()

if(EXISTS ${VENV_PYTHON})
    set(Python3_EXECUTABLE ${VENV_PYTHON})
    message(STATUS "Using virtual environment Python: ${VENV_PYTHON}")
else()
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    message(STATUS "Using system Python: ${Python3_EXECUTABLE}")
endif()

# Data files of the model (optional): src/models/<model>/resources/ becomes
# the folder resources/ of the FMU
set(MODEL_RESOURCES_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/models/${MODEL}/resources")

# The FMU is packaged after the library is linked (below). A changed, added
# or removed resource file must repackage it too, so the files are link
# dependencies of the library: changing one relinks it, which packages the
# FMU again. CONFIGURE_DEPENDS repeats the search at every build.
# (LINK_DEPENDS is honored by the Makefile and Ninja generators.)
file(GLOB_RECURSE MODEL_RESOURCE_FILES CONFIGURE_DEPENDS "${MODEL_RESOURCES_DIR}/*")
if(MODEL_RESOURCE_FILES)
    set_property(TARGET ${LIB_NAME} APPEND PROPERTY LINK_DEPENDS ${MODEL_RESOURCE_FILES})
endif()

# Package FMU
add_custom_command(
    TARGET ${LIB_NAME} POST_BUILD
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/scripts/package_fmu.py
        $<TARGET_FILE:${LIB_NAME}>
        ${MODEL_DESCRIPTION_XML}
        ${FMU_OUTPUT_DIR}
        ${LIB_NAME}
        ${MODEL_RESOURCES_DIR}
    COMMENT "Packaging FMU to ${FMU_OUTPUT_DIR}/${LIB_NAME}.fmu ..."
    VERBATIM
)