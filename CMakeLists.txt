cmake_minimum_required(VERSION 3.13)

# Project definition: IChem, C and C++ (the version is given here only)
project(IChem VERSION 5.3.14 LANGUAGES C CXX)

# Release date of this version. With the project VERSION, it is the only place
# where the version is written: headers/ICCore/version.h is generated from them.
set(ICHEM_RELEASE_DATE "2026-09-30")
configure_file(source/headers/ICCore/version.h.in
               ${CMAKE_BINARY_DIR}/generated/headers/ICCore/version.h @ONLY)

# CMake normally has NO build type set
# This forces a debug build
if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type: Debug or Release" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# STATIC_ANALYSIS : enable/disable -fanalyzer and clang-tidy
# ICHEM_DEBUG : project debug
option(STATIC_ANALYSIS "Enable static analysis (clang-tidy / GCC -fanalyzer)" ON)
option(ICHEM_DEBUG "Enable additional IChem debug code (ICHEM_DEBUG=1)" OFF)

# Debug : no optimization, full debug info
# Release : O3 with a portable ISA baseline.
# NB: do NOT use -march=native for distributed binaries: it bakes in the build
# machine's instruction set (e.g. AVX2/AVX-512 on CI runners) and crashes with
# SIGILL on older CPUs. We target the SSE4.2 baseline via -march=nehalem (2008+),
# which is equivalent to x86-64-v2 but understood by older compilers too
# (the x86-64-v2 name needs GCC 11+, while the UBI8 image ships GCC 8).
# -mtune=generic keeps instruction scheduling tuned for modern CPUs.
set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=nehalem -mtune=generic")

# Strict flags for development, can be commented when code is cleaner
set(STRICT_WARNING_FLAGS "")

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set(STRICT_WARNING_FLAGS
        -Wall
        -Wextra
        -Wpedantic
        -Wshadow
        -Wold-style-cast
        -Wzero-as-null-pointer-constant
        # We enable later:
        # -Wconversion
        # -Wsign-conversion
        # -Wnull-dereference
    )
endif()

# Static analysis configuration:
if(STATIC_ANALYSIS)
    message(STATUS "Static analysis: ON")

    # GCC static analyzer
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(STATUS "  GCC: enabling -fanalyzer")
        list(APPEND STRICT_WARNING_FLAGS -fanalyzer)
    endif()

    # If Clang-Tidy found on the system
    find_program(CLANG_TIDY_EXE NAMES clang-tidy)
    if(CLANG_TIDY_EXE)
        message(STATUS "  clang-tidy: ${CLANG_TIDY_EXE}")
        set(CMAKE_CXX_CLANG_TIDY
            "${CLANG_TIDY_EXE};-checks=clang-analyzer-*,modernize-*,bugprone-*,performance-*,readability-*,cppcoreguidelines-*,-clang-analyzer-alpha.*")
    else()
        message(STATUS "  clang-tidy is not found, skipping")
    endif()
else()
    message(STATUS "Static analysis: OFF")
endif()

find_package(Threads REQUIRED)

# Core library: all the IChem code except main.cpp
set(ICHEM_CORE_SOURCES
    source/sources/ICMole/coords.cpp
    source/sources/ICMole/edge.cpp
    source/sources/ICMole/graph.cpp
    source/sources/ICMole/vertex.cpp
    source/sources/ICMole/rigidbody.cpp
    source/sources/ICMole/residu.cpp
    source/sources/ICMole/physprop.cpp
    source/sources/ICMole/moletreat.cpp
    source/sources/ICMole/molecule.cpp
    source/sources/ICMole/global.cpp
    source/sources/ICMole/cycle.cpp
    source/sources/ICMole/complex.cpp
    source/sources/ICMole/chain.cpp
    source/sources/ICMole/bond.cpp
    source/sources/ICMole/atom.cpp
    source/sources/ICMole/grid.cpp
    source/sources/ICMole/fingerprint.cpp
    source/sources/ICMole/box.cpp

    source/sources/ICPars/molewriter.cpp
    source/sources/ICPars/molereader.cpp
    source/sources/ICPars/MOL2Parser.cpp
    source/sources/ICPars/PDBParser.cpp

    source/sources/ICCalcs/volsite.cpp
    source/sources/ICCalcs/pdbconvert.cpp
    source/sources/ICCalcs/interaction.cpp
    source/sources/ICCalcs/grim.cpp
    source/sources/ICCalcs/fragments.cpp
    source/sources/ICCalcs/ligand_selection.cpp

    source/sources/ICTools/switch.cpp
    source/sources/ICTools/atom_properties.cpp
    source/sources/ICTools/realign.cpp
    source/sources/ICTools/IFP.cpp
    source/sources/ICTools/BSAcalc.cpp
    source/sources/ICTools/grimcalc.cpp
    source/sources/ICTools/volcalc.cpp
    source/sources/ICTools/convert.cpp
    source/sources/ICTools/utils.cpp
    source/sources/ICTools/patch.cpp
    source/sources/ICTools/sims.cpp
    source/sources/ICTools/scoring.cpp
    source/sources/ICTools/phacalc.cpp
    source/sources/ICTools/convert_cav.cpp
    source/sources/ICTools/test.cpp
    source/sources/ICTools/ints.cpp

    source/sources/ICMole/similarity.cpp
    source/sources/ICMole/moleperceiv.cpp
    source/sources/ICMole/graphmatch.cpp
    source/sources/ICMole/pharmprop.cpp

    source/sources/ICPars/pharmwriter.cpp
    source/sources/ICPars/CHMParser.cpp

    # Topology / conformation model (IChem 6 migration)
    source/sources/ICCore/core_types.cpp
    source/sources/ICCore/topology.cpp
    source/sources/ICCore/entity.cpp
    source/sources/ICCore/sites.cpp
    source/sources/ICCore/site_geometry.cpp

    # Conversion of ICMole molecules to ICCore records (IChem 6 migration)
    source/sources/ICLegacyBridge/legacy_bridge.cpp

    # IFP application: inputs, layout, calculator, ensemble mode, API (IChem 6)
    source/sources/ICIFP/options.cpp
    source/sources/ICIFP/calculator.cpp
    source/sources/ICIFP/ensemble.cpp
    source/sources/ICIFP/api.cpp

    # Native readers (IChem 6 migration)
    source/sources/ICIO/mol2_blocks.cpp
    source/sources/ICIO/mol2_reader.cpp
    source/sources/ICIO/mol2_conventions.cpp
    source/sources/ICIO/mol2_source.cpp

    # Native perception (IChem 6 migration)
    source/sources/ICPerceive/mol2_typing.cpp
    source/sources/ICPerceive/formal_charge.cpp
    source/sources/ICPerceive/rings.cpp
    source/sources/ICPerceive/residue_classes.cpp
    source/sources/ICPerceive/pipeline.cpp

    # Pharmacophores of ICCore conformations (IChem 6 migration)
    source/sources/ICPharm/pharmacophore.cpp
    source/sources/ICPharm/perception.cpp
    source/sources/ICPharm/rules.cpp

    # Native interaction detection on ICCore (IChem 6 migration)
    source/sources/ICInteract/geometry.cpp
    source/sources/ICInteract/table.cpp
    source/sources/ICInteract/partner_frame.cpp
    source/sources/ICInteract/rules/contacts.cpp
    source/sources/ICInteract/rules/hydrophobic.cpp
    source/sources/ICInteract/rules/stacking.cpp
    source/sources/ICInteract/rules/hbond.cpp
    source/sources/ICInteract/rules/ionic.cpp
    source/sources/ICInteract/rules/pication.cpp
    source/sources/ICInteract/rules/metal.cpp
    source/sources/ICInteract/filters.cpp
    source/sources/ICInteract/pipeline.cpp

    # SVM code
    source/sources/ICSVM/svm_main.cpp
    source/sources/ICSVM/svm_learn.c
    source/sources/ICSVM/svm_hideo.c
    source/sources/ICSVM/svm_common.c
)

add_library(ichem_core ${ICHEM_CORE_SOURCES})

# we can link ichem_core into a Python extension module cleanly
set_target_properties(ichem_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Give ichem_core access to "headers/..."
target_include_directories(ichem_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/source
        ${CMAKE_BINARY_DIR}/generated
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICCore
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICInteract
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICMole
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICTools
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICPars
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICCalcs
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICRSA
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICSVM
        ${CMAKE_CURRENT_SOURCE_DIR}/source/external/nanoflann
)

target_link_libraries(ichem_core
    PUBLIC 
        Threads::Threads
)

# Enable debug macro on the core
if(ICHEM_DEBUG)
    target_compile_definitions(ichem_core PUBLIC ICHEM_DEBUG=1)
endif()

# We have c files (SVM code), restrict STRICT_WARNING to C++ compilation units
# No strict warnings for now
# if(STRICT_WARNING_FLAGS)
#     target_compile_options(ichem_core PRIVATE
#         $<$<COMPILE_LANGUAGE:CXX>:${STRICT_WARNING_FLAGS}>
#     )
# endif()

# Main executable IChem
add_executable(IChem
    source/main.cpp
)

# ----------------------------------------------------------
# Python bindings for IFP via pybind11
# ----------------------------------------------------------

# Bring in pybind11 from external/pybind11
add_subdirectory(external/pybind11)

# Build the Python extension module "ichem_ifp"
pybind11_add_module(ichem_ifp
    source/bindings/ichem_ifp_py.cpp
)

# Use the existing core library
target_link_libraries(ichem_ifp
    PRIVATE
        ichem_core
)

# Include IChem headers for the module as well
target_include_directories(ichem_ifp
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/source
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers
)
# Make sure we stay in C++20 for this target too
set_target_properties(ichem_ifp PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
)

target_link_libraries(IChem
    PRIVATE
        ichem_core
)

# Tests
enable_testing()
add_subdirectory(unit_tests)
# Developer documentation (optional, not built by default): doxygen pages with
# UML class graphs, and the module / class diagrams of devdocs/uml.py, in
# <build>/devdocs. Needs doxygen, Graphviz dot and Python 3.
find_package(Doxygen QUIET COMPONENTS dot)
find_package(Python3 QUIET COMPONENTS Interpreter)
if(DOXYGEN_FOUND AND TARGET Doxygen::dot AND Python3_Interpreter_FOUND)
    set(DEVDOCS_OUTPUT_DIR ${CMAKE_BINARY_DIR}/devdocs)
    get_filename_component(DEVDOCS_DOT_DIR ${DOXYGEN_DOT_EXECUTABLE} DIRECTORY)
    configure_file(devdocs/Doxyfile.in ${DEVDOCS_OUTPUT_DIR}/Doxyfile @ONLY)
    add_custom_target(devdocs
        COMMAND Doxygen::doxygen ${DEVDOCS_OUTPUT_DIR}/Doxyfile
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/devdocs/uml.py
                --source ${PROJECT_SOURCE_DIR}/source --xml ${DEVDOCS_OUTPUT_DIR}/xml
                --out ${DEVDOCS_OUTPUT_DIR}/uml --dot ${DOXYGEN_DOT_EXECUTABLE}
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
        COMMENT "Developer documentation and UML diagrams in ${DEVDOCS_OUTPUT_DIR}"
        VERBATIM
    )
else()
    message(STATUS "devdocs target disabled (needs doxygen, dot and Python 3)")
endif()
