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

# Include directories and settings shared by every module: includes are
# written "headers/<Module>/<file>.h" from source/; the legacy modules also
# include headers of their own folder by name.
add_library(ichem_headers INTERFACE)
target_include_directories(ichem_headers
    INTERFACE
        ${CMAKE_CURRENT_SOURCE_DIR}/source
        ${CMAKE_BINARY_DIR}/generated
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICMole
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICTools
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICPars
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICCalcs
        ${CMAKE_CURRENT_SOURCE_DIR}/source/headers/ICSVM
        ${CMAKE_CURRENT_SOURCE_DIR}/source/external/nanoflann
)
target_link_libraries(ichem_headers INTERFACE Threads::Threads)
if(ICHEM_DEBUG)
    target_compile_definitions(ichem_headers INTERFACE ICHEM_DEBUG=1)
endif()

# One static library per module (position independent: the Python module
# links them). DEPENDS lists the modules whose headers the module includes;
# the test module_layers (devdocs/uml.py --check) fails when a module includes
# headers of a module it does not list. The list of every module is written
# to <build>/module_depends.txt for that test.
set_property(GLOBAL PROPERTY ICHEM_MODULE_DEPENDS "")
function(ichem_module name)
    cmake_parse_arguments(MODULE "" "" "SOURCES;DEPENDS" ${ARGN})
    add_library(${name} STATIC ${MODULE_SOURCES})
    set_target_properties(${name} PROPERTIES POSITION_INDEPENDENT_CODE ON)
    target_link_libraries(${name} PUBLIC ichem_headers ${MODULE_DEPENDS})
    string(REPLACE ";" " " depends "${MODULE_DEPENDS}")
    set_property(GLOBAL APPEND_STRING PROPERTY ICHEM_MODULE_DEPENDS "${name}: ${depends}\n")
endfunction()

# ---- IChem 6 modules ----

# Foundation and molecular model: errors, diagnostics, chemistry tables,
# KD-tree and cell grid searches, topology / conformation, entities,
# perception framework
ichem_module(ICCore
    SOURCES
        source/sources/ICCore/core_types.cpp
        source/sources/ICCore/topology.cpp
        source/sources/ICCore/entity.cpp
        source/sources/ICCore/sites.cpp
        source/sources/ICCore/site_geometry.cpp
        source/sources/ICCore/point_grid.cpp
        source/sources/ICCore/simd_within.cpp
)
# The distance kernels give the same bits in every version: no fused multiply-add
set_source_files_properties(source/sources/ICCore/simd_within.cpp PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")

# Native readers
ichem_module(ICIO
    SOURCES
        source/sources/ICIO/mol2_blocks.cpp
        source/sources/ICIO/mol2_reader.cpp
        source/sources/ICIO/mol2_conventions.cpp
        source/sources/ICIO/mol2_source.cpp
    DEPENDS ICCore
)

# Perceivers: atom typing, rings and aromaticity, residue classes, charges
ichem_module(ICPerceive
    SOURCES
        source/sources/ICPerceive/mol2_typing.cpp
        source/sources/ICPerceive/formal_charge.cpp
        source/sources/ICPerceive/rings.cpp
        source/sources/ICPerceive/residue_classes.cpp
        source/sources/ICPerceive/pipeline.cpp
    DEPENDS ICCore
)

# Pharmacophores of conformations
ichem_module(ICPharm
    SOURCES
        source/sources/ICPharm/pharmacophore.cpp
        source/sources/ICPharm/perception.cpp
        source/sources/ICPharm/rules.cpp
    DEPENDS ICCore
)

# Symmetric interaction detection
ichem_module(ICInteract
    SOURCES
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
        source/sources/ICInteract/rules/halogen.cpp
        source/sources/ICInteract/filters.cpp
        source/sources/ICInteract/pipeline.cpp
    DEPENDS ICCore ICPharm
)

# ---- Legacy modules (IChem 5) ----

# Molecular model
ichem_module(ICMole
    SOURCES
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
        source/sources/ICMole/similarity.cpp
        source/sources/ICMole/moleperceiv.cpp
        source/sources/ICMole/graphmatch.cpp
        source/sources/ICMole/pharmprop.cpp
    DEPENDS ICCore
)

# Readers and writers
ichem_module(ICPars
    SOURCES
        source/sources/ICPars/molewriter.cpp
        source/sources/ICPars/molereader.cpp
        source/sources/ICPars/MOL2Parser.cpp
        source/sources/ICPars/PDBParser.cpp
        source/sources/ICPars/pharmwriter.cpp
        source/sources/ICPars/CHMParser.cpp
    DEPENDS ICMole
)
# The debug dumps of ICMole (ICHEM_DEBUG) write MOL2 files
if(ICHEM_DEBUG)
    target_link_libraries(ICMole PRIVATE ICPars)
endif()

# SVM of the VolSite druggability model
ichem_module(ICSVM
    SOURCES
        source/sources/ICSVM/svm_main.cpp
        source/sources/ICSVM/svm_learn.c
        source/sources/ICSVM/svm_hideo.c
        source/sources/ICSVM/svm_common.c
    DEPENDS ICMole
)

# Algorithms: interactions, VolSite, fragments, grim, PDB conversion
ichem_module(ICCalcs
    SOURCES
        source/sources/ICCalcs/volsite.cpp
        source/sources/ICCalcs/pdbconvert.cpp
        source/sources/ICCalcs/interaction.cpp
        source/sources/ICCalcs/grim.cpp
        source/sources/ICCalcs/fragments.cpp
        source/sources/ICCalcs/ligand_selection.cpp
    DEPENDS ICCore ICMole ICPars ICSVM
)

# ---- Between the generations, applications, command line ----

# Conversion of ICMole molecules to ICCore records (formats without native reader)
ichem_module(ICLegacyBridge
    SOURCES
        source/sources/ICLegacyBridge/legacy_bridge.cpp
    DEPENDS ICCore ICMole ICPars
)

# IFP application: options, inputs, layout, calculator, ensemble mode, API
ichem_module(ICIFP
    SOURCES
        source/sources/ICIFP/options.cpp
        source/sources/ICIFP/calculator.cpp
        source/sources/ICIFP/ensemble.cpp
        source/sources/ICIFP/api.cpp
    DEPENDS ICCore ICIO ICInteract ICLegacyBridge ICPerceive ICPharm
)

# Command line: tool dispatch and one front-end per tool
ichem_module(ICTools
    SOURCES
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
        source/sources/ICTools/ints.cpp
    DEPENDS ICCalcs ICCore ICIFP ICMole ICPars
)

# We have c files (SVM code), restrict STRICT_WARNING to C++ compilation units
# No strict warnings for now
# if(STRICT_WARNING_FLAGS)
#     target_compile_options(<module> PRIVATE
#         $<$<COMPILE_LANGUAGE:CXX>:${STRICT_WARNING_FLAGS}>
#     )
# endif()

# Main executable IChem
add_executable(IChem
    source/main.cpp
)
target_link_libraries(IChem
    PRIVATE
        ICTools ICCalcs ICMole ICPars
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

# The IFP application only
target_link_libraries(ichem_ifp
    PRIVATE
        ICIFP
)

# Make sure we stay in C++20 for this target too
set_target_properties(ichem_ifp PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
)

# Dependencies of every module and entry point, checked by the test module_layers
get_property(ICHEM_MODULE_DEPENDS GLOBAL PROPERTY ICHEM_MODULE_DEPENDS)
file(WRITE ${CMAKE_BINARY_DIR}/module_depends.txt
     "${ICHEM_MODULE_DEPENDS}main: ICTools ICCalcs ICMole ICPars\npython: ICIFP\n")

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
