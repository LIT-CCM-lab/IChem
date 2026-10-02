# ICTools/ifp_test.cpp test
add_executable(ifp_unit_tests
    ICTools/ifp_test.cpp
)

target_link_libraries(ifp_unit_tests
    PRIVATE
        ichem_core
)

add_test(
    NAME ICTools_ifp_unit
    COMMAND ifp_unit_tests
)

# ICMole/molecule_test.cpp: molecule editing on test/dataset ligands
add_executable(molecule_unit_tests
    ICMole/molecule_test.cpp
)

target_link_libraries(molecule_unit_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(molecule_unit_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICMole_molecule_unit
    COMMAND molecule_unit_tests
)

# ICCore/core_test.cpp: topology / conformation model, on test/dataset files
add_executable(core_unit_tests
    ICCore/core_test.cpp
)

target_link_libraries(core_unit_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(core_unit_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICCore_unit
    COMMAND core_unit_tests
)

# ICPharm/pharm_test.cpp: pharmacophore perception, on test/dataset files
add_executable(pharm_unit_tests
    ICPharm/pharm_test.cpp
)

target_link_libraries(pharm_unit_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(pharm_unit_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICPharm_unit
    COMMAND pharm_unit_tests
)

# ICTools/ifp_ensemble_test.cpp: IFP ensemble mode (-r / -l) on test/dataset files
add_executable(ifp_ensemble_tests
    ICTools/ifp_ensemble_test.cpp
)

target_link_libraries(ifp_ensemble_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(ifp_ensemble_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICTools_ifp_ensemble
    COMMAND ifp_ensemble_tests
)

# ICInteract/parity_test.cpp: native interaction detection vs the legacy one
add_executable(parity_unit_tests
    ICInteract/parity_test.cpp
)

target_link_libraries(parity_unit_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(parity_unit_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICInteract_parity
    COMMAND parity_unit_tests
)
