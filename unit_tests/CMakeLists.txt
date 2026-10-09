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

# ICInteract/legacy_compare_test.cpp: native interaction detection vs the legacy one
add_executable(legacy_compare_tests
    ICInteract/legacy_compare_test.cpp
)

target_link_libraries(legacy_compare_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(legacy_compare_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICInteract_legacy_compare
    COMMAND legacy_compare_tests
)

# ICInteract/rules_test.cpp: interaction rules, partner symmetry, interface regions
add_executable(interact_unit_tests
    ICInteract/rules_test.cpp
)

target_link_libraries(interact_unit_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(interact_unit_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICInteract_rules
    COMMAND interact_unit_tests
)

# ICIO/mol2_parity_test.cpp: native MOL2 reader vs ICMole's, on the MOL2 files of test/
add_executable(mol2_parity_tests
    ICIO/mol2_parity_test.cpp
)

target_link_libraries(mol2_parity_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(mol2_parity_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICIO_mol2_parity
    COMMAND mol2_parity_tests
)

# ICPerceive/perception_parity_test.cpp: native MOL2 perception vs ICMole's, on the MOL2 files of test/
add_executable(perception_parity_tests
    ICPerceive/perception_parity_test.cpp
)

target_link_libraries(perception_parity_tests
    PRIVATE
        ichem_core
)

target_compile_definitions(perception_parity_tests
    PRIVATE
        ICHEM_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

add_test(
    NAME ICPerceive_parity
    COMMAND perception_parity_tests
)

# ICIO/mol2_blocks_test.cpp: MOL2 blocks, record reader and ICMole conventions
add_executable(mol2_unit_tests
    ICIO/mol2_blocks_test.cpp
)

target_link_libraries(mol2_unit_tests
    PRIVATE
        ichem_core
)

add_test(
    NAME ICIO_mol2_unit
    COMMAND mol2_unit_tests
)
