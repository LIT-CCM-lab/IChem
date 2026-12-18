# IChem developer documentation

## Generating the diagrams

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSTATIC_ANALYSIS=OFF
cmake --build build --target devdocs
```

The `devdocs` target needs doxygen, Graphviz `dot` and Python 3. It is not part
of the default build, and is skipped when these tools are missing. It writes:

- `build/devdocs/html/index.html`: doxygen pages of every class and file, with
  UML class and collaboration graphs, and the directory dependency graphs;
- `build/devdocs/uml/`, from `devdocs/uml.py`:
  - `modules.svg`: module dependency graph from the `#include` lines; an edge
    A → B is labelled with the number of includes of B headers in A files, and
    edges in a dependency cycle are red;
  - `classes_<Module>.svg`: classes of a module with inheritance (hollow
    triangle), members held by value or in containers (diamond on the owner)
    and members held by pointer, reference or span (dashed arrow); classes of
    other modules are grey. The IChem 6 modules are drawn in UML with their
    members (`+` public, `#` protected, `-` private; static underlined,
    abstract in italics; private methods left out and counted) and their
    enumerations; hovering a member shows its declaration and description;
  - `classes_<Module>.html` (IChem 6 modules): the diagram and a reference of
    the classes, members, enumerations and functions of the module, with their
    descriptions;
  - the same diagrams as Mermaid text (`.mmd`), and `modules.md`, a table of
    the modules (files, lines, classes, dependencies).

The descriptions are the doc comments of the headers: `/** @brief ... */`
above a declaration, `/*!< ... */` after it (doxygen brief, else the first
sentence of the description).

```bash
python3 devdocs/uml.py --source source --xml build/devdocs/xml --undocumented
```

lists the classes, fields, public or protected methods, enumerations (and
values) and functions of the IChem 6 headers without one (exit status 1 when
there is any). `uml.py --members` also
adds the fields and public methods to the legacy class boxes.

## Module layers

Each module is a static library of `CMakeLists.txt` (`ichem_module`), whose
`DEPENDS` lists the modules whose headers it includes. The test
`module_layers` (`ctest`, `uml.py --check`) fails when a module includes
headers of a module it does not declare, or when the declared dependencies
form a cycle: add the dependency to `DEPENDS` when it is wanted, or move the
code to the right layer when it is not. Includes in `#ifdef ICHEM_DEBUG`
blocks (debug builds only) are not checked.

## Modules

The code is split into modules, one folder each in `source/headers` and
`source/sources`. The legacy modules (IChem 5) still run every tool; the
IChem 6 modules replace them step by step, starting with the IFP.

| Module | Generation | Purpose |
|---|---|---|
| ICMole | legacy | Molecular model: `Atom`, `Bond`, `Residu`, `Molecule`, `Complex`, ring graphs (`Graph`, `Cycle`), atom typing and ring perception, grids, fingerprints, alignment; constants; `MoleExcept` is `ICCore::Error` |
| ICPars | legacy | Readers and writers: MOL2, PDB, CHARMM, pharmacophores |
| ICCalcs | legacy | Algorithms: interactions (IFP, ints, grim), VolSite cavities and druggability, fragments, PDB to MOL2 conversion, pdbconv ligand selection |
| ICSVM | legacy | SVM (SVMlight) of the VolSite druggability model |
| ICTools | legacy | Command line: tool dispatch (`IChemSwitch`) and one front-end per tool |
| ICCore | IChem 6 | Foundation and molecular model: error type, diagnostics (and `WarningList` to replay them in order), chemistry tables, KD-tree and cell grid searches (`PointGrid`, SSE2 / AVX2 distance kernel), `parallelFor`; topology (atoms, bonds, residues, annotations) shared by conformations (coordinates), entities, record sources, perception pipeline, interaction sites |
| ICIO | IChem 6 | Native readers: MOL2, block by block |
| ICPerceive | IChem 6 | Perceivers: MOL2 atom typing, rings and aromaticity, residue classes, formal charges |
| ICPharm | IChem 6 | Pharmacophores: defined by rules from the topology (`PharmacophoreModel`: types, members, direction atoms; H-bond, ionic, metal, hydrophobic, aromatic ring, halogen bond donor and acceptor), located in each conformation (points, directions) for the types asked for |
| ICInteract | IChem 6 | Symmetric interaction detection between two partners: one rule per interaction family (halogen bonds included), interaction table, filters |
| ICIFP | IChem 6 | IFP application, used by the command line and the Python module: options, input reading, IFP layout, calculator, ensemble mode, Tanimoto, API |
| ICLegacyBridge | IChem 6 | Conversion of ICMole molecules to ICCore records, for the formats without native reader (PDB); the only module that sees both generations |

Entry points: `source/main.cpp` (the `IChem` executable) and
`source/bindings/ichem_ifp_py.cpp` (the `ichem_ifp` Python module, over
ICIFP only).
