# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- IFP ensemble mode: `IChem [options] IFP -r receptor.mol2... -l ligand.mol2...
  [-o directory]`. Each receptor file is one structure, each ligand record one
  conformation. Structures of the same receptor and poses of the same ligand
  are detected by their topology (same atoms, order, names, types, residues and
  bonds): they are perceived once and only their coordinates change. Every
  receptor conformation is paired with every ligand conformation (1v1, 1vall
  or allvall, from the inputs), or the i-th with the i-th with `-multi paired`.
  A warning is printed when a conformation would be perceived differently from
  the first one of its topology (the first one is kept).
- `-threads N` (ensemble mode): the receptor x ligand conformation pairs are
  computed by N threads (default 1, 0 for all cores); output files do not
  depend on N.
- Two files per complex (receptor topology r, ligand topology l), with the
  same IFP residue definition for every file of a run:
  `IFP_R<r>_L<l>.txt` (conformations, IFP definition, unique interactions with
  their atoms, and their distance / angle for each (i, j) conformation pair)
  and `IFP_R<r>_L<l>.bits` (one `i j bitstring` line per pair).
- `--raw`: every interaction found, without the legacy hydrophobic
  selection (closest atom of each residue per ligand atom), hydrophobic
  merging and stacking merge (`-mergeStack` still applies when given); also
  `IFPConfig.raw` in the Python API.
- Halogen bonds in the IFP: two interactions, one bit each whichever partner
  holds the halogen (bits 11 and 12 of a 13-bit residue layout), computed by
  `--all` and by the new `--xbond` profile (halogen bits only). Defaults from
  PLIP (Auffinger et al. 2004):
  - `Halogen_Bond`: Cl, Br or I bonded to one atom R (not F), and an N, O or S
    acceptor A (an H-bond acceptor, or a sulfur with at most two neighbours):
    X...A 2.3-4.0 A (`-d_Xb`, `-D_Xb`), angle R-X...A 165 +/- 30 degrees
    (`-a_Xd`, `-at_Xd`), angle X...A-Y 120 +/- 30 degrees for every heavy
    neighbour Y of A (`-a_Xa`, `-at_Xa`);
  - `Halogen_Pi`: the same halogens and an aromatic ring centre, 2.3-4.0 A
    (`-d_Xpi`, `-D_Xpi`), angle R-X...centre in the R-X...A window.
  Python API: `IFPConfig.xbond` and the same thresholds; records
  `HalogenBond` and `HalogenPi`. On the 374 test pairs (`--all`): 23 halogen
  bonds in 21 complexes (19 to a backbone carbonyl oxygen); no halogen-pi
  (the 7 halogen-ring contacts within 4 A are side-on, R-X...centre
  100-128 degrees).

### Changed

- `--all` fingerprints have 13 bits per residue (the two halogen bond bits
  after the 11 others) and residue labels two characters wider; their
  interactions and Tanimoto values change only where a halogen bond is found.
  `--basic`, `--weakh`, `--picat`, `--metal` and `--old` outputs are unchanged.

- IFP ensemble mode about 3 times faster with the same outputs (2 receptor
  structures x 1500 docked poses: 0.66 s -> 0.22 s on one thread, 0.18 s ->
  0.07 s on 16; 30000 pairs: 6.75 s -> 2.11 s, 1.50 s -> 0.56 s), and
  `-threads` also reads the ligand records and the receptor files.
- `IChem IFP protein ligand` now runs the ensemble mode (as `-r protein -l
  ligand`): nothing is printed, the two files above are written in the current
  directory. The `protein ligand ligand_ref` and 4-file Tanimoto forms are
  unchanged, and so are ints and grim (legacy detection, default order).
- Every IFP entry point uses the same detection: the Tanimoto forms
  (`protein ligand ligand_ref`, 4 files) and the Python API (`ichem_ifp`)
  give the bits of the ensemble mode for the same inputs (their output
  formats are unchanged).
- The IFP detects interactions symmetrically, between the
  pharmacophores of two partners, without assuming which one is the
  receptor. It retrieves the 5.3.14 interactions, with these deliberate
  changes (effects measured on the 374 test pairs, `--all`):
  - pi-cation: the same thresholds whichever partner holds the ring (minimum
    distance `-d_Pic`, angle bounds included); a ring of the ligand used
    `-d_Ar` as minimum distance (new interactions with a cation 2.3-3.2 A
    from a ligand ring: 9 of the 120 4d3j docking pairs gain the pi-cation
    bit);
  - metals are never cations (no ionic or pi-cation interaction with a metal,
    only metal coordination), and metal coordination is detected in both
    directions (a metal of the ligand file coordinated by receptor acceptors,
    credited to the coordinating residue): pi-cation bit lost on 3 pairs;
  - metal acceptors are the H-bond acceptors and the N, O and S atoms with a
    negative formal charge, perceived from the explicit valence (e.g. a
    deprotonated sulfonamide N, a thiolate), instead of the nitrogen-sulfur
    rule (any N bonded to S, without minimum distance). Metal bit: 1 pair
    lost (3BET, its sulfonamide is a neutral NH2 in the file), 3 pairs gained
    (zinc thiolates of 2HB9, 5EVD, 5EVK);
  - `--newH`: the hydrophobic environment is a property of the receptor
    hydrophobic atoms, counted on heavy atoms only (ring centres no longer
    counted), for every hydrophobic contact of the atom (aromatic ring atom
    pairs included): hydrophobic bit gained on 39 pairs, lost on 5;
  - no duplicate interactions: a hydrophobic atom pair of fused aromatic
    rings is reported once (was once per ring pair); the hydrophobic merging
    then differs in the listing of 22 pairs, not in the bits;
  - Face/Face or Edge/Face is decided whatever the requested bits;
  - the stacking ring centroid distance is limited by `-D_Ar` (was the
    largest of all maximum distances);
  - stacking merge: fused ring systems are computed over all the rings of
    each partner (the receptor ones were computed among the stacking rings of
    one residue), e.g. the pyrroles of a heme joined by the porphyrin ring;
  - interactions are listed by kind, then in (ligand, receptor) atom order.

- The IFP reads MOL2 files natively (same atoms, residues, atom properties,
  rings and residue classes as before, checked on the 1271 MOL2 files of
  `test/`): ICMole is no longer used on the IFP path for MOL2 inputs. Reader
  warnings go to stderr, each one once (`WARNING|IFP: ...`); the residue
  notice `|ERROR NO DATA FOUND FOR : ...` no longer appears on stdout.
- MOL2 reading (IFP): after the MOLECULE block, the blocks of a record may
  come in any order. Files read before are read the same; these files are
  now read or rejected differently:
  - accepted: BOND before ATOM, other blocks (e.g. UNITY_ATOM_ATTR) between
    ATOM and BOND, empty or comment lines after the atoms, no BOND block in
    a record without bonds (these were rejected with error 2020408 or
    2020409);
  - a record without ATOM or BOND block ends at the next MOLECULE line (it
    was read together with the next record: the file was rejected, or the
    two records were read as one): rejected with 2010405 / 2010406 when its
    counts need the block;
  - a block repeated in a record replaces the previous one (the residues of
    repeated SUBSTRUCTURE blocks were added together);
  - a block cut by the end of the file is an unexpected end of block (2020601
    for atoms, 2020501 for substructures; was 2020602 / 2020502);
  - the last line of a file is read the same with or without a final
    newline;
  - error messages give the line number.

### Fixed

- IFP of receptor files with several MOL2 records: the residues of a record
  whose number in the record was also used in a previous record were left
  out of the fingerprint (with their interactions). E.g. 2rh1 + 1eou
  proteins in one receptor file, 1eou ligand: 442 IFP residues and no bit
  set before, 700 residues and 6 bits now.
- Python API: a call with `includeSolvent` or `includeCofactor` set kept
  waters / cofactors in the fingerprints of the following calls.

### Internal

- New `ICCore` module, first step of the IChem 6 molecular model: an
  immutable topology (atoms, bonds, residues and perceived annotations stored
  as indexed arrays) shared by several conformations (coordinate sets), and a
  registry that merges identical topologies across input files (e.g. the
  structures of a protein ensemble, or the poses of a docked ligand).
  Molecules are still read and perceived by ICMole and converted.
- The receptor KD-tree is built once per receptor conformation in the ensemble
  mode (`Interactions::prepareReceptor`), instead of once per ligand.
- New `ICPharm` module: pharmacophores (type, member atoms, point,
  directions such as donor hydrogens and ring normals) perceived for each
  conformation by pharmacophore rules (one definition of one type; each
  partner has its own list of definitions), optionally restricted to a
  region of atoms.
- New `ICInteract` module: symmetric interaction detection between two
  partner conformations (`PartnerFrame`): one rule per interaction family
  (hydrophobic, stacking, H-bond, weak H-bond, ionic, pi-cation, metal) on
  pharmacophore pairs, an interaction table with provenance, optional
  filters (legacy hydrophobic selection, stacking merge, hydrophobic
  clustering), and interface regions (frames restricted to the residues near
  the other partner give the same interactions). The IFP is a view of the
  table relative to the receptor. `legacy_compare_tests --full` compares it
  with the legacy detection: no difference outside the deliberate changes
  above, filters identical; `interact_unit_tests` checks the rules, the
  partner symmetry and the interface regions. The other tools still use the
  legacy detection.
- IFP entry points share one calculator (`ifp_core`): ensemble mode,
  Tanimoto forms and Python API.
- New `ICIO` module: native MOL2 reader (`Mol2Source`, `readMol2Receptor`)
  reproducing ICMole's parser; `mol2_parity_tests --full` compares it on the
  1271 MOL2 files of `test/`.
- Command line: the tools are one table (name, function, help) instead of
  three lists kept in the same order; the front-ends that could not be
  reached (`pharma`, `convertCav`, `test`) and two empty ICCalcs headers are
  removed.
- One static library per module (`ichem_module` in `CMakeLists.txt`, with
  the modules it depends on) instead of one library for all the code; the
  Python module links ICIFP only, each unit test the modules it tests. New
  test `module_layers`: a module including headers of a module it does not
  declare, or a dependency cycle, fails it.
- New module `ICIFP` (namespace `ICIFP`): the IFP application (options,
  input reading, layout, calculator, ensemble mode, Tanimoto, Python API),
  moved out of ICTools, where only the `IFP` command front-end remains
  (`IFP.cpp`). It includes no legacy header: native bitstrings and Tanimoto
  (`ICMole::Fingerprint` and `Similarity` are no longer used), the ring
  aromaticity model as an option instead of the global ICMole setting, and
  the PDB fallback through ICLegacyBridge (`readLegacyReceptor`,
  `openLegacyLigands`). The Python module depends on ICIFP only.
- The version is written in one place, `CMakeLists.txt` (`project` VERSION
  and `ICHEM_RELEASE_DATE`); `headers/ICCore/version.h` is generated from it
  (it was also written in `switch.h`).
- The IChem 6 modules (ICCore, ICIO, ICPerceive, ICPharm, ICInteract) no
  longer include any legacy header: the error type is now `ICCore::Error`
  (`ICMole::MoleExcept` is the same type, so codes, messages and handlers
  are unchanged), and the KD-tree search moved from
  `ICCalcs/neighborsearch.hpp` to `ICCore/neighbor_search.h`
  (`ICCore::NeighborSearch`).
- New module `ICLegacyBridge` (namespace `ICLegacyBridge`): the conversion
  of ICMole molecules to ICCore records (`recordFromLegacy`,
  `LegacyFileSource`), moved out of ICCore, which no longer depends on the
  legacy model.
- No dependency cycle between modules any more (module graph of
  `devdocs/uml.py`): VolSite receives the command line it runs for cavity
  pharmacophores as a function (it called `IChemSwitch` itself);
  `Complex::selectLigand` (pdbconv) moved out of the molecular model into
  ICCalcs (`ligand_selection`); `Grid::printInFile` is now
  `writeBoxesMOL2` in ICPars; `Molecule::matchTemplate` reads the residue
  templates through a function given by pdbconv. ICMole includes the MOL2
  writer only for its debug dumps (`ICHEM_DEBUG`), which `uml.py` does not
  count.
- Developer documentation (`devdocs/`, optional target `cmake --build build
  --target devdocs`, needs doxygen, Graphviz and Python 3): doxygen pages with
  UML class graphs, and `devdocs/uml.py` diagrams: the module dependency graph
  from the `#include` lines (the includes that make dependency cycles in red)
  and one class diagram per module, as SVG and Mermaid. `devdocs/README.md`
  gives the purpose of each module.
- Class diagrams of the IChem 6 modules with their members (UML visibility,
  types, signatures; private methods left out) and enumerations, and one page
  per module (`classes_<Module>.html`) with the diagram and a reference of its
  classes, members, enumerations and functions (descriptions from the doc
  comments of the headers); `uml.py --undocumented` lists what has none.
- MOL2 reader rebuilt block by block: one class per block (MOLECULE, ATOM,
  BOND, SUBSTRUCTURE) with its data and how it is read (`mol2_blocks`), a
  record reader driven by a table of block readers (`Mol2Format`: blocks
  skipped, or read another way), and ICMole's interpretation (residue
  numbers from substructure names, placeholder residue, elements) kept
  apart in `mol2_conventions`. Only the lines of the current record are kept
  in memory; reading takes about half the instructions it took (2rh1, 1500
  poses). `mol2_unit_tests` tests each block; `mol2_parity_tests` also reads
  edge-case files with both readers.
- New `ICPerceive` module: perceivers of the ICCore perception pipeline,
  ports of ICMole's MOL2 atom typing, ring perception and aromaticity, and
  residue classes (HETLIST); `perception_parity_tests --full` compares them
  on the same files (11.4 million atoms, 149232 rings, 733716 residues, both
  aromaticity models). ICCore topologies keep the records they were read from
  and mark the placeholder residue of atoms without residue.
- Performance of the IFP path (outputs byte-identical at every step):
  - pharmacophores: a topology part (`ICPharm::PharmacophoreModel`) built
    once per molecule (per conformation only for `--newH`), the coordinates
    of a conformation computed only for the pharmacophore types the
    interaction rules and filters read (`DetectionPipeline::needs`): ligand
    poses are no longer re-perceived for each receptor conformation;
  - contact search on cell grids (`ICCore::PointGrid`) instead of KD-trees,
    with the same distances (d² summed as nanoflann does, no fused
    multiply-add); the distance kernel has an AVX2 version chosen at run time
    (`ICHEM_SIMD=scalar` forces the portable one; both give the same bits);
  - legacy hydrophobic selection from the contacts (ring pairs no longer
    enumerated), hydrophobic merging over the contacts not merged yet;
  - output lines without streams (`std::to_chars`, same characters as
    `std::fixed` / `setprecision`), one buffer per output section;
  - MOL2: plain decimals converted directly (same values as `atof`), records
    read by 64 KB blocks, carriage returns removed in one pass; docked poses
    of one molecule share its topology when their perception would give the
    same annotations (`Perceiver::sameResult`: the ring planarity of the sp2
    model), warnings given again for each pose;
  - ligand records (by chunks) and receptor files read by the `-threads`
    threads, given in order with their warnings and errors
    (`ICCore::parallelFor`, `ICCore::WarningList`); HETLIST read once per
    process.

## [IChem_5.3.14] - 2026-09-30

### Fixed

- Pi-cation with a receptor aromatic ring: only cations on one side of the
  ring were accepted (angle to the ring normal around 180 degrees), although
  the sign of a ring normal is arbitrary. Both sides are now accepted, as for
  ligand rings: 14 interactions added on the 374 test pairs (pi-cation bit set
  on 10 of them with `--all` / `--picat`), one in the ints test set (3GBB).
  The ligand-ring test now also uses the supplement of the angle instead of a
  shift by 180 degrees (identical for the default `-a_Pic 180`).
- Angles: the cosine is clamped before `acos`. Rounding could put it slightly
  outside [-1, 1] for exactly collinear or parallel geometries, giving a NaN
  angle that failed every test (no change on the test sets).
- Hydrophobic contacts between aromatic ring atoms were only searched in the
  last molecule of a receptor file with several MOL2 records; every receptor
  molecule is now used (single-record receptors are unchanged).
- Interaction detection no longer modifies the ligand atoms (a metal-acceptor
  property was set as a side effect; no result change).

### Changed

- IFP (command line and Python API) now detects only the interaction types of
  the chosen profile (`--basic`, `--weakh`, `--picat`, `--metal`, `--old`):
  listings no longer show the other types (e.g. `--basic` no longer lists
  metal, pi-cation and weak H-bond interactions). Fingerprints are unchanged.
- The aromatic ring pairs of the hydrophobic rule are skipped when their
  centres are too far apart for any atom pair to qualify (faster, same
  results).

## [IChem_5.3.13] - 2026-09-30

### Fixed

- IFP: the pi-cation bit was never set for a pi-cation interaction with a
  receptor aromatic ring (ligand cation): the interaction was credited to the
  placeholder residue of ring centres, which is not in the fingerprint. It is
  now credited to the ring's residue, as the stackings are. Fingerprints with
  the pi-cation bit (`--all`, `--picat`) gain it where such interactions
  exist (13 of the 374 test pairs).
- Interactions: the sulfonamide nitrogen rule recorded a Metal_Acceptor
  interaction with any receptor atom closer than the metal distance (e.g. the
  threonine hydroxyl H-bonded to the sulfonamide in 1EOU, or histidine carbons
  and aromatic ring centres in clashing poses) and ignored the metal
  interaction switch. It now requires a receptor metal, like the general metal
  rule. Affects IFP (metal bit cleared in 6 of the 374 test pairs), ints and
  grim.
- IFP and the Python API with a single-ligand file: the ligand MOL2 types were
  checked a second time after ring perception, which reset the ring flags of
  its atoms (ring, scaffold / substituent / linker, sp2 + planar
  aromaticity); multi-ligand files were not affected. Interaction listings
  change in 21 of the 374 test pairs (hydrophobic contacts); fingerprints are
  unchanged on the test set.
- IChem exited with status 0 after an error. It now exits with a failure
  status; with `-F`, the remaining commands still run and the status reports a
  failure if any of them failed. A missing `-F` command file is reported
  instead of making IChem loop forever.
- Python API: the `all` profile (`IFPConfig.all`) was not exposed.
- `Molecule::delAtom` (structure cleaning): deleting an atom shared by fused
  rings could leave a ring holding the deleted atom and freed ring centres in
  the ring pseudo-residues. Covered by a new unit test (`molecule_unit_tests`).
- `Residu::getDistMatrix` threw a pointer that no handler caught, aborting
  IChem instead of reporting the error.

## [IChem_5.3.12] - 2026-09-28

### Fixed

- Angle options (`-a_H -at_H -a_ArFF -at_ArFF -a_ArEF -at_ArEF -a_Pic
  -at_Pic`) are now given in degrees in every tool. IFP (and the Python API)
  documented degrees but passed the value unconverted to code expecting
  radians (e.g. `-a_ArFF 180` meant 180 radians); ints and grim took radians.
  Defaults are unchanged (e.g. Face/Face 180 +/- 30 degrees); ints / grim
  users passing radians must now pass degrees. Help texts updated, and ints
  `--verb` prints the angles in degrees.
- Interaction output no longer depends on the memory layout. The hydrophobic
  contacts (best one per residue) and the receptor rings around each ligand
  ring were processed in object address order, which varies with the heap
  layout (e.g. with the number of command-line options or the allocator): the
  order and numbering of IFP / ints interactions could change between runs,
  and so could grim results (e.g. an alignment RMSD). They are now processed in
  load order; interactions and fingerprints themselves are unchanged.

## [IChem_5.3.11] - 2026-09-25

**Behaviour change:** aromatic ring perception changed on both the ligand and
the receptor side, the default maximal pi-stacking distance is now 5.5 A and
stackings between fused ring systems are merged by default, so IFP / ints /
grim results can differ from 5.3.10 (mostly new aromatic interactions, see
below). `--oldAro` restores the legacy aromaticity criterion,
`-mergeStack noMerge` reports every ring-ring stacking and `-D_Ar 5.0` restores
the former distance.

(This release was re-issued on the same day: the first 5.3.11 build did not
merge stackings by default, kept 5.0 A for pi-stacking, did not expose the
ints options in grim nor the new options in the Python API, and was built with
GCC 8 on UBI 8 and with Debian 12 for the "ubuntu" binary.)

### Added

- Stackings between fused ring systems are merged: when a fused ligand ring
  system stacks on a fused receptor ring system (e.g. a naphthalene on a TRP or
  a purine), one stacking is reported instead of one per ring pair. Stackings
  are grouped per (ligand fused ring system, receptor residue fused ring
  system, interaction type). By default a Face/Face group is replaced by one
  stacking between the planes fitted on all the rings that individually passed
  the stacking criteria (distance between the two centroids, angle between the
  planes); Edge/Face groups keep their shortest stacking. The IFP, ints and
  grim option `-mergeStack` selects another behaviour: `closest` keeps the
  shortest centre-centre stacking of each group, `noMerge` reports every
  ring-ring stacking. Fingerprint bits are not affected.
- grim with structure inputs (`refProt refLig compProt compLig` or
  `refProt refFile dockFile`), where it detects the interactions itself, now
  accepts the ints interaction options with the same defaults: `-mergeStack`,
  distance thresholds `-D_*` / `-d_*`, angles `-a_*` / `-at_*`, `--solvent`
  and `--cofactor`.
- `--oldAro` global option: legacy aromaticity criterion (ring double /
  aromatic bond count).
- Python API (`IFPConfig`): `oldAro` (legacy aromaticity, set for the
  duration of each call) and `mergeStack` (`None` = default merging,
  `"closest"`, `"noMerge"`), same behaviour as the CLI options.

### Changed

- Default maximal pi-stacking (aromatic) distance `-D_Ar`: 5.5 A instead of
  5.0 A, for all tools. On the test set this about doubles the number of
  aromatic interactions reported by IFP (fingerprints changed for 128 of 374
  complexes).
- Ring aromaticity is now decided by an sp2 + planarity rule: a ring is
  aromatic when all its atoms are sp2 / conjugated (aromatic or sp2 MOL2 type,
  planar N, ring or exocyclic double / aromatic bond, or one lone-pair donor
  such as thiophene S or furan O between sp2 atoms) and the ring is planar. This
  finds heteroaromatic rings the bond-count rule missed (e.g. the guanine
  6-membered ring, xanthylium dyes, fused thiophenes).
- Receptor rings are now found by the same graph ring perception as the
  ligand rings, instead of a hardcoded list of residue names (PHE TYR HIS TRP
  dA dG rA rG dC dT rC rU). Residue and atom names from the input file are no
  longer trusted: RNA / DNA with any residue naming (A G C U DA ...), modified
  bases, HIS variants and cofactors now get their rings, and the TRP
  5-membered ring is now perceived (new TRP stackings).
- Ring perception is fast on large molecules: the chain-end pruning step and
  graph edge deletion were quadratic in the number of atoms (IFP on a 21k-atom
  receptor: 0.25 s, about the 5.3.10 time); perceived rings are unchanged.
- Release binaries: the UBI 8 binary is now built with GCC 13
  (gcc-toolset-13) instead of the system GCC 8, still for the RHEL 8 run-time
  baseline, and the "ubuntu" binary is now really built on Ubuntu 22.04 LTS
  (it was a second Debian 12 build).

### Fixed

- No pi-stacking was ever detected with nucleic-acid receptors (RNA / DNA).
- Legacy aromaticity rule: impossible ring bond counts corrected (a 5-membered
  ring now needs 5 aromatic bonds, not 10; unreachable 6- and 4-membered
  branches removed).
- Ring perception no longer fails on a hydrogen atom without any bond.
- ints: `-D_Pic` (maximal pi-cation distance, as documented) was rejected and
  `-d_Pic` set the maximal distance; `-D_Pic` / `-d_Pic` now set the maximal /
  minimal distance. `-D_WHb` / `-d_WHb` are also accepted, and a non-numeric
  threshold or angle value is now an error instead of being read as 0.

## [IChem_5.3.10] - 2026-09-23

### Fixed

- VolSite: robust grid orientation for degenerate structures. The grid axes
  are built from cross products of vectors seeded by the mass centre, inertial
  moment and first atom; for some inputs (e.g. the 1F1T RNA) these seeds are
  near-collinear, making the axis matrix singular. Its determinant then rounded
  to a tiny value under FMA (giving a result) but to exactly 0 under strict
  IEEE, producing NaN box coordinates and no detected cavities — so the same
  binary gave different cavity counts depending on the CPU/compiler. VolSite now
  detects the degenerate/singular frame and falls back to an axis-aligned
  orthonormal grid, giving well-defined, CPU-independent results. Verified
  against the 5-protein VolSite regression set (unchanged) plus the previously
  failing RNA case (now consistently detected).

## [IChem_5.3.9] - 2026-09-17

### Fixed

- Release binaries are now built with a portable ISA baseline
  (`-O3 -march=nehalem -mtune=generic`, i.e. the SSE4.2 / x86-64-v2 level)
  instead of `-march=native`. The `native` flag baked in the CI runner's
  instruction set (AVX2/AVX-512) and caused `SIGILL` (illegal instruction,
  core dumped) on older CPUs.

### Removed

- `IChem utils water` subcommand (water extraction near a ligand from a PDB
  file). The feature was unreliable; removed rather than fixed. The shared
  `Complex::selectWater()` helper is kept (still used by `pdbconv --SELWAT`).
- License / key-generation subsystem (`genKey`, `license` commands) and the
  RSA crypto module (`ICRSA`), obsolete since the project became open source.

### Changed

- Atom IDs in the IFP Python API (`id_atom_prot` / `id_atom_lig`) are now
  1-based, matching the MOL2 file and the CLI output, instead of the internal
  0-based index.
- MOL2 molecule names are no longer truncated to 40 characters (up to 200),
  and leading / trailing whitespace is removed from them.


## [IChem_5.3.8] - 2025-12-08

### Added

- High-level C++ API for IFP (`ICTools/ifp_api.cpp`, `headers/ICTools/ifp_api.hpp`):
  - New namespace `IFPAPI` providing a structured, programmatic API to the IFP engine, decoupled from the CLI
  - New configuration and data structures:
    - `IFPConfig`  
      - Mirrors the IFP CLI options in a single struct:
        - profile flags: `basic`, `weakh`, `picat`, `metal`, `old_layout`  
        - rules: `includeSolvent`, `includeCofactor`, `oldHydrophobic`  
        - optional distance overrides: `D_Hb`, `D_Hyd`, `D_Io`, `D_Me`, `D_Ar`, `D_Pic`, `D_WHb`  
        - optional minimum distances: `d_Hb`, `d_Hyd`, `d_Io`, `d_Me`, `d_Ar`, `d_Pic`, `d_WHb`  
        - optional angles and tolerances: `a_H`, `at_H`, `a_ArFF`, `at_ArFF`, `a_ArEF`, `at_ArEF`, `a_Pic`, `at_Pic`
    - `InteractionRecord`  
      - One interaction between protein and ligand:
        - `type_interaction`  
        - `atom_prot`, `id_atom_prot`  
        - `residue`, `chain`  
        - `atom_lig`, `id_atom_lig`  
        - `distance`
    - `LigandInteractions`  
      - Per-ligand container:
        - `ligand_name`  
        - `interactions`: `std::vector<InteractionRecord>`
    - `LigandFingerprint`  
      - Per-ligand fingerprint representation:
        - `ligand_name`  
        - `residues`: string with the list of interacting residues  
        - `bitstring`: IFP bitstring corresponding to the active profile
    - `TanimotoScore`  
      - Pairwise similarity container:
        - `ligand`, `ligand_residues`, `ligand_bitstring`  
        - `reference`, `reference_residues`, `reference_bitstring`  
        - `tanimoto` (double)

- New C++ entry points built on top of the IFP engine:
  - `std::vector<LigandInteractions> compute_ifp_interactions(const std::string& protein_file, const std::string& ligand_file, const IFPConfig& cfg = IFPConfig());`  
    - Compute all protein–ligand interactions for a protein and a (possibly multi-ligand) file  
    - Returns one `LigandInteractions` for each ligand in `ligand_file`.
  - `std::vector<LigandFingerprint> compute_ifp_fingerprints(const std::string& protein_file, const std::string& ligand_file, const IFPConfig& cfg = IFPConfig());`  
    - Compute IFP bitstrings for each ligand in `ligand_file` against the same protein
    - Each entry exposes the residues string and the bitstring, mirroring the IChem CLI output
  - `std::vector<TanimotoScore> compute_ifp_tanimoto(const std::string& protein_file, const std::string& ligand_file, const std::string& reference_file, const IFPConfig& cfg = IFPConfig());`  
    - One-protein, two-ligand-files mode:
      - `ligand_file`   : docked ligands  
      - `reference_file`: reference ligands  
    - Returns all pairwise similarities with full residue/bitstring context
  - `std::vector<TanimotoScore> compute_ifp_tanimoto_ensembles(const std::string& protein1_file, const std::string& ligand1_file, const std::string& protein2_file, const std::string& ligand2_file, const IFPConfig& cfg = IFPConfig());`  
    - Two-protein, two-ligand-files “ensemble” mode, matching the 4 argument CLI  
    - Returns all docked vs reference scores with associated residues and bitstrings

- Python bindings for the IFP API (`source/bindings/ichem_ifp_py.cpp`):
  - New Python extension module `ichem_ifp` built with pybind11, wrapping the C++ `IFPAPI` layer
  - Exposed Python classes:
    - `IFPConfig`  
      - Same fields as the C++ struct, accessible as attributes:
        - `basic`, `weakh`, `picat`, `metal`, `old`  
        - `includeSolvent`, `includeCofactor`, `oldHydrophobic`  
        - `D_Hb`, `D_Hyd`, `D_Io`, `D_Me`, `D_Ar`, `D_Pic`, `D_WHb`  
        - `d_Hb`, `d_Hyd`, `d_Io`, `d_Me`, `d_Ar`, `d_Pic`, `d_WHb`  
        - `a_H`, `at_H`, `a_ArFF`, `at_ArFF`, `a_ArEF`, `at_ArEF`, `a_Pic`, `at_Pic`
    - `InteractionRecord`  
      - Read-only view of a single interaction:
        - `type_interaction`, `atom_prot`, `id_atom_prot`,  
          `residue`, `chain`,  
          `atom_lig`, `id_atom_lig`,  
          `distance`
    - `LigandInteractions`  
      - Read-only container:
        - `ligand_name`  
        - `interactions` (list of `InteractionRecord`)
    - `LigandFingerprint`  
      - Read-only container:
        - `ligand_name`  
        - `residues`  
        - `bitstring`
    - `TanimotoScore`  
      - Read-only container:
        - `ligand`, `ligand_residues`, `ligand_bitstring`  
        - `reference`, `reference_residues`, `reference_bitstring`  
        - `tanimoto`
  - Exposed Python functions:
    - `ichem_ifp.compute_ifp_interactions(protein_file, ligand_file, cfg=IFPConfig())`  
      - Returns a list of `LigandInteractions`
    - `ichem_ifp.compute_ifp_fingerprints(protein_file, ligand_file, cfg=IFPConfig())`  
      - Returns a list of `LigandFingerprint`
    - `ichem_ifp.compute_ifp_tanimoto(protein_file, ligand_file, reference_file, cfg=IFPConfig())`  
      - Returns a list of `TanimotoScore` for a single protein and two ligand sets
    - `ichem_ifp.compute_ifp_tanimoto_ensembles(protein1_file, ligand1_file, protein2_file, ligand2_file, cfg=IFPConfig())`  
      - Returns a list of `TanimotoScore` for two protein/ligand ensembles

### Changed

- IFP engine and module layering (`ICTools/ifp_module.cpp`, `ICTools/ifp_engine.cpp`, `headers/ICTools/ifp_engine.hpp`, `headers/ICTools/ifp_module.hpp`):
  - The IFP code is now split into three logical layers:
    - IFP front-end (`IFPModule::runIFP` in `ifp_module.cpp`):
      - Responsible only for:
        - CLI argument dispatch (2/3/4 argument modes)
        - printing interaction/fingerprint/similarity results to stdout
      - Reuses the shared engine functions instead of embedding the full logic
    - IFP engine (`IFPInternal` namespace in `ifp_engine.cpp` / `ifp_engine.hpp`):
      - Hosts the core reusable building blocks:
        - `IFPOptions` and `InteractionOverrides`  
        - `parseIFPOptions()`  
        - `parseIFPNumeric()`  
        - `applyOverrides()`  
        - `configureResidueRules()`  
        - `computeIFPForLigand()`  
        - `computeIFPsFromFiles()`
      - This layer is used by both the CLI (`IFPModule::runIFP`) and the new C++/Python APIs
    - IFP high-level API (`IFPAPI` namespace in `ifp_api.cpp` / `ifp_api.hpp`):
      - Bridges the engine with external code (C++ or Python):
        - converts `IFPConfig` into `IFPOptions` via `makeIFPOptionsFromConfig()`  
        - builds `InteractionRecord`, `LigandInteractions`, `LigandFingerprint` and `TanimotoScore` structures  
        - keeps the CLI behaviour (profiles, thresholds, residue rules) consistent in all entry points

- Error reporting for API consumers:
  - All `IFPAPI` entry points (`compute_ifp_interactions`, `compute_ifp_fingerprints`, `compute_ifp_tanimoto`, `compute_ifp_tanimoto_ensembles`) now:
    - catch `MoleExcept`,  
    - append an API-specific trace (e.g: `"IFPAPI::compute_ifp_interactions"`),  
    - and rethrow as `std::runtime_error` with a message of the form: `"IChem::IFP error <code> - <details>"`
  - This preserves the IChem error codes and messages while making the failures visible as standard exceptions to C++ callers and Python users


## [IChem_5.3.7] - 2025-12-03

### Added

- IFP numeric threshold overrides (in `ICTools/ifp_module.cpp`):
  - Distances (maximum):
    - `-D_WHb`  : max weak H-bond distance
  - Distances (minimum):
    - `-d_Hb`, `-d_Hyd`, `-d_Io`, `-d_Me`, `-d_Ar`, `-d_Pic`, `-d_WHb`

- IFP “profiles” and 11 bit fingerprint layout:
  - New mandatory, mutually exclusive profile options:
    - `--all`   : activate all 11 bits (basic + pi-cation + metal + weak H-bonds)
    - `--basic` : only the basic 7 bits (hydrophobic, aromatic FF/EF, H-bond P/L, ionic P/L)
    - `--picat` : only the pi-cation bit
    - `--metal` : only the metal/acceptor bit
    - `--weakh` : only the weak H-bond bits
    - `--old`   : basic interactions, but using the legacy 7 bit layout
  - Internally, `parseIFPOptions()` computes an 11-bit mask:
    - bit 0 : hydrophobic  
    - bit 1 : aromatic face-to-face  
    - bit 2 : aromatic edge-to-face  
    - bit 3 : H-bond protein  
    - bit 4 : H-bond ligand  
    - bit 5 : ionic protein  
    - bit 6 : ionic ligand  
    - bit 7 : Pi-cation  
    - bit 8 : metal  
    - bit 9 : weak H-bond protein  
    - bit 10: weak H-bond ligand  
  - A dedicated flag bit (`FLAG_OLD_LAYOUT = 1u << 31`) is used to request the legacy 7 bit (basic interactions)

- Strict numeric parsing helper for IFP thresholds:
  - New function `parseIFPNumeric(const std::string& value, const std::string& optName)`:
    - Enforces at most **3 digits after the decimal point**
    - Requires at least one digit before the decimal point
    - Rejects inputs such as `"3."`, `".5"`, `"3.12345"`, `"abc"`, `"+"`, `"-"`, or garbage values
  - All distance and angle options in `parseIFPOptions()` now go through `parseIFPNumeric()`, and invalid values throw an exception

### Changed

- IFP help and documentation (`ICTools/IFP.cpp`):
  - `IChemSwitch::helpIFP()` has been fully rewritten to match the new IFP interface:
    - Documents all three modes:
      - `IChem [options] IFP protein ligand`
      - `IChem [options] IFP protein ligand ligand_ref`
      - `IChem [options] IFP protein1 ligand1 protein2 ligand2`
    - States that **all options must appear before the keyword `IFP`**
    - Documents that **distance thresholds accept at most 3 decimals**, matching `parseIFPNumeric()`
    - Describes the 11 bit vs legacy 7 bit formats and their relation to `--old`
    - Lists the new profile options (`--all`, `--basic`, `--picat`, `--metal`, `--weakh`, `--old`) and their effects
    - Lists default values for all distance and angle overrides, grouped by:
      - maximum distances (`-D_*`),
      - minimum distances (`-d_*`),
      - angle / tolerance options (`-a_*`, `-at_*`).
    - Adds concrete usage examples for 2-, 3- and 4argument modes with thresholds and profiles combined

- IFP options parsing (`ICTools/ifp_module.cpp`):
  - `parseIFPOptions()` now:
    - Requires **exactly one** of `--all`, `--basic`, `--weakh`, `--picat`, `--metal`, or `--old`
      - If none is given, it throws `MoleExcept(9020101, "IChem::IFP", "You must specify one of ...")` 
      - If more than one profile is specified, it throws a “mutually exclusive” error.
    - Populates `IFPOptions::bitMask` according to the chosen profile (basic/all/weakH/Pi-cation/metal/old) using the 11 bit layout and `FLAG_OLD_LAYOUT` for legacy output
    - Validates every min/max distance pair via a `checkInterval()` helper:
      - If both `-d_*` and `-D_*` are provided and `min > max`, an error is raised:
        - `"For H-bond (-d_Hb / -D_Hb) minimal distance (...) is greater than maximal distance (...)"`
      - This is applied for H-bond, hydrophobic, ionic, metal, aromatic, Pi-cation, and weak H-bond distances
  - Unknown IFP options are no longer silently ignored:
    - Any option key not matched by the explicit `if/else if` chain now triggers:
      - `MoleExcept(9020101, "IChem::IFP", "Unknown IFP option: ... Allowed options include: --all, --basic, --weakh, --picat, --metal, --old, --solvent, --cofactor, --newH, -name, -D_*, -d_*, -a_*, -at_*")`

- IChem front-end CLI parsing (`ICTools/switch.cpp`):
  - Both `IChemSwitch` constructors (`(int argc, char** argv)` and `(int argc, const std::vector<std::string>& argv)`) now treat **unknown tokens before the tool name** as hard errors:
    - After checking:
      - long options (`--...`),
      - short options (`-...` with value),
      - and known tool names (`IFP`, `grim`, `volsite`, etc.),
    - any remaining token in the “options zone” (before the tool name is seen) triggers:
      ```cpp
      std::ostringstream oss;
      oss << "Unknown option or misplaced token before tool name: '" << tmpStr << "'";
      throw MoleExcept(9010106, "IChem::CONSTRUCTOR", oss.str());
      ```
  - Once a valid tool name is encountered, `opts` is set to `false` and all following tokens are treated strictly as input parameters (`Input_Values`) for that tool

### Fixed

- CLI robustness and error reporting:
  - Typographical errors where a user forgets the leading dash on an option are now correctly reported instead of being silently misinterpreted. For example:
    - `./IChem --weakh d_WHb 2.4 IFP protein.mol2 ligand.mol2`
    - `d_WHb` (without `-`) is no longer consumed as a value for the previous option, it is rejected with `MoleExcept(9010106, "IChem::CONSTRUCTOR", "Unknown option or misplaced token before tool name: 'd_WHb'")`
  - Unknown IFP options or misspelled option names (e.g. `-D_WHbb`, `-D_XXX`) now produce a clear `MoleExcept(9020101, "IChem::IFP", "Unknown IFP option: ...")` instead of silently doing nothing
  - Inconsistent min/max distance overrides (e.g: `-d_Hb 4.0 -D_Hb 3.0`) are now detected and rejected early, preventing nonsensical threshold configurations from reaching the interaction engine

---

## [IChem_5.3.6] - 2025-11-27

### Added

- Refactoring IFP module:
  - IFP module refactor in `ICTools/ifp_module.cpp` and `headers/ICTools/ifp_module.hpp`:
    - New entry point `IFPModule::runIFP(const std::vector<std::string>& inputValues, const OptionMap& optValues)` called from `IChemSwitch::IFP()`
    - New configuration structures:
      - `IFPOptions` global IFP configuration
      - `InteractionOverrides` (distance / angle overrides for interactions)
    - New per ligand container `IFPEntry` storing ligand name, `Fingerprint` and bitstring (`fpString`)
    - Internal helper functions that structure the IFP pipeline:
      - `parseIFPOptions()` : parses CLI options (`Opt_Values`) into an `IFPOptions` instance
      - `configureResidueRules()` : applies solvent / cofactor rules based on `IFPOptions`
      - `computeIFPForLigand()` : runs `Interactions::detectInteractions()` and `genIFP()` on a single ligand
      - `processLigandMode()` : handles the 2 argument mode (protein + ligand file, 1 or many ligands)
      - `processReferenceMode()` : handles the 3 argument mode (protein, docked ligands, reference ligands)
      - `processFourArgMode()` : handles the 4 argument mode (two protein ligand ensembles)
      - `computeIFPsFromFiles()` : utility to compute all IFPs for a pair (protein file, ligand file)

- Extended IFP CLI: 4 argument mode
  - New usage:
    - `IChem IFP protein1.mol2 ligand1.mol2 protein2.mol2 ligand2.mol2`
      - `(protein1, ligand1)` is treated as the **docked** set
      - `(protein2, ligand2)` is treated as the **reference** set
  - Both ligand files may contain **multiple molecules**; the code computes IFPs for all ligands on both sides and prints:
    - All DOCKED bitstrings (protein1/ligand1)
    - Then all REF bitstrings (protein2/ligand2)
    - Then all pairwise Tanimoto similarities `DOCKED  REF  score`
  - Fingerprint size mismatches are detected and reported via an error instead of silently comparing incompatible fingerprints

- Unit test infrastructure:
  - New top level directory `unit_tests/` with its own `CMakeLists.txt`
  - New test target `ifp_unit_tests` in `unit_tests/ICTools/ifp_test.cpp`:
    - Exposes `chooseIFPType_forTests(bool polarOnly, bool extended, bool metalOnly)`
    - Verifies the full truth table of combinations for `--polar`, `--extended`, `--metal`
  - Tests are integrated with CTest:
    - `add_test(NAME ICTools_ifp_unit COMMAND ifp_unit_tests)` in `unit_tests/CMakeLists.txt`

### Changed

- Language and toolchain:
  - Project migrated from **C++11** to **C++20**:
    - `set(CMAKE_CXX_STANDARD 20)` in the top-level `CMakeLists.txt`
    - Updated compiler / standard requirements in the build configuration
  - Added `STATIC_ANALYSIS` CMake option to toggle GCC `-fanalyzer` and `clang-tidy`

- Build structure:
  - Core sources are now built into a reusable static library target `ichem_core`
  - The main `IChem` executable links against `ichem_core` instead of compiling every source directly
  - Unit test binaries under `unit_tests/` also link against `ichem_core`, so tests use exactly the same core code as the production binary

- IFP command line and behaviour:
  - `IChemSwitch::helpIFP()` updated:
    - Documents the 4 argument mode: `IChem [options] IFP protein1 ligand1 protein2 ligand2`
    - Document `--bitstringOFF` option added
  - The choice of IFP layout (standard / polar / extended / extended polar / metal) is centralized in:
    - `chooseIFPType(bool polarOnly, bool extended, bool metalOnly)`
    - with the result stored once in `IFPOptions::layoutIndex`

- Output ordering of IFP bitstrings and similarity lines is now consistent:
  - 3 argument and 4 argument modes both print all **docked/query** ligands first, then all **reference** ligands
  - Similarity lines always follow the pattern:
    - `DOCKED_LIGAND_NAME REF_LIGAND_NAME Tanimoto`

### Fixed

- Miscellaneous bugs (from the previous `[Unreleased]` section, now part of this release):
  - The function `getAngl_Tol_AromEF()` returning `AngT_AromFF` instead of `AngT_AromEF`
  - The function `setAngl_Tol_AromEF()` instanciating `AngT_AromFF` instead of `AngT_AromEF`
  - `Bond::~Bond()` destructor, no throwing errors and redirect the logs into the error standard
  - `Atom::getResiduName()` returns invalid reference, fixed
  - Warning implicit conversion from char to unsigned corrected
  - Return default value added in function `Molecule::getalpha()`

---

## [IChem_5.3.5] - 2025-09-05

### Added

- Refactoring:
    - Interactions::detectInteractions() replaces the old monolithic function calcInteractions() 
    - Interactions::addInteractions(): helper function to centralize creation of InterPoint entries and to update InterResults counters (N, O, Zn, CA, CZ, NZ, OD1)
    - Interactions::processAromaticInteractions(): refactored aromatic face/edge detection logic into its own function
    - Interactions::processHydrophobicInteraction(): refactored hydrophobic contact handling into its own function
    - Interactions::checkAromaticHydrophobicInteractions(): separate function that handles hydrophobic interactions between aromatic rings
    - A set of specialized helpers functions called from detectInteractions: 
        - checkMetalNitrogenSulfonamideCase(): detects metal interactions with a sulfonamide nitrogen bound to sulfur
        - checkMetalInteractions(): identifies metal ligand interactions based on the distance
        - checkHydrogenBondLigandAcceptor(): finds hydrogen bonds where the ligand acts as acceptor and protein as donor
        - checkWeakHydrogenBondLigandAcceptor(): detects weak hydrogen bonds with ligand as acceptor and protein as weak donor
        - checkWeakHydrogenBondLigandWeakAcceptor(): identifies weak hydrogen bonds when the ligand is a weak acceptor and protein is weak donor or just donor
        - checkHydrogenBondLigandDonor(): finds hydrogen bonds where the ligand acts as donor and protein as acceptor
        - checkWeakHydrogenBondLigandDonorProteinWeakAcceptor(): detects weak hydrogen bonds where the ligand is donor and protein is weak acceptor
        - checkWeakHydrogenBondLigandWeakDonorProteinAcceptor(): identifies weak hydrogen bonds with ligand as weak donor and protein as weak acceptor or just acceptor
        - checkIonicProteinInteractions(): detects ionic interactions between anionic ligand atoms and cationic protein atoms
        - checkIonicLigandInteractions(): detects ionic interactions between cationic ligand atoms and anionic protein atoms
        - checkPiCationInteraction(): identifies pi-cation interactions between ligand atoms and aromatic protein cycles
    - These helper functions break the previous long function (calcInteractions()) into focused and testable units

    - Spatial search / algorithmic data structures:
        - NeighborSearch KD-tree style index used to build a point cloud of protein atoms and perform fast neighborhood queries
        - The KD-tree can handle multiple ligand atoms in a single call returning a list of nearby protein atoms for each ligand atom efficiently and returning contact structs
        - Use of NeighborSearch::Contact (with ligand_idx, protein_idx, distance_squared) to efficiently iterate contacts
    - Minor data-structure additions:
        - resbest usage extended now used with both ligand and protein atom pointers in hydlist entries to store best hydrophobic candidate per residue
            - In the original struct with only the protein atom, we only track which protein atom was closest and its distance. But when we need to add the interaction we also need to know which ligand atom was involved. Without atmL we lose the information. it’s essential for being able to reconstruct the ligand-protein pair when flushing hydrophobic interactions
        - addInteraction increments NInter and appends to interResult.listInters using emplace_back for efficiency

- Feature IFP calculating the similarity of two IFPs (4 arguments)
- We display all the apolar interactions of type C.ar atoms between cycles
- Query optimized in neighborsearch, replace std::pair with a struct
- Nanoflann well integrated with all the interactions  

### Changed

- Refactoring:
    - Major refactor: monolithic calcInteractions() reworked into a modular pipeline:
    - heavy nested loops over boxes/adjacent boxes replaced by building a KD-tree of protein points and performing nearest-neighbour queries for all ligand atoms (big performance and clarity improvement)
    - grid adjacency based scanning (grid.getAdjacency() per ligand atom) removed in favor of NeighborSearch queries
    - Many responsibilities split into focused functions (see Added), this improves readability testability and future maintenance

    - Performance and  complexity:

        - Spatial complexity reduced by using KD-tree queries and performing a single query for all ligand atoms at once instead of iterating many boxes/atoms per ligand atom
        - Sorting by ligand atom groups contacts, allowing hydrophobic contacts to be finalized per atom before processing the next one
        - addInteraction centralizes InterPoint creation and result counters reducing duplication and chances for inconsistent updates

    - Behavioural / algorithmic changes:

        - Hydrophobic detection:
        
            - Old: used grid-adjacency and grid.getAdjacentAtoms then computed local neighbor density by iterating atoms in boxes
            - New: for a candidate protein atom atomP the hydrophobic density check uses neighborSearch.query around atomP and computes nbhyd/nbatm directly from the KD results
            - Hydrophobic candidates are accumulated per protein residue in hydlist and flushed per ligand atom, keeping the "best" protein atom per residue (smallest distance)

        - Aromatic interactions:
            - Old: iterated ligand cycles, got adjacency using grid.getAdjacency of the ligand cycle center; scanned protein atoms to find DuAr centers and then scanned full cycles comparing per atom
            - New: for each ligand aromatic cycle the KD-tree is queried around the ring center (neighborSearch.query({q}, searchRadius)), candidate protein ring centers are collected and made unique then perform per ring pair checks
            - Uses Cycle::calcVector() and getNormVector similarly but the candidate selection is KD-tree based
        
        - Pi-cation detection:
            -Old: pi-cation checks were done inside the big box loop and inside the aromatic pair loops. the new code isolates these checks into checkPiCationInteraction() and also uses KD-tree hits to find protein cation centers near ligand cycle centers
        
        - Metal / special cases:
            - Metal interactions are moved to checkMetalInteractions()
            - The special N-linked to sulfonamide is moved to checkMetalNitrogenSulfonamideCase()
        
        - Partial charges / PLP:
            - All the PLP logic is completely removed from detectInteractions()
        
        - Iteration and ordering:
            - Old: used grid boxes and nested iteration over boxlist and their firstAtom() loops, rotating molecules into the grid as necessary. 
            - New: builds proteinPoints and ligandPoints vectors and processes pairs returned by KD-tree. This changes processing order, hydrophobic flush per ligand atom uses sorted contact list keyed by ligand index

    - API changes:
        - Signature changed: calcInteractions(Molecule& ligand, InterResults& interResult, bool wMerge, bool oldh, bool mono_prop, bool out_lig, bool stdoutt) to detectInteractions(Molecule& ligand, InterResults& interResult, bool wMerge, bool oldh)
        - Removed parameters: mono_prop, out_lig, stdoutt
        - Internal global/static thresholds (Interactions::Dist_H, Dist_Hyd, dist_H etc) have been migrated to a parameter object. All these thresholds are now isolated and organised inside a struct.
        - Interactions::setStdRules() is removed as it is not necessary anymore

    - Code quality modernizations:
        - Use of C++-style containers (std::vector, std::array) and modern APIs:
            - emplace_back used to construct InterPoint
            - std::sort and std::unique used for deduplication of cycle lists (replacing SortUniqueVector)
            - std::max with initializer list used to compute max_allowed_dist
            - Batch processing (vectorized queries) and lambda helpers (eg push or flushHydList)

    - Robustness and correctness:

        - Multiple small defensive checks added:
            - skipping same residue hydrophobic entries
                - Same residue hydrophobic skip is applied earlier and centrally: instead of checking only at the final add the new code puts the guard into the flushHydList() helper that’s called for every ligand atoms batch. That guarantees that hydrophobic interactions within the same residue should not be added to the output list
            - Deduplication of protein cycles before evaluation to avoid redundant checks
                - Now the code removes duplicate cycles after collecting them from the KD-tree search by sorting and removing duplicates, we make sure each ring is only counted once

- Remove the best hydrophobic interaction in aromatic interaction: we display them all now.
- Function name calcInteractions() into detectInteractions()
- nanoflann well integrated to processAromaticInteractions()
- Refactoring processAromaticInteractions()

### Removed

- Refactoring:
    - Old monolithic implementation calcInteractions() with nested grid.getAdjacency() loops and box scanning removed and replaced by detectInteractions() with neighborsearch algorithm and helpers
    - The out_lig/stdoutt logging logic has been removed
    - The old setStdRules() initialization routine and the static variables such as Interactions::Dist_H, Interactions::Dist_Hyd, Interactions::Angl_H has been replaced by a params style configuration.
    - All PLP logic in the ligand loop are removed
    - grid.getAdjacentAtoms() for hydrophobic density calculations are removed in favour of NeighborSearch

- the if block flags for pication/aromatic interactions in calcInteractionsppi() is unecessary
     + (We need to add the change for everything we added as functions and how they are named)
- CalcInteractionPpi() removed from interaction.cpp
- The function mergeSpeInts() removed as it is used within calcInteractionsppi() function

---

## [IChem_5.3.4] - 2025-06-02

### Added

- Repository ci-containers for different OS (ubuntu 22.04 / ubi8.8 / debian 12)
- gitlab-ci.yml, pipeline added 
- add nanoflann header into the project
- refactoring calcInteractions: Isolating ionic interactions into its own function 
- Display ligand aromatic cycle atoms after detecting an aromatic interaction
- weakAcceptor and weakDonor properties added in physprop.cpp
- functional tests for grim module 
- functional tests for ints module
- functional tests for IFP
- AtomProps functional tests
- Add data for AtomProps functional tests
- AtomProps feature (atom_properties.cpp) added, included in switch.h and switch.cpp
- Functional tests for sims module
- Adding checking block for the files (PROD/TEST) 
- gitignore added

### Fixed

-  Repetitive aromatic interaction removed 
-  Use IChem indexation to solve the homodimer bug, map data structure do not allow repetitive index 
-  in mergeInteractions() bug invalid memory access pointers
- uninitialized value in physprop.cpp  

### Changed

- Separate metal nitrogen sulfonamide case into its own function
- IChem menu: AtomProps menu description changed
- Refactoring processHydrophobicInteraction() function
- Dist_WHBond value (max dist for weak hydrogen) to 3.5 from 2.8
- Refactoring: remove static variables from interaction.h
- Refactoring: encapsulate the distances into a struct
- Refactoring: move resbest struct into interaction.h
- Change parameters for calcInteractions() - update in all files using it (IFP-Grim-Ints)
- minimum distance of ionic and hydrogen bond is set to 2.3 from 2.5
- props.setWeakAcceptor(true) changed to props.setWeakDonor(true) in atom.cpp for aromatic
- Sending the warnings to stderr: to prevent the pollution of warning messages while parsing mol2 files
- Change menu ints for aromatic and Pi-cation interaction length set to 5.0
- Dist_Arom and Dist_PiCation set to 5.0 from 4.0


### Removed

- ppi related files deleted (detectPPI.cpp, ppi.h), removed from CMakeLists.txt and from modifications in switch.h and switch.cpp 