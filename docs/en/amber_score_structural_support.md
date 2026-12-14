# Structural support for native DOCK6 6.11 Amber Score

This is target-independent preprocessing implemented in `structure_sanitation.py`, `md_residue_support.py`, `md_cofactor_support.py`, `md_torsion_support.py` and integrated by `md_engine.py`. The 2WSL target is a validation case, not a branch in production code.

## Scope and architecture

The support is independent of PDB identifier. Execution retains immutable input, sanitizes an execution copy, normalizes explicit variants, selects a coherent protein profile, parameterizes retained components, prepares native topology, validates topology and torsions, selects a compatible kernel, refines and publishes the verified pair. Existing public signatures remain compatible; `residue_parameter_policy` has a default.

Immutable inputs → execution-local sanitation → explicit residue variants → coherent protein profile → retained-component parameters → native topology preparation → topology/torsion validation → native or local-compatible executable → implicit-solvent refinement/analysis → verified per-pair cache.

Target PDB and a target-matched coordinate pose are required. Bare SMILES are insufficient. The protocol is native Amber Score, not conventional trajectory-producing molecular dynamics; no RMSF, equilibrium trajectory or universal pKa/tautomer prediction is supplied.

## Sanitation and biological roles

`HETATM` is not a deletion rule. Peptide geometry, LINK/CONECT records, recognized cofactors and explicit retention choices distinguish covalent residues from removable additives. Recognized unbound additives/water and isolated amino-acid HETATMs may be removed; covalently connected PTMs, recognized cofactors/metals and ambiguous components are retained for parameter diagnosis. In Redocking, this also runs immediately before Chimera because the complex PDB may not exist when scripts are generated. The selected reference ligand is excluded from the receptor copy; covalent reference ligands require an appropriate bonded protocol.

Alternate conformations are chosen consistently per residue by occupancy with deterministic ties. Shared blank-altLoc atoms remain. Nonfinite coordinates, unresolved duplicates, duplicate serials and unselected multiple models fail before engines. Standard-protein aliases OT1/O, OT2/OXT, HN/H and ILE CD/CD1 are recorded. Existing explicit HIS hydrogens, disulfide annotations and backbone gaps control variant/TER normalization without moving observed atoms or inventing loops.

Classic Chimera DockPrep does not reconstruct missing side chains in the current helper (`incompleteSideChains=False`) and mutation of modified residues is disabled. AMBER templates can complete supported missing side-chain atoms when the required backbone exists; this is a separate stage.

In 2WSL, CSS is a covalent modification of the protein chain. Retaining it was correct: the failure came from the missing parameter model and the incompatible torsions. Removing it as a contaminant, or replacing it with CYS, would lose a sulfur atom and change the chemistry.

## Parameter profiles

`residue_parameter_policy=auto_curated` retains native ff94 for standard targets. Supported internal PTMs switch the entire protein to ff03 plus published Forcefield_PTM parameters, avoiding a mixture of incompatible backbone-charge profiles. `native_ff94` retains the native protein profile; `ff03_ffptm` forces the uniform ff03 profile.

There are 32 bundled models: 0AF, 2MR, ALY, BTK, CGU, CSO, CSP, CSS, DA1, DA2, DAH, DHP, FCY, GCY, HTR, HY3, HYP, LYZ, M3L, MLY, MLZ, ORN, PCA, PRK, PTN, PTR, PYH, SEN, SEP, SPC, TON and TPO. They are specific chemical states. Each model defines its own atom graph/types and chemical charge state; CSS is neutral while SEP/TPO/PTR have charge −2. These are fixed published states, not pH predictions. Hashes, graph, charge, origin and license are verified. Two duplicate hydrogen-name errors in source data (DA1 and SEN) were renamed without changing charges, types or bonded parameters; the exact adaptations are in the manifest.

Post-preparation checks require complete model atoms, expected bonds/types/charges and preservation of observed heavy coordinates within 0.002 Å. Incompatible termini and special crosslinks are rejected. Additional validated ff03 profiles can be provided through `BIOMOL_AMBER_PTM_PROFILES`, with `manifest.json`, PREP/frcmod files, graphs, charges, hashes, source URL and license; built-in models cannot be overridden.

Isolated organic components without native templates can use CCD-backed RDKit chemistry plus Chimera-bundled `antechamber`/`parmchk2`, GAFF and AM1-BCC. Graph/element inventories, stereochemistry, explicit charge/protonation evidence, finite charges and unresolved frcmod terms are checked. Parameters and source metadata are cached. A detached small-molecule GAFF model is never substituted for an unknown covalently embedded PTM. MSE without a validated bonded profile, unsupported metals/spin states and special crosslinks still require appropriate parameters. Selenium is not silently replaced by sulfur.

## Dynamic parameterization of isolated components

Isolated organic components without native templates may be parameterized automatically from CCD graphs and RDKit with Chimera-bundled `antechamber` and `parmchk2`, GAFF and AM1-BCC. Local definitions are checked before a CCD query. The flow verifies atom names and elements, stereochemistry, explicit charge state, observed hydrogens, absence of radicals, inventory, exported atom order and coordinates, charge sum, and unresolved frcmod terms. Instances of the same component and state share a model during preparation. Without a reliable chemical definition it fails rather than inferring bonds from distance.

The cache key includes chemical definition, charge state, molecular identity, parameterization geometry and executables. Intact installed execution files are recovered before another tool call. The manifest records source, declared license, hashes, method, tools and cache key. There is no universal safe parameterization for arbitrary PTMs, metals or cofactors; unknown covalent PTMs, unsupported metal centers, spin states and unusual crosslinks require validated models.

## Local AMBER kernel

Topologies are inspected before execution. When the original kernel cannot represent their periodicities/phases, sources from the licensed DOCK6 6.11 installation are copied and compiled locally with the full expression `E = k * (1 + cos(n*phi - phase))` and forward-mode coordinate derivatives. Terms are not truncated or fitted. The original installation remains unchanged. Native pi rounding (3.141594, tolerance 1e-5 rad) retains the native fast path for standard topologies.

The gradient uses forward-mode automatic differentiation over the twelve coordinates of each torsion, and multiple terms are preserved: periodicities are not truncated, phases are not rounded and parameters are not refitted. The build runs in a temporary directory with `make -j1`; the executable is cached and copied to `.amber-support/dock6` at execution time. No DOCK6 source is redistributed by the project.

This requires licensed DOCK6 sources, C/C++ compilers, make, flex and zlib. Build results have content-addressed cache identities. `requirements.yml` declares the compiler dependencies; the Python package does not install DOCK6 or Chimera. Unsupported source layouts fail explicitly.

## Persistence and performance

Final results use verified per-pair cache, while receptor, ligand and complex preparations have separate checkpoints. Preparation identity is distinct from analysis or refinement settings that do not alter parameters: temperature changes may reuse topologies. Ligand preparation does not inherit an unnecessary receptor PTM profile. Old derived files are cleared from the execution copy before restore or preparation so a failure cannot be mistaken for a prior topology. Empty diagnostic logs legitimately produced by reuse are excluded from cache objects; empty scientific artifacts still fail. The pair index is published only after objects are validated and written. Historical outputs and original data are not rewritten. A new scientific policy can require recalculation without erasing previous artifacts.

## Traceability and licenses

`residue_support.json`, `protocol.json`, sanitation reports and parameter manifests retain the decisions and sources. Forcefield_PTM data have **CC BY-NC 4.0** terms distinct from the code MIT license. The terms also appear in the UI, `LICENSE` and `NOTICE.md`. Primary sources are [Khoury et al.](https://doi.org/10.1021/ct400556v), the [original supplement](https://acs.figshare.com/articles/journal_contribution/2344720), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) and the [Chemical Component Dictionary](https://www.wwpdb.org/data/ccd).

## Historical validation evidence — 13 November 2026

`scripts/validate_amber_support.py --dock6-root /path/to/dock6 --output /tmp/validation` reproduces library checks; `--pairs-json` also validates exported pairs and full reuse. The dated evidence is in `validation/amber_support_2026-11-13.json`; complete run artifacts remained in temporary directories without changing the user’s Alzheimer project. The molecular case paired 2WSL with its target-matched CHEMBL92663 consensus pose, using 100 pre-refinement cycles, 1,000 internal steps, 10,000 post-refinement cycles, 300 K and GB5. The repeat blocked `run_pair` to demonstrate cache recovery.

All 32 models were checked with native tripeptide topologies for atom inventory and charge. An isolated synthetic organic component was parameterized with GAFF/AM1-BCC and repeated without calling the tool. These checks do not mean all PTMs or cofactors were simulated. Integrity checks compared 185 existing input, result and cache files, including 4M0E and 2QMG, plus the original DOCK6 executable. Two old Redocking tests had failures reproducible with the earlier HEAD `caad/docking.py` and are not counted as global approval. UI configuration and localization tests ran; complete interactive desktop acceptance did not. A finite positive AMBER Score proves numerical execution, not favorable affinity.

### Final results in the installed package

| Check | Result |
| --- | --- |
| Focused suite | 108 passed in 103.76 s |
| PTM libraries | 32/32 topologies with validated inventory and charges |
| Torsion expression | 100 energies and 1,200 derivatives checked |
| 2WSL + CHEMBL92663 | One pair completed, zero failures; 23.89 s with reused preparation |
| Pair repetition | One cache result; 0.135 s; calculation blocked in test |
| AMBER Score | 2027.359375; positive value needs scientific review of pose |
| 2WSL profile | ff03 plus PTM model, CSS retained and checked |
| 1LGU standard | Native ff94; no adapted kernel required |
| Isolated organics | GAFF/AM1-BCC ran and repeated without tools |
| Historical artifacts | 185 files intact |
| Application install | 347 files checked against wheel without differences |
| Installed dependencies | `pip check` found no broken dependencies |

This dated installation check does not verify later checkout changes. An open application must be restarted to load changed modules. The original DOCK6 executable SHA-256 was `62ddcc919069b6d7af3872b6b06ad344a75ca1d6be2a34013df265579d92f4f2`; the local compatible executable was `57a4b0ea566d4712297301889d6b032eb35938529065ceee51c2e70262bd0322`. No manual edit of 2WSL or its pose was needed.

```bash
PYTHONPATH=src python scripts/validate_amber_support.py --dock6-root /path/to/dock6 --output /tmp/amber-library-validation
```

This invokes native tools and writes validation products under `--output`. Optional `--pairs-json` accepts an exported nonempty `md_inputs` array and validates full execution plus completed-pair cache reuse. The example installation path must be replaced with the actual licensed installation.
