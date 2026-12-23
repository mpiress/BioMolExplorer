# Application layer usage

> Source synchronization: 2026-11-13. See [current source reference](current_reference.md) for exact registered parameters, defaults, compatibility and unsupported behaviors. This describes the checkout, not an installation or global release acceptance.


[Documentation](../README.md) · English · [Português](../backend_usage.md)

For the ready-to-use interface with authentication and projects, see the
[Flet workspace guide](frontend.md). This document covers the CLI and the Python
services used by the interface.

Before running the CLI or starting the interface, follow the [installation and configuration guide](installation.md): download the [GitHub repository](https://github.com/mpiress/BioMolExplorer) and install **UCSF Chimera 1.17 and DOCK6 6.11** on the computer running calculations. Configure their executables on `PATH`. Stages requiring these tools will fail without them.

Create or activate the Conda environment and install the project from the downloaded source code root:

```bash
conda env create -f requirements.yml
conda activate BioMolExplorer
python -m pip install -e '.[ui]'
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
```

Scientific dependencies are managed by the Conda files. The Python package
provides the application layer, scientific modules and resources; installing
the package alone does not install Chimera 1.17 or DOCK6 6.11.
Open Babel and Vina are declared in the Conda environment. Update an existing
environment as needed and check those executables too.

## CLI

```bash
biomolexplorer retrieve_compounds \
  --parameters examples/retrieve_compounds.json \
  --output ./datasets
```

The equivalent command is `PYTHONPATH=src python -m biomolexplorer ...`. The CLI runs the
operation to completion and returns JSON containing the artifacts. Without
installing the package, run `PYTHONPATH=src python -m biomolexplorer ...` from the
project root. Scripts in `workflow/` remain available and locate `src` relative
to their own files. `/datasets` retains its meaning as a workspace-relative
directory; `/tmp/study`, for example, is a normal absolute path.

ChEMBL filters are stored in `src/biomolexplorer/resources/crawlers`.
You can also supply a `chembl_filters` dictionary in the parameters, with
`target`, `bioactivity`, `molecules` and `similars` keys. Each supplied key replaces
the filter set for that stage; omitted stages use their defaults. This supports
configuring UI runs without changing global files.

## Jobs for Flet

```python
from pathlib import Path
from biomolexplorer.config import AppConfig
from biomolexplorer.jobs import JobManager

config = AppConfig(
    workspace=Path('/tmp/my-study'),
    max_jobs=1,
    cpu_workers=2,
    max_queued_jobs=100,
    job_timeout=None,
)
manager = JobManager(config)
job = manager.submit('retrieve_compounds', {
    'search_term': 'CHEMBL220',
    'include_pubchem': True,
    'pubchem_threshold': 75,
    'pubchem_max_records': 1000,
})
# This call returns without waiting for scientific retrieval to finish.
status = manager.get(job['id'])
# manager.cancel(job['id'])
# When shutting down the application: manager.close()
```

Use one long-lived `JobManager` instance per workspace. A `with` block closes
the manager on exit and cancels pending jobs; do not create a new manager for
every UI click.

`examples/flet_controller.py` provides a controller independent of widgets.
Its methods use `asyncio.to_thread` for management calls, and `updates` yields
snapshots for updating controls in the UI loop:

```python
job = await controller.submit('admet', {
    'base_input_path': '/tmp/my-study/datasets/compounds/CHEMBL220',
    'input_file': 'compounds.csv',
})
async for snapshot in controller.updates(job['id']):
    # Update Flet controls here; snapshots are serializable dictionaries.
    print(snapshot['status'], snapshot['error'])
```

Terminal states are `succeeded`, `failed`, `cancelled` and `interrupted`.
`result.artifacts` provides file paths; `log_path` points to the worker log.
Execution states are available, but stage progress percentages are not yet
provided. The interface must handle validation/submission errors and the `failed`
state of an already accepted job.

If the interface uses another Python environment, configure
`AppConfig(worker_python=Path('/path/conda/envs/BioMolExplorer/bin/python'), ...)`.
Scientific processes use that interpreter. Workers do not require Flet
dependencies. The controller does not build a visual interface.

## Available operations

See `biomolexplorer.operations.OPERATIONS` for the complete parameters.

| Operation | Main inputs | Outputs |
| --- | --- | --- |
| `retrieve_compounds` | `search_term`, PubChem options and ChEMBL filters | Source-specific data and `compounds/<target>/compounds.csv` |
| `retrieve_pubchem` | Manual SMILES/CID/name or compounds, threshold and maximum | Similar-compound table and per-reference report |
| `expand_similar_compounds` | `search_term`, `base_input_path` containing `ChEMBL/molecules` and `ChEMBL/similars` | New compounds, relationships and consolidated dataset |
| `retrieve_structures` | Text/IDs/UniProt/ligands or attribute filters; optional `target` | PDB files, `pdb_codes.csv`, retrieval report |
| `retrieve_zinc` | `base_input_path`, tranche-list `filename` | `compounds.csv`, individual MOL2 files and report |
| `admet` | `base_input_path`, optional `input_file` | Assessment CSVs, subsets and plot |
| `fingerprints` | `base_input_path`, algorithms, `chunk_size` | Fingerprint CSVs |
| `similarity` | Fingerprint `base_input_path`, metric, threshold and `approximate` | Edge CSVs in the `Similarity` subdirectory |
| `graphs` | `similarity_path`; optional compound `base_input_path`; MCS options | Independent graph/MCC models, fragments and CSVs |
| `prepare_structures` | Raw or prepared PDB receptor, compounds, `target`, PDB records and role options | Receptors, centers, `pdb_codes.csv` and candidates in selected formats |
| `redocking` | PDB directory, `target`, preparation parameters | Working copies, Vina or DOCK6 6.11 results and RMSD |
| `docking_vina` | Prepared complexes, selected compounds, `mol_filename` | PDBQT files and Vina results |
| `docking_dock6` | Prepared complexes, compounds, `base_vina_path`, `pdb_code`, DOCK6 installation | Conformations, scores and footprints |
| `dynamics_dock6` | `base_input_path`, `base_selected_mols`, pair selection and DOCK6 6.11 | Amber Score, energy terms, protocol, structures and available endpoint analysis |
| `consensus` | Directory containing `Vina` and `Dock6`, or separate `base_vina_path`, `base_dock6_path` and `base_gnina_path` inputs, `target` | Consensus CSV and plot |
| `pose_validation` | Prepared receptors, Vina/DOCK6/consensus poses and physical tolerances | `pose_validation.csv`, `pose_validation.json`, approved poses and the receptors used |

Enums accept names or values, such as `TanimotoSimilarity`/`Tanimoto` and
`Morgan`/`morgan`. PDB filter lists also use serializable strings.
The Vina `pdb_code` parameter follows the existing function: a list of
`[PDB_CODE, LIGAND, RESNUM, CHAIN]` records; DOCK6 receives one record with those
four fields. Redocking requires explicitly selected `pdb_codes`: a list of
`[PDB_CODE, LIGAND, RESNUM, CHAIN]`, with optional resolution as its fifth value,
 supplemented by `pdb_codes.csv` metadata. `preparation_options` defines common receptor/ligand preparation and takes precedence. For compatibility, `preparation_pairs` stores options
under `PDB|LIGAND|RESNUM|CHAIN` keys; receptor and ligand use the same chain.
Legacy `verbose` arguments are ignored; verbosity stays at zero.
See [redocking configuration](redocking_configuration.md).

Each job receives a new output directory. Chain jobs by passing their artifacts
to the next operation. `graphs` accepts only ready similarity CSVs or directories
through `similarity_path`. Each file produces an independent analysis.
`base_input_path` supplies an optional companion compound CSV or directory.
Edge files use `source,target,value`, with weights between 0 and 1, and need no
metric-based filename prefix. Compound tables with
`molecule_chembl_id,canonical_smiles` preserve isolated nodes and enable structures
and common-fragment search. Without them, only graph topology is available.

Metric, fingerprint and threshold belong to `similarity`. `graphs` does not
recalculate or filter weights. `mcs_timeout` defaults to 0 (no time limit),
`mcs_ring_matches_ring_only` to true and `mcs_complete_rings_only` to false.
See the [workspace guide](frontend.md) for selection, interaction and downloads.

Advanced callers may pass `graph_inputs`: dictionaries with `kind: "similarity"`,
`file`, `compound_files` (an empty list when structures are absent), and optional
`label`, `metric` and `fingerprint` provenance metadata. These fields describe
inputs rather than configure computation. `fingerprints` entries are rejected.
Workspace paths must belong to the project. Compound SMILES are resolved through
upstream stages, and each analysis remains separate under `plots/`, `Molecules/`,
`data/maxcomp/` and `centroids/`. MCS queries remain internal SMARTS; the model and interface also provide
fragment SMILES extracted from the reference molecule and search status.

## Redocking example

The example requires an existing `/tmp/study/PDB/Estruturas/4M0E.pdb` containing residue 1YL / 604 in chain A. Adapt paths and the pair to your collection; this call does not retrieve the PDB.

Choose `redocking_engine="vina"` (default) or `redocking_engine="dock6"`. DOCK6 uses `dock6_app_path` for its 6.11 installation, `conformer_search_type`, `density`, `radius`, `distance`, `max_orientations`, `num_scored_conformers` and `dock6_seed`. Prepared inputs require receptor `.dockprep.mol2` and `.noH.pdb`, ligand `.lig.mol2` and centers. Vina uses PDBQT. The legacy example below remains valid; new clients can replace `preparation_pairs` with one `preparation_options={"receptor": {...}, "ligand": {...}, "cofactors": []}`.

```python
from biomolexplorer.operations import execute_operation

parameters = {
    "base_input_path": "/tmp/study/PDB",
    "target": "Estruturas",
    "pdb_codes": [["4M0E", "1YL", 604, "A", 2.0]],
    "prepare_complex": True,
    "pH": 7.4,
    "sizeof_box": [24, 24, 24],
    "exhaustiveness": 20,
    "num_modes": 10,
    "charge_type": "gas",
    "preparation_pairs": {
        "4M0E|1YL|604|A": {
            "cofactors": [],
            "receptor": {
                "remove_solvent": True,
                "remove_hydrogens": True,
                "add_hydrogens": True,
                "minimize": True,
                "charge_type": "gas",
            },
            "ligand": {
                "remove_solvent": True,
                "remove_hydrogens": True,
                "add_hydrogens": True,
                "minimize": True,
                "charge_type": "gas",
            },
        },
    },
}
result = execute_operation("redocking", parameters, "/tmp/study/redocking-output")
```

When pair options are omitted, solvent removal, existing hydrogen removal, hydrogen addition and minimization default to `True`; receptor charges use `gas`, while omitted ligand charges inherit stage-wide `charge_type`. No cofactor is selected by default. With `prepare_complex=False`, retain receptors `<PDB>_<CHAIN>.dockprep.pdbqt`, reference ligands `<PDB>_<LIGAND>_<RESNUM><CHAIN>.lig.pdbqt` and three finite coordinates per complex in `Prepared/centers.csv`.

`execute_operation` prepares a copy in `structures/<target>/`, preserving the original input. Metadata with `RMSD` is saved in `structures/<target>/pdb_codes.csv`, prepared files in `structures/<target>/Prepared/`, and poses in `<target>/` within the output directory. `result.artifacts` lists exportable files. Direct calls to `wrappers.redocking.perform_redocking` do not provide the application layer's isolation. The CLI accepts the same dictionary through `--parameters`, without the interface's inspection dialogs.

## Tests

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

Run tests in the scientific environment. See the [architecture review](architecture.md)
for corrected behavior, verification and current limitations.

## Portable projects and multiple inputs

`WorkspaceStore.create_project(..., directory="/new/folder")` selects the project
file directory. `project_dir(id)` resolves both existing projects and selected
folders. `export_project(token,id)` and `import_project(token,archive,directory)`
transfer configuration, results and versions with integrity verification; accounts
and sessions are excluded. `history(token,id)` lists changes, while
`rollback(token,id,event_id)` restores the state preceding an event, requiring
ownership and no active execution.

Bindings accept a single reference or `{"sources":[...references...]}`. Each
reference uses `stage` or `asset`, with an optional `selector`. Selected CSVs are
normalized into working copies. `input_processing="individual"` separates files;
`input_processing="merge"` combines selected inputs. `provided_results` contains `kind`
and `asset_ids` to bypass calculation with validated results; completed ADMET
requires identifiers, SMILES, TPSA and WLOGP. See [projects and versions](projects.md).


## Selection, resume and interface language

`PipelineService.submit(token, project_id, reuse_results=True)` reuses compatible results. The interface checks `existing_results` and asks for the user's decision; `reuse_results=False` forces recalculation. Stages needing data pause as `awaiting_input`; `resume(token, run_id, configuration)` confirms explicit references and mode. Completed results persist across restarts. The CLI runs one operation and does not offer workspace popups.

`biomolexplorer-ui --language en` (default) starts in English; `--language pt` starts in Portuguese. Login allows session-specific switching. `ui/localization.py` applies catalogs in `resources/i18n/` only to presentation, preserving parameters, identifiers and editable data. See the [manual](user_manual.md) and [validation](pipeline_validation.md) guides.

## Flexible retrieval parameters

See the [retrieval guide](retrieval.md) for all ChEMBL `search_mode` values, direct compound search examples, optional PDB collection names, limits, filters and report files. Existing operation names and downstream CSV contracts remain available.

See [Logs and diagnostics](logging.md) for the common format, execution context, failure codes, job summary and `PYTHONPATH=src python -m biomolexplorer.log_report` command.


## Interoperable docking contract

**Docking with Vina** and **Docking with DOCK6** accept compounds from any block publishing molecules: ChEMBL, PubChem, ZINC, ADMET, fingerprints, graphs, consensus or user imports. Select a table at the compound input and connect the prepared receptor separately. Graphs, ADMET and the other engine are optional.

Reuse conformations by connecting **Vina → DOCK6** or **DOCK6 → Vina** at the compound input and selecting `docking_results.csv` or a specific pose. Identity and SMILES are retained; conversion uses the selected conformation instead of generating one from SMILES. Without an input pose, preparation generates a 3D conformer. DOCK6 uses the receptor site center to select spheres and position newly generated ligands; its optional Vina pose input remains available for refining corresponding candidates.

Review Vina box, pH and search effort and DOCK6 charges, surface, distance, radius, flexible/rigid search and footprint. Both require prepared receptors, metadata and centers; DOCK6 also needs receptor MOL2 and hydrogen-free PDB. Results show compound ID, receptor, score, SMILES, **3D** of the calculated pose and **Remove**. This viewer opens the structure produced by docking.

**Docking consensus** gathers selected results from each connected engine — Vina, DOCK6 and GNINA, two of them or all three — including multiple batches and branches. It computes only the pairs by compound ID and receptor that satisfy the pairing policy, choosing each source's best score for repeated poses. Matching identifiers with different structures are rejected. With no intersection, the block is skipped and says why, naming the sources it read, in the order they were declared, and the rule it applied — all the sources, or at least two of them. The published two-engine campaign keeps the sentence it always got, because that sentence is recorded inside results that already exist.

The consensus table uses `target-balanced-ecr-v1`: one row per compound, with one relevance column per connected source and their mean consensus, each source weighing 1/S; larger is better. Each source/target uses mean tie ranks and `exp(-q/0.1)`, under the direction the source itself declares. Across targets, geometric aggregation and observed coverage penalize missing evaluations. The three relevance columns display three decimal places while CSVs preserve precision. Z-score/min-max and clipping positive energies to zero are not part of the active model; `repulsion_weight` remains a compatibility argument with no effect. A singleton has relevance 1; a constant distribution with more than one compound has `q=0.5`. For multiple targets, each engine's 3D button and the footprint first open a searchable target selector; a single target opens directly. Removal remains audited and published summaries remain authoritative. See [consensus model](docking_consensus.md).

Native outputs use `docking_results.csv`: `molecule_chembl_id,canonical_smiles,receptor_id,engine,score,conformer_file`. Pose paths are relative to the table. Import the conformation files too. For direct backend calls, `base_selected_mols` is the table directory and `mol_filename` its name without `.csv`; DOCK6 `base_vina_path` is optional. Consensus accepts directories through `base_vina_path`, `base_dock6_path` and `base_gnina_path`, exports each source's pose into `poses/` and returns `skipped_reason` for an empty intersection. GNINA's table carries `ranking_metric` and `ranking_direction`, and that column is where the consensus reads that source's direction.


`prepare_structures` accepts `preparation_options` containing `receptor`, `ligand` and `cofactors`. Each role accepts boolean `remove_solvent`, `remove_hydrogens`, `add_hydrogens`, `minimize` and a `charge_type` of `gas` or `am1`. The wrapper applies these settings to explicit records or records inferred from `pdb_codes.csv`. pH remains shared across roles. Legacy calls without this parameter retain previous preparation behavior; the UI uses role settings and migrates earlier configurations while retaining custom templates.


`prepare_structures` also accepts `base_selected_mols`, `mol_filename` (default `compounds`), `receptor_prepared` and `docking_engines` (`vina`, `dock6` or `both`). The pipeline detects prepared redocking receptors automatically. Prepared receptors are copied with companion files and binding centers without repeated preparation; raw PDBs use the redocking preparation procedure. External candidates are prepared under `Target/Compounds/compounds.csv`, preserving identifiers and SMILES with `prepared_pdbqt` and/or `prepared_mol2` columns. Vina and DOCK6 reuse these files without further minimization. The manifest records available formats; an engine cannot use an output that excludes its format. The CSV and all referenced files must travel together. Legacy calls without `base_selected_mols` still prepare structures only.

Use a separate block for each receptor mode: do not combine raw PDBs and prepared receptors in the same block. pH remains available for candidate preparation when reusing a receptor. Before preparing compounds, the block checks binding centers (three finite coordinates) and receptor files required by the selected output. Vina requires `.dockprep.pdbqt`; DOCK6 additionally requires `.dockprep.mol2` and `.noH.pdb`. PDBQT remains the receptor selection file for either engine. Missing files stop the process with the required filename, without repeating receptor preparation.

## Per-file imports and ZINC tranches

`import_results` accepts `asset_types`, a mapping `{asset_id: type}` covering exactly the selected `asset_ids`. A block can combine compound CSVs, structures and ZINC lists, publishing their respective types. Without `asset_types`, legacy `kind` still applies to every file. The pipeline revalidates files and bundles before execution; prepared receptors still require metadata. Removing a file from the form table changes the block's selection only.

`download_workers` configures parallel downloads in `retrieve_zinc` and `wrappers.crawlers.load_zinc`: integer from 1 to 16, default 4; 1 runs sequentially. Each task owns its HTTP session. Prefetch is bounded by the thread count; molecular normalization follows list order. The setting is validated before downloads and the report records the effective `download_workers`, limited to the number of links.

`retrieve_zinc` calls `wrappers.crawlers.load_zinc`. `base_input_path` identifies the list folder and `filename` its name (default `zinc_urls.txt`); the interface resolves both from selected files. The output has the stable name `compounds.csv` regardless of the list name. Individual MOL2 files reside in `Conformers/`, with authorized paths in the manifest. `conformer_origin=library` identifies conformations still requiring binding-site placement; the preparation block preserves this origin as `prepared_origin`.

```python
from biomolexplorer.operations import execute_operation

execute_operation('retrieve_zinc', {
    'base_input_path': '/path/to/lists',
    'filename': 'zinc-download.uri',
}, '/path/to/output')
```

See [2D and 3D tranches](retrieval.md#zinc-2d-and-3d-tranches) for formats and artifact organization.

## Specific compounds and preconfigured docking inputs

Input references under `base_selected_mols` in `docking_vina` and `docking_dock6` accept optional `compound_id` alongside `stage`/`asset` and `selector`. Without this key, every compound in the file participates. Filtering occurs per reference before deduplication and preserves conformations and prepared files. A missing code stops the stage with a validation message. The selection is part of configuration, caching and materialized input provenance.

```json
{"stage": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa", "selector": "compounds.csv", "compound_id": "CHEMBL1"}
```

`requires_curation` skips repeat input confirmation when the required files are configured and every reference identifies files (`asset` or an explicit `selector`). Stage references with `selector=auto` still require selection. Configuration is revalidated before execution. Incompatible connections use the same standard message in the canvas and `validate_pipeline`.

## Execution duration

Scientific calculations and pipeline stages have no automatic duration limit. Chimera, Open Babel, Vina, DOCK6 and other commands wait for completion or failure. User cancellation stops the process group, including child commands. `job_timeout=None` is the default; a positive limit only applies when explicitly supplied by an API caller. `run_command` also accepts an explicit timeout for specific use cases but no longer reads `BIOMOL_COMMAND_TIMEOUT`. For MCS, 0 allows the search to complete; positive values are an optional budget configured in the block. Previously saved blocks may retain this budget. HTTP communication timeouts remain per request and do not limit total stage duration.

## ADMET configuration and provenance

Research parameters are `admet_profile`, `admet_mode`, `prediction_backend`, `bbb_target`, `hia_target`, `rule_set`, `max_rule_violations`, `alert_catalogs`, `alert_policy` and `property_limits`. Omitting the profile retains `legacy`; declare it for a new analysis. Example selection parameters, combined with operation inputs:

```json
{
  "admet_profile": "custom",
  "admet_mode": "filter",
  "prediction_backend": "rdkit",
  "bbb_target": "BBB-",
  "hia_target": "HIA+",
  "rule_set": "oral",
  "max_rule_violations": 1,
  "alert_policy": "annotate",
  "alert_catalogs": ["PAINS", "BRENK"],
  "property_limits": {"ESOL_logS": [-4, null], "QED": [0.3, null]}
}
```

Ranges are inclusive and combine with AND; `null` leaves one side open. These thresholds are research choices. `ML_` keys require backend `admet_ai` and must correspond to available outputs. Missing values fail required criteria. `_admet_report.json` records settings, versions, methods and counts; evaluated/selected/rejected tables preserve reasons. See the [ADMET guide](admet_research.md) and [predictor installation](installation.md#optional-admet-ai-predictor).

## Batch docking and excluded-compound reports

Completed runs with documented preparation exclusions can be reused without repeating docking, preserving their original counters and reasons. See the [docking cache criteria](../docking_cache.md).

Prepared receptors are validated and reused. Vina's Python API reuses maps per receptor/box/configuration within a batch; unsupported templates or a missing API use the logged CLI fallback. DOCK6 shares surface, spheres and grids per receptor/site, validates MOL2 and runs minimization/docking/footprint per compound. Individual failures exclude the candidate; global failures stop the stage. See [Vina reuse](user_manual.md#reusing-receptors-in-vina) and [DOCK6 validation](user_manual.md#dock6-validation-and-exclusions).

`preparation_failures.csv` remains the report filename for later DOCK6 failures too. Columns: `compound_identifier`, `submitted_smiles`, `input_file`, `input_row`, `preparation_step`, `preparation_context`, `reason`. Step/context fields identify the concrete operation, including docking/footprint. Operation details include `preparation_failures`, counts and the report path when available. Record exclusions when interpreting how many compounds produced usable results.

## Persistent and incremental results

Published results belong to durable SQLite runs. Each completed batch records its
configuration, selected input hashes, output manifest, scientific implementation
and worker runtime. Completed batches survive later failures, cancellation and
restart. Active, incomplete, removed, modified or incompatible batches are not
reused. New runs reference valid existing results rather than copying them.

Only selected inputs determine validity; unrelated datasets and presentation labels
do not invalidate independent experiments. Merge operations and whole-dataset
metrics are recalculated when their actual input set changes, without substituting
scientifically incompatible individual results.

Project caches live in `.biomolexplorer/cache`. Docking and redocking share prepared
receptors when PDB content, chain, receptor settings, cofactors, pH, templates and
tools match. Complex extraction remains local to preserve each ligand's original
atom inventory. Fingerprints are also reused by molecular identity, algorithm,
options and RDKit version in a compressed, checksummed SQLite store. Disabling reuse
bypasses computational caches.

`ResultFiles.remove_project_results(token, pid)` removes generated results and
computational caches while preserving every setting. `clear_project_results` also
restores scientific defaults and clears selections and custom templates, keeping
block topology. Both retain original library files and history and reject active
runs. The UI obtains explicit confirmation before invoking either operation.

`WorkspaceStore.result_removal_plan` compares normalized scientific requests and
persisted content hashes, listing affected files and blocks. The backend rejects
destructive changes until confirmation. After confirmation, call
`save_pipeline(..., prune_results=True, confirmation=proposal['confirmation'])`.
Confirmation is bound to the previewed state and rechecked under the SQLite lock;
concurrent changes require another confirmation. Cancel does not save the draft.
A work queue and file-consumer indexes propagate invalidation through the DAG
without repeated full descendant scans. Independent batches and shared files
survive; affected aggregate operations are invalidated. Files, metadata and audit
roll back if the transaction fails.

No manual synchronization action exists: saving, `submit` and `resume` verify
equivalence. Confirmed curation is also persisted in the project so run-time choices
are not mistaken for later edits. Normalized requests and file-content checksums
use bounded caches; checksums are recomputed when inode, size, mtime or ctime change.
Fingerprint units are independent per input and algorithm. Joint preparation keeps
both formats in the same native conformation. Partial redocking indexes retain valid pairs and shared receptors
without resurrecting removed pairs. Earlier combined fingerprint jobs can supply
verified components without launching those jobs again.

Legacy results remain readable. An unverifiable scientific version or provenance
may require recomputation, without deleting the historical artifact. Unknown legacy
producer versions are not relabeled as the current processing version.

Version-1 caches can migrate for builds and scientific runtimes explicitly audited
in `resources/legacy_cache_compatibility.json`. Migration verifies original requests
and artifact hashes and preserves provenance. Earlier batches and pairs can be
reused even when new inputs are added. Compatibility is not assumed for unknown
versions or for unverified legacy ADMET-AI model weights.

Result deletion uses a durable file-move journal coordinated with the SQLite
transaction. On workspace startup, interruption before commit restores files;
interruption after commit finishes cleanup. Conflicting recovery preserves files
and logs the problem without overwriting existing data.

## Exact active parameter reference

Inventory extracted from the current registry without executing calculations. Required means required by the API; the UI may supply the value. Optional does not mean valid for every combination: validators check types, domains and dependencies. The CLI exposes 18 scientific operations; `import_results` is the 19th block type, managed by the workspace rather than the CLI. Names below are API keys, not translated UI labels.

### API dynamics_dock6

`wrappers.dynamics.perform_dynamics_dock6`

| Required | Optional |
| --- | --- |
| `base_input_path`, `base_selected_mols` | `dock6_app_path`, `md_inputs`, `md_seed_path`, `selected_pairs`, `excluded_pairs`, `amber_score_type`, `amber_score_movable_region`, `amber_score_minimization_rmsgrad`, `amber_score_before_md_minimization_cycles`, `amber_score_md_steps`, `amber_score_after_md_minimization_cycles`, `amber_score_gb_model`, `amber_score_nonbonded_cutoff`, `amber_score_temperature`, `amber_score_movable_distance_cutoff`, `amber_score_receptor_movable_atom_expr`, `amber_score_complex_movable_atom_expr`, `amber_score_abort_on_unprepped_ligand`, `use_existing_ligand_charges`, `residue_parameter_policy`, `md_cache_epoch` |

### API retrieve_pubchem

`biomolexplorer.pubchem_retrieval.retrieve_pubchem`

| Required | Optional |
| --- | --- |
| — | `target`, `reference_source`, `reference_type`, `reference`, `selection_mode`, `compound_id`, `threshold`, `max_records`, `base_input_path`, `input_file` |

### API retrieve_compounds

`wrappers.crawlers.retrieve_compounds`

| Required | Optional |
| --- | --- |
| `search_term` | `include_pubchem`, `pubchem_threshold`, `pubchem_max_records`, `chembl_filters`, `search_mode`, `max_targets`, `max_records`, `expand_chembl`, `similarity_threshold` |

### API expand_similar_compounds

`wrappers.crawlers.expand_similar_compounds`

| Required | Optional |
| --- | --- |
| `search_term` | `threshold`, `max_records`, `base_input_path`, `input_file` |

### API retrieve_structures

`wrappers.crawlers.load_pdb`

| Required | Optional |
| --- | --- |
| — | `target`, `pdb_query`, `pdb_ids`, `uniprot_ids`, `ligand_ids`, `max_records`, `pdb_ec`, `organism`, `PolymerEntityTypeID`, `ExperimentalMethodID`, `max_resolution`, `must_have_ligand`, `ligand_selection`, `excluded_pdb_ids` |

### API retrieve_zinc

`wrappers.crawlers.load_zinc`

| Required | Optional |
| --- | --- |
| `base_input_path` | `filename`, `verbose`, `download_workers` |

### API prepare_structures

`wrappers.redocking.prepare_structures`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target` | `pdb_codes`, `pH`, `charge_type`, `preparation_options`, `base_selected_mols`, `mol_filename`, `receptor_prepared`, `docking_engines` |

### API admet

`wrappers.admet.ADMETWrapper`

| Required | Optional |
| --- | --- |
| `base_input_path` | `input_file`, `verbose`, `admet_profile`, `admet_mode`, `prediction_backend`, `bbb_target`, `hia_target`, `rule_set`, `max_rule_violations`, `alert_policy`, `alert_catalogs`, `property_limits`, `dataset_origin` |

### API fingerprints

`wrappers.molecular_analyzer.generate_fingerprints`

| Required | Optional |
| --- | --- |
| `base_input_path` | `morgan_n_bits`, `radius`, `files`, `morgan`, `maccs`, `pharmacophore`, `chunk_size` |

### API similarity

`wrappers.molecular_analyzer.compute_similarity`

| Required | Optional |
| --- | --- |
| `base_input_path` | `metric`, `fingerprint`, `filename`, `threshold`, `approximate` |

### API graphs

`wrappers.molecular_analyzer.analyze_graphs`

| Required | Optional |
| --- | --- |
| — | `similarity_path`, `base_input_path`, `mcs_timeout`, `mcs_ring_matches_ring_only`, `mcs_complete_rings_only`, `graph_inputs` |

### API redocking

`wrappers.redocking.perform_redocking`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target` | `pdb_codes`, `pH`, `sizeof_box`, `exhaustiveness`, `num_modes`, `prepare_complex`, `charge_type`, `preparation_pairs`, `preparation_options`, `redocking_engine`, `dock6_app_path`, `density`, `radius`, `distance`, `conformer_search_type`, `max_orientations`, `num_scored_conformers`, `dock6_seed`, `dock6_mode` |

### API docking_vina

`wrappers.docking.perform_docking_vina`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target`, `base_selected_mols`, `mol_filename` | `pdb_code`, `pH`, `sizeof_box`, `exhaustiveness`, `num_modes`, `preparation_options`, `receptor_prepared` |

### API docking_dock6

`wrappers.docking.perform_docking_dock6`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target`, `base_selected_mols`, `dock6_app_path`, `charge_type`, `mol_filename` | `pdb_code`, `base_vina_path`, `density`, `radius`, `distance`, `conformer_search_type`, `plot_max_residues`, `pH`, `preparation_options`, `receptor_prepared`, `dock6_mode` |

### API docking_gnina

`wrappers.gnina_docking.perform_docking_gnina`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target`, `base_selected_mols`, `mol_filename` | `pdb_code`, `pH`, `sizeof_box`, `exhaustiveness`, `num_modes`, `preparation_options`, `receptor_prepared`, `gnina_path`, `ranking_metric`, `cnn_scoring`, `cnn_model`, `scoring`, `use_gpu`, `gpu_device`, `cpu_count`, `seed`, `timeout` |

This block searches: it generates its own conformations inside the declared box, with the centre the preparation wrote and the same prepared ligand Vina receives. `ranking_metric` chooses among `CNNaffinity`, `CNNscore` and `minimizedAffinity`, and the published table records the metric and its direction, so the generalized consensus reads it as one more source. `use_gpu` and `gpu_device` are optional in both directions. `seed` alone promises no repetition: `repeatable` is true only with a seed, one thread and no GPU. Installation, modes and kinds of evidence are in [docking engines](docking_engines.md).

### API consensus

`wrappers.docking.generate_consensus`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target` | `repulsion_weight`, `base_vina_path`, `base_dock6_path`, `base_gnina_path`, `ranking_sources`, `pairing`, `pose_order` |

`base_gnina_path` accepts both GNINA modes (docking and rescoring) and counts as a single source. `ranking_sources` is the general form, for named sources outside the three ports. `pairing` is `all` (every source must have seen the pair) or `any-two` (at least two). `pose_order` declares which source speaks for the row; absent, it is `('dock6', 'vina')` and the rest follow in declaration order. A `Vina` or `Dock6` folder beside the campaign is still searched when there is a campaign root; GNINA's is not — only the port connects that engine.

### API gnina_rescoring

`wrappers.gnina.rescore_poses`

| Required | Optional |
| --- | --- |
| `base_input_path` | `target`, `base_selected_mols`, `pose_inputs`, `selected_receptors`, `selected_ligands`, `excluded_pairs`, `gnina_path`, `ranking_metric`, `cnn_scoring`, `cnn_model`, `cpu_count`, `timeout` |

This block does not search: it rescores poses that already exist, without moving an atom. That is why there is no box, exhaustiveness, seed or GPU in this list. The score that produced the pose stays on the row, beside `CNNscore`, `CNNaffinity` and the empirical affinity, so the second reading never replaces the first. The input port accepts poses from Vina, DOCK6, the consensus and generic poses, and not GNINA's own. `target` is optional here, defaulting to `MeuAlvo`.

### API pose_validation

`wrappers.pose_validation.validate_poses`

| Required | Optional |
| --- | --- |
| `base_input_path`, `target` | `base_selected_mols`, `pose_inputs`, `selected_receptors`, `selected_ligands`, `excluded_pairs`, `strict_filter`, `vdw_clash_scale`, `delta_energy_limit`, `bond_tolerance`, `angle_tolerance`, `planarity_tolerance`, `minimization_steps` |

Criteria, per-pose measurements, report format and interpretation limits are in [pose validation](pose_validation.md).

## Native Amber Score: requirements, settings and outputs

`dynamics_dock6` requires a receptor structure and compatible three-dimensional ligand coordinates; a SMILES-only table is not a pose. Selection starts empty or restores saved choices. Use the separate receptor and ligand tables, review the pairs, and execute only the selected pairs. Downstream blocks receive receptor structures from redocking, not its crystal ligands.

Preflight requires an executable reporting **DOCK6 6.11**, `bin/`, `parameters/leap`, and the bundled `prepare_amber.pl`, `amberize_receptor`, `amberize_ligand`, `amberize_complex`, `tleap`, `teLeap`, `antechamber` and `parmchk`. These internal AMBER utilities are not a separately configured AmberTools environment. Missing requirements block the protocol; no alternative scoring function is substituted.

The exact settings are listed below. Defaults are extracted from the current `md_config.DEFAULTS`; they describe implementation, not a recommended universal research protocol.

| Setting | Implemented default |
| --- | --- |
| `amber_score_type` | `dock6` |
| `amber_score_movable_region` | `ligand` |
| `amber_score_minimization_rmsgrad` | `0.01` |
| `amber_score_before_md_minimization_cycles` | `100` |
| `amber_score_md_steps` | `3000` |
| `amber_score_after_md_minimization_cycles` | `100` |
| `amber_score_gb_model` | `5` |
| `amber_score_nonbonded_cutoff` | `18.0` |
| `amber_score_temperature` | `300.0` |
| `amber_score_movable_distance_cutoff` | `10.0` |
| `amber_score_receptor_movable_atom_expr` | `::` |
| `amber_score_complex_movable_atom_expr` | `::` |
| `amber_score_abort_on_unprepped_ligand` | `True` |
| `use_existing_ligand_charges` | `False` |
| `residue_parameter_policy` | `auto_curated` |

Temperature is in K; nonbonded and movable-distance cutoffs are in Å. Cycle/step counts are nonnegative integers. The internal step is fixed at 0.001 ps, so the 3000-step default is a short refinement rather than a validated equilibrium trajectory. GB model choices are 1, 2 and 5. Movable-region choices are ligand, everything, nothing, distance and nab_atom_expression. NAB expressions are not cpptraj masks. `use_existing_ligand_charges=true` preserves MOL2 charges; otherwise the DOCK6 bundle performs its AM1-BCC preparation.

Outputs include score and complex/receptor/ligand contributions, protocol, structures and diagnostics. When compatible endpoint structures exist, analysis compares RMSD, radius of gyration and hydrogen atom counts. Hydrogen counts are not hydrogen-bond counts. No trajectory-based RMSF or temporal occupancy is offered; energy-only mode may lack a final structure. The interface does not expose an explicit solvent box, pressure or conventional equilibration. Unparameterized metals/cofactors, charge inconsistencies and typing problems require explicit resolution. Not every selected pair is necessarily technically viable.

## Native AMBER structural support

Native Amber Score includes target-independent sanitation, 32 ff03/PTM models, CCD-backed isolated-organic-component parameters and execution-local DOCK6 torsion compatibility when required. It preserves the original DOCK6 installation. The default `residue_parameter_policy` is `auto_curated`; `native_ff94` and `ff03_ffptm` are alternatives. Compiler/make/flex/zlib requirements and the noncommercial **CC BY-NC 4.0** license of bundled PTM data are separate from the MIT code license. Unknown covalent PTMs and unsupported metals require validated parameters. See [structural support](amber_score_structural_support.md) for supported states, caches, limits and reproduction.

## DOCK6 search versus pose evaluation

`dock6_mode` is independent of `conformer_search_type`. For candidate docking its default is `auto`: a target-bound input pose selects `guided`; otherwise it selects `denovo`. A generic library conformer alone is not evidence of a target-bound pose. `denovo` performs the configured conformational search; `guided` disables reorientation and locally minimizes the supplied pose; `score_only` disables both reorientation and ligand minimization; `restrained` applies coordinate-restraint minimization. These three pose-evaluation modes require structural coordinates. Redocking defaults to `redock`; the exposed alternatives are `score_only` and `restrained`. Mode-defining switches are enforced even for customized templates. Grid/site and molecule caches remain reusable when their signatures match. See `dock6_protocol.py`; do not equate grid scoring with the separate native Amber Score operation.

## Removing AMBER results and requesting a new calculation

File/stage removal is authorized, confirmed and audited, and is blocked while the project has an active execution. Deletion reads authoritative stage metadata on its own existing SQLite transaction rather than entering the result-projection writer through another connection. A failed mutation restores moved files and metadata; the splash closes before reporting the error and confirmation controls can be retried.

For `dynamics_dock6`, removing files or all stage results renews the internal `result_cache_epoch`. The pipeline supplies `md_cache_epoch` to completed-pair reuse so deleted final results are not silently restored from the shared scientific cache. This does not change scientific settings or discard compatible preparation/grid/kernel caches. Other blocks retain their cache identities. The value is not a visible scientific form option. Project-wide cleanup also renews MD generations. Removing a pair through the pair table is a separate exclusion action: it updates `excluded_pairs` and preserves historical files for audit; reselect/configure the pair if it should run again.
