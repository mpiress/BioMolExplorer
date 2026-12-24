# Architecture and technical review

> Source synchronization: 2026-11-13. See [current source reference](current_reference.md) for exact registered parameters, defaults, compatibility and unsupported behaviors. This describes the checkout, not an installation or global release acceptance.


[Documentation](../README.md) · English · [Português](../architecture.md)

The application has a dedicated Python layer and a Flet workspace, with explicit
operations, serializable results and scientific execution outside the interface.
The review covered Python modules, wrappers, workflow scripts, templates,
environment configuration and documentation. Scientific method validation and
external engine execution have a different scope from the architecture
verification described here.

> Historical problem/treatment sections and dated checks record earlier reviews, not approval of the current release. This documentation audit did not execute scientific algorithms. The current `pyproject.toml` declares console commands and the `ui` extra; scientific dependencies remain in `requirements.yml`. This audit did not repeat a clean installation or certify dependency resolution.

## Structure

```text
src/
  biomolexplorer/
    diagnostics.py    central logs, rotation and tracebacks
    config.py         workspace configuration and resource limits
    contracts.py      operation and result contracts
    operations.py     use-case registry and dispatch
    jobs.py           job supervision and SQLite history
    worker.py         scientific process entry point
    __main__.py       CLI using the same use cases
    paths.py          absolute paths and example compatibility
    storage.py        atomic writes and artifact I/O
    processes.py      engine execution with argv, without automatic timeouts
    rate_limit.py     local PubChem request coordination
    workspace.py      accounts, permissions, projects and files
    pipeline.py       dependencies, snapshots and pipeline execution
    stage_cache.py    output integrity and incremental stage reuse
    result_catalog.py compact read models derived from authoritative runs
    result_index.py   disposable SQLite indexes for large CSV tables
    data_access.py    queries by occurrence and by entity over the existing readers
    view_cache.py     disposable cache of derived visualizations
    provenance.py     provenance levels full/partial/none and the reuse gate
    integrity.py      read-only integrity assessment of catalog, files and stores
    recovery.py       rebuilds the derived catalog from the run JSON
    legacy_index.py   in-place, resumable indexing of earlier projects
    lifecycle.py      dry-run cleanup, protected set and retention
    history_compaction.py verified, streaming compaction of full snapshots
    calculation_cache.py verified scientific checkpoints
    checkpoint_ledger.py per-unit reuse decisions, with reason, CHR and ACR per module
    admet_descriptors.py per-molecule ADMET descriptors under the ADR-004 signature
    consensus_model.py compound-level target-balanced ECR
    structure_sanitation.py biological-role-aware execution-local cleanup
    md_residue_support.py coherent protein/PTM profiles and topology checks
    md_cofactor_support.py CCD-backed isolated-component parameters
    md_torsion_support.py cached execution-local DOCK6 compatibility build
    compound_tables.py paginated tables and authorized, audited curation
    graph_inputs.py   independent graph inputs and compound provenance
    flow.py           port types, connections and visual layout
    catalog.py        stage metadata and parameters
    templates.py      validation and per-stage template copies
    visualizations.py versioned graph/EGG artifacts and spatial hit testing
    ui/               Flet authentication, workspace and editor
      flow_canvas.py  draggable blocks, ports, zoom and editing history
      guided.py       typed forms and scientific configuration generation
      compound_table.py compound tables and 2D/3D/removal actions
      molecule_3d.py  native molecular conformer rendering
    resources/        JSON filters and engine templates
  crawlers/           data provider implementations
  caad/               scientific method implementations
    graph_results.py  exact comparisons, MCC fragments and degree exports
  kernel/             shared descriptors, filters and utilities
  wrappers/           adapters for existing scientific workflows
workflow/             executable examples and compatibility
examples/             JSON parameters and an asynchronous Flet controller
tests/                offline tests and local integration
docs/                 architecture, limitations and usage
```

Scientific modules remain at their familiar paths. This introduces the
application layer without requiring existing consumers to update every import
simultaneously. Configuration and templates moved to
`src/biomolexplorer/resources` and are included in the installable package.
The adapter resolves legacy internal resource paths.

```mermaid
flowchart LR
    UI[Flet workspace] --> Controller[Project and pipeline services]
    Controller --> Jobs[JobManager]
    Jobs --> State[(SQLite history)]
    Jobs --> Worker[Scientific process per job]
    CLI[CLI] --> Operations[Operation registry]
    Worker --> Operations
    Operations --> Wrappers[Scientific adapters]
    Wrappers --> Providers[ChEMBL / PubChem / PDB / ZINC]
    Wrappers --> Science[ADMET / fingerprints / graphs / docking]
    Science --> Files[Job artifacts]
    Providers --> Files
```

The CLI runs operations synchronously. The Flet workspace uses `WorkspaceStore`
and `PipelineService`, which supervises each stage with `JobManager`. The example
asynchronous controller also supports integrating individual operations. A
separate process isolates PyMOL, CPU pools, Matplotlib and external tools. The
interface can query status and cancel jobs without running those routines in
the UI loop. This follows Flet guidance on [asynchronous tasks](https://flet.dev/docs/cookbook/async-apps/)
and [multiprocessing](https://flet.dev/docs/cookbook/multiprocessing/).

## Findings and changes

| Area | Finding | Change |
| --- | --- | --- |
| Initialization | The ChEMBL client accessed the network during imports | The client loads when the crawler is instantiated, after configuration |
| Paths | Concatenating `cwd` and removing the first character broke absolute and relative paths | Centralized resolution; `/datasets` stays workspace-relative and other absolute paths are preserved |
| Configuration | Global filters required editing files for each run | Per-call `chembl_filters`; packaged files provide defaults |
| ChEMBL concurrency | Threads modified the same filter dictionary | Each query receives a copy; repeated references are not submitted again |
| CPU resources | Using all cores or `cpu_count()-2` could overuse resources or yield zero workers | Explicit `cpu_workers` and a fallback of at least one worker |
| Errors | Wrappers and libraries logged errors but returned as if execution had succeeded | Operational exceptions reach the job layer, producing `failed` and a log |
| Supervision | Initialization/scheduling failures and large histories could leave locks or pending jobs | Failed initialization releases locks, scheduling failures are recorded, and shutdown queries all active jobs |
| Numeric validation | `radius` meant different things in fingerprints and DOCK6 | Integer fingerprint radius; positive decimal DOCK6 radius; optional positive finite timeout |
| Libraries | `exit(1)` terminated the host application | Exceptions in reusable code |
| Logs | Imports created files/directories and warnings were globally hidden | Lazy file handlers, separate worker logs and removal of global warning suppression |
| Persistence | CSVs could be partially written | Atomic replacements and chunked outputs |
| Fingerprints | Entire CSVs and large batch results remained in memory | Configurable chunks; consolidated CSVs are recognized by columns |
| Similarity | `eval` executed CSV content | `ast.literal_eval` |
| Similarity | Score 1 was discarded and only the first identifier for a fingerprint was considered | Preserve relationships between distinct identifiers, including score 1; omit self-edges |
| Similarity | All edges accumulated in memory | Incremental chunked output; the fingerprint index still uses memory |
| Approximate methods | LSH candidate selection had no exhaustive-search option | All pairs are compared by default; `approximate=True` keeps LSH candidate selection, for Tanimoto only |
| ADMET | Legacy structural alerts were counted as exclusions but remained in output | Legacy exclusions are applied; new profiles annotate alerts by default and preserve selection reasons |
| Filters | Subclass initialization skipped the base class; fragment counting compared a tuple with an integer | Correct initialization, fragment counting and stable deduplication |
| PubChem | Duplicates across sources and references | CID exclusion before property retrieval, structural deduplication and separate provenance relationships |
| PubChem | Repeated/concurrent jobs duplicated queries or competed for temporary files | Persistent workspace-shared cache, atomic writes and coordinated request intervals |
| HTTP | ChEMBL allowed day-long timeouts and high concurrency; ZINC retries were unused | Lower ChEMBL limits; ZINC uses its configured session and propagates HTTP failures |
| External engines | Shell use, space-sensitive commands, artificial waits and unclosed descriptors | `argv`, no automatic timeouts, explicit showbox redirection and synchronization with descriptor closure |
| Chaining | Some stages required inputs and results in the same directory | Explicit inputs and outputs for expansion, ZINC, fingerprints, graphs and Vina → DOCK6 conformations |
| Redocking | The wrapper could delete files from its input directory | The application operation creates a working copy of structures |
| Docking preparation | The last complex's chain was reused for other complexes; the first run required an existing center CSV | Each record uses its own chain; initial center CSV creation |
| Distribution | No installable package and undeclared direct environment dependencies | `pyproject.toml`, CLI and explicit Conda environment dependencies |

ADMET, filter and score-1 relationship corrections change results that were
previously incorrect. Rerun those stages if earlier datasets need to reflect
the corrected behavior.

## Application contract

`OPERATIONS` registers names, adapters, required/optional parameters and enums.
`validate_operation` rejects unknown operations, unexpected parameters, target
names containing path separators and invalid limits before submission. Workers
convert enums from JSON names/values. Scientific dependencies are imported only
during dispatch.

`OperationResult` returns:

```json
{
  "operation": "admet",
  "artifacts": ["/workspace/.biomolexplorer/jobs/<id>/artifacts/input.csv"],
  "details": {"rows": 10}
}
```

Artifacts are local paths; RDKit objects and DataFrames do not cross process
boundaries. The `molecule_chembl_id` identifier field remains part of the CSV
contract for compatibility, including `PUBCHEM<CID>` values. A future schema
version may adopt `compound_id` with an explicit migration.

## Artifact flow and identity

Public names use `TG[TARGET]-SRC[SOURCE]-OP[OPERATION]-TYPE-ID[hash].ext`; physical working names described below remain an internal compatibility protocol. IDs and metadata, not filenames, determine identity. See [public names](projects.md#public-names-and-traceability).

Every registered output has a stable block/logical-path `artifact_id`, a per-run `occurrence_id`, SHA-256 manifest, producer, batch, context and the inputs actually consumed. A physical path locates bytes but is not their identity. Names describe scientific content (`docking_results.csv`, `pdb_codes.csv`, `dynamics_results.json`) inside directories already identified by run, block and, when needed, pair, avoiding long IDs in displayed filenames.

The pipeline favors one authoritative index plus required heavy artifacts over derived copies. Graphs write one full CSV with component columns and one `*.biomol-view.json`; components are navigated or exported on demand. Redocking and dynamics retain verified pair checkpoints, reusing receptor/preparation or results only when inputs, settings, tools and hashes match. Batches and stages reuse output only from completed runs. Legacy formats remain readable but are not regenerated when an equivalent indexed representation exists.

## Job lifecycle

```text
queued → running → succeeded
                 → failed
queued / running → cancelled
queued / running after an unexpected shutdown → interrupted
interrupted → (explicit user action) → a new run that adopts the validated outputs
```

An interrupted run stays interrupted: the default has not changed. By explicit
action, `PipelineService.continue_interrupted` starts a **new** run that adopts
only the stages whose published content still verifies by hash and recomputes
the rest, forcing the blocks it could not adopt so that whatever depends on them
is redone as well. The resume plan records, block by block, what was adopted and
why the rest was not
([ADR-005](adr/0005-dependency-invalidation.md)).

Each job has a UUID and its own files under
`<workspace>/.biomolexplorer/jobs/<uuid>/`:

- `request.json`: original operation parameters.
- `execution.log`: worker stdout and stderr.
- `logs/`: scientific library logs.
- `artifacts/`: results and working structures.
- `result.json`: serializable result or operation error.

History is stored in `.biomolexplorer/jobs.sqlite3`. Connections are short-lived
and closed per call. An operating system lock guarantees one supervisor per
workspace. `max_jobs`, `max_queued_jobs` and `cpu_workers` limit resource usage.
`job_timeout=None` does not limit duration; positive values are explicit and optional. `cancel` terminates the process group, including commands and
pools that remain in the same group. The manager must stay alive throughout
the session and close when the application shuts down.

Interrupted jobs do not resume automatically. A new submission runs the
operation again and reuses PubChem HTTP responses already in the cache.
ChEMBL data from an earlier job can feed `expand_similar_compounds` through
`base_input_path`.

## Execution state persistence

The authoritative `runs.stages` column holds the configuration, the state and a
descriptor of every produced file. SQLite rewrites a whole row for any column of
it, so a single progress update would cost rewriting every descriptor of the
run. Writes are separated by the kind of change:

| Change | Write |
| --- | --- |
| Results, block state, `log_path`, `job_id`, timestamps, error or pause | The authoritative run row, plus the read projection |
| Only the progress of the running block | The read revision and the projection's status overlay; the authoritative row is untouched |

The revision published in `result_read_versions` is still incremented by the
trigger when the authoritative column changes, and is announced directly by the
execution when only progress changed, so followers notice both cases. The
progress of the running block lives in the projection overlay; once it finishes,
the final state is written to the authoritative column.

Recording the execution in the project history — which walks and verifies every
project file — happens **after** the final state is committed, in its own
transaction. A failure there is diagnosed and never turns a finished execution
into a failed one. The workspace database uses WAL journalling, so readers of a
project do not wait for its execution to write; when the filesystem cannot
provide the required shared memory, the previous mode is kept.

The interface reads execution state through the proof projection (`review_run`,
`list_review_runs`) and loads file descriptors only when presenting results or
configuring a block, through `get_result_run` and `list_result_runs`.

## Limitations and evolution

In the workspace, `PipelineService` reuses completed stages by project and block
ID. The key includes resolved parameters, bindings, templates, scientific source
code and input content hashes; output hashes are verified before reuse. Canvas
positions and block titles do not change this key. Missing or changed outputs
require execution. Legacy results without cache metadata may be adopted; inputs
edited after completion prevent this migration. The interface asks whether to reuse;
**No, run again** bypasses the stage cache. Previous selections are restored for
compatible results, including after restart. Adoption across versions verifies
original provenance and reevaluates inputs/configurations; recalculating with a
different environment remains an explicit scientific decision.

Compound curation checks identity, permission, active runs and the CSV version
under a SQLite transaction. Replacement is atomic, with a private original copy
and a `compound_edits` audit record. Manifests of stages sharing that CSV are
updated: retrieval remains reusable while input hashes invalidate dependent
analyses. Table queries use streaming reads and pagination; the 3D representation
generates an RDKit conformer rendered on a local Flet canvas.

`data_access.QueryService` addresses tables by catalog occurrence or by
scientific entity, rather than by run, stage and file. It reads no CSV: it
translates the logical address to the reader the interface already uses for the
stage (`DockingResults`, `CompoundTables` or `ResultTables`) and adds column
projection, exact batch lookup and a cursor pinned to the content version, which
reports a change between pages instead of absorbing it. `locate` is the only
place that knows the physical address. CSV stays authoritative, and
`ResultIndex` stays restricted to tables of 512 KiB or more
([ADR-006](adr/0006-analytical-dataset-storage.md),
[ADR-007](adr/0007-unified-data-access.md)).

The results dashboards read through the same readers. The origin of each file
is named in a batch, once per listing; a freshly decoded run is projected
without a deep copy; the reuse verification of the results tab reads each file
once per opening. `QueryService` also serves graphs and molecular dynamics pairs
by occurrence. Derived images (ADMET EGG, graph report) live in
`view_cache.ViewCache`, under `.biomolexplorer/cache/views`, keyed by the
SHA-256 of the sources, the parameters, the renderer version and the run and
project revisions. A corrupted entry is rebuilt
([ADR-011](adr/0011-visualization-data-retrieval.md)).

This is a **local Linux backend**, suited to the existing scientific stack and
the desktop Flet interface or Flet served by a Python backend. SQLite, subprocesses
and local locks do not provide a distributed queue. For multiple servers, replace
the job layer with external workers and shared storage; operation contracts are
the boundary for that evolution. Static browser-only or mobile Flet cannot run
this native toolchain directly. A packaged application must configure
`worker_python` for an interpreter with the scientific environment installed.

Fingerprint generation and edge writing use chunks. The LSH index and NetworkX
graph remain in memory; dense graphs, exhaustive comparisons and large
visualizations still have high costs. Similarity compares all pairs by default.
LSH mode (`approximate=True`) approximates candidate selection and does not
guarantee retrieving all pairs above a threshold; it applies to Tanimoto only,
and every other metric always uses exact search. The cost of exact search grows
with the square of the number of compounds. No benchmarks
with millions of compounds have been performed.

Local BBB/HIA classes are heuristic. Optional ADMET-AI adds trained models with recorded outputs/versions; this implementation does not validate applicability to new series or turn results into experimental evidence.
Scores, protonation, receptor preparation, RMSD references and docking consensus
criteria require scientific validation with study data. The alternative
`caad/redocking.py` module remains available, but the active wrapper uses
`caad/docking.py`; consolidating them requires comparing their results.

There is no automatic installer: the former `install.sh` was removed on
2026-12-15 because it did not install the package, relied on local installers
and `sudo`, and reported success even after failures. The
[installation guide](installation.md) describes the Conda environment and the
external tools, and `biomolexplorer-check` verifies the environment, Chimera and
DOCK6 before execution. Scientific tools still need to be installed for docking
execution.

The CLI accepts trusted local paths, including absolute paths. The Flet workspace
applies project-level authorization and restricts inputs, artifacts and
configuration to their scope. Accounts, invitations, uploads and DAGs are
persisted in SQLite; `PipelineService` coordinates workers and keeps snapshots
per run. See the [interface guide](frontend.md) for installation, formats and
limitations. There is no public scientific HTTP API or container isolation.

## Verification

The suite covers network-free imports, contract validation, paths containing
spaces, CSV preservation, error propagation, ADMET exclusions, PubChem
deduplication and caching. It includes real ADMET worker integration, cancellation,
timeouts, persistent history and fingerprints → similarity → graphs chaining.
Center/chain preparation is also tested with simulated engines.
Authorization tests cover viewer/editor invitations, refusal, role changes,
revocation and result isolation. Viewer tests cover artifacts, PNG/EGG output,
compound metadata, empty and edgeless graphs, MCC ties, hover/click and overlapping
points. Local browser checks also cover invitations, editing, viewer access,
revocation and chart exploration.
Regression tests cover invitations changed before acceptance, closing private
dialogs after access loss, responses arriving after logout, and compound
rendering finishing out of order. Collaborator changes load when no local draft
exists, retaining revision checks.
ChEMBL/PubChem queries are mocked in retrieval tests; no full live retrieval or
external docking study was performed. Wheel construction and import outside the
project tree are also checked, including packaged filters and templates.

## Versions, portability and collaboration

`project_locations` maps projects to selected folders without changing the original
project table. `project_state.py` snapshots metadata, membership, assets, completed
runs, curation and file contents stored by SHA-256 in `.history/`. `project_history`
records the actor, action and time. Restoration prepares and verifies files before
replacement, retaining current files for recovery on failure. Versions are not
automatically purged; full-form snapshots of earlier releases can be compacted on
request, byte for byte ([ADR-009](adr/0009-project-migration-and-compatibility.md)).

`project_archive.py` exports states and files without credentials; version 2 stores
each distinct content once under `objects/`, and version 1 is still read. Import verifies
the manifest, hashes, expansion limits, paths and identifiers, rebases references
and adopts compatible completed results. Imported invitations require acceptance.
`project_merge.py` merges independent edits and reports conflicting fields. The UI
autosaves changes and checks shared updates every two seconds, preserving open forms.

`bindings.py` shares multiple references across the canvas, DAG and cache.
`input_validation.py` validates scientific formats and combines CSVs while preserving
originals. `provided_results` disables calculation dependencies and registers supplied
artifacts. Completed ADMET only generates a visualization of supplied descriptors.
Tests cover cross-workspace migration without invoking workers again, restoration
of files and permissions, identifier collisions, unsafe paths, input unions,
validation and collaboration conflicts. See [the project guide](projects.md).

## Independent graph experiments

In individual mode, each selected ready similarity file produces its own
experiment. Merge combines selected relationships and compounds into one analysis. Only similarity stages connect to the graph input;
validated external edge files and optional compound tables are also supported. `graph_inputs.py` follows the
producer chain to locate compound SMILES, including legacy fingerprints without
embedded metadata. Resolved paths are project-scoped. Execution and cache
resolution use the saved run configuration, so concurrent project edits do not
change a running analysis. Cache keys include source-file and inferred compound
content hashes, independently of source run paths.

`caad/graph_results.py` consumes validated ready relationships without
recalculating similarity. External edge tables without compound metadata still
produce topology; molecular structures and fragments are explicitly unavailable.
The application graph operation rejects fingerprints and calculation parameters.
Legacy scientific helpers remain available to standalone Python callers.
Duplicate undirected ready edges retain their maximum weight; ready datasets are
not recalculated. Full graphs include isolated nodes. Separate MCC layouts,
normalized degrees, source metadata and common-fragment search status travel
in versioned visualization models. The native explorer supports degree legends,
pan/zoom, alternate layouts and molecule popups. Its authorized services export
the selected MCC compound table and a figure with fragment and degree panels.

The chemical profile of each component (`component_profiles.py`) is derived on
demand from the saved artifact and kept in `view_cache.ViewCache`. It changes
neither artifacts nor the identity of `graphs`. An interrupted calculation is
not stored.
The Components tab (`ui/component_table.py`) reads that profile and links each
row to the network and to the structures.
The profile includes bridges, articulation points and scaffold diversity per
component, and `network_thresholds.py` recounts components at higher thresholds
from the edges already recorded — lower thresholds would need a new run.

Selecting a component is an input filter, not a new file: `selection_views.py`
reads `component_id` as a group filter over the `graph_component` column, and
`pipeline.py` prefers the full-graph table and materializes the selection as a
cached view before docking and ADMET.

Regression coverage includes individual and merge, arbitrary similarity filenames,
rejection of fingerprints as direct graph inputs, alias columns, identifier collisions across inputs,
MCS timeouts, lineage, access checks, cache invalidation and inline controls.
See the [frontend guide](frontend.md) for scientific interpretation and limits.


## Contract review and localization

`flow.input_types` shares redocking's variable contract across canvas, selector and form. `artifact_contracts.INTERNAL_PORTS` declares the ports that publish results without being an input to another block — today the redocking poses, whose RMSD control is not a dataset — and `flow` excludes them from the connectable types, leaving provenance and each artifact's role intact. Consensus synchronizes its Vina alias and merges all selections before intersecting receptor and compound identities. `docking_inputs.py` restricts DOCK6 to corresponding candidates and references. Materialization preserves prepared auxiliary files and filters centers/metadata by the same reference. Degenerate consensus scores receive finite normalization.

`ui/localization.py` uses a session-owned translator and packaged JSON catalogs. It translates controls and recognized messages during rendering/updates without changing editable values, selection keys or persisted data. `verbatim` protects user-provided content and scientific identifiers. Selection is available at login and the initial language through `--language`; no shared global user-language state exists. Scientific logs retain their original language.

[Pipeline validation](pipeline_validation.md) brings together the matrix, regressions and limits. The [user manual](user_manual.md) describes the complete workflow. Both have translations and navigation in generated HTML pages.

## Chimera dependency assessment

The [Chimera preparation guide](chimera_migration.md) describes active entry points, receptor and ligand options, exported formats and diagnostics. Chimera prepares structures; Vina and DOCK6 execute their respective protocols.

## DMS dependency assessment

The [DMS port report](dms_migration.md) describes the native Python rolling-probe SES implementation in `biomolexplorer.molecular_surface`. DOCK6 preparation calls it directly and retains the DMS file contract for sphgen. NumPy and SciPy replace the standalone DMS installation; 31 C-generated reference surfaces validate the port. Actual sphgen/docking execution is not covered by the retained fixtures.

## Flexible retrieval

`biomolexplorer.retrieval` centralizes search modes, identifier validation and safe collection names. PDB combines RCSB query builders with bounded POST pagination, retries, finite timeouts, concurrent parsed downloads and outcome reports. ChEMBL supports target evidence and direct molecule queries; guided fields follow the selected mode. See [retrieval](retrieval.md) for contracts and limits.


## Retrieval controls and ligand curation

`ui/color_palette.py` keeps color codes internal and displays visual swatches. Storage retains legacy tags for compatibility, but the interface does not expose or search them. `ui/folder_browser.py` uses the same desktop/web navigation, hides hidden folders and creates and selects subfolders under the current location.

`ui/pdb_results.py` adds per-structure actions to results and input selection. `ResultFiles.pdb_ligands` and `set_pdb_ligands` authorize the structure and metadata by run/stage, validate real residues, detect digest conflicts and save atomically with history and updated manifests. The pipeline still carries metadata automatically. `pdb_view.py` authorizes temporary capabilities for the bundled 3Dmol.js WebGL viewer. Desktop binds only to loopback; `ui/web_host.py` mounts private viewer routes before Flet on the same web origin.

`ui/activity_measures.py` paginates a public standard_type snapshot in a responsive grid while preserving scientific names and selections. The bundled catalog works without fresh network calls and accepts additional names. Organisms use editable suggestions; assays use six official codes described in both interface languages. No additional dependency was needed.


`project_folders.py` implements named destinations, confirmation bound to folder state and permanent removal. `create_project_in_parent` accepts the parent folder; `create_project(directory=...)` and imports retain exact-destination semantics for compatibility. Replacement/deletion check ownership, overlap, symbolic paths and active runs inside a SQLite transaction. The old folder moves to a hidden sibling, allowing restoration if creation fails before commit. Physical cleanup follows commit and uses a persistent record for retries after failure. The viewer converts Flet `ws://`/`wss://` addresses into `http://`/`https://` pages, retaining host and port.

## Redocking and language regressions

The review covers pandas structured records (which cannot be sliced like lists), configured selection without another prompt, missing pairs, invalid residues, missing tools, paths with spaces, cofactors and prepared centers. Preparation errors propagate their cause instead of returning an empty set.

Tests traverse forms for every operation in English, verify nested worker messages and preserve scientific values and custom names. Template labels, default stage names and selectors follow the session language. Messages originally written in English are translated for Portuguese sessions.

Automated integration tests replace external tools at the execution boundary. Following the October 6, 2026 log review, the real 4M0E / 1YL / 604 / A case was also executed using Chimera, Open Babel, Vina and PyMOL: with the original options, including receptor and ligand minimization, redocking completed with an RMSD of approximately 0.149 Å. A complementary run without minimization produced approximately 0.215 Å. Both runs used temporary copies of the input; these results verify this case's execution flow and do not establish scientific tolerances for other complexes.

## Redocking result inspection

`redocking_results.py` resolves simulations from completed stages using metadata and the manifest authorized by `ResultFiles`. Identity includes the metadata origin and pair, keeping imported collections independent even when their PDB identifiers match. The service groups the corresponding receptor, reference, poses and metadata; ZIP downloads preserve relative paths to prevent filename collisions. Each read revalidates project authorization.

`ui/redocking_results.py` presents the paginated RMSD table and per-simulation file dialog. Running or failed stages retain generic artifact inspection. `pdb_view.py` issues temporary access to the PDB/PDBQT/MOL2 viewer; project or session changes invalidate pending actions. Visualization opens in the browser and uses the same 3D component as retrieved PDBs.

See [Logs and diagnostics](logging.md) for the common format, execution context, failure codes, job summary and `PYTHONPATH=src python -m biomolexplorer.log_report` command.


`docking_data.py` preserves compound ID, SMILES and pose in both Vina ↔ DOCK6 directions. `result_tables` uses every batch summary while excluding redundant receptor tables. `DockingResults` and `DockingResultsTable` share pagination, authorized pose previews and audited row removal across both engines and consensus. DOCK6 sphere selection uses the prepared binding-site center, enabling independent candidates without a prior Vina conformation.


`prepare_structures` also accepts `base_selected_mols`, `mol_filename` (default `compounds`), `receptor_prepared` and `docking_engines` (`vina`, `dock6` or `both`; `vina` exports the PDBQT that both Vina and GNINA read, so `both` covers all three engines). The pipeline detects prepared redocking receptors automatically. Prepared receptors are copied with companion files and binding centers without repeated preparation; raw PDBs use the redocking preparation procedure. External candidates are prepared under `Target/Compounds/compounds.csv`, preserving identifiers and SMILES with `prepared_pdbqt` and/or `prepared_mol2` columns. Vina and DOCK6 reuse these files without further minimization. The manifest records available formats; an engine cannot use an output that excludes its format. The CSV and all referenced files must travel together. Legacy calls without `base_selected_mols` still prepare structures only.

Use a separate block for each receptor mode: do not combine raw PDBs and prepared receptors in the same block. pH remains available for candidate preparation when reusing a receptor. Before preparing compounds, the block checks binding centers (three finite coordinates) and receptor files required by the selected output. Vina requires `.dockprep.pdbqt`; DOCK6 additionally requires `.dockprep.mol2` and `.noH.pdb`. PDBQT remains the receptor selection file for either engine. Missing files stop the process with the required filename, without repeating receptor preparation.

## Typed imports and ZINC retrieval

`import_inputs.py` centralizes per-file types and bundle validation, falling back to `kind` for older blocks. `ui/import_files.py` supports upload and project-file selection in the type, filename and removal table. The interface validates content on upload or type changes; the pipeline revalidates groups and publishes the union of types in `asset_types`.

`zinc_retrieval.py` treats URI lists and download scripts as data without executing them. It extracts and validates links, retries downloads and checks redirects. A `ThreadPoolExecutor` performs up to `download_workers` simultaneous downloads (default 4, maximum 16), with a separate HTTP session per task and bounded prefetch. Molecular consolidation follows list order in the main thread, preventing concurrent writes to the table and conformer selection. Compressed downloads are streamed; MOL2 blocks become individual conformations. Identifiers and structures are consolidated in `compounds.csv`, while `retrieval_report.json` records provenance and hashes. Materialization carries referenced conformations with their table; preparation and engines distinguish library conformations from calculated poses.

## Block help, compound selection and docking confirmation

`ui/block_help.py` uses `flow.py` contracts to describe inputs and outputs in the library and canvas information popup. Validation rejection is an expected interface notice without a traceback; editing remains transactional and preserves undo history.

Docking compound references can include `compound_id`. `InputEditor` and `FileSelection` preserve the choice per file. `_materialize_docking_compounds` filters each reference, preserves conformations and prepared files, then deduplicates compounds. Input configuration is part of the materialization key, separating different selections from the same CSV. A missing identifier is rejected.

`requires_curation` retains later selection for automatic connections. Vina/DOCK6 docking with receptor and compounds already defined by explicit files runs without repeat confirmation. File, parameter and permission validation still occurs during resolution and execution.

## Molecular scenes and interactions: October 10, 2026 review

`docking_scene.py` selects poses and computes heavy-atom contacts in original
coordinates. `docking_interactions.py` recovers topology through RDKit and
classifies parallel/T-shaped π–π, hydrogen bonds with explicit H, hydrophobic
contacts and geometric van der Waals contacts. Each relation includes type,
color, residue, distance and 3D endpoints; the scene payload carries the palette.
Classification does not run the complete PLIP engine or calculate energy.

`docking-viewer.js` applies independent receptor/ligand styles and visibility of
H retained in the file. Dashed 3D shapes retain thickness and picking geometry;
hover callbacks display type, residue, chain and distance. Legend, filters and
list share the palette. Coincident relations receive a presentation offset only,
retaining chemical endpoints and distances. Redrawing, filtering and hiding
layers clear previous shapes and tooltips. `pdb-viewer.js` applies the same styles
and H filter to standalone structures.

`pdb_view.py` retains authorization and local assets versioned by content hash.
Insufficient topology disables classification while retaining distance contacts.
The [Molecular viewer guide](molecular_viewer.md) describes the workflow; the
[validation report](../validation/viewer_controls_2026-10-10.md) (Portuguese)
delimits geometric and WebGL coverage.

## ADMET, batch execution and result maintenance

`admet_config.py` validates profiles/ranges; `admet_predictors.py` resolves optional prediction and validates outputs; `admet_ai_runner.py` supports an isolated Python environment; `egg_plot.py` centralizes geometry/export. `ui/admet_settings.py` separates objectives, criteria and advanced options. See [methods and limits](admet_research.md).

`vina_session.py` retains affinity maps per configuration in the worker; receptor/box changes invalidate sessions. `dock6_validation.py` checks MOL2 inputs/outputs. `preparation_failures.py` maintains per-compound exclusions shared with the pipeline. DOCK6 uses site-shared grids and independent candidate subprocesses. Global errors still propagate. `stage_cache.py` includes preparation, interoperability and validation implementations in its signature to prevent incompatible reuse after code changes.

`ui/action_help.py` provides contextual help; `ui/run_presentation.py` presents run summaries. Artifact removal in `result_files.py` checks permissions/active runs, records history and invalidates references. See the [interface guide](frontend.md#navigation-canvas-and-completed-runs) and [execution evidence](pipeline_validation.md#vina-and-dock6-batch-validation).

## Incremental docking calculation index

`calculation_cache.py` complements whole-stage caching with SQLite in the configured cache directory, which may be shared between jobs/projects. Tables include `experiments(namespace,key,metadata)`,
`artifacts(namespace,experiment_key,role,sha256)` and `objects(sha256,size)`.
`subjects(namespace,experiment_key,role,identifier,input_sha256)` provides
indexed lookup by compound, receptor, reference identity or input hash.
Validated checkpoints are published transactionally under per-key locks.
Content-addressed objects are checked by SHA-256 before reuse. Reflinks, with
independent-copy fallback, keep editable outputs separate from cached objects.
Metadata retains project/run/job origin when available.

`structure_cache.py` separates receptor and reference-ligand preparation;
`redocking_cache.py` publishes completed pairs independently of the enclosing
run's final status. `vina_batch.py` keys calculations by receptor/ligand content,
effective options and Vina version/binary. `dock6_cache.py` separates shared
site/grids from compound calculations, including effective templates,
executables and parameter files. Large-file hashes are memoized by file
signature within a batch to avoid rereading grids for each compound.

The scheduler retains whole-stage/batch shortcuts and includes scientific tool
identity in reuse checks. Complete batches with exclusions fully explained by matching preparation/docking reports may be reused with their original accounting. Incomplete, unaccounted or changed inputs are retried through per-item reuse. The existing reuse
choice controls these worker checkpoints without adding interface options.

## Current execution and result contract

[DAG order, lazy selection, pause/cancellation, cleanup and incremental reuse](projects.md#execution-lazy-selection-and-result-preservation). [Public names and lineage](projects.md#public-names-and-traceability).

## Scientific artifacts and semantic references

New connections persist the producer block identifier, typed output port,
dynamic or pinned mode, and an optional entity selection. The executor follows
`reference → execution manifest → artifact occurrence → entity → storage`.
Filenames are confined to external-tool adapters and explicit legacy
compatibility. `artifact_contracts.py` is the shared definition of types,
cardinality and compatibility used by the canvas, validator and executor.

The SQLite registry stores manifests, immutable occurrences, hashes,
dependencies, provenance and entities. `artifact_catalog.py` separates an
artifact's four identities into queryable rows: content in `content_objects`,
identified by the SHA-256 of its bytes; the logical artifact in
`artifact_instances`, unchanged; the scientific entity in `artifact_entities`;
and the operation — one execution of one block — in `operations`, with its
inputs and outputs as edges. A run that reuses a cached result points at the
operation that produced it, so reuse is a reference and not a copy. Queries by
entity, content, producer, upstream and downstream answer from the indexes
alone, without walking directories. `catalog_schema.py` applies schema changes
in order, once, idempotently and non-destructively, recorded in
`schema_migrations`; the model is in
[ADR-001](adr/0001-artifact-identity-model.md) and
[ADR-002](adr/0002-catalog-technology.md).

`content_store.py` is the single implementation of content-addressed storage:
it publishes to a temporary file, verifies the digest of the written bytes,
marks the object read-only and only then renames.
`objects/<prefix>/<digest>` is the layout `calculation_cache` already used, and
it now delegates to the store without changing tables, readers or addresses.
`artifact_manager.py` is the boundary between the catalog and the bytes: it
adopts a published artifact — the published path and the object become two names
of one read-only inode, at no cost in bytes, and `storage_ref` stops being null
([ADR-013](adr/0013-published-result-management.md)) — resolves content with its
digest verified, hands
it to a job shared and read-only — a hard link, which costs no bytes where there
is no copy-on-write — or as an isolated writable copy for an engine that
rewrites its own input, and explains provenance from the operations.
`artifact_validation.py` applies each type's content contract, declared in
`artifact_contracts.CONTENT_CONTRACTS`: content that fails it is neither
published nor reused. Because a published result is one of its object's names,
deleting results sweeps the objects no row references any more: curating a
complex, pruning on save and Clear All free the bytes they removed.
`storage.copy_out` is the way out of the store: copying an object out returns a
file its owner can write. When nothing in the project's store holds the content
and the run's checkpoint cache does, adoption **borrows that inode** instead of
making a second copy of it: the published result, the cache's object and the
project's object become one inode with three names, and a donor that is absent,
unverifiable or on another device is simply ignored (#40). The bytes reach the store before any row references them,
so an interruption can leave inert bytes, never a dangling reference; the
decisions are in [ADR-003](adr/0003-content-addressable-storage.md) and
[ADR-008](adr/0008-transactional-publication.md). Publication automatically indexes
compounds, structures/chains, receptors, poses, communities and molecular
pairs. A selection such as `pdb:4M0E, chain:A` can be configured before
retrieval; after publication it is checked against the entity index and only
materialized at the scientific-tool boundary. Multiple-compound selections use
a deterministic `.input-cache` view without changing the source artifact.

Dynamic references follow a port in the current execution. Pinned references
include the execution and artifact identity and resolve through the historical
manifest, including occurrences shared by several consumers. Cache signatures
remain scientific: equivalent blocks may share work within an active run, but
a newly added block does not silently inherit another block ID's historical
result.

On startup, save and import, a legacy reference receives a port only when one
compatible choice exists. Incompatible or ambiguous cases remain unchanged for
review and are recorded in `artifact_migration_issues`. Backfill is idempotent
and never silently moves, renames or reassociates scientific files.

The run JSON is the authority on what a run did; the catalog is derived from it
and can be rebuilt (`recovery.rebuild_catalog`). Each published result has a
provenance level (`full`, `partial`, `none`) derived from what its run recorded;
the planner never adopts a `none` result automatically, but it stays visible and
can be chosen explicitly ([ADR-012](adr/0012-metadata-authority-and-provenance.md)).
`legacy_index.index_project` indexes a project of an earlier release in place and
stores observed digests apart from published ones. `store_adoption` brings results
already on disk under management through the same two calls as the cleanup: the dry
run only reads and returns the digest of its list, the application refuses a stale
digest, adopts in committed batches and writes the audit; a result whose bytes
diverge from the recorded identity is refused and left as it is.
`integrity.assess` reports
faults without repairing them, and `lifecycle` reclaims derived data and leftovers
only after a dry run confirmed by its digest, never touching uploads, anything a run
refers to or history content
([ADR-010](adr/0010-artifact-lifecycle-and-retention.md)). Bytes are reported by
two distinct rules, because a published result has two names: a reclaimable class
states what deleting **that** name frees, zero when the inode has another; the
protected set and the folder of a deleted project, where every name goes together,
count each inode once.
`scripts/catalog_maintenance.py` runs the assessment read-only, and it is also the
entry point of the two steps: `plan` prints the dry run and `clean` applies the
listing that digest covers (#40). Before that the second step had no caller
anywhere, neither here nor in the interface, for every class but
`history_snapshots`.


## Current structural and result flow

```mermaid
flowchart LR
    Inputs[Typed targets and compounds] --> Preparation[Chimera preparation or compatible checkpoints]
    Preparation --> Vina[Vina docking]
    Preparation --> Dock[DOCK6 mode-specific search or pose evaluation]
    Preparation --> Gnina[GNINA docking, optional engine]
    Vina --> Consensus[One ECR row per connected source]
    Dock --> Consensus
    Gnina --> Consensus
    Consensus --> Poses[Target-matched structural references]
    Poses --> Sanitation[Generic sanitation and coherent parameters]
    Sanitation --> Amber[Native or execution-local compatible Amber Score]
    Amber --> Results[Structures, energies, provenance and verified cache]
```

See [the consensus model](docking_consensus.md), [AMBER support](amber_score_structural_support.md), [exact API reference](current_reference.md) and [result deletion contract](projects.md#removing-amber-results-and-requesting-a-new-calculation). Indexes support presentation; no separate relational-analysis scientific operation is registered.


## Legacy MD semantic-port compatibility

`md_semantic.semantic_context` creates a detached current-run context for target producers consumed by Amber Score. In a mixed legacy manifest it can supply a missing receptor-PDB port only for a typed target producer, an available current-run PDB and a descriptor without a declared output port. It preserves identities, paths and provenance; it does not rewrite saved artifacts, fill another declared port or borrow another run's publication. Pinned references and genuinely missing outputs remain subject to strict resolution.
