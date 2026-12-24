# Flet workspace

> Source synchronization: 2026-11-13. See [current source reference](current_reference.md) for exact registered parameters, defaults, compatibility and unsupported behaviors. This describes the checkout, not an installation or global release acceptance.


[Documentation](../README.md) · English · [Português](../frontend.md)

The interface brings together authentication, private projects, invitations,
a file library, a pipeline editor and execution monitoring. It uses the backend
Python services; scientific calculations continue to run in separate processes.

When opening block settings, a centered indicator with the BioMolExplorer logo
and a spinning ring shows that information is being read. It disappears when
the form opens, if an error occurs, or when leaving the project.

## Portable collaborative projects

Creating a project requires selecting a folder through the button inside **Project folder**; the field cannot be typed into. Desktop and web browse visible folders on the computer running BioMolExplorer. Create folder asks for a name and automatically selects the new folder inside the current location. Enter the name first and choose a parent folder; a subfolder named after the project is created and its
inputs, configuration, history and results are stored there. In web mode, this
path refers to the computer running the backend. The workspace offers **Import project**,
**Export** and **History**, including complete version restoration. Configuration
is saved automatically and collaborator updates appear in open projects. Blocks
accept multiple inputs and validated completed results. See
[the projects and versions guide](projects.md) for instructions and formats.

## Getting started

Before starting, download the source code from [GitHub](https://github.com/mpiress/BioMolExplorer) and install **UCSF Chimera 1.17 and DOCK6 6.11** on the computer running calculations. Follow the [installation and configuration guide](installation.md) to prepare the environment, configure `PATH` and check executables. Installing the interface does not install these tools; stages requiring them will fail if they are absent.

From the downloaded source code root, with the scientific environment prepared:

```bash
conda activate BioMolExplorer
# Source-checkout alternative; package installation also provides console commands.
biomolexplorer-ui --web --language en --dock6-path /path/to/dock6-6.11
```

Open `http://127.0.0.1:8550`. To serve the interface without opening a browser
automatically:

```bash
biomolexplorer-ui --web --no-browser --data-dir ./workspace-data --port 8550 --dock6-path /path/to/dock6-6.11
```

To allow browser access on the same network, replace `--web` with
`--web-server` and open `http://MACHINE_IP:8550`. This mode listens on every
interface (`0.0.0.0`); open the firewall port only to the trusted network and
do not expose the built-in HTTP server directly to the internet.

`--worker-python /path/to/python` selects the calculation environment.
`--dock6-path /path/to/dock6` sets the DOCK6 installation available to stages.
Chimera, Open Babel, Vina, DOCK6 and their dependencies remain necessary for the
respective protocols. Installing the interface does not install those engines.

The default data directory is `~/.local/share/biomolexplorer`. It contains the
SQLite account/project database and temporary uploads. Inputs, configuration,
versions and results reside in each selected project folder. Use a persistent directory
and back it up while the application is stopped. One instance supervises each
directory; two processes cannot run the same workspace simultaneously.

## Choose a language

Start with `--language en` or `--language pt`; without this option the interface starts in English. In the top bar, the flag menu in the right corner selects English (United States) or Portuguese (Brazil) for the session and preserves filled fields. User names, filenames, molecular data and scientific parameter keys retain their original values. To switch during use, open the same flag menu without signing out. See the [detailed user manual](user_manual.md).

## Accounts and collaboration

Create an account on the initial screen. Passwords have at least 10 characters
and are stored using an individual salt and scrypt. Sessions last eight hours
and are invalidated on logout.

Each project starts private. In the **Share** tab, the owner enters
the email of an already registered account and chooses a permission. An invitation
appears in the recipient's workspace and must be accepted. The owner can revoke it.
Invitations show whether the role is **Editor** or **Viewer**. Declined
or revoked invitations cannot be accepted later. Changing a collaborator's role
creates a new invitation and suspends previous access until acceptance. Inviting
an active collaborator again with the same role does not remove access.
If the role changes while an invitation is displayed, the application refreshes
it before allowing acceptance. Authorization is checked on requests: when access
loss is detected, the interface closes project viewers and returns to the
workspace. Expired sessions return to authentication. Responses started in a
previous session cannot reopen projects or charts after logout.
The interface supports English and Portuguese. This reference guide retains some
Portuguese labels with English explanations; the user manual follows the English controls.

| Permission | Capabilities |
| --- | --- |
| Viewer | View pipelines, files, results and logs; download artifacts |
| Editor | In addition to viewing, configure stages, upload files and run/cancel analyses |
| Owner | In addition to editing, invite/revoke collaborators and delete the project |

Invitations are delivered inside the application and send no email. The only
email the application sends is the **Forgot password?** code, through SMTP
configured in the environment ([installation](installation.md#password-recovery-email));
it proves access to the inbox at recovery time, but registration does not verify
ownership of the address, and this version does not integrate with an
institutional identity provider. Before publishing an institutional service
on the internet, configure HTTPS, verified identity and infrastructure controls.
Local workers share the operating system user: isolation is implemented through
application authorization and path restrictions, not containers.

## Projects and pipelines

Create projects with a name, description and color selected from visual swatches. Search by name or description.
Projects can be archived, restored or deleted. Deletion requests confirmation showing the path and permanently removes the project, its records and the whole folder on disk. Finish or cancel active runs before deletion.

In **Pipeline**, click a category title in the stage library to expand its blocks; categories start collapsed. Search expands categories containing matches. Drag blocks onto the grid, or use
**+**. Drag a block header to move it. Drag an output to another block's input,
or click the output followed by the input. Colors identify retrieval, analysis,
docking and imports. Incompatible connections and cycles are rejected without
changing the graph.

Double-click a header or use **Configure selection**. The
**Visual** mode provides forms, lists, selectors and controls for ChEMBL filters,
PDB records, docking boxes and engine options. Scripts are generated from these
choices. **Avançado** (Advanced) allows JSON parameter/connection editing and full
scientific templates. **Apply configuration** validates and commits the draft;
**Cancel** keeps the previous block configuration.

After a stage completes, execution pauses before a connected block only when a required input still needs file selection. Explicit selections already saved in that block are respected across operations. The file selection popup opens for unresolved automatic inputs. Check the compatible files to use for
each input, then click **Continue with selected files**. Only outputs
from this run are listed. Choose **Process individually** (the popup default)
to keep each file and its results separate, or **Merge files** to
combine selected inputs. Multiple input ports form file combinations in individual
mode. DOCK6 retains only matching receptor/compound/pose combinations; consensus always merges selections before intersecting compound/receptor identities. Required structure metadata accompanies selected receptors in both modes.
The choice is recorded for each stage. Stages with unresolved automatic inputs require confirmation; reused stages complete without repeating file selection.
Closing the popup keeps the run paused and preserves the selected files and mode.
Reopen it from the progress window or the runs tab; **Configure stage** opens
the full configuration with those choices already filled in. Confirmed selections
are also saved in the block. Resuming keeps
completed outputs and follows the dependencies defined by the connections.

Use zoom, canvas navigation, automatic layout, duplication, undo and redo.
The pipeline, charts and images support zoom from 0.1% to 10,000%, including
when the content is smaller than its viewport. Reset the view to restore its
initial position and scale. The 3D molecule zoom control uses the same range,
with a logarithmic slider for fine adjustments at small and large scales.
**Ctrl+Z**, **Ctrl+Y** and **Delete** operate while configuration is closed;
**Escape** cancels a pending connection. Undo history belongs to the editing
session; positions and connections autosave after a short editing pause.
**Save** also commits changes. The selection
menu and buttons provide alternatives to dragging. Visual positions do not define
execution order: connections define dependencies. An enabled stage cannot depend
on a disabled stage.

Run the entire pipeline or the selected stage with its dependencies. Each run
records a configuration snapshot. When saved results exist, **Reaproveitar dados
e resultados?** asks whether to reuse them. **Sim, reaproveitar** completes
compatible stages from those results, including after restarting the application
or adding new blocks. The system compares parameters, templates,
inputs and output integrity. Moving or renaming blocks does not repeat work;
changed parameters or inputs recalculate affected stages. Select **Não, executar
novamente** to recalculate all stages. Reused
outputs remain in the directory of the run that produced them.

Starting a run opens a dialog showing the current stage, elapsed time, every
block's state and the number of completed stages. ChEMBL retrieval also reports
the query phase and the number of processed molecular records. The animated
indicator shows ongoing work without estimating a percentage for calculations
whose duration is unknown. **Minimize** keeps a project status banner;
**Track run** reopens the dialog. Completion, cancellation
or failure is shown with access to stage logs and results. Editors and owners can
request **Cancel run**; the request remains visible while
the backend stops the process. Readers can track runs.

**Runs** shows states, errors, logs and downloadable files. Cancellation stops the worker;
after an application interruption, the previous run is recorded as interrupted.
A new run reuses compatible completed stages and executes the remaining ones.
The progress dialog and history label these stages **Reused**.
Every two seconds, open projects load collaborator changes when there is no
open configuration form or local draft. If permission changes to viewer, editing drafts and private dialogs are
discarded when the change is detected.

Templates include retrieval → ADMET, graph selection → ADMET, user-supplied
compounds → ADMET, user-supplied PDBs → preparation and a complete route through
consensus. They are starting points: review targets, inputs and scientific choices
before running. DOCK6 requires a configured installation and a reference complex.

## Exploring charts and compounds

In **Runs**, expand **Retrieve compounds** or
**Expand similar compounds**. The compound table appears
directly within the stage. The table
selector lists available `<target>_FULL`, `<target>_MOLS`, `<target>_SIMS` CSVs and
`compounds.csv`, the integrated ChEMBL/PubChem dataset. Columns show compound codes,
SMILES and actions, with search and a selected-table download. **Items per page**
(Items per page) offers 10, 25, 50 or 100 rows; the default is 25.
Only generated files appear; runs without similar compounds may omit some CSVs.

**2D** displays the molecular structure. **3D** generates a local conformer from
SMILES with drag rotation, zoom and reset; it is not a docking pose. Readers can
also use these previews.

**Remove** asks for confirmation and deletes only the selected CSV row,
preserving its other columns. Editors and owners can curate tables while no
pipeline is active in the project. The original file and authorship record remain
in private curation history (`.curation/` and SQLite table `compound_edits`).
Retrieval remains reusable after curation; stages consuming changed data are
recalculated on the next run. Other CSVs are not synchronized: select the table
to use in the next block's input connection.

After running a stage, click the block's **Results** icon, or open
**Runs** and expand the stage. Fingerprints, similarity and other
file lists use paginated tables with download, preview when available, and remove
actions on the right. **Files** uses the same layout. Removing files
requires editor access and no active pipeline; unlink input files from blocks
before deleting them. Project history can restore removed files. Stages with
removed outputs cannot be reused as complete results on the next execution.

In **Filter by graphs** (Graph filtering), **Similarities** is the only
canvas input. Connect one or more **Calculate similarity** (Compute similarity)
stages and select their output files. Each CSV produces an independent analysis.
Fingerprint, compound retrieval and generic import stages cannot connect directly.
Metric, fingerprint type and threshold belong to the similarity stage; graph
filtering preserves the relationships and weights it receives.

Optionally, **Upload my files** uploads external UTF-8 CSVs with
`source,target,value` columns, valid identifiers and finite numeric weights
between 0 and 1. Example: `MOL1,MOL2,0.85`. Invalid headers, missing identifiers
and invalid weights produce messages explaining the expected format.

Pipeline compound SMILES are identified automatically. For external inputs,
**External compounds and SMILES file · optional** accepts a companion CSV
with `molecule_chembl_id,canonical_smiles` and matching edge identifiers. This
provides molecular 2D structures, common-fragment search and isolated compounds.
Without the companion table, topology remains available and missing structures
are explained; these CSVs cannot feed stages requiring SMILES until the compound
table is supplied.

Older projects preserve similarity connections and saved experiment results.
Direct fingerprint connections and graph calculation parameters are removed
when opening the project. If no similarity connection remains, connect a
**Calculate similarity** stage before execution. Older archives receive the
same update on import.

Expand the stage in **Runs** and select **Análise de grafos · entrada e
origem**. Each option shows only what tells it apart from the other analyses
of the same stage: repeated lineage is left out of the label and stays whole
in the option's tooltip. The graph appears inline. Switch between the full graph, including
isolates, and the MCC (largest connected component). Blue outlines highlight
MCC nodes in the full graph. Interactive node sizes reflect selected centrality
within visual bounds; exported MCC presentations retain uniform small markers. Viridis colors indicate degree
(connection count). The color selector also offers normalized connectivity,
defined as degree / (n − 1) for the displayed dataset. The legend gives the
range. This per-node measure differs from global edge density, recorded in the
result model. Components occupy separate areas and vertices retain spacing as
the canvas expands. **Navigate components** selects a component;
**Fit to view** fits the visible graph. Pan, zoom, recenter or choose circular
organization. Selecting a node highlights its neighbors and relations; the
neighbor list follows connections and displays similarity values. Code searches
can locate compounds in other components. Toggle node
labels as needed. Hover to identify a compound; clicking updates Selected Compound.
**View Molecular Details** opens full structures, properties and relationships.

Under **Molecular Scaffold → MCS**, the right panel shows the persisted MCC
fragment, its image, **Fragment SMILES**, counts, scope and search status. The modal
includes SMARTS when available. The image and
SMILES depict the matched fragment of a reference molecule. SMARTS remains in
the result model for matching. Older saved graphs receive this display and
layout update when opened. Configure the time limit
(default: 0, no time limit) and ring-matching options in the block. The search requires
a match in every MCC compound. When the limit is reached, the interface and
exported figure label the best fragment found as partial; its maximum size is
unconfirmed. This distinction follows the [RDKit FindMCS documentation](https://www.rdkit.org/docs/source/rdkit.Chem.rdFMCS.html).

**Download MCC presentation** exports a PNG with the degree-colored MCC, fragment
image, degree rank, histogram and degree distributions. **Baixar compostos do
MCC** exports the selected analysis CSV with original identifiers and metadata.
**Files for this analysis** lists files for the selected result in a paginated table (25 items by
default). Every analysis has its own CSV, figure, interactive model and edges.
`Molecules/molecules.csv` retains the union of MCCs for existing pipelines. If
independent analyses reuse an identifier for different structures, this union
uses suffixed identifiers and preserves `original_code`; individual analyses
keep their original identifiers. Select a specific output in the next block
to work with one analysis.

Equal-sized components are resolved deterministically by compound code. With
no edges, one isolated compound forms an MCC of size one. Networks larger than
1,000 nodes use concentric rings within each component to reduce layout cost, preserving all nodes and
relationships.

For **Evaluate ADMET**, choose a result CSV and one of four
datasets: all evaluated compounds, BBB+, BBB− or HIA+. The interactive EGG appears
within the stage and shows TPSA × WLOGP and HIA/BBB regions. Axis bounds include
outliers. Clicking a point opens a popup with its molecular 2D structure and
properties. Two buttons on the right download the selected EGG chart or matching
CSV. Filtered CSV downloads preserve compound properties. JSON files remain
internal visualization data and are hidden from the ADMET file list.

One EGG plot can gather up to eight files. Choose an analysis in the selector and
use **Add to the view** to join it to the current plot, or **Show only this one**
to replace what is there. **Data source** lists the included files, each with its
outline colour, its lineage and a button to remove it; the last file cannot be
taken out. The fill of a point still states the BBB classification and the outline
states which file it came from. A compound described identically in several files
is a single point, outlined in dark and naming every set it belongs to; where the
files disagree on descriptors or classification the records are kept apart and
named after their set, with no choice made between them. In a composition the
chart and compound downloads cover every included file and are named so that they
cannot be mistaken for one of them.

**Generate fingerprints** offers one algorithm per block:
Morgan, MACCS or pharmacophore. Radius and bit-count fields appear only for Morgan.
**Calculate similarity** (Compute similarity) automatically identifies and locks
the algorithm for selected application-generated inputs. The selector remains
editable for user-supplied inputs. Different fingerprint types cannot be combined.
For older projects generating several types per block, select a specific output
file before configuring similarity.

In both interactive viewers:

1. Hover over a point to see the compound code.
2. Click to open its 2D structure, SMILES and available properties.
   If several compounds occupy the same point, a list lets you choose one;
   the `(+N)` indicator shows how many other compounds overlap there.
3. Search by code to select a compound with the keyboard, including overlapping
   points. In MCC mode, search is restricted to that component.
4. Drag the background to pan, use zoom and **Recenter** (Reset view).

Viewers can explore and download charts; editing and execution remain restricted
to editors and owners. Authorization is checked when opening files and compound
details. Versioned `*.biomol-view.json` artifacts are produced alongside PNGs,
without external services or HTML/script execution. Opening is limited to 32 MB;
larger artifacts can be downloaded. Older results retain their PNGs: select
**No, run again** in the reuse prompt, then rerun the stage
to generate interactive artifacts.

## Using your own files

Each block supports **Upload my files**, **Add input**
(Add input) and a separate completed-results mode, with expected-format validation.
The import block remains available:

1. Add **Import my files** to the pipeline and open its configuration.
2. Choose **Type of files to add** and click **Select files from disk**. Select all required files; each file is validated before entering the project.
3. Reuse existing uploads through **File already uploaded to the project** or **Add all project files**.
4. Review the **Type / File / Actions** table. You can change each row's type (with fresh validation) or use **Remove** in the **Actions** column. Removing a row preserves the file in the project library.
5. Include metadata and companion formats for prepared receptors. Set the target folder for structures and apply the configuration. One block can publish several types, connected to the corresponding consumer inputs.

Each file can be up to 200 MB. In the browser, uploads use a signed, temporary URL;
files enter the library only after the session, permission and size are checked
again. The server limits transfers to the configured size, with another check
before incorporating a file into the project. Files are not served from a public
assets directory; downloads go through authorization.

Compound CSVs accept `canonical_smiles` and `molecule_chembl_id`, or `smiles` and
`name`. Import normalizes column names and generates missing identifiers.
Identifiers must be safe for filenames. The uploaded original is preserved.
To select a particular result, use **Result used in this input** (Input result).
The selector lists imported files and outputs from previous runs; automatic
bindings can start automatic, but execution asks you to confirm files. Advanced mode accepts other `selector` values.

For your own PDBs, use the **PDB complexes** import type, followed
by **Prepare for docking**, and add records through the
form (PDB, ligand, residue and chain). You can also upload `pdb_codes.csv` with
`PDB_CODE,LIGAND,RESNUM,CHAIN`. PDB retrieval or redocking is then unnecessary.

For already prepared receptors, choose **Prepared receptors** (Prepared
receptors) and upload the bundle required by the existing protocol:
`<PDB>_<CHAIN>.dockprep.pdbqt` files, `centers.csv` and `pdb_codes.csv`.
Import creates `<target>/Prepared` and puts metadata in `<target>/pdb_codes.csv`.
Connect this import directly to Vina, and connect compounds to the other input.
A raw PDB alone still needs molecular preparation.

Fingerprints, similarity relationships and Vina/DOCK6 results can also be
imported. They must follow backend formats: fingerprints contain
`molecule_chembl_id,fingerprint`, relationships contain `source,target,value`,
Vina results include `.lig.pdbqt`, and DOCK6 results include `_scored.mol2`.
Consensus accepts separate inputs from the two engines, including imports.

## Diagnostics and ChEMBL retrieval

The interface uses the current `imgs/BioMolLogo.png` wordmark and `imgs/logo.png` symbol, bundled with the package,
and adapts to smaller screens. Block configuration uses identification, input and
parameter cards. Filters and engine options expand into spaced, responsive forms.

Errors are written under the repository's `logs` directory. Outside a source
checkout, the default is `logs` in the working directory. Use UI option
`--log-dir /path/logs` or environment variable `BIOMOL_LOG_DIR` to override it.

| File | Contents |
| --- | --- |
| `logs/frontend.log` | Interface actions, authentication and event failures |
| `logs/backend.log` | Supervisor/pipeline failures with execution IDs |
| `logs/errors.log` | Aggregated main-process errors with tracebacks |
| `logs/jobs/<job-id>/` | Scientific logs, errors and an `execution.log` copy for each worker |
| `logs/chembl-check.log` | Live retrieval probe diagnostics |
| `logs/chembl-check-report.json` | Latest probe status, target and error/counts |

Diagnostic files rotate at 5 MB, retaining three previous copies. `execution.log`
is copied when the worker exits; the original private log remains available in
**Runs** while running. Do not serve `logs` as public assets: diagnostics
include paths and project identifiers.

ChEMBL retrieval uses paginated REST endpoints with bounded retries and timeouts,
without initializing `/spore`. An unavailable API remains an explicit error, rather
than an empty dataset. Activity thresholds use `standard_value`/`standard_units`;
natural-product filtering applies to both Yes and No.

The **Retrieve compounds** block calls `wrappers.crawlers.retrieve_compounds` in a
separate Python worker. `workflow/1-InformationRetrieval/retrieve_compounds.py` is
a manual example calling the same function; its options and output directory may
differ from the project's configuration. Worker startup records its interpreter
in `logs/jobs/<job-id>/backend.log`. The private job's `request.json` records the
operation and supplied parameters. Block filters can also come from saved stage
templates.

ChEMBL endpoint HTTP 500 responses or retrieval timeouts are reported to the
frontend with query context after automatic retries. Downloading some files before
a failure does not complete retrieval: partial files remain in that run's private
directory and dependent stages are not executed. The dialog and **View stage log**
(View stage log) help distinguish this situation from a worker startup failure.

To probe CHEMBL220 using only IC50, without similarity expansion:

```bash
PYTHONPATH=src python scripts/check_chembl.py --target CHEMBL220 --limit 5
```

This probe downloads at most five IC50 activity records in nM, up to 5000 nM and
with pChEMBL, plus their compounds. Successful results are exported under
`datasets/chembl-check/CHEMBL220`. HTTP 500, timeouts and empty results are recorded
in the report and produce exit code 1. Offline tests use controlled responses to
verify filtering and pagination independently of live service availability.

## Advanced configuration and extension

Each stage exposes its wrapper's arguments in guided forms. JSON and template
editors are available in Advanced mode. Inputs and outputs
are managed by the project to preserve its scope. ChEMBL filters and Chimera,
Vina and DOCK6 templates can be edited per stage; the worker receives its own copy.
Keep formatting placeholders intact. Editing accepts scientific configuration
and rejects external commands and unrestricted paths.

The catalog is in `biomolexplorer/catalog.py`; scientific contracts and execution
are in `operations.py`; authentication/files are in `workspace.py`; ordering and
execution are in `pipeline.py`; the interface is in `ui/app.py`, canvas in
`ui/flow_canvas.py`, forms in `ui/guided.py` and visual contracts in `flow.py`. A newly registered
operation can use the same parameter editor, with a title and help added to the catalog.

The current executor uses SQLite and a bounded local queue, with two concurrent
runs and at most 20 queued/active runs. For multiple servers, the interface can
retain these services as a contract while storage and supervision are replaced
with distributed services. This version does not expose a public HTTP API for
scientific services.

For contracts and test evidence, see [pipeline validation](pipeline_validation.md).


## Color swatches, folders and retrieved structures

Choose colors from visual swatches; the form has no Tags field. Desktop and web use the same folder browser, hiding dot-prefixed directories and folders marked as hidden by the operating system. Under **Create folder**, enter only the name: the folder is created inside the current location and selected automatically. For example, creating `teste` while browsing `/home/michel/Downloads` selects `/home/michel/Downloads/teste`. For new projects, enter the name first and select the parent: the destination is a subfolder named after the project. Existing destinations require replacement confirmation when saving.

PDB listings provide ligand editing, local structure previews and links to RCSB. Metadata files are hidden in this list and retained for the pipeline. See [retrieval](retrieval.md) for ChEMBL filters and curation rules.


## Explore a PDB in 3D

**View 3D structure** opens a browser tab with the local WebGL explorer. Drag to rotate, wheel to zoom and right-drag to pan. The panel provides representations, colors, chains, models, ligands and water; the header offers fullscreen and PNG export. See [the retrieval guide](retrieval.md) for controls, permissions and browser requirements. PDB data is not sent to external services.

## Checks before execution

Pair selection is mandatory and uses one **Chain** for both receptor and ligand. A configured redocking stage reuses its selected pairs; the pipeline requests selection only when it is missing. Resolution comes from metadata and has no editable field. Cofactors and solvent, hydrogen, minimization and charge options are configured per pair. Ligand preparation and conformation share those options.

Before calculations, the system checks residues, chain and cofactors in the PDB files. Prepared inputs require PDBQT files and three finite coordinates in `Prepared/centers.csv`. The scientific environment must provide Chimera, Open Babel (`obabel`) and Vina; without preparation, only Vina is required. The scientific interpreter's directory is also included in subprocess PATH.

Tool failures report the executable, exit code and process message. Failed Chimera scripts remain available for diagnosis. Correct the reported input or installation and retry. There is no verbose control: Vina verbosity stays at zero.

See [Redocking configuration](redocking_configuration.md) for the complete workflow.

## Inspect redocking results

Expanding a completed stage in **Runs** shows a table of PDB, ligand, residue, chain and **RMSD (Å)**. **View simulation** opens a dialog listing files for that selection. The list distinguishes the prepared receptor, reference ligand, poses and metadata. Files shared by the receptor or collection accompany their corresponding simulations.

Use each row's download button for an individual file, or **Download all (ZIP)** for the simulation bundle. The ZIP preserves directories, including when the reference ligand and Vina output share a filename. Files from other simulations are excluded.

**View 3D structure** opens the browser viewer, following the same flow as PDB inspection. It accepts PDB, PDBQT and MOL2 for inspecting receptors, ligands and poses before downloading. Use **Model** when opening a file containing multiple poses. The scene opened by the table’s **3D** button automatically selects the lowest-scoring pose, or the first unscored pose; that scene does not offer model switching. Labels and actions follow the selected language. Readers can also inspect and download results.

See [Logs and diagnostics](logging.md) for the common format, execution context, failure codes, job summary and `PYTHONPATH=src python -m biomolexplorer.log_report` command.


## Docking inputs and results

**Docking with Vina** and **Docking with DOCK6** accept compounds from any block publishing molecules: ChEMBL, PubChem, ZINC, ADMET, fingerprints, graphs, consensus or user imports. Select a table at the compound input and connect the prepared receptor separately. Graphs, ADMET and the other engine are optional.

Reuse conformations by connecting **Vina → DOCK6** or **DOCK6 → Vina** at the compound input and selecting `docking_results.csv` or a specific pose. Identity and SMILES are retained; conversion uses the selected conformation instead of generating one from SMILES. Without an input pose, preparation generates a 3D conformer. DOCK6 uses the receptor site center to select spheres and position newly generated ligands; its optional Vina pose input remains available for refining corresponding candidates.

Review Vina box, pH and search effort and DOCK6 charges, surface, distance, radius, flexible/rigid search and footprint. Both require prepared receptors, metadata and centers; DOCK6 also needs receptor MOL2 and hydrogen-free PDB. Results show compound ID, receptor, score, SMILES, **3D** of the calculated pose and **Remove**. This viewer opens the structure produced by docking.

**Docking with GNINA** searches for conformations inside the chosen box and ranks them with the engine's convolutional network, alongside Vina and DOCK6. It accepts compounds from any block publishing molecules, takes Vina or DOCK6 poses as a starting conformation, and requires the prepared receptor at the other input. Configure the box, the effort and the number of modes as with the other engines, plus what belongs to GNINA: the metric that orders the ranking (**CNNaffinity**, **CNNscore** or **minimizedAffinity**), the network mode, the model, the seed and whether it runs on CPU or GPU. It publishes poses as `gnina_docking`, the compound table and the receptors used. The science of the metrics is in the [engines guide](docking_engines.md).

**Rescore poses with GNINA** scores the poses Vina, DOCK6 or the consensus already produced with the same network, **without moving any of them**: the delivered coordinates are preserved and nothing is minimised. It receives the prepared receptors at one input and poses or tables from those engines at the other. Choose targets and compounds by `receptor_id` and compound identifier, and the ranking metric. The results table shows the source score and the GNINA metrics side by side, so the comparison is between two readings of the same pose, not between two poses, and opens each pose in 3D with the residues in contact from the copy the block published. Poses that failed stay in the table, with the engine's message and inside the count. It publishes the rescored poses as `gnina` and the report as `scores`.

**When GNINA is not installed**, both blocks stay unavailable on the three paths that would offer them: the editor palette, the guided flow, and the **Three engines → consensus** preset, which is no longer offered. The block's tooltip gives the reason and the next step — *"GNINA is not installed. This block stays unavailable until the engine exists on this machine: run `python scripts/setup_gnina.py --check` to see whether it is compatible. The engine is optional and no other protocol depends on it."* Saved pipelines that already contain GNINA blocks keep opening and being read: the gate stops you adding one, it never erases what is there. Installation is covered in [installation](installation.md) and in the [engines guide](docking_engines.md).

**Docking consensus** gathers selected results from every connected source -- Vina, DOCK6, GNINA or another declared under **Declared ranking sources** -- including multiple batches and branches. **Coverage required per compound** decides who gets in: *Require every connected engine* or *Require at least two engines*. Pairing is by compound ID and receptor, choosing the lowest score for repeated poses. Matching identifiers with different structures are rejected. With no intersection, the block is skipped and explains that the engines did not evaluate common compounds against the same receptor.

The consensus table uses `target-balanced-ecr-v1`: one row per compound, one relevance column per connected source and the mean of the factors, each weighing `1/S` for `S` sources; larger is better. With two sources the expression is the published mean. **Engine whose pose represents the row** declares the precedence of the cited pose; footprint and provenance come from that source alone, never from another. Each engine/target uses mean tie ranks and `exp(-q/0.1)`. Across targets, geometric aggregation and observed coverage penalize missing evaluations. The three relevance columns display three decimal places while CSVs preserve precision. Z-score/min-max and clipping positive energies to zero are not part of the active model; `repulsion_weight` remains a compatibility argument with no effect. A singleton has relevance 1; a constant distribution with more than one compound has `q=0.5`. For multiple targets, 3D Vina, 3D DOCK6 and footprint first open a searchable target selector; a single target opens directly. Removal remains audited and published summaries remain authoritative. See [consensus model](docking_consensus.md).


Under **Prepare for docking**, connect **PDB receptor (retrieval or redocking)** and **Selected compounds** separately. For a raw retrieval PDB, enter `[PDB, reference ligand, residue, chain]` records or provide `pdb_codes.csv`; receptor preparation options remain available. For redocking receptors, select the `.dockprep.pdbqt` file under **Receptor to use**: ligand-only files are hidden and receptor preparation options are disabled. Companion receptor files and binding centers follow the selection, and the receptor is reused without preparation.

Add one or more **ChEMBL**, **PubChem**, **ZINC** or uploaded compound sources under **Selected compounds**. **Ligand preparation and conformation** configures these external candidates and remains available. The PDB reference ligand defines the docking site and is not a candidate. Choose **Prepare output for → Vina and GNINA (same PDBQT), DOCK6, or Vina, GNINA and DOCK6**: GNINA reads the same PDBQT as Vina, so there is no third export to ask for. Each candidate is prepared once and selected formats are exported from the same conformation. Connect this block to both the receptor and compound inputs of each selected engine. Use **Merge files (merge)** to combine sources in one execution; individual mode prepares each selected combination separately. Inspect the generated receptors, candidates and centers.

Use a separate block for each receptor mode: do not combine raw PDBs and prepared receptors in the same block. pH remains available for candidate preparation when reusing a receptor. Before preparing compounds, the block checks binding centers (three finite coordinates) and receptor files required by the selected output. Vina requires `.dockprep.pdbqt`; DOCK6 additionally requires `.dockprep.mol2` and `.noH.pdb`. PDBQT remains the receptor selection file for either engine. Missing files stop the process with the required filename, without repeating receptor preparation.

**Validate poses** receives the prepared receptors and the poses from Vina, DOCK6, GNINA (both docked and rescored) or the consensus block. Choose targets and compounds by `receptor_id` and compound identifier, remove specific complexes when needed, and adjust the physical tolerances. With the strict filter enabled, only approved poses continue to the next blocks; disabled, every pose continues annotated with its validation result.

Its result is the validation table itself: cards with evaluated, approved, rejected and delivered poses, a filter across all/approved/rejected, one row per pose with engine, score, failed criteria, minimum contact and internal ΔE, the complete per-pose verdict and the receptor–pose complex in 3D. The block's files — report, poses and receptors — stay collapsed below the table for download, preview or removal. See the [criteria and limits](pose_validation.md).

## Block help and compound selection

The **ⓘ** icon appears in the library and on every canvas block, including for viewers. The popup explains the block, its inputs and its outputs. Similarity accepts fingerprints; connecting ChEMBL or PubChem directly shows a standard incompatibility notice without a traceback. Rejection preserves connections and undo history.

In docking configuration and the file popup, each compound table offers **Compound for docking (optional)**. Search by identifier; an empty selection uses all compounds. The choice survives reopening settings; changing the file clears the identifier. With an explicit receptor and compound files, Vina and DOCK6 do not repeat the popup at execution. Automatic origins request selection once their data becomes available.

## Updates from the master branch

**Updates** checks `master` on startup and uses a one-hour network-check interval; the UI poll wakes every 60 seconds. **Install update** downloads the archive pinned to the displayed GitHub commit, validates its paths and package layout, repacks only `src/` and packaging files, then invokes the current interpreter with `pip install --no-deps --upgrade`. It installs on the application host, including for web sessions; it is not a ZIP sent to the browser for manual extraction.

After successful installation, restart BioMolExplorer to load new modules. There is no automatic process restart or Conda/scientific-tool upgrade. The updater does not deliberately rewrite projects, accounts, scientific results or the original DOCK6/Chimera installations. The install log is saved under `updates/install-<sha>.log` in the application data directory. **Remind me in 24 hours** persists per account. Network or installation errors remain visible and allow retry; a failed network check does not prove the installation is current.

Git metadata, an archive directory named `BioMolExplorer-<commit>`, or the recorded baseline identify the current revision. A previously unversioned installation records its first observed commit as a baseline. See the [current source reference](current_reference.md) for paths and limits.

## Molecular viewer and 3D interactions

**Receptor style** and **Ligand style** are independent: for example, show receptor
ribbons with ligand spheres. **Ligand hydrogens** shows or hides only H present in
the file; it does not generate H absent from Vina output or change preparation or
scores.

**Show 3D interactions** draws each classified relation as a dashed trace: green
for hydrogen bonds, pink/coral for parallel/T-shaped π–π, lilac for hydrophobic
contacts and lime green for geometric van der Waals contacts. Hover over a trace
for type, residue, chain and distance. The legend and filters use matching
colors; click the list to highlight a residue.

Classification requires valid chemical topology and residue identities;
hydrogen bonds require explicit H. If necessary data is missing, the interface
explains the limitation and retains distance contacts. The 3D analysis is
geometric and differs from **Footprint** per-residue energies. See the
[viewer guide](molecular_viewer.md) for layers, pose selection, controls,
interpretation and updates.

## Navigation, canvas and completed runs

In **Your workspace**, **My projects**, **Import project** and **New project** are in the sidebar. Inside a project, two collapsible groups organize actions:

| Group | Actions and purpose |
| --- | --- |
| Project navigation | **Workspace** returns to the list; **Project** opens project details; **Share** manages invitations/access; **History** reviews changes and restores versions. |
| Pipeline and execution | **Save** commits the state; **Templates** inserts reference pipelines; **Run pipeline** runs enabled stages; **Run through selected stage** executes the selected block and its dependencies. |

Collapse a group or the sidebar to free space. Each information icon explains the action and options; contextual help keeps longer explanations out of the canvas. Viewer permissions prevent editing actions.

The logical canvas starts at a minimum of 4,000 × 2,800 and grows to accommodate blocks, with logical width limited to 12,000. The window displays part of that area. Use zoom, pan, **Arrange blocks** and **Reset view** for large pipelines. Collapsing the sidebar enlarges the visible area. Connections determine execution order; moving blocks does not change the scientific hypothesis.

Execution honors explicit file selections and filenames saved in blocks. Input selection appears when a connected input still relies on automatic selection; review files and individual/merge processing then. To change a saved selection, reconfigure the block input before executing.

**Runs** groups status, duration, stage progress, results and logs in cards. Expand the stage to inspect tables, charts, molecules, files and **Excluded compounds**, when available. Previous runs are grouped to limit the amount of content open at once.

In **Results by stage**, **Remove all results** requires confirmation and removes stage artifacts, auxiliary files and references reused by other runs. Run records and logs remain. Affected cache references are invalidated; recover files through project history. Editing permission is required and active runs block removal. Export wanted results first.

## ADMET: configure, explore and export

In **Evaluate ADMET**, start with profile and output mode, then adjust BBB/HIA and criteria. The form uses columns when space permits and collapsible sections for alerts/ranges. **Annotate all compounds** preserves diversity; **Filter by hypothesis** combines all chosen criteria. ADMET-AI requires [installation on the worker](installation.md#optional-admet-ai-predictor).

In results, select the ADMET table, filter classes and hover to identify points. Click to inspect the 2D structure; use compound lookup for coincident points. Zoom, recenter and fit-to-screen help navigate. Downloads export PNG and the selected file. To compare sets, include several files in the same EGG: the outline of each point states which file it came from, and **Data source** lets any of them be removed. Colors/shapes indicate local BBB rather than P-gp substrate status. See [ADMET methods and profiles](admet_research.md) for audit files and scientific limits.

**Analysis summary**, below the plot, counts the rows of the batch's evaluated table and keeps rows, plottable points, selected, rejected and selection-unavailable compounds apart, with the BBB × HIA matrix, reasons by criterion, alerts and the descriptor distribution. It is computed on demand, when the panel is expanded, and exported as JSON with its source, filter, methods and limitations.

The compound card (`ui/admet_card.py` over `admet_card.py`) groups the row into identity, physicochemical properties, barrier heuristics, criteria, alerts and trained-model endpoints, and attributes unit, method, origin and availability to every value. A method recorded in the row itself (`BBB_method`, `HIA_method`, `PGP_method`) wins over the report's and over the module default, and the `(computed for display)` suffix is shown as a display recomputation. The project's own labels and units are translated; column names from the reader's file and provider metadata go through `verbatim`.

The composition's comparison (`ui/admet_comparison.py` over `admet_comparison.py`) is computed on demand by `result_files.admet_comparison`, which reads the disagreements from `compose` itself — each point of a disagreeing compound carries the whole disagreement in `node['divergence']` — and each file's hypothesis from that file's report. `admet_composition` now returns `admet_reports`, one entry per included file, keeping `admet_report=None` for the composition. The composition's footer does not sum classes of differing hypotheses.

### Structural network exploration

The explorer offers force-directed, Kamada–Kawai, circular, community layouts and
an exploratory BFS hierarchy rooted at the highest-degree node in each component.
This hierarchy does not imply causality. Layouts preserve original relationships
and explain computational limits.

**Centrality / size** offers degree, Degree Centrality, Betweenness, Closeness,
Eigenvector and PageRank. Metrics and rankings describe the selected universe
(Full Graph or LCC), before visual filters. Above 400 nodes, Betweenness uses 64
pivots with seed 42, explicitly labeled as approximate. Eigenvector requires a
connected universe. Scores are not treated as distances: metrics describe
unweighted topology, not biological activity.

**Visual filters and neighborhood** combines identifiers, degree, centrality,
edge scores and ego networks with radii of 1–3 hops. Clearing filters returns to
the analyzed universe without changing scientific CSVs. **Detect communities**
uses unweighted Louvain with resolution 1 and seed 42. Colors, community IDs and
counts identify topological groups. Aggregation represents every community in
the selected universe before filters: nodes count compounds and edges count
relationships between groups.

Indicators include nodes, edges, density, components, isolates, LCC fraction,
mean degree, clustering, modularity and distributions. **Calculate indicators**
runs calculations within the stated budgets. Component and community selectors
use pages of 50 options; statistical charts show up to 25 bins and the JSON
report contains complete distributions.

Individual rendering is limited to 3,000 nodes and 12,000 edges. Above that limit,
use a component, filters, ego or aggregation; there is no silent sampling. Other
metrics and layouts explicitly report their budgets. Aggregate rendering is
limited to 500 communities. **Export metrics CSV**, **JSON report** and **SVG view**
export topological analyses and the current view alongside existing MCC exports.
On small screens, molecular inspection appears below the network.

### Integrated molecular dashboard

Layout, centrality and component controls use collapsible panels so the network
occupies the main area. Full Graph and LCC show their own counts. Opening legacy
results without a recorded fragment does not start an MCS search. Valid component
coordinates are reused; older layouts receive inexpensive rings, while costly
layouts run on request.

The **Molecular analysis** tab starts with **MCC / LCC** data and charts.
**Compound set** switches to Full Graph; **Analyze descriptors** refreshes
recorded numerical attributes. Select a property to inspect distributions,
LCC versus other-component profiles, calculated communities, or descriptor–centrality
scatter plots. Pearson correlation is exploratory, requires at least three pairs
and nonzero variance, and missing values are not imputed. Scatter rendering is
limited to 2,000 pairs, explicitly stated. Clicking a point inspects its compound;
**Select range in network** links the visual selection to the network. Changing the
universe refreshes initialized molecular charts. **Compare 2D structures**
uses available SMILES for the selected compound and a connected neighbor. Existing
compound inspection also provides 3D.

**Refresh sources from this run** lists CSVs by producer, run and artifact identity.
**Load selected source** joins one table by compound ID. On opening, the `Molecules`
CSV with the same producer and analysis identifier is selected and loaded automatically.
Without that exact match, **Data recorded in the graph** is the initial source.
Selecting another source applies it immediately; the button can reload the choice. When
both SMILES are available, canonical structures must agree. Conflicting duplicate
rows and structures are excluded and counted. Recorded graph values take precedence;
the selected source supplements missing properties. The details panel identifies
field provenance and the JSON report records the source and matching rule. Other
runs and targets are never combined automatically. Incompatible tables report errors.

Visualization files above 32 MB are labeled in the selector and remain downloadable.
They do not block other analyses from the same stage. Size and rendering limits
preserve original scientific files.


#### Navigation, framing and selection

**Network**, **Indicators**, **Molecular analysis** and **Ranking** tabs separate
analytical topics while retaining the mounted viewer and its camera. Fit to view
uses actual viewport bounds and a margin on loading, Full Graph/LCC changes,
layout changes, replacements of displayed vertices and viewport resizing. Manual
zoom and pan do not continuously trigger fitting. **Expand graph** hides analytical
controls and the inspector; the same button or Escape exits. The inspector can
also be collapsed independently.

Clicking empty canvas space clears selection and highlighting without changing
filters or the camera. Escape clears selection outside expanded mode. The gesture
recognizer distinguishes clicks from drags; toolbar and detail controls sit outside
the selection-clearing canvas. Community exploration remains in the paged selector,
without the redundant textual list below configuration.

Indicator cards describe the selected universe. Charts provide axes and hover
values, with two columns where space permits and one on phones. Ranking supports
metric choice, ID search, ordering, 10/20/50/100 rows and proportional bars. Selecting
an already visible compound preserves the camera; **Locate** explicitly centers it.

Source search accepts complete filenames, substrings and prefixes, ignoring case.
Options are paged in groups of 50 with internal scrolling. A previously selected
option remains available outside the current search. Loaded data change only on
**Load selected source**; tooltips expose complete filename and producer.

#### Molecule, scaffold and details

Selected Compound displays a 2D structure, concise network properties and actions.
**View Molecular Details** opens a responsive, internally scrolling modal containing
structures, descriptors, identifiers, network properties and relationships. Missing
values are never fabricated. Existing 3D exploration remains accessible in the modal.

**Bemis–Murcko** shows the individual ring/linker scaffold; acyclic molecules have
an explicitly empty scaffold. This does not imply a shared substructure. **MCS**
is a separate, on-demand analysis of Full Graph, LCC, a chosen community or a
filtered subset. A persisted LCC result can be reused when its IDs and count agree.

Interactive MCS accepts 2 to the configured molecule limit (default 50; allowed
2–200), a 1–30 second search timeout (default 10) and up to 256 atoms per molecule.
No compounds are silently sampled or discarded to fit limits. Missing or invalid
SMILES prevent claiming a common result. Queries require 100% coverage, ring-to-ring
matching and complete rings, with criteria shown beside the result. Fragments
under two atoms are treated as uninformative. Timed-out searches identify their
best fragment as partial, without claiming maximality. **Interrupt MCS** requests
termination through RDKit's progress callback.

In-memory caches are keyed by IDs, structures and parameters. Individual selections
do not recalculate MCS. Matching query atoms and bonds are highlighted when the
selected compound belongs to the analysis set. JSON reports include IDs, SMARTS,
criteria, status and available provenance. Pipeline files are never overwritten.

Communities initialize within the existing computation limits, independently of
community coloring. MCS parameters occupy separate rows; the depiction sits beside
the result summary, with both static and dynamic texts localized in English/Portuguese.

## Current execution and result contract

[DAG order, lazy selection, pause/cancellation, cleanup and incremental reuse](projects.md#execution-lazy-selection-and-result-preservation). [Public names and lineage](projects.md#public-names-and-traceability).

## Removing AMBER results and requesting a new calculation

File/stage removal is authorized, confirmed and audited, and is blocked while the project has an active execution. Deletion reads authoritative stage metadata on its own existing SQLite transaction rather than entering the result-projection writer through another connection. A failed mutation restores moved files and metadata; the splash closes before reporting the error and confirmation controls can be retried.

For `dynamics_dock6`, removing files or all stage results renews the internal `result_cache_epoch`. The pipeline supplies `md_cache_epoch` to completed-pair reuse so deleted final results are not silently restored from the shared scientific cache. This does not change scientific settings or discard compatible preparation/grid/kernel caches. Other blocks retain their cache identities. The value is not a visible scientific form option. Project-wide cleanup also renews MD generations. Removing a pair through the pair table is a separate exclusion action: it updates `excluded_pairs` and preserves historical files for audit; reselect/configure the pair if it should run again.
