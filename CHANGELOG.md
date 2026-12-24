# Changelog

Notable changes to BioMolExplorer, newest first. Dates are the dates of the
work, not of a published release. Each entry links the evidence that supports
it; nothing is listed here that is not implemented and tested in the tree.

This file starts with the scientific artifact architecture work of
[#6](https://github.com/mpiress/BioMolExplorer/issues/6). Earlier history is in
the git log, in `docs/validation/` and in
[docs/current_reference.md](docs/current_reference.md).

## 2026-12-23 — The rescoring result had no reading in the workspace (#158)

`gnina_rescoring` ran, cached and published correctly and was the only
registered scientific operation with no results view: `ui/stage_results.py`
dispatched a dedicated view for `dynamics_dock6`, the four docking and consensus
operations, `redocking`, `pose_validation`, the three retrievals and `admet`,
and had no branch for this one. Its execution fell through to the generic file
listing, so the reader was handed a CSV to download and nothing else, while the
wrapper writes thirty columns per pose.

Three readings the block exists to offer were unreachable. The comparison
between the two readings — `source_score` and the network's metrics on one line
— is the block's declared purpose and existed only inside the file. The pose in
3D was never opened by anything: `rescore_poses` writes `published_pose_file`
and no component of the interface read that column. And `status` and `error`
were written per row and shown nowhere.

New: `biomolexplorer/rescoring_results.py` reads the report with the project's
authorization and resolves each pose to the copy the block published, and
`ui/rescoring_results.py` renders it as the block's own table — the producing
engine and its untouched score beside `CNNscore`, `CNNaffinity` and
`minimizedAffinity`, a per-pose panel with the provenance of the row, 3D and
**Resíduos** from the published copy, and failures on screen in red with the
engine's message and inside the count.

The 3D button raised a question the other tables never had to answer. A pose
file may hold several conformations, GNINA scored one of them, and a scene
chooses the lowest-scoring one — which for a Vina PDBQT happens to be the same
conformation, by a convention of Vina's output rather than by anything the code
guarantees. `conformer_index` now travels with the pose through
`issue_scene` into `best_pose`, and the layer is labelled **Conformação
avaliada**, so the geometry on screen is the geometry the metrics beside it
describe. It is sent only where the report counted more than one conformation;
elsewhere the viewer's own choice stands.

That line in `docking_scene.py` cost six cache identities — `consensus`, the
three docking operations, `prepare_structures` and `redocking` — because
`redocking_dock6.heavy_atom_rmsd` calls `best_pose` to pick the pose whose RMSD
it measures, which is genuine science and makes the closure not narrowable. The
move is routing-only and audited as such: the two calls inside a closure pass no
conformation, and the no-conformation path was compared before and after the
edit over six inputs, loaded side by side from `git archive HEAD`, with the same
result in all of them. `scene_payload`, the other function touched, is reached by
no wrapper at all — only by `pdb_view` and the interface. Four hops, 74 flat and
19 qualified re-pointings, snapshot updated.

Six mutations were run against the new tests and six were caught — but not at
first: dropping the conformer in `scene_payload` passed, because the tests
covered the ticket and `best_pose` and not the scene the browser receives. The
test added for it immediately failed for a different reason, a missing `format`
key in the layers this view builds, which would have broken **Resíduos** in
production.

Documented: `molecular_viewer.md`, `user_manual.md` and `frontend.md` in both
languages — including the line deliberately omitted in #159 because it was not
true then.

- Views: `src/biomolexplorer/rescoring_results.py`, `src/biomolexplorer/ui/rescoring_results.py`
- Tests: `tests/test_gnina_rescoring_results.py`
- Audit: `audit_2026_12_23_issue_158_scene_conformer` in `resources/processing_compatibility.json`
- Issue: [#158](https://github.com/mpiress/BioMolExplorer/issues/158)

## 2026-12-23 — The documentation the user is shown had not followed the third engine (#159)

`docs/current_reference.md`, the page nearly every guide's header cites for "the
exact registered parameters", named GNINA **zero times**. Both operation
sections were missing, the `--gnina-path` flag was missing, and the consensus
table listed neither `base_gnina_path` nor `ranking_sources`, `pairing` or
`pose_order`. It declared 16 scientific operations; there are 18.
`docs/backend_usage.md`, under a heading that promises an exact reference of the
active parameters, documented 16 of the 18: `docking_gnina` and
`gnina_rescoring` had no entry. A promise of exactness that omits two
operations is worse than no promise.

The landing page `index.html` had not been revisited since the engine shipped:
the hero capability read "Docking (Vina / DOCK6)", the structural flow chip read
"Vina → DOCK6 → Consensus", architecture layer 03 listed "Vina and DOCK6", and
three operation cards described contracts that had since changed — the consensus
as Vina/DOCK6 only, the preparation exporting "Vina, DOCK6 or both", and pose
validation accepting Vina, DOCK6 or consensus poses when `INPUT_PORTS` also
accepts `gnina` and `gnina_docking`. The installation block offered no
`--gnina-path` although the flag has existed since #146.

The Mermaid diagram in `architecture.md`, rendered in the guide and on the
portal, drew two engines feeding the consensus. `molecular_viewer.md` named
GNINA zero times while `pdb_view.py` accepts `.sdf` and the consensus table
builds one 3D button per connected source. `docs/README.md` was missing **five
published guides** from its hub, `docking_engines` among them — the main GNINA
guide — and the root `README.md` still announced 17 block types.

Discoverability was its own defect: of the 24 guides, exactly one was findable
by searching the portal for "gnina", though nine documented it. Now eleven are.

`scripts/validate_docs.py` grew two fences. Every page in `REFERENCE_PAGES` must
carry a heading for each registered operation, in the spelling that page uses,
so a page promising a per-operation reference cannot quietly omit one. And every
count of operations, block types or portal cards is read from the registry and
the builder rather than trusted: dated audit reports are exempt, because they
state what was true when they were written, and every other page must agree with
the code. The second fence immediately found two more stale counts in the root
`README.md`, which the audit had not reached.

Removed: `docs/pt/current_reference.html` and `docs/en/current_reference.html`,
stale build output for a page that is no longer built. The only `href` they held
pointed at each other, nothing on the site reaches them, and `build_docs.py`
never regenerates them because `current_reference` is not in `GUIDES`. They
claimed 15 scientific operations. The page now lives in Markdown only, like its
peers `artifact_naming.md` and `docking_cache.md`.

What this does not check: the 197 remaining "Vina and DOCK6" statements that do
not name GNINA were read individually and are correct — redocking genuinely
offers two engines, the consensus worked examples are deliberately `S=2`, the
footprint is DOCK6's, and `block_contracts.md` quotes `INPUT_PORTS` verbatim.
Prose is still verified by reading.

One claim was withdrawn rather than published: that rescored GNINA poses open in
3D. `ui/stage_results.py` dispatches a dedicated view for every scientific
operation except `gnina_rescoring`, so the result is only a downloadable file.
That is [#158](https://github.com/mpiress/BioMolExplorer/issues/158).

- Fences: `scripts/validate_docs.py` (`REFERENCE_PAGES`, `COUNTS`)
- Issue: [#159](https://github.com/mpiress/BioMolExplorer/issues/159)

## 2026-12-23 — The block documentation said a contract that was not the code's (#156)

`docs/pose_validation.md` tabulated `base_selected_mols` as accepting `vina`,
`dock6`, `molecular_poses` and `scores`. `INPUT_PORTS` accepts those four plus
`gnina` and `gnina_docking`, and `OUTPUT_PORTS` publishes `gnina_docking` the
page never mentioned. Someone reading the documentation to learn what the block
takes would have read it wrong, in both languages.

`docs/frontend.md`, the interface guide, named GNINA **zero times** while the
platform ships two GNINA blocks, a three-engine preset and a gate that closes
both when the engine is absent. Its consensus paragraph still described "Vina
relevance, DOCK6 relevance and their mean", the text from before #131
generalised the ECR to N sources, and it offered "Prepare output for → Vina,
DOCK6 or Vina and DOCK6" when the interface now reads "Vina and GNINA (same
PDBQT)" and "Vina, GNINA and DOCK6".

Also corrected: `docking_cache.md` credited two engines with the reuse levels
that `docking_reuse` grants to three; `output_datasets.md` described the
consensus dataset as the consensus of Vina and DOCK6; `architecture.md` listed
`docking_engines` without saying that `vina` now covers GNINA's PDBQT; and the
`pose_validation` example in both user manuals omitted GNINA.

`scripts/validate_docs.py` grew the fence that keeps this from drifting again:
every page declared in `PORT_PAGES` must name, **in the row that tabulates the
port**, each kind the contract declares for it, and a page that tabulates a port
with its kinds without being declared is itself an error. Naming the kind
elsewhere on the page does not make the table right.

What this does not check: the manuals describe the same contracts in prose, on
purpose, and prose is still verified by reading.

- Fence: `scripts/validate_docs.py` (`PORT_PAGES`)
- Issue: [#156](https://github.com/mpiress/BioMolExplorer/issues/156)

## 2026-12-22 — The validation dispatcher no longer taxes every identity (#154)

`validate_file` holds one branch per artifact kind, each importing that kind's
reader locally, and the closure walk is syntactic, so every operation's identity
carried the reader of every kind. Measured file by file, **23 files moved 16 or
more of the 18 identities**: a comment in the ZINC reader moved `admet`, which
can only be given a compound table.

The rule now reads the contract instead of an operation's name. `KIND_MODULES`
keeps files that serve only their own kinds out of a non-reader's closure by any
door; `DISPATCH_READERS` gates the dispatcher's branch alone, for files that
serve other purposes too; `kind_readers` derives who may read a kind from
`INPUT_PORTS` and `output_kind`. `GNINA_READERS`, hand-written for #149, is
gone: the same four names now fall out of the contract. An import added to the
dispatcher and declared nowhere stays in every closure, and the fence fails
until somebody declares the kind on purpose — or, in `UNGATED`, why the branch
cannot be gated, as `validate_bundle`'s image branch cannot.

The same rule repairs the opposite direction, the one that serves old results as
new. While the `md_*` exclusion keyed on the name `dynamics_dock6`, it covered
less than the code runs: `gnina_rescoring` and `pose_validation` accept
`receptor_pdb` and `molecular_poses`, both kinds reach
`md_inputs.validate_structure`, and hardening that validation moved neither
identity. It does now.

After the rule, `admet` is built from 16 package files instead of 31, `graphs`
from 9 instead of 26, `retrieve_pubchem` from 10 instead of 27, while
`gnina_rescoring` and `pose_validation` each gain three — the direction that was
invalidating too little. Files that move 16 or more identities: from 23 to 6.
The docking family loses one file only, because the rest reach it through its
own wrappers, which is coupling and not a tax. Sixteen identities moved and are audited in
`processing_compatibility.json`, including the hard one: `06bf4a68` was the
identity of four retrieval operations at once and now splits into three, so the
seventeen flat keys that reached it moved to the qualified section of each
operation that had them.

- Evidence: [docs/validation/dispatcher_closure_2026-12-22/](docs/validation/dispatcher_closure_2026-12-22/)
- Fence: `tests/test_stage_cache.py` (`DispatcherClosureTests`), `tests/test_processing_identity.py`
- Issue: [#154](https://github.com/mpiress/BioMolExplorer/issues/154)

## 2026-12-21 — The SwissADME comparison: the descriptor is the whole distance (#111)

The last open part of #111's scope 5 was a manual submission to SwissADME,
manual because the service's terms of use forbid automated collection. Fifteen
molecules went in: five from the real case of 2026-12-18, ten as controls with a
published answer.

Fed the descriptors the service itself returns, this implementation of the
published contours reproduces the service's own classification in **29 of 30**
calls; fed this platform's RDKit descriptors, in 22. That separates the two
causes scope 5 existed to separate: the geometry answers for the service once it
has the service's descriptor, and the eight differences are the descriptor
alone. The ellipse reconstruction gains a second, independent validation — on
the six molecules where the descriptors coincide, the margins come out equal to
the article's published margins, four of them in the thousandths.

Two things the submission settled that were open. Today's service does **not**
fully reproduce the 2016 article: in 13 comparisons with a published answer, two
diverge (gabapentin and maropitant on BBB), and in both this implementation
sides with the article — for gabapentin the 2016 WLOGP is demonstrably the one
the published confusion matrix requires. And quinacrine's `BBB−`, which the
2026-12-18 report flagged as not robust, was on the wrong side: with the
authors' own descriptor it is `BBB+`, and the service agrees. Its `HIA+`, the
agreement that report celebrated, is confirmed with a comfortable margin.

No code changes. What changes is what can be claimed, and `admet_research.md`
now says it in both languages. "Equivalent to SwissADME" still cannot be
claimed, and is not the goal.

Evidence:
[docs/validation/boiled_egg_swissadme_2026-12-21/](docs/validation/boiled_egg_swissadme_2026-12-21/).

## 2026-12-21 — A skipped consensus now names the sources it read (#148)

Since the consensus was generalized to any number of sources, a run that found
no intersection still said *"Vina e DOCK6 não avaliaram compostos em comum"* —
beside a `consensus_report.json` that correctly listed three. The report and the
sentence disagreed in the same file, and the sentence sent a reader to check two
tables when the gap could be in the third. Under `pairing='any-two'` it stated a
requirement that was not even the rule in force.

The message now names the sources it read, in the order they were declared, and
the rule it applied. The published two-engine campaign keeps its own sentence
word for word, because that sentence is recorded inside results that already
exist. Both new sentences are in `patterns.json` and `patterns_pt.json`, so they
translate in full.

Found while running a three-source consensus on real tables for
[#144](https://github.com/mpiress/BioMolExplorer/issues/144).

## 2026-12-21 — The real engine finds what 120 green tests could not (#144)

GNINA was installed in [#146](https://github.com/mpiress/BioMolExplorer/issues/146)
and run for the first time against the Alzheimer campaign. The first run of the
rescoring block failed **30 real poses out of 30**: GNINA reads one conformation
per ligand file and refuses the `MODEL`/`ENDMDL` wrapper that Vina publishes.
The suite could not catch it — its stand-in engine was a shell script that never
read the file, so whether a parser accepted the fixture was untestable by
construction.

Fixed in `gnina_engine.py`, which now hands the engine the cited conformation
alone, atoms copied verbatim, for wrapped PDBQT and for multi-record SD files
alike — the second being the quieter half of the same defect, where GNINA
succeeds five times over and the caller publishes the first number without
saying which pose it belongs to. The rescoring table gained `conformer_index`
and `conformers_in_file`; the stand-in engine now parses like GNINA and records
what it was handed.

Also measured, and corrected in the docs: **a seed alone does not make GNINA
docking repeatable.** Two runs on one device with `--seed 42` diverge on 4
compounds of 5; with `--cpu 1` they are identical. The docking table gained
`cpu_threads`, `gpu_device` and `repeatable`.

Evidence:
[gnina_real_engine_2026-12-21](docs/validation/gnina_real_engine_2026-12-21/README.md)
— both modes on CPU and GPU with cost per compound, the four metric labels
against raw output, a three-engine consensus on real tables, footprint
precedence with three sources, and a rebuilt binary invalidating both
operations.

## 2026-12-20 — GNINA, and the consensus that takes any number of sources (#5)

The six fractions of [#5](https://github.com/mpiress/BioMolExplorer/issues/5),
from the generalized ECR to this documentation. Evidence:
[gnina_real_case_2026-12-20](docs/validation/gnina_real_case_2026-12-20/README.md),
which also declares what is **not** verified.

This entry covers the GNINA phase only. The changelog has a gap between
2026-12-06 and this entry — the issues merged in between are in the git log and
in `docs/validation/`, and filling it is not part of this work.

### Added

- **A consensus of N ranking sources** (#131). `consensus_model.ranked_consensus`
  takes any number of named sources, each with its own ranking direction;
  `consensus_rows(vina, dock6)` is literally that function with two ascending
  sources, and a fixture compares the published pair's whole row, column order
  included. A pairing policy decides how many sources must have seen a
  compound (`all`, or `any-two`), and pose precedence declares which source
  speaks for a row instead of leaving `dock6_pose or vina_pose` implicit.
- **GNINA discovery and parsing** (#132). `gnina_tools` resolves the engine in
  the order DOCK6 established — configured path, `BIOMOL_GNINA_PATH`, the
  worker's `PATH`, the usual build folders — and answers `None` without
  complaint when there is none. `gnina_engine` declares each metric's
  direction, reads the labels from GNINA's own source, and refuses to hand two
  metrics of one engine to a consensus that averages its sources.
  `biomolexplorer-check --gnina-path` reports the engine at informational
  level when it is absent, because no protocol depends on it.
- **Mode A: rescoring existing poses** (#133). The block scores poses other
  engines produced, where they already are, and accepts only the strategy that
  does not move the ligand. The published table carries the origin score and
  GNINA's metrics side by side.
- **Mode B: full docking** (#134). A third engine beside Vina and DOCK6,
  searching inside a declared box — the centre from the same `centers.csv` the
  others read, never inferred from a reference ligand, so that two engines
  given "the same site" do not search two volumes.
- **The interface and the third port** (#135). `base_gnina_path` on the canvas
  and in the artifact contracts, availability and metric panels, named choices
  for pairing and pose precedence, and a results table whose sources come from
  the columns instead of a hard-coded `vina` plus `dock6`.
- **Documentation** (#136). A new bilingual guide,
  [docking_engines.md](docs/docking_engines.md), on installing and configuring
  GNINA, CPU and GPU, the difference between scoring, rescoring and full
  docking, hybrid consensus examples, and what each number is — calculated
  data, trained model, platform heuristic or experimental evidence.

### Changed

- [docking_consensus.md](docs/docking_consensus.md), in both languages, states
  the model for N sources: notation, source direction, the pairing policy, pose
  precedence, a column schema derived from the source names, and two new worked
  examples — three sources with one descending, and the same campaign under
  both pairing policies.
- `gnina_path` became an **administrator installation**, like the DOCK6 root:
  `--gnina-path` at startup, read-only in the form, and a stage that supplies
  its own path has it replaced, or is refused by name on a host with no engine.
- The scientific documentation, the backend guide and both user manuals name
  the three engines and the 1/S weight.

### Not changed

- No claim of predictive performance. There is no prospective comparison of
  the three engines with actives and decoys in this repository, and the
  documentation says so in every place where someone might infer one.
- The real-case validation. The development environment has neither the GNINA
  executable nor `torch`; the block is declared in the evidence file and in
  [#136](https://github.com/mpiress/BioMolExplorer/issues/136).

## 2026-12-06 — ADR-013: published results come under management, by link (#52)

The decision ADR-003 deferred, which ADR-010 was supposed to take and did not.
No production code changes: this is the decision, with the measurements it
needed. Evidence:
[published_results_management_2026-12-06](docs/validation/published_results_management_2026-12-06/README.md).

### Added

- [ADR-013](docs/adr/0013-published-result-management.md), accepted in both
  languages: a published result becomes a hard link to the object in the
  project's store, adopted at publication, with the store gaining adoption by
  link (`os.link` plus in-place digest verification) and a fallback to copying
  across devices. Existing results are adopted through ADR-010's two steps,
  never automatically.
- The evidence that decides it. ADR-003 set two conditions and both are now
  measured instead of assumed:
  - **Duplication exists and is large.** In the large project, 2,182,832,554 of
    3,395,636,318 published bytes — **64.3%** — are the same content under
    distinct paths, and **19,920 of the 25,154 repeats are inside a single
    run**: the same file written into more than one stage folder. The other
    projects measure 9.2%, 2.0% and 0.4%.
  - **Every consumer is read-only in the sense that matters.** Five code paths
    can write over a published artifact and all five replace it atomically
    (temporary file, `fsync`, `rename`), which replaces the *name* and does not
    write through the inode, so a 0444 hard link survives. None opens the
    artifact for writing. That is ADR-008's discipline, inherited.

### Changed

- ADR-003's deferral now says where the decision was taken, in both languages,
  so the record no longer points at an ADR that did not take it.

### Not changed

- The run path. ADR-013 is a decision; implementing it is [#59](https://github.com/mpiress/BioMolExplorer/issues/59), named by the
  ADR so this deferral has the destination the first one lacked.
- `docs/architecture.md` describes what exists, and still does.

## 2026-12-06 — History: the execution audit names the previous event instead of copying it (#41)

The last write path that still inlined a full snapshot.
Evidence: [history_compact_default_2026-12-06](docs/validation/history_compact_default_2026-12-06/README.md).

### Changed

- A finished run's audit records **which** earlier event its `before` state is,
  instead of reading that event's snapshot and writing a copy of it inline.
  Until now only runs of `consensus`, `docking_vina`, `docking_dock6` and
  `redocking` did that; every other run copied. Both branches already read the
  same source — the previous history event's `after` — so the content of the
  audit is unchanged and only its representation is: measured on the reference
  workspace's large project, 456 B in six events against **8.54 GB in sixteen**.
  With the compact form now the default for the `after` side as well, an
  execution event of that project costs 105.4 MB and 76 B instead of up to
  5.6 GB twice.
- `workspace.py` no longer asks for `compact_runs=True` when saving the
  pipeline: it has been the default since earlier today. `compact_md` stays,
  because what it really decides is the molecular-dynamics branch below it.

### Identity

- `pipeline.py` is read directly by `stage_cache.implementation_digest`, so that
  identity moved: `68f968c7…` → `0b1657c7…`. Measured across all sixteen
  operations before and after, **no `operation_digest` moved**. The audited
  alias `audit_2026_12_06_issue_41_execution_audit` maps the new value onto the
  previous one with its reason, and `tests/test_processing_identity.py` confirms
  the resolved identity is unchanged. No checkpoint is invalidated.

## 2026-12-06 — History: migrating the snapshots already written, and the restated threshold (#41)

The remaining three of the four things
[#41](https://github.com/mpiress/BioMolExplorer/issues/41) asks for.
Evidence: [history_compact_default_2026-12-06](docs/validation/history_compact_default_2026-12-06/README.md).

### Added

- `scripts/catalog_maintenance.py compact-history` migrates the history
  snapshots a project still holds in the full form, through ADR-010's two steps:
  it needs the digest of the dry run of that same class (`plan --classes
  history_snapshots`, also new), writes the row in `lifecycle_actions` and the
  audit file, and refuses if the project changed in between. It applies one
  class and **deletes nothing** — each snapshot is replaced by an equivalent
  verified byte by byte, or left as it was. Deleting what a cleanup lists still
  has no entry point outside the application, and ADR-010 is amended to say so.
- `lifecycle.apply_project`, the application without the owner check, for local
  maintenance; `lifecycle.apply` keeps the check and delegates to it, the same
  pair `plan`/`plan_project` already formed. Both now take a `progress` hook,
  which the script reports per snapshot with `--verbose`.

### Verified

- The migration was applied to a **copy** of the reference workspace — a SQLite
  backup plus a sampled copy of the snapshot files, in a scratch folder; the
  real workspace was opened read-only and never written. 35 snapshots across
  three project sizes, 18.18 GB. The bytes the application returned were exactly
  the bytes the dry run promised, in all three projects. On the large project's
  three biggest, 18,155,341,696 B of snapshots became 316,129,385 B plus
  6,816,623,714 B of blobs, and each file's final size was exactly what `assess`
  had predicted before any write.
- Every compacted snapshot's original bytes were rebuilt from the compact file
  and its blobs, by the report's own code rather than by the code under test,
  and the sha256 compared with the one recorded beforehand: **35 of 35
  identical**. The 32 that are small enough to decode were also compared through
  `read_snapshot`: 32 of 32 identical. The three multi-gigabyte ones cannot be
  decoded, which is the reason ADR-009 gives for compacting by byte ranges.

### Changed

- `REQ-STO-006` moves from `BLOCKED` to `IMPLEMENTED` in the requirement
  register, with this evidence. Applying the migration to the workspace in use
  is the owner's action, not a code gap.
- The `R_storage` threshold is restated, with the owner's approval. It stays
  ≥ 40% for a project whose history dominates its bytes (90.7% measured). For a
  project where it does not, the metric is inverted: the bytes that are **not**
  authoritative — derived views, leftovers and materialized copies — must be at
  most 30% of the project. Measured 27.6% and 19.3%. A ceiling improves as the
  architecture stops duplicating; the old floor could only be met by deleting a
  user's results, which ADR-006 forbids.
- One correction to the PHASE-08 report: the small and medium projects do have
  history snapshots (35 files/5.8 MB and 61 files/16.8 MB), contrary to what it
  says. The conclusion holds and is now measured instead of inferred —
  compacting every snapshot of both returns 0.80 MB (0.40%) and 1.90 MB (0.09%).
- `REQ-PERF-002` stays `BLOCKED`, on the half this does not touch: `S_comp`,
  `CHR` and `ACR` with real engines outside the 1ABE project, and molecular
  dynamics, which does not run in this environment.

## 2026-12-06 — History: the compact snapshot form becomes the default on write (#41)

The first of the four things [#41](https://github.com/mpiress/BioMolExplorer/issues/41)
asks for. Compaction existed since PHASE-07 and reclaimed what was already on
disk; it did not stop the growth, because a new snapshot was still written in
full.

### Changed

- `project_state.snapshot` and `project_state.record`, and with them
  `WorkspaceStore.change`, write the compact form by default: the execution
  JSON goes to a content-addressed blob under `.history/run-stages` and the
  snapshot refers to it. Measured read-only on the reference workspace, the
  same file in both forms: its largest snapshot is **6,922,020,934 B and would
  be 105,400,099 B compact — 98.5% less**, and its five largest pipeline edits
  are 5,616,660,381 B against 105,364,643 B each. The compact cost does not
  grow with the history: all six converge on 105.4 MB, which is the exact mean
  of the 38 compact snapshots the project already holds. Attributed by action,
  the full form accounted for **143.5 GB of the 211.7 GB** in `pipeline` events
  alone, and 206.05 GB of it (97.3%) across all actions.
- The `_compact_runs` marker is now written by `snapshot` itself instead of by
  each caller, so no caller can write a compact state that does not declare
  itself. It stays the first key, which the readers that scan a prefix instead
  of parsing a multi-gigabyte file depend on.
- The `.bme.zip` export asks for the full form explicitly: the archive ships no
  `.history/run-stages` and expands every compact snapshot it carries, so a
  reference in its own manifest would point at a blob it does not carry.
- [ADR-009](docs/adr/0009-project-migration-and-compatibility.md) amended. The
  full form is still read, and compacting a snapshot that already exists stays
  the opt-in `history_snapshots` class, with the user's confirmation.

### Unchanged on purpose

- `caad/`, `wrappers/`, `kernel/` and `pipeline.py` are untouched, so no
  processing identity moves and no checkpoint is invalidated by this change.

## 2026-12-06 — Cache roots: the input views stop copying structures (#40)

The second and largest of the duplications the inventory measured.
Inventory: [cache_roots_inventory_2026-12-05](docs/validation/cache_roots_inventory_2026-12-05/README.md).

### Fixed

- A selected structure was copied into one input view per combination that uses
  it: 1,995.1 MB of `.input-cache` over 439.2 MB of distinct content. The bytes
  now enter a content store inside the cache once and each view is a hard link
  to the read-only object. Measured through the real code path with eight
  combinations: **25,443,608 B become 3,181,305 B on disk (87.5% less)**, and
  the views' own bytes fall to the tables each block writes. The store lives
  inside `.input-cache` so the cache stays the one removable unit that cleanup
  and archiving already treat it as; the 294.7 MB the catalog also holds remain
  a separate decision. Alias: `audit_2026_12_06_issue_40_input_views`.
- A real redocking (Chimera, obabel, Vina) against a read-only hard-linked
  input completed in 306.9 s with the structure byte-identical, which is what
  decided the fix: every engine writes new files under `Prepared/` and none
  writes over a materialized input.

### Changed

- A cleanup simulation promised the size of every file it would delete. A hard
  link frees nothing while its object lives, so it now reports **the bytes the
  removal actually frees**, and an object of the input store is reclaimed
  exactly when no view links it.
- The inventory declares an eleventh root, `input_objects`.

## 2026-12-05 — Cache roots: inventory, and the first duplication removed (#40)

The PHASE-08 report named "redundant cache roots" without saying which or how
much. The ten declared roots are now measured with data, each by the path that
creates it, and the first measured duplication is gone.
Inventory: [cache_roots_inventory_2026-12-05](docs/validation/cache_roots_inventory_2026-12-05/README.md).

### Added

- `scripts/audit_cache_roots.py`: where each cache root is, what it holds, who
  writes it, who reads it, and how much of it something else already holds.
  Read-only: the workspace database is opened with `mode=ro`.
- A guard over the inventory (`tests/test_cache_root_inventory.py`): a module
  that resolves a cache directory or builds a content store must appear as a
  declared owner. It found two roots the first inventory had missed.

### Fixed

- A published receptor entry kept a second copy of bytes the content store
  already held. It is now a hard link to the read-only object, as the consumer
  materialization already was: measured **1,112,735 B less per receptor key
  (42.3%)** on a real redocking of the same pair in both engines, with the run
  time unchanged. What a job restores is still its own writable copy.

### Changed

- The inventory's claim that the storage fixes "move no cache key" is amended:
  `operation_digest` hashes the bytes of every module in an operation's import
  closure, so editing one moves five operations' identities even when the
  computation does not change. Each such fix carries an audited alias; this one
  is `audit_2026_12_05_issue_40_receptor_entry`.

## 2026-12-05 — Scientific artifact architecture complete (#6, PHASE-08)

Final phase of #6: the remaining computational modules migrated to the shared
signature model, the whole pipeline validated with the installed engines, the
Appendix A.5 benchmarks measured and the final report delivered.
Report: [phase_08_integration_2026-12-05](docs/validation/phase_08_integration_2026-12-05/README.md).

### Added

- Every unit-level cache records its reuse decision with the reason, in one
  checkpoint ledger: fingerprints and ADMET descriptors; ligand, receptor and
  structure preparation; Vina, DOCK6 and every calculation checkpoint;
  consensus and pose validation; Amber Score and molecular dynamics; PubChem
  responses and wwPDB chemical definitions. `CHR` and `ACR` come from that
  record instead of an estimate.
- A refused reuse names the component that changed (`parameters.options`,
  `inputs.pose_sha256`, …) instead of reporting a changed key.
- Two guides, in Portuguese and English:
  [reuse, recompute, clean up and migrate](docs/en/reuse_and_cleanup.md) for
  users and [declaring a new block](docs/en/block_contracts.md) for developers.
- A guard over the processing identities (`tests/test_processing_identity.py`):
  a change that moves them fails the suite until an audited alias states that
  the method did not change.
- `scripts/validate_docking.py --dock6-mode`, so a batch of candidates with no
  bound pose can be validated with a real site search.

### Fixed

- An incomplete PubChem property response written by an earlier release failed
  every later run of that query and nothing could replace it. The completeness
  rule now applies on reading as well, so such a response is a miss and is
  fetched again.
- A cached PubChem response that cannot be parsed is a miss instead of an
  exception.

### Unchanged on purpose

- No cache key was rewritten: nothing already computed is recomputed because of
  this work. Measured: 0 canonical stage identities moved between PHASE-07 and
  PHASE-08.
- A workload that reuses nothing pays nothing for the machinery: with reuse
  refused at both levels, this release runs the real-engine validation in
  167.85 s against 169.66 s on the PHASE-07 code, 1.1% faster, three repetitions
  each.
- The consensus methodology (ECR) and every scientific parameter stay as they
  were. The cold and warm passes of the real-engine validation produce
  byte-identical published results.

### Known limits

Listed with their justification in section 20 of the final report: molecular
dynamics and ADMET-AI are not validated with their real engines in this
environment (`sander`/`pmemd` and the ADMET-AI model are not installed);
applying a retention cleanup and forcing one block have no entry point in the
interface (both work through the service); the compact history form is not yet
the default; PHASE-05 to PHASE-07 moved 6, 8 and 7 stage identities without an
audited alias, which recomputes stages whose method did not change.

## 2026-11-26 to 2026-12-04 — Phases 00 to 07 of #6

| Date | Phase | What it delivered | Report |
| --- | --- | --- | --- |
| 2026-11-26 | PHASE-00 (#7) | Architectural assessment, artifact inventory, baseline benchmarks and the requirement register; no production code changed | [report](docs/validation/artifact_architecture_assessment_2026-11-26/README.md) |
| 2026-11-28 | PHASE-01 (#8) | Content, artifact, entity and operation identities; versioned, idempotent catalog migrations | [report](docs/validation/phase_01_identity_catalog_2026-11-28/README.md) |
| 2026-11-28 | PHASE-02 (#9) | One content-addressed store with atomic publication, verified reads and shared read-only materialization | [report](docs/validation/phase_02_content_store_2026-11-28/README.md) |
| 2026-11-28 | PHASE-03 (#10) | Receptor preparation reused across redocking, Vina and DOCK6; refusal by dimension with a recorded reason; validated with real DOCK6 | [report](docs/validation/phase_03_receptor_reuse_2026-11-28/README.md) |
| 2026-11-29 | PHASE-04 (#11) | Deterministic execution plan, resume from validated outputs, single-flight claims with orphan recovery | [report](docs/validation/phase_04_incremental_2026-11-29/README.md) |
| 2026-12-02 | PHASE-05 (#12) | `QueryService`: logical addressing, stable cursor, batch lookup, column projection, selective reading of indexed tables | [report](docs/validation/phase_05_data_access_2026-12-02/README.md) |
| 2026-12-03 | PHASE-06 (#13) | Dashboards served from the data layer, without directory scans; view cache keyed by source content | [report](docs/validation/phase_06_visualization_2026-12-03/README.md) |
| 2026-12-04 | PHASE-07 (#14) | Legacy projects indexed in place, integrity assessment and catalog rebuild, retention classes with a dry run, provenance levels | [report](docs/validation/phase_07_lifecycle_2026-12-04/README.md) |
