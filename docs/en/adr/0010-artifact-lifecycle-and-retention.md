# ADR-010 — Artifact lifecycle and retention

- **Status:** Accepted
- **Date:** 2026-12-04
- **Phase:** PHASE-07 (#14)
- **Requirements:** REQ-MIG-003, REQ-STO-005, REQ-STO-006, REQ-INT-001, AC-07-03
- **Authors and reviewers:** Michel

## Context

PHASE-00 measured where the disk of the reference workspace goes:

- history snapshots with the full run JSON in every event, 211.7 GB in 463
  files (F-01);
- deleted projects kept on disk with no retention policy, about 2.6 GB in four
  projects (F-09);
- a project location pointing to a folder that no longer exists (F-15).

The only deletion available before this phase was `clear_results`, which
removes the results of a project or stage. Derived caches, orphaned
content-store objects and the leftovers of interrupted operations had no
cleanup at all.

A cleanup that deletes a supplied input, a final result or the content a
history snapshot needs destroys scientific work that may not be reproducible.
The cleanup therefore has to know what is protected before it knows what is
reclaimable.

## Alternatives considered

| Alternative | Advantages | Disadvantages |
| --- | --- | --- |
| A — Protected set computed on every plan, reclaimable classes, dry run with a digest, confirmed application through the result-transaction journal *(selected)* | The user sees exactly what goes; a project that changed in between is refused; crash-safe | Each plan reads every run JSON of the project |
| B — Reference counts stored in the catalog and decremented on delete | Cheap plans | One missed decrement deletes protected content; the catalog is derived (ADR-012) and cannot be trusted for deletion |
| C — Time-based expiry of everything not touched in N days | Simple | Final results are rarely touched; it would delete them |
| D — Delete deleted projects immediately | Reclaims F-09 | A deletion cannot be undone; there is no retention window |

## Selected solution

### What is never deleted

The protected set is computed on every plan from the authorities (ADR-012):

- uploads and supplied files (`assets`), and supplied results of earlier
  releases that have no library entry (`lifecycle.protected_originals`, also
  used by `clear_results`);
- every path that any run JSON mentions (published results, retrieved inputs,
  input manifests, logs), for every run including active ones, and every path
  the catalog indexes or the legacy indexer observed. A referenced directory
  protects everything below it, and a path is also matched through its tail
  after `/runs/<run id>/`, so a project folder moved by an earlier release
  keeps its protection;
- history content that a snapshot refers to;
- `.exports`, and the computation checkpoints of `calculation_cache` and
  `preparation_cache`, which are reusable scientific work.

### Reclaimable classes

| Class | Default | What |
| --- | --- | --- |
| `derived_views` | Yes | `.biomolexplorer/cache/views` and `cache/result-index`, rebuilt on demand |
| `input_views` | Yes | `.input-cache` entries no run references |
| `orphaned_objects` | Yes | Content-store objects no catalog row uses or registers |
| `interrupted_leftovers` | Yes | `.clear-*`, `restore-*`, `.cleanup-*` folders with no live journal; `pending-*` and `.compact-*` temporaries |
| `orphaned_history` | No | History blobs no snapshot refers to (reads every snapshot) |
| `history_snapshots` | No | Full-form snapshots rewritten in the verified compact form (ADR-009) |
| `materialized_inputs` | No | Input copies inside run folders that no run references |
| `unreferenced_run_files` | No | Other intermediate files of finished runs that no run references |

The default policy only selects derived data and leftovers. The other classes
appear in the dry run with their sizes, and are applied only when the user
selects them.

### Two calls

`lifecycle.plan(store, token, project_id, classes)` is the dry run. Only the
owner can call it. It returns, per class, the number of files, the bytes, up
to 20 examples, the size of the protected set, and a SHA-256 of the exact list.

`lifecycle.apply(store, token, project_id, digest, classes)` computes the plan
again and refuses if the digest differs or a run is active. It then:

1. compacts the selected snapshots one by one (each replace is atomic and
   verified, so no journal is needed);
2. moves every other listed file into `.history/.cleanup-<id>` through a
   `ResultTransaction` with scope `lifecycle` (ADR-008). The database commits,
   then the staging folder is removed. An interruption on either side of the
   commit is recovered on the next open;
3. records the action in `lifecycle_actions` and writes an audit file to
   `.history/cleanup/<id>.json` with the full list.

`clear_results` uses the same protected originals and records its own actions
(`clear_results`, `remove_results`) in `lifecycle_actions`.

### Deleted projects

Releases before the current deletion flow only marked a project as deleted.
`lifecycle.deleted_projects` lists the owner's projects in that state, with
their size and age. A project is eligible after a retention of 30 days, counted
from its last update. `purge_deleted_projects` requires the digest of that dry
run, and removes the folder and rows of each eligible project through the
pending-deletion journal of `project_folders`.

### Integrity

`integrity.assess` is the read-only counterpart: it reports missing content,
hash mismatches, orphaned objects, dangling references and locations, catalog
divergence and interrupted transactions, with a severity for each. It repairs
nothing. `WorkspaceStore.integrity_report` exposes it to the project owner, and
`scripts/catalog_maintenance.py assess` runs it on a database opened with
`mode=ro`.

## Rationale

Computing the protected set from the authorities on every plan means that a
bug in the catalog cannot cause a deletion. The worst a derived-table error can
do is protect too much. The digest closes the gap between what the user saw
and what is deleted. Going through the existing journal reuses a recovery path
that PHASE-02 already tests.

## Trade-offs

- A plan reads every run JSON of the project: seconds on the large reference
  project. Cleanup is occasional, so this is accepted.
- `orphaned_history` and `history_snapshots` read every snapshot. They are
  opt-in for that reason.
- Deleted projects are purged only on request; nothing runs on a timer.

## Scientific implications

Nothing a run refers to can be deleted. A cleanup that removes a derived view
or an input view only costs time the next time it is needed.

## Migration implications

`lifecycle_actions` is added by schema version 3. Journals written before this
phase have no scope and are read as `results`.

## Validation requirements

- `tests/test_lifecycle_integrity.py` (`LifecycleTests`): for several random
  populations, the listed files are exactly the removed files, protected files
  keep their bytes, a stale digest removes nothing, the action is audited, a
  second plan is empty; owner-only plans; active runs block the application.
- `tests/test_lifecycle_integrity.py` (`SnapshotCompactionTests`,
  `DeletedProjectRetentionTests`).
- `tests/test_clear_all_results.py`, `tests/test_md_result_deletion.py`.
- The read-only assessment and dry run on the reference workspace
  ([report](../../validation/phase_07_lifecycle_2026-12-04/README.md)).

## Deviations from the reference specification

- Protection is computed from references, not stored as reference counts
  (alternative B). The issue asked for reference counting from catalog edges;
  the edges are used, but as part of the protected set and not as counters.
- Applying a cleanup is an owner action in the application. The script only
  prints the dry run.
- **Reviewed in PHASE-08 (#15):** in the current checkout, `lifecycle.apply` is
  called by no path of the application — only by the tests. The dry run is
  available through `scripts/catalog_maintenance.py plan`; the owner's
  application, described above, still has no entry point in the interface. The
  mechanism (two steps, digest confirmation, protected set, journal and audit)
  is implemented and covered by property tests; what is missing is the wiring to
  the interface. The result cleanup that does exist in the interface ("Remove
  all results" and "Clear all") is the earlier `result_files` flow, and it does
  not apply this ADR's retention classes.

  **Amendment of 2026-12-08 (#77): two leftovers no class reached.** The classes
  of this decision operate **inside** a project's folder, which left two things
  outside every maintenance. The first is the database: deleting rows does not
  return space, because SQLite keeps the free pages until a `VACUUM`, and no
  path of the product ran one -- whoever deleted many results kept the file at
  its peak size. `plan-vacuum` and `vacuum` now offer it through the same two
  steps, with the dry run's digest, a check that temporary space of the order of
  the database is available, and the row count of every table before and after.
  It does not run by itself, and the dry run is what shows why: after the
  reconciliation below, the reference workspace held 177 free pages, 724,992 B
  -- rewriting 7.6 GB to return that is not justified, and now that is visible
  before asking. `auto_vacuum=INCREMENTAL` was considered and left out:
  switching it on an existing database requires a full `VACUUM` of its own and
  makes every page of the database carry pointer-map overhead; the dry run
  reports the current mode and the cost, and the switch is not made.

  The second is `project_locations`. `plan-locations` and `reconcile-locations`
  classify each project and treat each case for what it is. Removing only the
  row of a deleted project whose folder is gone does **not** fix the diagnosis:
  resolution falls back to the default path, which is absent as well, and the
  `dangling_location` simply moves -- so the project's rows go, through the same
  `purge_rows` the deletion flow uses, since a logically deleted project with
  nothing on disk has nothing to keep. A project whose folder exists but has no
  row gets one, so resolution stops depending on the fallback. A project that is
  **live** and whose folder vanished is only reported: that is the owner's
  decision.

  And a rule the measurement imposed: with no row and nothing at the default
  path, **nothing is removed**. That reading is indistinguishable from the one a
  copy of the database produces, where the fallback lands inside the copy, which
  holds no files -- this issue's first dry run, against a copy, proposed purging
  a project whose data was intact. Only a recorded row naming an absent folder
  is an unambiguous statement about the workspace in front of us. Applied to the
  reference workspace, with authorization and a backup: the integrity assessment
  went from 1 error to **zero**, of the 18 it started with. See
  `docs/validation/workspace_maintenance_2026-12-08`.

  **Amendment of 2026-12-09 (#85): an artifact another step rewrote in its
  producer's folder.** ``perform_redocking`` used to write ``pdb_codes.csv`` into
  the folder it read the complexes from, and that folder is the artifact folder
  of whoever retrieved the structures. It wrote the index down to the pairs that
  survived preparation, so **a single failed preparation truncated the
  producer's own table**, and the producer's manifest was never re-recorded.
  Since a unit whose manifest does not match is never reused again, 57 units of
  the reference workspace became unreusable over three files. The wrapper no
  longer writes there: it gives the index back exactly as it found it, on
  failure too. That stops new damage and does not undo what is already recorded.

  ``plan-artifact-repair`` and ``repair-artifacts`` are the undo, through the
  same two steps. The decision that matters is to **restore rather than bless**:
  re-recording the manifest against whatever is on disk would make the units
  reusable while writing the damage into the record as if it were the producer's
  output. Instead the table is rebuilt from the two intact files beside it --
  ``ligand_candidates.csv`` and ``retrieval_report.json``, which the same
  execution wrote and nothing ever rewrote -- through the producer's own
  selection rule and its own writer, and it is accepted **only** when its sha256
  equals the digest the damaged units recorded. A restoration is proved, not
  argued. The units that recorded the *damaged* bytes are the other half of the
  same defect -- a stage re-records its manifest on every reuse, so the stages
  are what carried the truncated file -- and their entries move to the restored
  digest in the same step.

  And a second rule the measurement imposed, as in #77: matching the digest is
  not enough. Of the three files of the reference workspace, one held two rows on
  disk that the reconstruction cannot account for, one of them the structure
  published in that very folder; the digest matched all the same. Restoring there
  would discard data, so **a repair that would lose rows is not a repair**: only
  a file whose content is a subset of the reconstruction is restored. The dry run
  on the reference workspace: 38 of the 57 units become reusable again with 76
  entries re-recorded, and 19 stay reported for the owner to decide.

  **Applied on the reference workspace on 2026-12-10, with authorization and a
  backup:** the dry run against the real database reproduced exactly the
  digest of the one reviewed on a copy, which is the best assurance that
  nothing changed along the way. Two files were restored (674 B with 34 rows
  and 78 B with 2 rows) and 76 recorded entries moved to the restored digest.
  Measured by an independent census, not by the tool's own report: reusable
  units went from 1,981 to **2,019**, and divergent ones from 57 to **19**.
  The 19 that remain are the file that would lose rows, untouched and byte
  for byte identical to the backup, as the rule above requires. The action is
  in `lifecycle_actions` with its plan digest. See
  `docs/validation/artifact_repair_2026-12-09`.

- **Amendment of 2026-12-10 (#89): the "read-only" handoff became read-only.**
  Criterion 4 of #85 asked for a test proving that a consumer **cannot** change
  the artifact folder of a finished result, *or* that the change is detected and
  named. The amendment above delivered the second branch: it fixed one writer
  and built the maintenance that names the damage. This one addresses the class.

  `Pipeline._materialize_inputs` hands a consumer its input in one of three
  ways. `redocking` and `prepare_structures` get a **copy**, precisely because
  the legacy routine filters and deletes files in its input directory;
  structures are **materialized** under `.input-cache`; and a single table
  identical to the producer's artifact is handed over **by reference** -- the
  consumer's `base_input_path` *is* the producer's artifact folder. The comment
  there read `A read-only handoff references the original artifact` and nothing
  made that true. It is the handoff of `admet`, `fingerprints`, `similarity`,
  `graphs`, `retrieve_pubchem` and `expand_similar_compounds` whenever a block
  reads one file, which is the common shape of a linear pipeline.

  **Why it is not a file permission.** Measured, not assumed: the product's own
  publication path -- a temporary file in the same folder and `os.replace` --
  overwrites a `0444` artifact without any error, and the file even comes out
  with the temporary's mode. `os.replace` needs write permission on the
  *directory* and knows nothing about the mode of the file it replaces; that is
  why the `pdb_codes.csv` of #85, which was `0444`, was rewritten all the same.
  Making the *folder* read-only would refuse the write and break the pipeline,
  because a consumer legitimately **creates** files inside the folder it reads
  the complexes from (`Prepared/`). The line that matters is between creating
  and overwriting, and that distinction the file system cannot make.

  **The rule.** `artifact_barrier` is armed only while a scientific operation
  executes, in the worker process: inside a folder the operation does not own, a
  file that was already there may not be overwritten or removed; creating a new
  file stays allowed; and inside the operation's own output there is no
  restriction. The owner **is not a consumer** and is never armed -- the ligand
  curation (`result_files.set_pdb_ligands`) rewrites `pdb_codes.csv` on purpose
  and re-records the manifest in the same transaction, the maintenance above
  restores bytes against a proof, and the publication renames run in the
  interface process.

  **Two lines, because one is not enough.** The refusal holds at the product's
  write seam (`storage.py`, where `kernel.fileHandling` publishes and where the
  write of #85 went). A write that reaches the bytes by another route -- a raw
  `open`, an external engine, `shutil` -- cannot be refused there, so the
  barrier also takes a `stat` census of the folders it watches when it is armed
  and compares it when the operation returns: the stage fails naming the file
  **before** the result is recorded in the catalog, instead of leaving a
  divergence for a later audit to find. The declared limit:
  `content_store.clone_or_copy` was left without the question on purpose,
  because editing it would move the identity of fourteen operations, and the
  census covers that case.
