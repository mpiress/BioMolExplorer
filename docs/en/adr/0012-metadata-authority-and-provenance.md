# ADR-012 — Scientific metadata authority and provenance

- **Status:** Accepted
- **Date:** 2026-12-04
- **Phase:** PHASE-07 (#14)
- **Requirements:** REQ-PROV-001, REQ-PROV-002, REQ-PROV-003, REQ-INT-001, REQ-INT-002, AC-07-02
- **Authors and reviewers:** Michel

## Context

By PHASE-06 the same fact could be read from four places: the run JSON
(`runs.stages`), the execution manifests, the catalog tables
(`artifact_instances`, operations and their edges) and the files themselves.
The phases that introduced each place said which one was written first. None
said which one wins when they disagree. That matters for recovery (what do we
rebuild from?) and for integrity (what is "divergence" measured against?).

Projects of earlier releases also hold results that cannot be tied to the
software that would compute them today:

- runs written before output hashes existed (`artifact_manifest`);
- runs written before the producing software was recorded
  (`processing_version`, `producer_software`);
- results adopted by the old mtime heuristic, which treated a file newer than
  its inputs as a valid cache hit.

Before this phase the planner reused all of them. A result with no record of
its software can be silently reused after the software changed, which breaks
REQ-PROV-002.

## Alternatives considered

| Alternative | Advantages | Disadvantages |
| --- | --- | --- |
| A — The run JSON is the authority for what a run did; the files and the content store for the bytes; the catalog is derived *(selected)* | One rebuild path; the catalog can be dropped and derived again; the run JSON already exists for every run of every release | The run JSON is large (F-02); deriving the catalog for a large project takes time |
| B — The catalog is the authority | Fast queries are already answered by it | Older projects have no catalog; a corrupted catalog would lose facts that exist nowhere else |
| C — Each fact has its own authority, chosen per table | Fine-grained | Recovery becomes a set of special cases; nobody can say in one sentence what the source of truth is |
| D — Provenance as a score (0–100) | Expressive | No threshold is defensible; the planner needs a decision, not a score |
| E — Three provenance levels decided by what is recorded *(selected)* | Each level maps to one planner decision; derivable from the run JSON | Coarse: two `partial` results can differ in how much is missing |

## Selected solution

### Authority of each fact

| Fact | Authority | Derived copies |
| --- | --- | --- |
| What a run executed: operation, effective configuration, inputs, outputs, status, software | Run JSON (`runs.stages`) | `execution_manifests`, `operations`, `operation_inputs`, `operation_outputs`, `operation_provenance`, `artifact_instances` |
| The bytes of a published result | The file at its recorded path, or the content-store object named by its digest | `content_objects` (size, media type, location) |
| The published digest of a file | The run JSON (`artifact_manifest`, `artifact_records`) | `artifact_instances.content_sha256` |
| The digest of a legacy file observed today | `content_observations` (written by the legacy indexer) | none |
| Uploads and supplied files | `assets` and the file | none |
| History | `project_history` and the snapshot files | none |

Two rules follow:

1. **The catalog is derived.** `recovery.rebuild_catalog` deletes the derived
   rows of a project and derives them again from the run JSON, in one
   transaction. It never edits the run JSON, a file or the store. Integrity
   compares the catalog with the run JSON, never the reverse.
2. **An observed digest is not a published digest.** A digest computed today
   from a legacy file cannot vouch for what was published back then; it can
   only detect a change from now on. Observations live in their own table and
   never fill `content_sha256`.

### Provenance levels

`provenance.assess(stage)` returns a level and its reasons. It is computed from
the run JSON for each stage, and for each succeeded batch of an individual-mode
stage.

| Level | Recorded | Planner |
| --- | --- | --- |
| `full` | Configuration, output hashes, input hashes (or no inputs), software identity | Reuse by cache key |
| `partial` | As `full`, but inputs recorded as paths only | Reuse only through a verification that re-establishes the inputs: the recomputed cache key under the recorded software, the producer's manifests, or an audited policy (`legacy_cache`) |
| `none` | Configuration, output hashes or software identity missing | Never reused automatically |

A stage is as weak as its weakest succeeded batch. Batches of cache contract
version 1 recorded no status; their stage's own manifest and software are
their record. A unit that published nothing on purpose (a recorded skip) has
nothing to hash.

A `none` result stays visible in the results screen. It can still be chosen as
an explicit input, and it is not deleted. When the planner refuses it, the
refusal is recorded as a reuse decision with reason `insufficient_provenance`,
the level and the missing facts. So the user can see why the step ran again.

The gate is applied in every reuse path: `_cached_stage` (including the old
mtime path for runs with no cache key), `_cached_batch`, `_reuse_stage` and
the checkpoint branch of `published_results`.

The level is stored in `operation_provenance` as a derived column and shown by
`ArtifactManager.provenance` (`level`, `level_reasons`).

## Rationale

The run JSON is the only record that exists for every run of every release,
and it is written in the same transaction as the publication (ADR-008).
Choosing it as the authority makes the catalog a cache in the precise sense: it
can be lost without losing a fact.

Levels decided by presence rather than by a score give the planner a decision
it can explain in one sentence. The three facts that make a result `none` are
exactly those without which reuse cannot be checked at all: without the
configuration there is no key; without output hashes there is no way to know
the file is the one published; without the software there is no way to know
the computation would give the same answer today.

## Trade-offs

- Results that the planner used to reuse are now recomputed. On the reference
  workspace, 60 published stages are `none`: 59 in the three deleted projects
  (no software identity recorded) and 1 of 292 in the active project (no output
  hashes); the other 297 are `full`. The audited cache v1 policy
  (`legacy_cache`) keeps the results it covers reusable.
- Deriving the catalog of a large project reads its whole run JSON. A rebuild
  is a repair, not a routine operation.

## Scientific implications

No result changes value. Some steps that used to be skipped run again, which
can only replace an unverifiable result by one computed by the current
software. The recorded decision says which and why.

## Migration implications

Schema version 3 adds `operation_provenance`, `content_observations` and
`lifecycle_actions`. All three are additive, and the first is filled lazily by
`backfill_operations` and by the legacy indexer (ADR-009).

## Validation requirements

- `tests/test_lifecycle_integrity.py` (`ProvenanceLevelTests`): each level and
  reason, batches, recorded skips, the refusal decision.
- `tests/test_stage_cache.py`: a legacy result without output hashes is kept
  and visible but not adopted; the decision is recorded.
- `tests/test_lifecycle_integrity.py` (`IntegrityAndRecoveryTests`): each
  injected fault is detected; the rebuild restores a consistent catalog
  without writing a file, and is a fixed point.
- `tests/test_docking_completed_reuse.py`, `tests/test_redocking_completed_reuse.py`,
  `tests/test_result_persistence.py`: results with full provenance and the
  audited cache v1 remain reused.

## Deviations from the reference specification

- Gaps found while observing legacy files are recorded in
  `content_observations` (state `missing` or `unreadable`) and mirrored in
  `catalog_backfill_issues`, not in `artifact_migration_issues`. That table
  holds pipeline references and is rewritten by `migrate_project_references`;
  a file gap is not a reference.
