# ADR-009 — Project migration and backward compatibility

- **Status:** Accepted
- **Date:** 2026-12-04
- **Phase:** PHASE-07 (#14)
- **Requirements:** REQ-MIG-001, REQ-MIG-002, REQ-MIG-004, REQ-PROV-003, AC-07-01, AC-07-04
- **Authors and reviewers:** Michel

## Context

Every project created before PHASE-01 has results without a catalog entry, and
many runs have no artifact descriptors (`artifact_records`). Earlier phases
already derive what they need lazily when the workspace opens:

- `artifact_registry.backfill` writes descriptors and execution manifests;
- `semantic_references.migrate_project_references` rewrites pipeline
  references and keeps the ambiguous ones in `artifact_migration_issues`;
- `naming_migrations` reads legacy names (`B01__…`);
- `legacy_cache` verifies cache contract version 1 under an audited policy.

The opening does not read the bytes of files whose run recorded no digest.
Hashing them reads every such file, and the reference workspace holds hundreds
of gigabytes. Exporting a project also wrote every file once per name, even
when several names had the same content.

The two test investigations left open by earlier phases were part of this
migration:

- **I1:** results of cache v1 were recomputed although their policy allowed
  them. The test policy recorded operation digests that no longer matched the
  code, so the tests now build the policy from the current digests and
  runtime. A new test proves that a changed operation is recomputed.
- **I2:** a pipeline saved by an earlier release referred to a batch output as
  `NNN_label/…`, while the current layout is `individual/NNN_label___action/…`.
  `artifact_choices.legacy_batch_selector` translates the old selector when
  the match is unique, and the reference is rewritten to the current form.

## Alternatives considered

| Alternative | Advantages | Disadvantages |
| --- | --- | --- |
| A — Index in place, observe content on request, adopt into the store only on request *(selected)* | Nothing moved or rewritten; each step can be repeated; the user decides when to pay the I/O | Two kinds of digest (published and observed) to keep apart (ADR-012) |
| B — Copy every legacy file into the content store on first open | Uniform storage afterwards | Doubles the disk use of large projects on filesystems without copy-on-write; hours of I/O at the first open |
| C — Rename legacy files to the current scheme | One naming scheme | Breaks paths recorded in run JSON, history snapshots and the user's own notes |
| D — Archive format v2 with content-addressed `objects/` *(selected)* | Each content stored once; the manifest stays the authority for names | Older releases cannot read v2 archives |

## Selected solution

### Legacy indexing

`legacy_index.index_project(store, project_id, adopt=False, batch=500, progress=None)`:

1. **Runs.** Descriptors and execution manifests for runs that have none
   (`artifact_registry.backfill`), then operations, edges and provenance
   levels (`artifact_catalog.backfill_operations`), limited to the project.
2. **Content.** Each indexed file with no recorded digest is hashed where it
   is. Its digest, size and mtime are stored in `content_observations`, never
   as the published digest (ADR-012). A missing or unreadable file is stored
   with that state and mirrored in `catalog_backfill_issues` for review.
3. **Adoption** (off by default). Content whose recorded digest verifies is
   registered in the project's content store through
   `ArtifactManager.register_many`. A refusal is reported; the file stays.

The function is idempotent and resumable. Step 1 skips runs already described,
and step 2 skips occurrences already observed. Step 2 also commits every
`batch` files, so an interruption loses at most one batch. Progress is
reported as `{phase, done, total}` events.

Step 1 adds descriptors to the run JSON of runs that had none, as every open
already does. No scientific file is moved, renamed or rewritten; the tests
compare the bytes and mtimes of every file before and after.

### History snapshots

Releases before 0.2.0 (commit `4b1249a`, 2026-11-12) wrote the full run JSON
in every history snapshot (F-01: 211.7 GB in 463 snapshots). A snapshot can be
several gigabytes, more than a process can decode.
`history_compaction.compact` rewrites one snapshot in the compact form that
the current release already reads:

- a tokenizer walks the file through `mmap` and finds each run's `stages`
  array without decoding it;
- the literal bytes of each array become a content-addressed blob under
  `.history/run-stages`, referenced with `source_root_json = "@project"`, so
  `read_snapshot` translates nothing;
- the compact file plus its blobs must reproduce the SHA-256 of the original,
  and the compact file must decode, before the original is atomically
  replaced. Arrays of 1 KiB or less stay inline.

Compaction is offered by the lifecycle (ADR-010) as the opt-in class
`history_snapshots`; nothing compacts a snapshot without the user's
confirmation.

### Export and import

`.bme.zip` version 2 stores each distinct content once under
`objects/<sha256>`. The manifest maps every file name to its digest, size and
mtime, and lists the objects. Import accepts versions 1 and 2, checks every
entry's digest once, and restores each name from its object. Objects restored
into the project's content store are made read-only, as the store requires.
`export_project(..., version=1)` still writes the old format for an older
release.

### Compatibility statement

| Origin | Opens | Results visible | Reused automatically | Notes |
| --- | --- | --- | --- | --- |
| Projects of releases before PHASE-01 (no `artifact_records`) | Yes | Yes | Only with `full` or `partial` provenance (ADR-012) | Descriptors derived on open |
| Legacy names `B01__…` and batch selectors `NNN_label/…` | Yes | Yes | As above | Translated when unique; ambiguous references kept in `artifact_migration_issues` |
| Cache contract v1 | Yes | Yes | Under the audited `legacy_cache` policy | Verification is read-only |
| History snapshots in the full form (before 0.2.0) | Yes | — | — | Rollback reads both forms; compaction is opt-in |
| `.bme.zip` version 1 | Imported | Yes | As above | Exported on request |
| `.bme.zip` version 2 | Imported by this release onwards | — | — | Older releases reject it by version |

## Rationale

Indexing in place costs only reads, and it keeps every path that history, run
JSON and the user's notes recorded. Separating observation from adoption lets
the user hash a project without doubling its disk use. Compacting snapshots
byte for byte, with a hash check before the replace, is the only form of
history migration that loses nothing, and the PHASE-00 risk register asked
for exactly that.

## Trade-offs

- Observed digests can detect future changes but cannot raise a result's
  provenance level, so legacy results with `none` stay `none`.
- A v2 archive cannot be opened by a release older than this one.
- Hashing a large project is long; it is resumable and reports progress.

## Scientific implications

None on values. The I1 fix restores reuse that the policy already allowed. The
I2 fix resolves a reference that previously failed. Neither changes what a
computation produces.

## Migration implications

Schema version 3 is additive. No file is moved or rewritten by indexing.
Snapshot compaction rewrites only snapshots the user selects, and leaves
each one either as the original or as a verified equivalent.

## Validation requirements

- `tests/test_lifecycle_integrity.py` (`LegacyIndexingTests`): indexing in
  place with byte and mtime comparison, idempotence, resumption after an
  interruption, missing files recorded, projects with and without descriptors
  and with legacy names reopened and still accessible.
- `tests/test_lifecycle_integrity.py` (`SnapshotCompactionTests`): exact round
  trip, rollback after compaction, a failed verification leaves the original.
- `tests/test_lifecycle_integrity.py` (`ArchiveTests`) and
  `tests/test_project_portability.py`: v2 deduplication, round trip, v1
  import, corrupted archives of both versions rejected, two projects sharing
  content imported into one workspace.
- `tests/test_result_persistence.py` and `tests/test_analysis_origins.py`: I1
  and I2.

## Deviations from the reference specification

- Import does not deduplicate across projects of the target workspace: each
  project keeps its own content store (ADR-003). The archive itself is
  deduplicated.
