# ADR-007 — Unified data access interfaces

- **Status:** Accepted
- **Date:** 2026-12-02
- **Phase:** PHASE-05 (#12)
- **Requirements:** REQ-API-001, REQ-API-002, REQ-API-003, REQ-API-004, REQ-API-005, REQ-CAT-003, AC-05-01, AC-05-02, AC-05-03, AC-05-04, AC-05-05
- **Authors and reviewers:** Michel

## Context

The result readers are correct, and they are addressed physically: a run, a
stage and a file name. That is what ties each screen to the storage layout.

| Reader | What it serves | Policy |
| --- | --- | --- |
| `CompoundTables` | Compound tables | Only summary and integrated tables; searches the code and the SMILES; audited curation |
| `DockingResults` | Docking and consensus | Only each batch's summary table; per-row footprint availability |
| `ResultTables` | Any other published CSV | Searches every column; read-only |
| `ResultIndex` | Pages of tables of 512 KiB or more | Ordinals, missing values last, ties in original order, stamp verified |

The PHASE-01 catalog already answers *which artifact this is*: by entity, by
content, by producer and by lineage. The PHASE-02 `ArtifactManager` already
resolves an occurrence to hash-verified content. What was missing was the layer
joining the two: asking by occurrence or by entity and receiving the rows the
reader would serve.

The PHASE-00 assessment left two items for this phase: resolve references in
the access layer before changing how `artifact_records` are written (F-02), and
the read projection of every run (F-14), present for 23 of 52.

## Alternatives considered

| Alternative | Advantages | Disadvantages | Evidence |
| --- | --- | --- | --- |
| A — A query service translating a logical address to the existing reader *(selected)* | No duplicated parsing; equivalence by construction, verified on real projects; each reader's authorization still applies | The service inherits the readers' limits, for example substring search | REQ-API-005 |
| B — A new read layer over the index, without the readers | A single implementation | Would duplicate parsing and exposure policies; equivalence would become a promise to test rather than a property | Issue: "wrap, do not duplicate" |
| C — Keyset pagination on the sort column's value | Stable under insertions in the middle | A CSV changes as a whole (append, curation); a value keyset would hide the version change instead of reporting it, and would require reimplementing the ordinal contract | `ResultIndex` contract |
| D — Positional cursor pinned to the content version *(selected)* | The ordinal contract makes the order total, so the position is a key; a change is reported, never absorbed | A change between pages forces a restart | `StaleCursor` |

## Selected solution

`data_access.QueryService`, in three layers.

### Artifact repository

| Call | Answer |
| --- | --- |
| `artifacts(entity=… \| content=… \| producer=…)` | Catalog occurrences (REQ-CAT-003) |
| `content(occurrence)` | A path whose hash was verified against the catalog, from the content store or from the publication (`ArtifactManager.resolve`) |
| `provenance(occurrence)`, `lineage(occurrence, direction)` | Producing operation, inputs, software, upstream or downstream lineage |
| `locate(occurrence)` | The physical address — **the only function that knows runs, stages and files exist** |

### Tables

| Call | What it adds to the reader |
| --- | --- |
| `table(occurrence, offset, limit, query, sort_by, ascending, columns, cursor)` | Logical address, column projection and cursor; the rest is the reader's page |
| `rows_by_id(occurrence, identifiers)` | Exact batch lookup, in the order asked; refuses more than 100 identifiers instead of truncating |
| `remove_row(occurrence, index, expected_version)` | The reader's audited curation, addressed logically |

The reader is the one the interface uses for the stage (`ui/stage_results.py`):
`DockingResults` for `docking_vina`, `docking_dock6` and `consensus`;
`CompoundTables` for the compound tables it authorizes; `ResultTables` for any
other CSV. The choice is cached against the run's revision.

**The cursor.** With missing values last and ties in original order, the order
of a view is total and fixed by the content version, the search and the sort;
the position in that order is therefore a key. The cursor carries the
occurrence, the version (SHA-256 of the CSV), the search, the sort and the
position. A page served from another version raises `StaleCursor`: an append or
a curation between two pages is **reported**, and no row is silently skipped or
repeated.

### Scientific queries

| Call | Source |
| --- | --- |
| `compounds(target=…, source=…)` | Compound tables of retrieval stages, by search term and by source (`chembl`, `pubchem`, `import`); returns occurrences to page |
| `docking_scores(compound, receptor=…, engine=…)` | Rows of docking tables mentioning the compound |
| `consensus_rows(compound, receptor=…)` | Rows of consensus tables |
| `poses(compound, receptor=…)` | Docking rows with a conformer file, with ordinal and version, which is what `DockingResults.pose` takes |
| `entity_rows(compound, operations, where)` | The shared mechanism: the catalog says which tables mention the compound and each table's reader returns the rows |

Every query by compound is **exact**: the readers search by substring
(`CHEMBL1` also finds `CHEMBL10`), so the search pages are walked to the end and
only exact matches are kept. Bounded results say whether they are complete.

Molecular dynamics pairs and results, and graph nodes and communities, have
their interface defined here, but their implementation goes to PHASE-06: their
only consumers are the dashboards, whose data retrieval is the subject of
ADR-011, and `MDResults.pairs` is already authorized per stage.

### Authorization

Every call checks membership and role before touching the catalog; reading the
table checks again, in the reader. Editing requires the editor role, checked by
the reader before anything is read. A table that is read-only for its stage
stays read-only.

### Read projections (F-14)

`result_catalog.backfill_projections` builds the projection of runs that were
never opened since projections exist, with a per-call budget. It is idempotent
and resumable, only reads the authoritative JSON and leaves active runs to the
executor. It does not run when the workspace opens: a large run costs seconds,
and that must not block opening.

**Amendment of 2026-12-08 (#76).** Resuming was not enough. An exception on a
single run propagated and stopped the whole backfill: the caller got nothing —
not even the list of what had already been built, nor the id of the run that
failed — and since the obstacle is deterministic, repeating the command stopped
at the same run forever, so one unreadable run blocked every run after it. The
run that fails is now recorded in a refused list, with its reason, and the
backfill finishes the rest, as `rebuild_catalog` already does with
`unreadable_runs`. The return carries both lists. A database error is **not**
caught: swallowing it per run would report a backfill that did nothing as a
backfill that found everything unreadable.

## Rationale

Equivalence with the readers (REQ-API-005) is the phase's strongest
requirement, and the only way to guarantee it without a promise is not to
reimplement reading. The service translates addresses and delegates. In
validation it returned, page by page, the same as the reader on the four
reference projects, and the reader returned the same as the source file.

Layout independence (REQ-API-002) comes from concentrating the physical address
in `locate`. Moving the content and updating the catalog changes no answer to
any question; the real-project validation does exactly that, because it
reproduces each run under another root.

## Trade-offs

- The service inherits the readers' substring search. The exact query walks the
  search pages; it costs more on very common codes, and the bounded result says
  when it is incomplete.
- A cursor does not survive a change to the table. That is deliberate: the
  alternative is serving pages of different versions without warning.
- The measured cost of the service over the reader is about 2 ms per page (one
  indexed catalog query, plus the choice of reader), whatever the size of the
  run. This depends on the run's revision coming from the `runs_metadata`
  index: read from the `runs` row, it walks the run's JSON and cost about
  100 ms on a 733 MB run.
- MD and graph go to PHASE-06, documented above.

## Scientific implications

None. Values, order and totals are the reader's, which reads the authoritative
CSV; validation also compares with the source file and its SHA-256.

## Migration implications

No write changes. Read projections are derived and disposable; the backfill
only creates them where missing. Changing how `artifact_records` are written
(F-02) can now be done in a later phase, because reading by occurrence no longer
depends on the copies.

## Validation requirements

- `tests/test_data_access.py`: equivalence with each reader, cursor and
  concurrent append, measured selective loading, layout change, authorization
  (non-member, reader trying to edit, revoked access), scientific queries and
  projection backfill.
- `scripts/benchmark_data_access.py`: golden equivalence and `R_query` on the
  reference projects, with the query plans of the real catalog
  ([report](../../validation/phase_05_data_access_2026-12-02/README.md)).
- The full suite passes with no new failure.

## Deviations from the reference specification

- The issue asks for keyset pagination. The cursor is positional within a
  version; by the ordinal contract, the position is the key, and the version in
  the cursor gives the stability a keyset would, with the advantage of
  reporting the change.
- MD and graph: interface defined, implementation in PHASE-06, for the reason
  above.
- Wiring the results screen to the service is also PHASE-06; in this phase the
  interface still calls the readers directly.
