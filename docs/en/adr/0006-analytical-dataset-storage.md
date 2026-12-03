# ADR-006 — Analytical dataset storage

- **Status:** Accepted
- **Date:** 2026-12-02
- **Phase:** PHASE-05 (#12)
- **Requirements:** REQ-API-003, REQ-ENG-006, REQ-PERF-002, AC-05-02, AC-05-04, AC-05-05
- **Authors and reviewers:** Michel

## Context

The platform's scientific tables are CSV: retrieved compounds, ADMET
properties, docking scores, consensus, similarity. CSV is the
**authoritative** format: it is what the user exports, what `.bme.zip` packages
carry, and what each stage's manifest verifies by hash.

For tables of 512 KiB or more, `result_index.ResultIndex` already keeps a
**disposable** SQLite index in `.biomolexplorer/cache/result-index/`, with row
ordinals, up to eight search and sort views, and a check of the file stamp on
every call. Below the threshold, `CompoundTables` reads the file and keeps an
in-memory view.

The issue asks for two decisions, based on measurement:

1. Is a columnar or derived format, such as Parquet, justified? It would require
   `pyarrow`, a new dependency, and REQ-ENG-006 only admits a new dependency
   with a measured benefit.
2. Should `ResultIndex` also cover tables below 512 KiB?

`pyarrow`, `duckdb` and `polars` are absent from the environment; `pandas`
2.1.4 is present.

### Measurements

`scripts/benchmark_analytical_storage.py` opens the workspace read-only, picks
one real table per size class, copies it to a probe folder and measures there
(median of 5 repeats;
[storage.json](../../validation/phase_05_data_access_2026-12-02/storage.json)):

| Class | Size | Rows × columns | Build the index | Page from the index (first / sorted / deep / search) | Read and sort the whole CSV |
| --- | --- | --- | --- | --- | --- |
| large | 10.4 MB | 2,390 × 139 | 0.488 s | 0.9 / 1.0 / 0.8 / 1.0 ms | 71.8 ms |
| threshold | 502 KB | 211 × 100 | 0.198 s | 0.6 / 0.7 / 0.7 / 0.7 ms | 3.5 ms |
| small | 122 KB | 30 × 49 | 0.183 s | 0.6 / 0.7 / 0.6 / 0.6 ms | 0.6 ms |
| tiny | 20 KB | 4 × 49 | 0.183 s | 0.2 / 0.3 / 0.3 / 0.4 ms | 0.1 ms |

And across the whole workspace:

| | Files | Bytes |
| --- | --- | --- |
| CSV of 512 KiB or more (already indexed) | 463 | 1.45 GB |
| CSV below the threshold | 4,570 | 200 MB |
| Building the index of every table below the threshold | — | ~837 s (0.183 s each) |
| Space of that index (measured ratio 3.47×) | — | ~694 MB |

## Alternatives considered

| Alternative | Advantages | Disadvantages | Evidence |
| --- | --- | --- | --- |
| A — Keep CSV authoritative and the current `ResultIndex`, with the 512 KiB threshold *(selected)* | No new dependency; sub-millisecond pages already on the largest tables; nothing to migrate | The index takes about 3× the CSV it indexes | Table above |
| B — Derived Parquet with `pyarrow` | Columnar reads and compression | A new dependency with no latency to remove: the indexed page already costs 0.8–1.0 ms; a second derivative to keep coherent with the CSV and the index | REQ-ENG-006 |
| C — Index every table, no threshold | One read path | Below the threshold the index is **slower** than reading the file (0.18 s to build against 0.1–3.5 ms to read); ~837 s and ~694 MB for gains of at most 3 ms per query | Table above |
| D — Lower the threshold to somewhere between 120 KB and 512 KiB | Middle ground | At the threshold class, reading and sorting the file takes 3.5 ms; building the index takes 57 times that, and the build only pays for itself after dozens of distinct queries on the same version | Table above |

## Selected solution

1. **CSV stays authoritative.** No columnar format is introduced and `pyarrow`
   does not enter the dependencies.
2. **`ResultIndex` remains the only derivative**, disposable, outside the
   scientific artifacts, and still restricted to tables of 512 KiB or more
   (`MIN_INDEX_BYTES`). Below the threshold, direct reading with an in-memory
   view continues.
3. Reassessment is **by measurement, not by assumption**: the same script
   measures both questions again. A columnar format comes back to the table if
   the indexed page of the largest table goes above 100 ms, or if a query
   appears that aggregates columns across many tables — something no current
   reader does.

## Rationale

What a columnar format would solve is reading few columns of a large table.
That is already solved another way: the index serves a page of 25 rows in under
1 ms, sorted or not, shallow or deep, on the largest real table measured, while
reading and sorting the whole file takes 72 ms. There is no latency to justify
the dependency REQ-ENG-006 asks about.

The threshold is justified by the shape of the cost. Building the index is
almost constant (about 0.18 s), dominated by the lock, the schema and the
commit, not by size. Below 512 KiB, reading the whole file costs 0.1 to 3.5 ms.
Indexing those tables would make each one's first query 50 to 1,800 times
slower in order to save, later, a few milliseconds the user cannot see.

## Trade-offs

- The index takes 3 to 3.5 times its source CSV. It is disposable cache space,
  and exists only for the 463 tables that need it.
- A query aggregating one column across many tables still reads each table by
  its page. No reader does that today.
- The in-memory view below the threshold is per reader instance: a new session
  rereads the file. Measured, that costs at most 3.5 ms.

## Scientific implications

None. The values served are those of the CSV, read by the same reader; the
index stores each cell's text and only ordering uses the numeric conversion,
which already exists in `table_sort.value_key`. No algorithm, protocol or
numerical precision changes.

## Migration implications

None. Nothing changes in the written format, in `.bme.zip` packages or in
existing indexes.

## Validation requirements

- AC-05-02: a page of an indexed table neither reads the CSV nor decodes rows,
  measured in bytes read and rows decoded, on a service with no in-memory cache
  (`tests/test_data_access.py`, `SelectiveLoadingTests`). With the index
  disabled, the same test fails: each page reads 1.2 MB and decodes 6,000 rows.
- AC-05-04: the measurements above, reproducible with
  `scripts/benchmark_analytical_storage.py`.

## Deviations from the reference specification

None. The issue asked to decide by measurement whether a columnar format was
justified and whether the threshold should come down; both measured answers
were no.
