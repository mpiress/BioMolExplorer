# ADR-011 — Visualization data retrieval

- **Status:** Accepted
- **Date:** 2026-12-04
- **Phase:** PHASE-06 (#13)
- **Requirements:** REQ-VIS-001, REQ-VIS-002, REQ-VIS-003, REQ-VIS-004, REQ-PERF-005, REQ-TEST-005, AC-06-01, AC-06-02, AC-06-03, AC-06-04
- **Authors and reviewers:** Michel

## Context

The issue asks for the priority dashboards to be chosen from measurements.
PHASE-00 measured table reads; the dashboards had no measurement, so this phase
starts with one. `scripts/benchmark_dashboards.py` replays each reference
project under another root and calls, in the order of the results screen, the
operation behind each dashboard. It measures the first call of a new process
and the median of the next five, and counts `rglob`, `glob`, `iterdir` and
`os.walk`. The user's database is opened read-only.

What the measurements showed was not in the addressing but in the shared code
every screen uses:

| Finding | Where | Measured cost (large project) |
| --- | --- | --- |
| Naming the origin of each file renamed the whole catalog, once per file | `ResultOrigins.describe`, called in a loop by the file list, the ADMET and graph choices, the input selection and the compound tables | Listing the DOCK6 stage of 15,258 poses: about 1 h 40 min per call; the session expired before it ended. 3,267 files: 290 s |
| Every request decodes the run and deep-copies it | `project_run` in `get_result_run` | 2.5 s of copying on every call for a 675 MB run; a redocking scene decoded the run four times |
| Reuse verification re-read every file when the tab opened | `published_results.verify`: the digest cache (16,384 entries) is smaller than the more than 30,000 verified artifacts, and each file was resolved and checked several times | Opening the results tab: 11.4 s, with 28 `glob` calls over the packaged templates |
| Derived images rebuilt on every request | ADMET EGG, graph report | 6.8 s and 2.7 s |

Molecular scenes were already loaded on demand: one pose or structure per
request, in 15 to 45 ms. Tables were already paged and filtered by the PHASE-05
data layer.

## Alternatives considered

| Alternative | Advantages | Disadvantages | Evidence |
| --- | --- | --- | --- |
| A — Batch naming: materialize the routes of every requested file and name the catalog once *(selected)* | Linear cost; same output as naming one at a time | Identifier prefixes become those of the whole set | Golden comparison: 22 identical views |
| B — Write public names at publication and only read them | No read cost | Changes the write path (ADR-012, PHASE-07); old runs would stay slow | — |
| C — Verification memo valid for one `catalog()` pass *(selected)* | Same strength of proof; same assumption `_PARENTS` already made | A file changed during the check is only seen on the next one | Results tab measured |
| D — Persistent verification cache across openings | Near-instant opening | It would have to stamp every verified file to be safe, and would fail silently if one were missed | — |
| E — Shallow projection when the run was just decoded *(selected)* | Removes the copy without changing the result | The caller must declare it owns the object | `project_run` only replaces top-level fields |
| F — In-memory cache of decoded runs | One decode per process | 675 MB of JSON becomes several GB of Python objects; revision invalidation in every reader | — |
| G — File cache of visualizations under `.biomolexplorer/cache/views` *(selected)* | Disposable, outside the artifacts and the history, next to the table indexes; survives a restart | Uses disk; needs a bound | — |
| H — Visualization cache in the workspace SQLite | Transactional | Images of hundreds of KB in the authoritative database; corruption is no longer disposable | — |

## Selected solution

### Priority dashboards and access pattern

| Dashboard | Query | Page | On-demand fields |
| --- | --- | --- | --- |
| Results tab | `list_result_runs(limit=1)` and `available_results`, one verification per opening with a per-pass memo | Runs: 1 (tab) and 100 (block editor) | Artifact records only for the expanded stage |
| Files of a stage | `ResultFiles.files`: run decoded once, stage records reused, origins named in a batch | The stage's whole list | Content only on download or in a scene |
| Compound, docking and consensus tables | PHASE-05 readers and `QueryService.table`; sorting, search and filtering in the index (ADR-007) | 25 rows (up to 100) | Pose and structure only in the scene of one row |
| Docking and redocking scene | One row or one simulation; the redocking list and the files of a simulation come from the same listing | 1 scene | Receptor, pose and reference read when opened |
| ADMET (EGG plot) | Model of the authorized dataset; image from the visualization cache | Whole dataset (already filtered by subset) | Image built on first request |
| Graph | `QueryService.graph` and `graph_png` by occurrence; image from the cache | Whole graph (25 MB limit) | Image and enrichment on demand |
| Molecular dynamics | `QueryService.md_pairs` and `md_dashboard` by occurrence | Pairs of the current selection | One pair's dashboard when opened |

The results screen keeps the physical address (run, stage, file) the authorized
listing gives it, and benefits from the same fixes, because the service and the
screen call the same readers. Moving the screen to occurrences is left to a
later phase.

### Prefetching

There is no prefetching of the next scene or page. The issue asks for it only
if measurements show a benefit, and they show scenes of 15 to 45 ms and warm
pages of 7 to 220 ms; the first page of a table (up to 1 s) is the index build, which prefetching the next page would not avoid.

### Visualization cache

`view_cache.ViewCache` stores derived bytes (today the ADMET EGG and the graph
report) under `<project>/.biomolexplorer/cache/views`.

- **Key:** the SHA-256 of each source file, the view parameters (stage, path,
  subset), the renderer name and version, the BioMolExplorer version, and the
  run and project revisions. The revisions are included because the run's
  names label the image.
- **Invalidation:** no entry is deleted to invalidate it. A changed source, a
  curation, a block edit or a new renderer produce another key.
- **Corruption:** each entry stores the size and SHA-256 of its content. A
  truncated, altered or unreadable entry is deleted and rebuilt.
- **Bound:** 256 entries, least recently used first. Trimming lists the cache
  directory once every 32 writes, never the results.
- **Authorization:** checked before the cache lookup, on every request.
- **Disk failure:** a cache that cannot be written only loses the speed-up; the
  image is still returned.

### Directory scans

Routine dashboard operations do not call `rglob`, `glob` or `os.walk`, and a
test checks it. The scans that remain in `ui/app.py`, `graph_inputs.py` and
`md_inputs.py` list a folder the user typed into a block's configuration, for
which there is no catalog. The one in `docking_data` belongs to the consensus
computation, not to display. Those in `molecular_adapters` digest the
installed software.

## Rationale

The acceptance criterion asks for a measured improvement over the baseline, and
the baseline showed the time was in the shared code, not in the address. Fixing
the shared code improves the screen and the service at once, without changing
the interaction contract the screen already has: ordinals shared by
pagination, scene and curation, hover and click, downloads with public names.

## Trade-offs

- Batch naming gives each file the identifier prefixes of the described set,
  not those of the partial set that existed when it was described. Names used
  to depend on the listing order; now they do not.
- The verification memo assumes files do not change during one `catalog()`
  pass, the same assumption directory resolution already made.
- `project_run(..., fresh=True)` may only be used by a caller that just
  decoded the run and keeps no other reference to it.
- The cache holds up to 256 images per project, a few hundred KB each.

## Scientific implications

No scientific value changes; the golden comparison checks lists, tables,
scenes, models and images. One reproducibility fix: the graph PNG report drew
the nodes of the largest component in the order of a Python set, so node
overlap varied with `PYTHONHASHSEED`. It now draws them in graph order. The
positions, colours and metrics are the same, and the image is now identical
across processes.

## Migration implications

None. The cache is derived and disposable, and no result write changes.

## Validation requirements

- `tests/test_visualization_retrieval.py`: batch naming equivalent to naming one
  at a time and run once per batch; a listing with one decode; the verification
  memo; the visualization cache (hit, miss after a change of source, revision
  and parameters, rebuild after corruption, unwritable disk, entry bound,
  authorization before the cache); template listing without a scan.
- `tests/test_data_access.py` (`VisualizationQueryTests`): graph and MD by
  occurrence equivalent to the readers, authorization, and routine operations
  without `rglob`, `glob` or `os.walk`.
- `scripts/benchmark_dashboards.py`: latency before and after on the four
  reference projects
  ([report](../../validation/phase_06_visualization_2026-12-03/README.md)).
- The full suite passes with no new failure.

## Deviations from the reference specification

- The results screen was not moved to occurrence addressing. The service gained
  graph and MD by occurrence, and the screen uses the same fixed readers. Scope
  decision recorded with the maintainer.
- No prefetching, per the measurements above.
- The cache covers the images. Graph and ADMET models are read from the file on
  each request, because their cost was the run decode, which is gone.
