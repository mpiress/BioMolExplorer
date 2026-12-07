# Requirement register — #6 (PHASE-00 proposal)

Status: **proposed for review** in #6. Once the review is accepted, these
identifiers are permanent and must never be renumbered (02.3 of #6). A
withdrawn requirement keeps its identifier with state `NOT_APPLICABLE` and a
justification.

`REQ-ENG-001 … 010` are defined in section 02.2 of #6 and are not repeated here.
The "Source" column traces every requirement to #6 (sections 01–04 and
Appendix A) or to a PHASE-00 finding (`F-nn`, see `README.md`).

States: `PENDING`, `IN_PROGRESS`, `IMPLEMENTED`, `VALIDATED`, `BLOCKED`,
`NOT_APPLICABLE`. At the end of PHASE-00 every requirement is `PENDING`, except
those listed with another state in the status table at the end.

## REQ-ARCH — Architecture

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-ARCH-001 | Computational modules and presentation components access artifacts through the artifact services and data access layer of 03.2, never through the physical storage layout. | 03.2, 04 |
| REQ-ARCH-002 | There is a single persistent catalog and a single content store. Existing components (`artifact_registry`, `calculation_cache`, `stage_cache`, `preparation_cache`, `result_catalog`) are generalized, not duplicated. | REQ-ENG-001, A.4, F-08 |
| REQ-ARCH-003 | The architecture requires no external database server, cloud service or other mandatory infrastructure. | 01.4 |
| REQ-ARCH-004 | Each significant decision is recorded as an ADR (A.6) in both languages. | REQ-ENG-007, A.6 |

## REQ-ID — Identity

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-ID-001 | Physical content is identified by the SHA-256 of its bytes. | A.2, ADR-001 |
| REQ-ID-002 | Logical artifacts keep independent identities (`artifact_id`, `occurrence_id`) that depend neither on physical paths nor on display names. | 01.2, A.2 |
| REQ-ID-003 | Scientific entities (compound, target, structure/chain, receptor, pose, pair, community, trajectory) have canonical identifiers with explicit qualifiers. | 01.2, F-10 |
| REQ-ID-004 | Each computational operation has a deterministic identity derived from its signature (REQ-CACHE-001). | ADR-001, ADR-004 |

## REQ-CAT — Catalog and indexing

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-CAT-001 | The catalog persists content objects, logical artifacts, occurrences, entities, operations and dependency edges as rows, not as embedded JSON. | 01.2, A.2, F-04 |
| REQ-CAT-002 | Schema changes use ordered, versioned, idempotent and non-destructive migrations. | A.2, REQ-ENG-005 |
| REQ-CAT-003 | Artifacts are retrievable by scientific entity, content hash, producer and dependency without recursive directory traversal. | 01.2, 04 |
| REQ-CAT-004 | Representative queries have documented query plans that use indexes. | A.5 |
| REQ-CAT-005 | Catalog and descriptor overhead is measured (`IO`) and does not grow with the number of times an artifact is reused. A reused artifact is referenced, not copied into each run. | 01.2, F-02, F-03, F-14 |

## REQ-STO — Storage

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-STO-001 | Identical immutable content is stored once in managed storage. | 01.2, 04 |
| REQ-STO-002 | Stored content is immutable and verified by hash before it is reused or restored. | 01.3 |
| REQ-STO-003 | Writable execution inputs are isolated copies. Stored objects are never modified through a materialization. | 01.3 |
| REQ-STO-004 | Publication is atomic (temporary file, fsync, rename) and happens only after validation. | A.2 |
| REQ-STO-005 | Original scientific inputs and essential results are never deleted automatically. | 01.4 |
| REQ-STO-006 | Project history, versioning and execution folders reference content instead of keeping additional full copies of results or of the run state. | 01.2, F-01, F-05, F-06 |

## REQ-CACHE — Computational caching

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-CACHE-001 | Cache signatures are deterministic. They cover operation type and version, effective parameters, input content hashes, tool identity, implementation digest and schema version, and exclude cosmetic fields. | 01.2, A.2 |
| REQ-CACHE-002 | One signature model is shared by all modules. Each existing key format is mapped onto it. | REQ-ENG-001, F-08 |
| REQ-CACHE-003 | Cached results are validated (hashes and artifact contract) before reuse. A failed validation is a miss, never a hit. | 01.3 |
| REQ-CACHE-004 | Users can bypass the cache for one operation and force recomputation of an operation and its descendants. | A.3 |
| REQ-CACHE-005 | Concurrent requests with the same signature compute once (single-flight), and stale locks are recovered. | A.3 |

## REQ-DEP — Dependencies

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-DEP-001 | Every executed operation records its input and output edges. | 01.2 |
| REQ-DEP-002 | A change invalidates only the dependent operations. Invalidation marks artifacts as stale and never deletes content. | 01.2, 01.4 |
| REQ-DEP-003 | Incremental execution plans are deterministic and persisted with the run. | 01.2 |

## REQ-REUSE — Artifact reuse

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-REUSE-001 | Scientifically compatible artifacts are reused across modules, starting with receptors prepared for redocking, Vina and DOCK6. | 01.2, 03.1 |
| REQ-REUSE-002 | Each artifact type has explicit compatibility rules. A mismatch is a rejection with a recorded reason, never a fallback. | 01.3, 01.4 |
| REQ-REUSE-003 | Reuse decisions (reused, rejected with reason, recomputed) are recorded and visible to the user. | 01.3, F-11 |
| REQ-REUSE-004 | Reuse never turns exclusions or failures into successes. | 01.3, `docs/docking_cache.md` |

## REQ-API — Data access

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-API-001 | An artifact repository resolves logical artifacts and entities to validated content. | 04 |
| REQ-API-002 | Scientific query services are independent of the physical storage layout. | 03.2, 04 |
| REQ-API-003 | Queries support stable pagination, batch retrieval and column projection. Large datasets are read selectively. | 01.2, 04 |
| REQ-API-004 | Authorization, project membership and edit permission are checked on every call. | A.2 |
| REQ-API-005 | Query results are equivalent to the existing readers. | 01.3 |

## REQ-VIS — Visualization

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-VIS-001 | Priority dashboards use the standardized interfaces and do not depend on routine directory scans. | 01.2, 04, F-07 |
| REQ-VIS-002 | Molecular structures and poses are retrieved on demand. | 01.2 |
| REQ-VIS-003 | Filtering, sorting and search run in the data layer. | 01.2 |
| REQ-VIS-004 | Derived views are cached by source content, view parameters and renderer version, and are invalidated when their source changes. | 01.2 |

## REQ-INT — Integrity

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-INT-001 | An integrity assessment detects missing content, hash mismatches, orphaned objects, dangling references (including project locations) and catalog/run divergence. | 04, F-15 |
| REQ-INT-002 | The catalog can be rebuilt from authoritative sources, and interrupted publications are recovered. | 04 |
| REQ-INT-003 | Interrupted operations resume from validated outputs only. | 01.2 |

## REQ-PROV — Provenance

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-PROV-001 | Each artifact records its producer operation, inputs, effective parameters, software and run/job. | 01.3 |
| REQ-PROV-002 | Each artifact has a provenance level (`full`, `partial`, `none`). Artifacts with insufficient provenance are never reused automatically. | 01.3, 04 |
| REQ-PROV-003 | Historical provenance survives reuse, migration, export and import. | 01.3 |
| REQ-PROV-004 | Distinct experiments remain distinguishable even when they share content. | 01.3 |

## REQ-MIG — Migration

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-MIG-001 | Legacy projects are indexed in place, idempotently, resumably and non-destructively. | 01.2, 01.4 |
| REQ-MIG-002 | `.bme.zip` export and import stay self-contained and lossless with deduplicated content. | 04 |
| REQ-MIG-003 | Cleanup runs a dry run first, requires explicit confirmation and protects inputs, final results and history references. Retention policies are explicit. | 01.4, F-09 |
| REQ-MIG-004 | Compatibility with projects and caches of earlier versions is stated and tested. | REQ-ENG-005 |

## REQ-TEST — Testing

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-TEST-001 | The existing suite passes after each phase. Until the baseline failures (F-16, F-17) are resolved in separate work, a phase passes when it introduces no failure absent from the PHASE-00 baseline (`tests.json`). | REQ-ENG-008, F-16, F-17 |
| REQ-TEST-002 | Each phase adds unit and integration tests for its components. | A.4 |
| REQ-TEST-003 | Recovery, crash-injection and concurrency scenarios are tested. | A.3 |
| REQ-TEST-004 | Scientific validation uses real engines and is reported separately from mock-based tests. | A.4, REQ-ENG-009 |
| REQ-TEST-005 | Golden or equivalence tests compare new readers and views with the current ones. | 01.3 |

## REQ-PERF — Performance

| ID | Requirement | Source |
| --- | --- | --- |
| REQ-PERF-001 | Baseline (PHASE-00) and final (PHASE-08) measurements follow the methodology of A.5. | A.5 |
| REQ-PERF-002 | `S_comp`, `R_storage`, `R_query`, `CHR`, `ACR` and `IO` are reported for each project size. | A.5 |
| REQ-PERF-003 | Acceptance thresholds are derived from the baseline and reviewed before PHASE-01 (`README.md`, Plan). | A.5 |
| REQ-PERF-004 | Workloads without reuse do not regress beyond the agreed threshold. | A.5 |
| REQ-PERF-005 | Visualization latency improvements are demonstrated on real projects. | 04 |

## Acceptance criteria

`AC-PP-NN` identifies acceptance criterion `NN` of phase `PP`, in the order of the
sub-issue. Each criterion lists the requirements it verifies.

| AC | Criterion | Verifies |
| --- | --- | --- |
| AC-00-01 | Existing behavior is understood and the architecture map is reviewed. | REQ-ARCH-001 |
| AC-00-02 | Scientific invariants are documented. | REQ-ENG-003 |
| AC-00-03 | Reuse and indexing opportunities are identified and ranked by measured impact. | REQ-PERF-001 |
| AC-00-04 | Architectural risks are documented. | REQ-ENG-007 |
| AC-00-05 | Baseline measurements are reproducible from committed scripts. | REQ-PERF-001, REQ-ENG-009 |
| AC-00-06 | No production code was modified. | REQ-ENG-002 |
| AC-01-01 | Multiple logical artifacts can reference one physical content object. | REQ-ID-001, REQ-ID-002, REQ-CAT-001 |
| AC-01-02 | Scientific entities can be associated with artifacts. | REQ-ID-003 |
| AC-01-03 | Indexed queries work without recursive directory scans. | REQ-CAT-003, REQ-CAT-004 |
| AC-01-04 | ADR-001 and ADR-002 are merged in both languages. | REQ-ARCH-004 |
| AC-02-01 | Identical content is stored only once in managed storage. | REQ-STO-001 |
| AC-02-02 | Writable execution inputs are isolated. | REQ-STO-003 |
| AC-02-03 | Artifact relationships remain traceable. | REQ-PROV-001 |
| AC-02-04 | Storage impact, including catalog and index overhead, is measured. | REQ-PERF-002, REQ-CAT-005 |
| AC-03-01 | Compatible prepared receptors can be reused. | REQ-REUSE-001 |
| AC-03-02 | Incompatible receptors are rejected. | REQ-REUSE-002 |
| AC-03-03 | Reuse produces scientifically consistent downstream results. | REQ-TEST-004, REQ-ENG-003 |
| AC-03-04 | Redundant preparation is measurably reduced compared with the baseline. | REQ-PERF-002 |
| AC-03-05 | ADR-004 is merged. | REQ-ARCH-004, REQ-CACHE-001 |
| AC-04-01 | Localized parameter changes affect only dependent operations. | REQ-DEP-002 |
| AC-04-02 | Interrupted runs can resume from validated outputs. | REQ-INT-003 |
| AC-04-03 | Concurrent requests do not duplicate cacheable computations. | REQ-CACHE-005 |
| AC-04-04 | ADR-005 is merged, and the resume behavior change is approved and documented. | REQ-ARCH-004 |
| AC-05-01 | Scientific queries are independent of the physical storage layout. | REQ-API-002 |
| AC-05-02 | Large datasets can be accessed selectively. | REQ-API-003 |
| AC-05-03 | Query results remain equivalent to the existing readers. | REQ-API-005 |
| AC-05-04 | Query plans show index usage, and latency is compared with the baseline. | REQ-CAT-004, REQ-PERF-002 |
| AC-05-05 | ADR-006 and ADR-007 are merged. | REQ-ARCH-004 |
| AC-06-01 | Dashboard operations show measurable improvements against the baseline. | REQ-PERF-005 |
| AC-06-02 | Visualizations preserve scientific correctness. | REQ-TEST-005 |
| AC-06-03 | Routine result retrieval no longer depends on full directory scans. | REQ-VIS-001 |
| AC-06-04 | ADR-011 is merged. | REQ-ARCH-004 |
| AC-07-01 | Existing projects remain accessible. | REQ-MIG-001, REQ-MIG-004 |
| AC-07-02 | Legacy artifacts with insufficient provenance are not silently reused. | REQ-PROV-002 |
| AC-07-03 | Cleanup preserves required scientific content. | REQ-MIG-003, REQ-STO-005 |
| AC-07-04 | Project migration is non-destructive. | REQ-MIG-001 |
| AC-07-05 | ADR-009, ADR-010 and ADR-012 are merged. | REQ-ARCH-004 |
| AC-08-01 | Existing workflows remain operational. | REQ-TEST-001 |
| AC-08-02 | Performance improvements are demonstrated, and regressions are reported. | REQ-PERF-002, REQ-PERF-004 |
| AC-08-03 | Scientific reproducibility and traceability are preserved. | REQ-PROV-003, REQ-TEST-004 |
| AC-08-04 | Every requirement and AC is in a valid state with evidence or justification. | REQ-ENG-010 |

## Status at the end of PHASE-00

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-00-01 … AC-00-06 | `IMPLEMENTED` (awaiting review) | `README.md`, `audit.json`, `baseline.json` |
| REQ-PERF-001 | `IN_PROGRESS` | Baseline done; final measurement in PHASE-08 |
| REQ-PERF-003 | `IN_PROGRESS` | Thresholds proposed in `README.md`, pending review |
| REQ-ARCH-004 | `IN_PROGRESS` | ADR process and template published; no ADR yet |
| REQ-TEST-001 | `IN_PROGRESS` | Baseline suite failed: 45/169 modules, 50 failures, 38 errors, 1 hang (`tests.json`). After the [triage](../test_suite_triage_2026-11-27/README.md), the [decisions](../test_suite_decisions_2026-11-27/README.md), the [code fixes](../test_suite_code_fixes_2026-11-27/README.md) and the [port contract](../test_suite_port_contract_2026-11-28/README.md), the suite is green: 169/169 modules, 0 failures, 3 tracked `expectedFailure` tests. Decisions C1–C8 are closed; the two remaining items are the I1 and I2 investigations, both PHASE-07 (#14). A phase passes when it adds no failure and turns no tracked item into an unexpected success without updating it. |
| All other REQ-* and AC-* | `PENDING` | — |

## Review and status at the end of PHASE-01

The register was approved on 2026-11-28, together with the acceptance thresholds
proposed in `README.md`. The identifiers above are therefore permanent (02.3)
and are not renumbered. PHASE-01 is reported in
[phase_01_identity_catalog_2026-11-28](../phase_01_identity_catalog_2026-11-28/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-01-01, AC-01-02, AC-01-03, AC-01-04 | `IMPLEMENTED` | `tests/test_artifact_catalog.py`, query plans and ADR-001/ADR-002 in both languages |
| REQ-ID-001, REQ-ID-002, REQ-ID-003 | `IMPLEMENTED` | `content_objects`; logical identities unchanged; entity queries served by an index |
| REQ-ID-004 | `IN_PROGRESS` | Operation identity recorded; the signature is provisional until ADR-004 (PHASE-03) |
| REQ-CAT-001, REQ-CAT-002, REQ-CAT-003, REQ-CAT-004 | `IMPLEMENTED` | Content, operations and edges as rows; ordered migrations; no plan contains a table scan |
| REQ-CAT-005 | `IN_PROGRESS` | Overhead measured at 670 B per artifact and independent of reuse in the new tables; the `artifact_instances` duplication goes to PHASE-02 |
| REQ-DEP-001 | `IN_PROGRESS` | Edges recorded for operations that publish artifacts; runs without output belong to PHASE-04 |
| REQ-ARCH-002, REQ-ARCH-003 | `IMPLEMENTED` | One catalog generalized, not duplicated; no external service (ADR-002) |
| REQ-ARCH-004 | `IN_PROGRESS` | Two of the twelve ADRs accepted |
| REQ-MIG-001, REQ-MIG-004 | `IN_PROGRESS` | Additive migration and idempotent, resumable backfill, verified against legacy rows; project migration as a whole is PHASE-07 |
| REQ-PERF-003 | `IMPLEMENTED` | Thresholds reviewed and approved on 2026-11-28 |
| REQ-TEST-001, REQ-TEST-002 | `IMPLEMENTED` for this phase | Suite green with 22 new tests, no new failure and no tracked item turned into an unexpected success |

## Status at the end of PHASE-02

Reported in
[phase_02_content_store_2026-11-28](../phase_02_content_store_2026-11-28/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-02-01, AC-02-02, AC-02-03, AC-02-04 | `IMPLEMENTED` | `tests/test_content_store.py`; `R_storage` = 0.333 for one receptor published by three blocks, with three hard-linked materializations costing 0 extra blocks |
| REQ-STO-001, REQ-STO-002, REQ-STO-003, REQ-STO-004 | `IMPLEMENTED` | One object per content; verification on read and before reuse; isolated writable materialization; temporary file, fsync, digest check, atomic rename |
| REQ-STO-005 | `IMPLEMENTED` for this phase | Recovery never deletes referenced content |
| REQ-STO-006 | `IN_PROGRESS` | Published results stay in the run folders; ADR-010 (PHASE-07) decides the move, with retention |
| REQ-INT-002 | `IN_PROGRESS` | Interrupted publications recover; rebuilding the catalog belongs to PHASE-07 |
| REQ-CAT-005 | `IN_PROGRESS` | `R_storage` measured; the `artifact_instances` duplication goes to PHASE-05 |
| REQ-ARCH-002 | `IMPLEMENTED` | One store, generalized from `calculation_cache` rather than duplicated |
| REQ-ARCH-004 | `IN_PROGRESS` | Four of the twelve ADRs accepted (ADR-001, ADR-002, ADR-003, ADR-008) |
| REQ-MIG-004 | `IN_PROGRESS` | 16 identities moved by routing `calculation_cache`, registered as an audited equivalence and measured back to their previous values |
| REQ-TEST-003 | `IMPLEMENTED` for this phase | Crash injection at four points and concurrent publication |
| REQ-TEST-001, REQ-TEST-002 | `IMPLEMENTED` for this phase | Suite green with 28 new tests, no new failure and no tracked item turned into an unexpected success |

## Status at the end of PHASE-03

Reported in
[phase_03_receptor_reuse_2026-11-28](../phase_03_receptor_reuse_2026-11-28/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-03-01, AC-03-02, AC-03-04, AC-03-05 | `IMPLEMENTED` | `tests/test_receptor_reuse.py`, `tests/test_reuse_decisions.py`; 37 pairs of one receptor occupy 97.3% less; ADR-004 in both languages |
| AC-03-03 | `IMPLEMENTED` | Real DOCK6: the native `.dms` and `.sph` files are byte-identical between a receptor directory of hard links and one of copies, and the engine does not modify the directory |
| REQ-CACHE-001, REQ-CACHE-002 | `IMPLEMENTED` | One declared model; the five existing signatures mapped onto it, with the intentional differences documented |
| REQ-ID-004 | `IMPLEMENTED` | The provisional signature of PHASE-01 now comes from the ADR-004 model |
| REQ-REUSE-001 | `IMPLEMENTED` for this phase | Compatible prepared receptors reused across redocking, Vina and DOCK6 |
| REQ-REUSE-002, REQ-REUSE-003 | `IMPLEMENTED` | Refusal by dimension with the reason recorded; F-11's unexplained case is now `content_changed` |
| REQ-STO-003 | `IMPLEMENTED` for this phase | Receptor inputs are shared read-only; a writer is refused by the kernel |
| REQ-STO-006 | `IN_PROGRESS` | Receptor materialization no longer copies; published results stay in the run folders (ADR-010) |
| REQ-DEP-001 | `IN_PROGRESS` | The pilot operations' edges verified; runs without output belong to PHASE-04 |
| REQ-PERF-002 | `IN_PROGRESS` | Reuse metrics (CHR, ACR) and the receptor occupancy measured; the full set is PHASE-08 |
| REQ-ARCH-004 | `IN_PROGRESS` | Five of the twelve ADRs accepted (ADR-001 to ADR-004, ADR-008) |
| REQ-TEST-001, REQ-TEST-002, REQ-TEST-004 | `IMPLEMENTED` for this phase | Suite green with 35 new tests; the scientific validation used real engines, reported separately from the mock-based tests |

## Status at the end of PHASE-04

Reported in
[phase_04_incremental_2026-11-29](../phase_04_incremental_2026-11-29/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-04-01, AC-04-02, AC-04-03, AC-04-04 | `IMPLEMENTED` | `tests/test_execution_plan.py`, `tests/test_operation_claims.py`, `tests/test_incremental_execution.py`; ADR-005 accepted in both languages, with the approved behaviour change documented |
| REQ-CACHE-004 | `IMPLEMENTED` | Per-block cache bypass and forced recomputation with a cascade, through the service |
| REQ-CACHE-005 | `IMPLEMENTED` | A single-flight claim per operation signature, with orphan recovery; a verifiably live holder is never dispossessed |
| REQ-DEP-002, REQ-DEP-003 | `IMPLEMENTED` | Invalidation marks and never deletes; the plan is deterministic and persisted with the run |
| REQ-DEP-001 | `IN_PROGRESS` | Operations that publish artifacts record their edges; operations that publish nothing stay outside the graph, because recording them requires observing the execution rather than reconstructing it |
| REQ-INT-003 | `IMPLEMENTED` for this phase | A continued run adopts only outputs whose content verifies by hash |
| REQ-ARCH-004 | `IN_PROGRESS` | Six of the twelve ADRs accepted (ADR-001 to ADR-005, ADR-008) |
| REQ-TEST-001, REQ-TEST-002, REQ-TEST-003 | `IMPLEMENTED` for this phase | Suite green with 26 new tests, including concurrency and the recovery of an interrupted run |

## Status at the end of PHASE-05

Reported in
[phase_05_data_access_2026-12-02](../phase_05_data_access_2026-12-02/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-05-01 | `IMPLEMENTED` | `tests/test_data_access.py` (`PathIndependenceTests`); the real-project equivalence runs entirely under another root |
| AC-05-02 | `IMPLEMENTED` | An indexed page reads 0 bytes of the CSV and decodes 0 rows, measured, with a mutation check |
| AC-05-03 | `IMPLEMENTED` | Golden equivalence with the readers: 4,352 tables and 22,320 pages on 4 real projects, 0 mismatches |
| AC-05-04 | `IMPLEMENTED` | Plans of the real catalog use indexes; `R_query` compared with the baseline |
| AC-05-05 | `IMPLEMENTED` | ADR-006 and ADR-007 accepted in both languages |
| REQ-API-001, REQ-API-002, REQ-API-003, REQ-API-004, REQ-API-005 | `IMPLEMENTED` | `data_access.QueryService`: logical addressing, the physical address only in `locate`, version-pinned cursor, batch lookup, column projection, authorization on every call, delegation to the existing readers |
| REQ-CAT-003 | `IMPLEMENTED` | Lookup by entity, content and producer without directory traversal |
| REQ-CAT-004 | `IMPLEMENTED` for this phase | Plans of the service's catalog queries documented |
| REQ-CAT-005 | `IN_PROGRESS` | F-02 resolved at the access layer, reading no longer depends on the copies; the writing of `artifact_records` still copies. F-14: `backfill_projections` available, not run on the real workspace |
| REQ-PERF-002 | `IN_PROGRESS` | `R_query` measured for every project size; the full set is PHASE-08 |
| REQ-ARCH-004 | `IN_PROGRESS` | Eight of the twelve ADRs accepted (ADR-001 to ADR-008) |
| REQ-TEST-001, REQ-TEST-002 | `IMPLEMENTED` for this phase | Suite green with 39 new tests |

## Status at the end of PHASE-06

Reported in
[phase_06_visualization_2026-12-03](../phase_06_visualization_2026-12-03/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-06-01 | `IMPLEMENTED` | `scripts/benchmark_dashboards.py` before and after on the four reference projects, first call and warm median with standard deviation |
| AC-06-02 | `IMPLEMENTED` | Golden comparison of the old and new code on the large project: every file listing (22 views, up to 15,258 files) and the tables, scenes, models, images and MD pairs, identical |
| AC-06-03 | `IMPLEMENTED` | No `rglob`, `glob` or `os.walk` in routine dashboard operations, by test (`VisualizationQueryTests`) and by measurement; the remaining scans list user-typed folders or installed software |
| AC-06-04 | `IMPLEMENTED` | ADR-011 accepted in both languages |
| REQ-VIS-001 | `IMPLEMENTED` | Priority dashboards chosen by measurement (ADR-011); graph and MD by occurrence in `QueryService`; the results screen keeps physical addressing (deviation recorded in ADR-011) |
| REQ-VIS-002 | `IMPLEMENTED` | Scenes load one pose or structure on request; no prefetch, measured unnecessary |
| REQ-VIS-003 | `IMPLEMENTED` | Tables sorted, searched and filtered by the PHASE-05 data layer; unchanged |
| REQ-VIS-004 | `IMPLEMENTED` | `view_cache.ViewCache`: key by source SHA-256, parameters, renderer version and run/project revision; rebuild after corruption |
| REQ-PERF-005 | `IMPLEMENTED` | Measured on real projects (report) |
| REQ-TEST-005 | `IMPLEMENTED` for this phase | Golden comparison above |
| REQ-ARCH-004 | `IN_PROGRESS` | Nine of the twelve ADRs accepted (ADR-001 to ADR-008, ADR-011) |

## Status at the end of PHASE-07

Reported in
[phase_07_lifecycle_2026-12-04](../phase_07_lifecycle_2026-12-04/README.md).

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-07-01 | `IMPLEMENTED` | Projects with and without `artifact_records`, legacy `B01__` names and cache v1 reopen and stay accessible (`LegacyIndexingTests`, `test_result_persistence`, `test_analysis_origins`); compatibility statement in ADR-009 |
| AC-07-02 | `IMPLEMENTED` | `provenance` gate in every reuse path; a `none` result is kept, visible and recorded as `insufficient_provenance` (`test_stage_cache`, `ProvenanceLevelTests`) |
| AC-07-03 | `IMPLEMENTED` | Protected set computed from the authorities on every plan; property tests over random populations, both policies; real dry run lists no protected file |
| AC-07-04 | `IMPLEMENTED` | Indexing in place with byte and mtime comparison; rebuild writes no file; snapshot compaction verified by SHA-256 before an atomic replace |
| AC-07-05 | `IMPLEMENTED` | ADR-009, ADR-010 and ADR-012 accepted in both languages |
| REQ-MIG-001 | `IMPLEMENTED` | `legacy_index.index_project`: idempotent, resumable (batch commits), progress events, observed digests kept apart |
| REQ-MIG-002 | `IMPLEMENTED` | `.bme.zip` v2 with `objects/<sha256>`, v1 still imported and exported on request; round trip tested |
| REQ-MIG-003 | `IMPLEMENTED` | `lifecycle.plan`/`apply` with digest confirmation, audited transactions, protected classes, 30-day retention for deleted projects |
| REQ-MIG-004 | `IMPLEMENTED` | Compatibility statement (ADR-009); I1 and I2 resolved |
| REQ-PROV-002 | `IMPLEMENTED` | Levels `full`/`partial`/`none`; 60 of 357 published stages of the reference workspace are `none` |
| REQ-INT-001 | `IMPLEMENTED` | `integrity.assess`, `WorkspaceStore.integrity_report`, `scripts/catalog_maintenance.py assess` (read-only); run on the reference workspace |
| REQ-INT-002 | `IMPLEMENTED` | `recovery.rebuild_catalog` replays pending transactions and derives the catalog again; fixed point tested |
| REQ-STO-006 | `IN_PROGRESS` | Existing full snapshots can be compacted (192 GB measured on the large project); most history events are still written in the full form |
| REQ-ARCH-004 | `IMPLEMENTED` | All twelve ADRs of the plan accepted in both languages (ADR-001 to ADR-012) |

## Status at the end of PHASE-08

Reported in
[phase_08_integration_2026-12-05](../phase_08_integration_2026-12-05/README.md).
This is the final state of every identifier of the register, as section 04 of #6
requires: `VALIDATED` with evidence, or `BLOCKED` / `NOT_APPLICABLE` with a
justification. Nothing unimplemented, skipped or untested is marked complete.
"Report" below means the PHASE-08 report; its section numbers follow Appendix
A.7.

### Validated

| Identifier | State | Evidence |
| --- | --- | --- |
| AC-08-01 | `VALIDATED` | The pipeline runs end to end with the installed engines, cold and warm: preparation, Vina, DOCK6, pose exchange in both directions and three consensus tables, plus fingerprints, similarity, graphs and local ADMET (report, sections 11 and 14) |
| AC-08-02 | `VALIDATED` | Performance measured against the thresholds approved on 2026-11-28 (report, section 16): `R_storage` 90.7% on the large project, `R_query` 99.2%, `CHR` and `ACR` 100% on the identical rerun, 0 directory scans of project results, and a no-reuse workload 1.1% faster than the PHASE-07 code. The two thresholds that were **not** met are reported with their cause: `R_storage` on projects without history, and the JSON a fully reused run writes (REQ-CAT-005) |
| AC-08-03 | `VALIDATED` | The cold and warm passes produce an identical `validation.json` and byte-identical published results (46 of 52 scientific files identical, 0 different, 6 intermediates not recreated); every reuse decision is recorded with its reason (report, section 14) |
| AC-08-04 | `VALIDATED` | This table |
| AC-00-01 … AC-00-06 | `VALIDATED` | PHASE-00 report; no production code was modified in that phase |
| AC-01-01 … AC-01-04 | `VALIDATED` | PHASE-01 report and tests; ADR-001 and ADR-002 merged in both languages |
| AC-02-01 … AC-02-04 | `VALIDATED` | PHASE-02 report and tests; ADR-003 and ADR-008 merged |
| AC-03-01 … AC-03-05 | `VALIDATED` | PHASE-03 report, with real DOCK6; ADR-004 merged |
| AC-04-01 … AC-04-04 | `VALIDATED` | PHASE-04 report and tests; ADR-005 merged with the approved behaviour change |
| AC-05-01 … AC-05-05 | `VALIDATED` | PHASE-05 report; golden equivalence repeated in PHASE-08 on a stratified sample of the four reference projects: 136 tables, 854 pages, 0 mismatches |
| AC-06-01 … AC-06-04 | `VALIDATED` | PHASE-06 report; dashboard latency re-measured in PHASE-08 |
| AC-07-01 … AC-07-05 | `VALIDATED` | PHASE-07 report; ADR-009, ADR-010 and ADR-012 merged |
| REQ-ID-001 … REQ-ID-004 | `VALIDATED` | SHA-256 content identity, path-independent artifact and occurrence identities, canonical scientific entities, operation identity from the ADR-004 signature |
| REQ-CAT-001, REQ-CAT-002, REQ-CAT-003, REQ-CAT-004 | `VALIDATED` | Rows rather than embedded JSON; four ordered, idempotent, non-destructive migrations; lookup by entity, content and producer with no directory traversal; query plans in the report, section 7 |
| REQ-STO-001, REQ-STO-002, REQ-STO-003, REQ-STO-004, REQ-STO-005 | `VALIDATED` | One object per content (34,271 contents for 122,572 occurrences in the large project), verification before reuse, read-only materialization, atomic publication after validation, nothing deleted automatically |
| REQ-CACHE-001, REQ-CACHE-002, REQ-CACHE-003 | `VALIDATED` | One signature model shared by every module, each existing key mapped onto it; a failed validation is a miss (report, sections 10 and 11) |
| REQ-CACHE-005 | `VALIDATED` | Single-flight claims per signature with orphan recovery (PHASE-04) |
| REQ-DEP-002, REQ-DEP-003 | `VALIDATED` | Invalidation marks and deletes nothing; the plan is deterministic and persisted with the run |
| REQ-REUSE-001, REQ-REUSE-002, REQ-REUSE-003, REQ-REUSE-004 | `VALIDATED` | Receptors reused across redocking, Vina and DOCK6; refusal by dimension and by component with the reason recorded; 24 of 24 units of the identical rerun recorded as hits; exclusions and failures are never turned into successes |
| REQ-API-001 … REQ-API-005 | `VALIDATED` | `QueryService`; equivalence with the readers re-measured in PHASE-08 |
| REQ-VIS-002, REQ-VIS-003, REQ-VIS-004 | `VALIDATED` | On-demand structures and poses, filtering and sorting in the data layer, view cache keyed by source content |
| REQ-INT-001, REQ-INT-002, REQ-INT-003 | `VALIDATED` | Integrity assessment run read-only on the reference workspace; catalog rebuilt as a fixed point; resume adopts only hash-verified outputs |
| REQ-PROV-001, REQ-PROV-002, REQ-PROV-003, REQ-PROV-004 | `VALIDATED` | Producer, inputs, parameters, software and run recorded; provenance levels gate every reuse path; provenance survives reuse, migration, export and import; distinct experiments stay distinguishable when they share content |
| REQ-MIG-001, REQ-MIG-002, REQ-MIG-003, REQ-MIG-004 | `VALIDATED` | Indexing in place, `.bme.zip` v2 with v1 still read, cleanup with dry run, digest confirmation, protected set and audit, compatibility stated and tested. The missing interface entry point for applying a cleanup is recorded as a gap in the report, section 20, and in ADR-010; the requirement's own behaviour is implemented and tested |
| REQ-ARCH-002, REQ-ARCH-003, REQ-ARCH-004 | `VALIDATED` | One catalog and one store, generalized from the existing components; no external server; twelve ADRs accepted in both languages and reviewed in the report |
| REQ-PERF-001, REQ-PERF-003 | `VALIDATED` | Baseline and final measurements follow A.5; thresholds derived from the baseline and approved on 2026-11-28 |
| REQ-PERF-004 | `VALIDATED` | Measured on a workload with reuse refused at both levels, three repetitions each, against the PHASE-07 code on the same workload: 167.85 s against 169.66 s, **1.1% faster**, inside the ≤ 5% threshold and inside two standard deviations of the baseline. All 22 units recorded with the reason `reuse_disabled` (report, section 16) |
| REQ-PERF-005 | `VALIDATED` | Visualization latency measured on the real projects in PHASE-06 and re-measured in PHASE-08 |
| REQ-TEST-001, REQ-TEST-002, REQ-TEST-003, REQ-TEST-005 | `VALIDATED` | Suite green at the end of every phase, with the new tests of each; crash injection and concurrency; golden comparisons of readers and views |
| REQ-ENG-001 … REQ-ENG-010 | `VALIDATED` | Generalization instead of duplication, scientific invariants preserved, bilingual documentation, ADRs, reproducible scripts, and the rule that nothing unimplemented is marked complete — applied to this very table |

### Blocked, with justification

| Identifier | State | Justification |
| --- | --- | --- |
| REQ-ARCH-001 | `BLOCKED` | The computational modules and the priority dashboards go through the services; the results screen still addresses files directly. Scope decision recorded with the maintainer in ADR-011 |
| REQ-CACHE-004 | `BLOCKED` | Per-block cache bypass and forced recomputation with a cascade are implemented and tested **through the service**; the interface offers only the all-or-nothing reuse prompt, so the requirement's "users can" is not satisfied in the application (report, section 20) |
| REQ-DEP-001 | `BLOCKED` | Operations that publish artifacts record their input and output edges; operations that publish nothing stay outside the graph, because recording them requires observing the execution rather than reconstructing it (ADR-005, PHASE-04) |
| REQ-CAT-005 | `BLOCKED` | `IO` measured (report, section 18): the catalog and its indexes are 1.394 GB of 7.960 GB of database pages, and the large project's overhead is 0.60% of its bytes even when the whole catalog is charged to it. But the catalog still adds rows per indexed run — 405,919 rows for 122,572 distinct occurrences across 23 runs — so the overhead grows with the number of runs that reuse an artifact, which is what this requirement forbids. The reading path no longer depends on those copies (PHASE-05); the writing path still produces them |
| REQ-STO-006 | `BLOCKED` | The compact history form is implemented and verified (exact round trip, restore after compaction) and 192 GB are recoverable on the large project, measured. It is not the default and the existing snapshots were not compacted: both are the owner's decision, pending since PHASE-07. *(Settled on 2026-12-06 — see the amendment at the end of this file)* |
| REQ-VIS-001 | `BLOCKED` | The priority dashboards no longer scan directories, measured; the results screen was not moved to occurrence addressing (ADR-011) |
| REQ-PERF-002 | `BLOCKED` | `R_query`, `R_storage` and `IO` are reported for every project size. `S_comp`, `CHR` and `ACR` with real engines were measured only on the 1ABE validation project: repeating the large pipeline with real engines takes hours per run, and molecular dynamics does not run in this environment (report, section 20). The `R_storage` threshold of ≥ 40% proposed for the small and medium projects is not met either — 3.5% and 6.2% with the default classes, 27.6% and 19.3% with the optional ones — because almost all of their bytes are published CSV tables, which ADR-006 keeps authoritative and retention never deletes. Revising that threshold for projects without history is tracked in [#41](https://github.com/mpiress/BioMolExplorer/issues/41) (report, section 16). *(The threshold was restated on 2026-12-06 — see the amendment at the end of this file; the real-engine half of this entry still stands)* |
| REQ-TEST-004 | `BLOCKED` | Scientific validation with real engines was done and reported separately for Vina, DOCK6, Chimera and antechamber/teLeap. Molecular dynamics (`sander`, `pmemd`, `parmchk2`) and ADMET-AI are not installed in this environment, so their engine-level validation is not done |

### Not applicable

None. No requirement of the register was withdrawn.

### Amendment of 2026-12-05: the thresholds the measurement invalidated

Two of the thresholds approved on 2026-11-28 do not describe the system they were
meant to measure, and PHASE-08 says so with the numbers rather than reporting a
failure that is not one:

- **`R_storage` ≥ 40% for the small and medium projects.** Derived by analogy with
  the large project, where the duplication is in the history snapshots. Those two
  projects have no snapshots: almost all of their bytes are published CSV tables,
  which ADR-006 keeps authoritative and which retention never deletes. What can be
  reclaimed is derived data and leftovers — 3.5% and 6.2% with the default classes,
  27.6% and 19.3% with the optional ones. A threshold for projects without history
  has to be set against what is reclaimable, not against the project size. Tracked
  in [#41](https://github.com/mpiress/BioMolExplorer/issues/41).
- **`IO` must not grow with the number of reuses.** It does not: the overhead is
  independent of reuse. It grows with the number of **indexed runs**, which the
  threshold did not name. That is a real defect, kept as `REQ-CAT-005` `BLOCKED`,
  and not a threshold to relax.

The other seven thresholds stand as approved. Neither amendment changes a
measurement: the numbers are in sections 16 and 18 of the PHASE-08 report.

## Amendment of 2026-12-06 (#41): the restated `R_storage` threshold, and `REQ-STO-006`

Three of the four things [#41](https://github.com/mpiress/BioMolExplorer/issues/41)
asked for landed, each measured. Evidence:
[history_compact_default_2026-12-06](../history_compact_default_2026-12-06/README.md).

### `R_storage` restated, by what a project is made of

The threshold of **≥ 40%** stands for a project whose history dominates its
bytes, and is met: the large project's snapshots are 211.7 GB of its 234.4 GB,
and 90.7% of them is recoverable with no restore lost.

For a project whose history does **not** dominate, the metric is inverted. The
question that matters there is not how much a cleanup can take away, but how
much of the project is not authoritative in the first place:

> **The bytes a project holds that are not authoritative — derived views,
> leftovers and materialized copies of inputs — must be at most 30% of its
> bytes.**

Measured in PHASE-08: **27.6%** (small, 55 MB of 199 MB) and **19.3%** (medium,
391 MB of 2,027 MB). Both met. This is a ceiling rather than a floor, so it gets
better as the architecture stops duplicating — [#40](https://github.com/mpiress/BioMolExplorer/issues/40)
lowered it directly by making the input views hard links to one store object —
and it cannot be met by deleting a user's authoritative results, which ADR-006
forbids anyway. The old threshold could only be met that way, which is why it
described nothing.

One correction to the PHASE-08 report's explanation, measured on 2026-12-06: it
says those two projects have no history snapshots. They do — 61 files, 16.8 MB in
the medium project and 35 files, 5.8 MB in the small one. The conclusion is
unchanged, and now rests on a measurement instead of on the absence of a folder:
16.8 MB is 0.8% of that project, and compacting every snapshot of both projects
returns **1.90 MB (0.09%)** and **0.80 MB (0.40%)**. The history is not where
their bytes are.

### Status changes

| Requirement | Was | Is | Evidence |
| --- | --- | --- | --- |
| `REQ-STO-006` | `BLOCKED` | **`IMPLEMENTED`** | The compact form is what an audited change writes, with no flag, and the full form is still read. Measured on the same file in both forms: the large project's biggest snapshot is 6,922,020,934 B and 105,400,099 B compact, 98.5% less. Migrating what earlier releases wrote has an entry point through ADR-010's two steps (`compact-history`, digest confirmation, `lifecycle_actions` row, audit file), applied on a copy of the reference workspace: 35 snapshots across three project sizes, **35 of 35 rebuilt byte-identical** to the recorded sha256, 32 of 32 also identical decoded. Applying it to the workspace in use is the owner's action, not a code gap |
| `REQ-PERF-002` | `BLOCKED` | `BLOCKED` | The `R_storage` half of the reason is settled by the restatement above, which the owner approved on 2026-12-06. What keeps it blocked is the other half, unchanged: `S_comp`, `CHR` and `ACR` with real engines were measured only on the 1ABE validation project, and molecular dynamics does not run in this environment (report, section 20) |

The rows in the PHASE-08 table above are left as they were written: they record
what was true at the end of that phase.

## Amendment of 2026-12-07 (#59): published results enter managed storage

[#59](https://github.com/mpiress/BioMolExplorer/issues/59) implements
[ADR-013](../../adr/0013-published-result-management.md), which takes the
decision ADR-003 deferred and ADR-010 did not cover. Evidence, in three parts:
[the store's adopt](../store_adoption_2026-12-06/README.md),
[adoption at publication](../published_result_adoption_2026-12-06/README.md) and
[the migration of what is already on disk](../result_adoption_migration_2026-12-07/README.md).

### Status changes

| Requirement | Was | Is | Evidence |
| --- | --- | --- | --- |
| `REQ-STO-001` | `IMPLEMENTED` | `IMPLEMENTED`, now for published results too | Until #59 the requirement was met *inside* managed storage while every published result sat outside it, so identical published content was stored as many times as it was published. Adoption puts them in: on a copy of the reference workspace, one project's 487 protected published names resolve to **152 inodes**, and the duplicates freed 15,213,798 B, confirmed against the folder's own size |
| `REQ-STO-006` | `IMPLEMENTED` | `IMPLEMENTED`, with the execution-folder half closed | The amendment of 2026-12-06 closed the history half. The other half — execution folders keeping full copies of results — is closed here: a published result **is** the content object, by hard link, at no byte cost. Measured on the large project's sample: 19,829 results brought under management added 19,829 names and **one** inode, and that one is the migration's own audit file |
| `REQ-STO-003` | `IMPLEMENTED` | `IMPLEMENTED` | Unchanged, and now load-bearing for every published result: `storage.copy_out` is the single way out of managed storage, 26 `copy2` and four `copytree` were converted to it, and a real redocking with Chimera, obabel and Vina produced **0** working files the owner cannot write |
| `REQ-CAT-005` | `BLOCKED` | `BLOCKED` | Unchanged and untouched by #59. The catalog still writes rows per indexed run — the same 405,919 rows for 122,572 distinct occurrences — and adoption addresses the bytes, not the row count. The measurement here puts a number on the gap from the other side: a dry run of that project listed **117,479 occurrences over 20,000 files** |

### One thing the measurement added to the record

The migration refused **231 of ~22,000** adoptable occurrences, every one of
them on the content contract of its own type — real results whose registered
type does not match what the file holds, including a `.biomol-view.json`
classified as a compound table. The divergence predates #59, the migration
refuses it by name and leaves the file writable where it is, and no requirement
covers it. It is recorded here rather than resolved.
