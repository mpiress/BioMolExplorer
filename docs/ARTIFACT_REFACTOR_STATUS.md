# Artifact refactor status

Updated: 2026-12-05

> Historical implementation/validation snapshot. The statuses and test counts below are dated evidence, not a fresh certification of the current checkout. See the [current source reference](en/current_reference.md) and [documentation audit](documentation_audit_2026-11-13.md).

## Scientific artifact architecture (#6), PHASE-00 to PHASE-08

The work of [#6](https://github.com/mpiress/BioMolExplorer/issues/6) — identity
model, catalog, content store, cache signature, dependency-aware execution, data
access, visualization, lifecycle and the integration of the remaining modules —
ran in nine phases, each with its own report under `docs/validation/`. The
decisions are in the twelve [ADRs](adr/) (bilingual). The requirement register
and the final state of every requirement and acceptance criterion are in
[requirements.md](validation/artifact_architecture_assessment_2026-11-26/requirements.md).

| Phase | Subject | Status | Evidence |
| --- | --- | --- | --- |
| PHASE-00 (#7) | Assessment, inventory and baseline benchmarks | Complete | [artifact_architecture_assessment_2026-11-26](validation/artifact_architecture_assessment_2026-11-26/README.md) |
| PHASE-01 (#8) | Identity model and versioned catalog schema | Complete | [phase_01_identity_catalog_2026-11-28](validation/phase_01_identity_catalog_2026-11-28/README.md) |
| PHASE-02 (#9) | Content-addressed store and artifact manager | Complete | [phase_02_content_store_2026-11-28](validation/phase_02_content_store_2026-11-28/README.md) |
| PHASE-03 (#10) | Receptor reuse pilot, with real engines | Complete | [phase_03_receptor_reuse_2026-11-28](validation/phase_03_receptor_reuse_2026-11-28/README.md) |
| PHASE-04 (#11) | Dependency-aware incremental execution, recovery, concurrency | Complete | [phase_04_incremental_2026-11-29](validation/phase_04_incremental_2026-11-29/README.md) |
| PHASE-05 (#12) | Unified data access and analytical storage | Complete | [phase_05_data_access_2026-12-02](validation/phase_05_data_access_2026-12-02/README.md) |
| PHASE-06 (#13) | Visualization data retrieval | Complete | [phase_06_visualization_2026-12-03](validation/phase_06_visualization_2026-12-03/README.md) |
| PHASE-07 (#14) | Legacy migration, integrity and artifact lifecycle | Complete | [phase_07_lifecycle_2026-12-04](validation/phase_07_lifecycle_2026-12-04/README.md) |
| PHASE-08 (#15) | Remaining modules, validation, benchmarks and final report | Complete, with the limits listed in its report | [phase_08_integration_2026-12-05](validation/phase_08_integration_2026-12-05/README.md) |

What PHASE-08 integrated, one pull request per module group: fingerprints,
similarity/graphs and ADMET; ligand, receptor and structure preparation; the
remaining DOCK6 modes, consensus and pose validation; Amber Score and molecular
dynamics; retrieval. Every unit-level cache now records its reuse decision with
the reason, and the stage identities of the five pull requests move to no new
value: measured 0 canonical identities moved between PHASE-07 and PHASE-08.

Open items are not marked complete: the final report lists, with its
justification, every requirement left in `BLOCKED` (molecular dynamics and
ADMET-AI not validated with their real engines, for want of `sander`/`pmemd` and
of the ADMET-AI model; cleanup application and per-block force without an
interface entry point; the compact history form not yet the default) and the
stage identities that PHASE-05 to PHASE-07 moved without an audited alias.

Follow-up work opened from that report is tracked in its own issues. The first
of them, #40 (redundant cache roots), has its measurement in
[cache_roots_inventory_2026-12-05](validation/cache_roots_inventory_2026-12-05/README.md):
the ten declared roots, each measured with data by the path that creates it, and
what each one duplicates. Nothing was removed by that inventory.

## Semantic artifact migration (2026-11-06)

The section below records the semantic artifact migration that preceded #6, as
verified on 2026-11-06. A step is marked complete only after its focused
regressions pass.

| Step | Status | Evidence |
| --- | --- | --- |
| Preserve future semantic references in the editor | Complete | `InputEditor.read()` now preserves port, selection, current/pinned mode and artifact identity; focused reopen regression passes. |
| Resolve current and pinned references through execution manifests | Complete | Central resolver handles current ports, entity indexes and pinned/shared occurrences; generic, graph, docking and MD adapters consume `_resolved_paths`. |
| Automatically index published entities | Complete | Transactional publication indexes each occurrence/content revision once and records index errors without failing science; focused registry test passes. |
| Complete scientific contracts and semantic selectors | Complete | Required/conditional inputs, batch cardinality, schemas and metadata are declared; new UI links show producer port/mode and hide physical selectors. |
| Integrate specialized resolvers | Complete | Graph, docking, redocking helpers and MD consume manifest-resolved paths before applying their scientific adapters. |
| Fix cache and deferred-configuration regressions | Complete | Cross-block historical cache aliasing and nested async preparation deadlock fixed; both named regressions pass. |
| Migrate legacy/imported projects | Complete | Startup/save/import migration is idempotent, backfills imported runs and records incompatible/ambiguous references without guessing. |
| Alzheimer integration coverage | Complete (architectural) | Small coherent AChE/BChE/BACE1 DAG tests cover branches, convergence, future 4M0E/chain selection, manifests, multiple compounds and reopen persistence. External engines are not scientifically validated by mocks. |
| Portuguese and English documentation | Complete | Architecture guides document contracts, registry, selection, cache/provenance and migration; generated HTML validation passes. |

Consolidated validation: 162 tests passed across semantic artifacts, Alzheimer DAGs, registry/publication, cache, file selection, graphs, project portability/import, pipeline execution, strict ports, docking sources, MD/Amber and redocking. Documentation — 34 generated pages validated. `py_compile` and `git diff --check` pass.

Scientific engine acceptance remains separate from architectural tests. Mocked
or fixture-based docking tests must not be reported as validation of Vina,
DOCK6, AmberTools, or Amber Score.
