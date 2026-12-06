# Architecture decision records

ADRs (Architecture Decision Records) document the decisions of the scientific
artifact architecture described in #6 and in sub-issues PHASE-00 to PHASE-08
(#7 to #15). Each decision records its context, alternatives, solution, rationale,
trade-offs, scientific and migration implications, validation requirements and
deviations from the reference specification.

## Process

- An ADR is created in the phase listed below, with status **Proposed**, from the
  [template](adr/0000-template.md).
- A decision becomes **Accepted** when its AC criteria have verifiable evidence.
  A superseded decision is never deleted: its status becomes
  **Superseded by ADR-XXX**.
- Numbers are permanent and never reused.
- Each ADR has a Portuguese version (`docs/adr/`) and an English one
  (`docs/en/adr/`).

## Index

| ADR | Decision | Phase | Status |
| --- | --- | --- | --- |
| ADR-001 | [Scientific artifact identity model](adr/0001-artifact-identity-model.md) | PHASE-01 | Accepted |
| ADR-002 | [Persistent metadata catalog technology](adr/0002-catalog-technology.md) | PHASE-01 | Accepted |
| ADR-003 | [Content-addressable storage strategy](adr/0003-content-addressable-storage.md) | PHASE-02 | Accepted |
| ADR-004 | [Computational cache signature model](adr/0004-cache-signature-model.md) | PHASE-03 | Accepted |
| ADR-005 | [Dependency tracking and invalidation](adr/0005-dependency-invalidation.md) | PHASE-04 | Accepted |
| ADR-006 | [Analytical dataset storage](adr/0006-analytical-dataset-storage.md) | PHASE-05 | Accepted |
| ADR-007 | [Unified data access interfaces](adr/0007-unified-data-access.md) | PHASE-05 | Accepted |
| ADR-008 | [Transactional publication and recovery](adr/0008-transactional-publication.md) | PHASE-02 | Accepted |
| ADR-009 | [Project migration and backward compatibility](adr/0009-project-migration-and-compatibility.md) | PHASE-07 | Accepted |
| ADR-010 | [Artifact lifecycle and retention](adr/0010-artifact-lifecycle-and-retention.md) | PHASE-07 | Accepted |
| ADR-011 | [Visualization data retrieval](adr/0011-visualization-data-retrieval.md) | PHASE-06 | Accepted |
| ADR-012 | [Scientific metadata authority and provenance](adr/0012-metadata-authority-and-provenance.md) | PHASE-07 | Accepted |
| ADR-013 | [Published results under content-addressed management](adr/0013-published-result-management.md) | Follow-up (#52) | Accepted |

## Starting evidence

The PHASE-00 assessment is in
[docs/validation/artifact_architecture_assessment_2026-11-26](../validation/artifact_architecture_assessment_2026-11-26/README.md)
(in Portuguese, following the validation reports convention). It contains the
inventory, the baseline measurements, the requirement register and the
implementation plan that every ADR must take into account.
