# ADR-004 — Computational cache signature model

- **Status:** Accepted
- **Date:** 2026-11-28
- **Phase:** PHASE-03 (#10)
- **Requirements:** REQ-CACHE-001, REQ-CACHE-002, REQ-ID-004, REQ-REUSE-002, REQ-REUSE-003, AC-03-05
- **Authors and reviewers:** Michel

## Context

The platform had **five** signatures, each correct within its own scope:

| Signature | Where | What it covers |
| --- | --- | --- |
| `stage_cache.stage_key` | A pipeline stage | `version: 2`, operation, effective parameters, bindings reduced to source plus asset, input content manifests, `operation_digest`, a runtime signature (packages plus tools), templates, input mode |
| `preparation_cache.receptor_key` | A prepared receptor | `schema: 1`, source structure digest, chain, receptor options, cofactors, pH, Chimera templates, tool manifest, the digest of `chimera_preparation`, the AST of four protocol functions |
| `ligand_cache.preparation_identity` | The ligand preparation adapter | Digests of eight adapter files and of the installed tools, including Chimera's internal modules |
| `vina_batch` (per-calculation identity) | One compound's pose | `identity(recipe)` over the recipe, plus an adapter digest |
| `dock6_cache.site_key` / `compound_key` | A DOCK6 grid and compound | Receptor, settings, tools (`bin` plus `parameters`), adapter, ligands, templates; `compound_key` adds only that compound's dependencies |

They **agree in substance**: canonical JSON, input content digests, tool digests
and an implementation digest. They differ in shape, and that is where the
problem PHASE-00 measured comes from:

- **F-08** — seven caches with roots and key formats of their own. Nothing
  compares two signatures from different scopes.
- **F-11** — **13 recomputations of units whose key was the same as a completed
  one, costing 0.92 h, with no reason for the refusal recorded anywhere.** A key
  answers "different"; it never answers "the charge model differs".

The second finding is what decides this ADR. The missing value is not a new
hash: it is being able to say **which component diverged**.

## Alternatives considered

| Alternative | Advantages | Disadvantages | Evidence |
| --- | --- | --- | --- |
| A — Declare a model, map the five signatures onto it and build new ones from it *(selected)* | One comparable shape; refusal with a reason; no already computed result is invalidated | The five still exist; the unification is of shape, not of implementation | F-08, F-11 |
| B — Rewrite the five to use the model | A single implementation | Every key changes, and the keys **are** the identity of scientific results the user has already computed: preparations, grids, poses and docking runs would all be recomputed | 01.3, REQ-MIG-004 |
| C — Keep them as they are and only record the reason | Minimal change | Without a common shape, "the reason" is not computable across scopes; it would be free text again | F-11 |
| D — One global signature per operation | Simple to describe | Loses the granularity that keeps DOCK6's `compound_key` from invalidating one compound when another is added | `dock6_cache.compound_key` |

## Selected solution

### The declared components

`cache_signature.COMPONENTS`, in the order a report reads them:

| Component | Content |
| --- | --- |
| `operation` | The operation type |
| `operation_version` | The operation's version |
| `parameters` | The **effective**, resolved parameters; cosmetic fields such as a block's position and title are excluded, as they already were |
| `inputs` | The content digest of each input — never a path, so relocating a project does not change the signature |
| `tools` | Tool identity: version and binary digest |
| `implementation` | The implementation digest |
| `schema_version` | The schema version |

The signature is the SHA-256 of the canonical JSON of those components,
prefixed by `signature_version`. The canonical serialization is one for the
whole platform: `sort_keys`, `ensure_ascii=False`, `allow_nan=False` — a `NaN`
is refused rather than hashed.

### What the decision actually delivers

`cache_signature.difference(available, requested)` walks the components in the
declared order and compares mappings **key by key**, because "the parameters
differ" is not a reason a user can act on, while
`parameters.charge_type: "gas" ≠ "am1bcc"` is. That is what closes F-11 and
satisfies REQ-REUSE-002 and REQ-REUSE-003.

### Mapping the five

None is rewritten. Each is read in terms of the model:

| Signature | `operation` | `parameters` | `inputs` | `tools` | `implementation` | `schema_version` |
| --- | --- | --- | --- | --- | --- | --- |
| `stage_key` | `operation` | `parameters` minus bindings and paths | `inputs` plus `path:<field>` | `runtime.tools` | `processing_version` | `version: 2` |
| `receptor_key` | receptor preparation | `receptor`, `cofactors`, `ph` | `source` (digest) | `tools` | `implementation` plus `protocol` | `schema: 1` |
| `preparation_identity` | ligand preparation | — | — | installed tools | digests of the eight adapter files | implicit |
| `vina_batch` | `docking_vina` | `recipe` | `recipe` (digests) | `vina` | `adapter` | implicit |
| `dock6_cache` | `docking_dock6` | `settings` | `receptor`, `ligands`, `grid` | `tools` | `adapter`, `site_adapter` | implicit |

**Intentional differences**, which the model does not erase:

- `preparation_identity` has neither inputs nor parameters: it identifies the
  *adapter and the tools*, not a computation. It is a component of other
  signatures, not an operation signature.
- `dock6_cache.compound_key` deliberately covers only the dependencies of the
  compound in question: adding another ligand does not invalidate a completed
  minimization. The model allows per-unit granularity.
- `receptor_key` includes the AST of four protocol functions. That is a finer
  implementation digest than the whole file's, and it is still an
  `implementation`.
- Three of the five have no explicit `schema_version`. The model requires one
  for new signatures; the existing ones keep their implicit version until a
  schema change forces them to declare it.

### The provisional signature of PHASE-01

`artifact_catalog.signature` was declared provisional in ADR-001, with the
`signature_version` column existing for exactly this. It is now built from the
model, and `SIGNATURE_VERSION` becomes 2. Since it is not yet used as a cache
key, the change invalidates nothing; the catalog's derivation version is raised
so that already derived operations are rebuilt with the new signature.

### The receptor compatibility rules

`receptor_compatibility` declares the eleven dimensions of a prepared receptor
as **values** rather than a hash: source structure, chain, model, solvent,
cofactors, protonation, pH, charge model, minimization, tools and the formats
the consumer requires. Ten are equality; `formats` is containment — a receptor
carrying more formats than the consumer asks for still serves, and one carrying
fewer does not, because the missing file would have to be produced anyway and a
partial reuse is how a silent inconsistency starts.

Publication now records the descriptor beside the files. An entry published
before it existed stays usable by its own exact key and is **not** eligible for
reuse by another module: insufficient provenance is not reused automatically
(REQ-PROV-002).

## Rationale

Alternative B is the naive reading of "unify the signatures", and it would be
destructive: the keys are the identity of hours of scientific computation
already done. C cannot compute reasons across scopes. D would lose the
granularity DOCK6's `compound_key` has for good reasons.

Declaring the shape and mapping the implementations delivers what the
requirements ask — determinism, component coverage, a shared model, and the
reason for a refusal — without invalidating a single result.

## Trade-offs

- The five implementations still exist. REQ-CACHE-002 is met by documented
  mapping, not by a single function.
- The model is not imposed retroactively: an existing signature migrates only
  when a schema change forces it.
- `difference` compares one level of nesting. A parameter that is a deep object
  is reported whole.
- The avoided-time estimate (ACR) uses the median of the units of the same
  operation that did execute. An operation whose units were all reused has no
  such measurement, and the report says `unknown`.

## Scientific implications

No algorithm, protocol or tolerance changes. No existing key changes, so no
preparation, grid, pose or docking run already computed is invalidated. What
changes is what the platform can **say**: a refused reuse now has a reason, and
an incompatible receptor is refused by the dimension that differs instead of
being silently recomputed.

The `formats` refusal is more restrictive than the previous behavior, on
purpose: it prevents a partial reuse.

## Migration implications

Additive. The descriptor is a new key in the entry's manifest, and
`restore_valid` checks `key` and `files`, so older entries stay valid. An
earlier release reads the manifest and ignores the descriptor.

The catalog's signature changes version and the derived operations are rebuilt
on the first open — index work, never scientific work.

## Validation requirements

| Criterion | Verification |
| --- | --- |
| Determinism and component coverage | `test_receptor_reuse.SignatureModelTests` |
| `difference` names the field | `test_the_difference_names_the_field_that_diverged` |
| One dimension per refusal | `test_receptor_reuse.ReceptorCompatibilityTests`, one test per dimension |
| The reason for a refused reuse | `test_reuse_decisions`, including the case F-11 counted |
| CHR and ACR | `test_reuse_decisions.MetricTests` |
| Scientific validation | `docs/validation/phase_03_receptor_reuse_2026-11-28/README.md`, with real engines |

## Deviations from the reference specification

| Deviation | Reason |
| --- | --- |
| The five signatures are mapped, not rewritten | Rewriting them would invalidate scientific results already computed; #10 asks for a mapping and for the intentional differences to be documented, which is what this is |
| `schema_version` stays implicit in three of them | Making it explicit would change the key, at the same cost as above |
