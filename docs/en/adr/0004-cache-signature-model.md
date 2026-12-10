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
| Stage key unchanged; components, difference and decision; ledger, CHR and ACR per module; fingerprint and ADMET migration; ligand, structure and receptor preparation | `test_module_signatures` |
| Audited processing identities | `test_processing_identity` |
| Scientific validation | `docs/validation/phase_03_receptor_reuse_2026-11-28/README.md`, with real engines |

## PHASE-08 integration

Up to PHASE-08 the receptor and the catalog used the model, but no module
cache did. The integration works at two levels.

**Stage.** `stage_cache.stage_configuration` builds the configuration that
`stage_key` always used, and `configuration_key` turns it into the same key,
byte for byte, so no earlier run loses its reuse. `stage_components` reads that
configuration into the seven components. Values longer than 160 characters
become `sha256:<digest>`, runtime packages become `package:<name>` and
templates `template:<name>`. The components are kept in the run JSON
(`cache_components`) and derived into the catalog table `stage_signatures`
(migration 4). When a stage is planned, `pipeline._stage_decision` compares the
key with the latest recorded signature of the same stage and writes the
`reuse_decision`: `reused_history`, `reuse_disabled`, `no_candidate`,
`no_historical_match` or `signature_changed`, the last with the difference (up
to 20 entries) and the explanation.

**Unit.** Inside a stage, each module keeps its own checkpoints (one
fingerprint per molecule, one set of ADMET descriptors per molecule). The
`checkpoint_ledger` records each unit in a JSONL file of the job
(`BIOMOL_CHECKPOINT_LEDGER`), with the outcome (`reused` or `recomputed`), the
reason (`no_candidate`, `signature_changed`, `content_changed`,
`reuse_disabled`), the time and, for up to five units per module, the
difference. Each line is a single write in append mode, below 3.5 KB, so
parallel workers do not interleave lines. The job supervisor summarizes the
file, the run keeps the summary with the stage (`checkpoint_decisions`), and
`reuse_decisions.summary` reports CHR and ACR per module, separate from the
stage metrics. The avoided time is estimated from the median of the units that
computed in the same job; a module whose every unit was reused reports it as
unknown.

**Migrated modules.**

| Module | Signed key | Earlier entries |
| --- | --- | --- |
| Fingerprints (`molecular_cache`) | `fingerprint`: `kind`, `radius`, `bits`; input: SHA-256 of the canonical SMILES; RDKit; digest of the worker and of the parser | Table `entries`, read, verified by SHA-256 and copied into `signed`; never written |
| ADMET descriptors (`admet_descriptors`) | `admet_descriptors`: alert catalogs, legacy profile; input: SHA-256 of the SMILES; RDKit; digest of the evaluator and of `calculate` | Key of the earlier recipe recomputed for the wrapper of each release that wrote it (`LEGACY_WRAPPERS`) and copied under the signature |
| Similarity and graphs | Stage components | No unit cache |
| Ligand preparation (`ligand_cache`) | Key unchanged; `ligand_preparation` components: options, pH, engines; code and structure (SMILES or pose digest); Chimera and Open Babel, one digest each; the eight adapter files | Entries without components are still reused; reuse records the subject in the index |
| Redocking structure preparation (`structure_cache`) | Keys unchanged; `structure_receptor_preparation` and `structure_ligand_preparation` | Entries without components are still reused |
| Vina, DOCK6 (compounds and site), charges, minimization, MD support (`calculation_cache`) | Keys unchanged; the unit (compound, receptor, step, pair) and the recipe recorded with the entry | Earlier entries are still reused; they have no unit recorded, so they explain no miss |
| Receptor preparation (`preparation_cache`) | `receptor_key` unchanged; `receptor_preparation`: receptor, cofactors, pH; source and chain; tools; implementation, protocol and templates | Same |
| Molecular dynamics and Amber Score (`md_cache`, recorded by `wrappers/dynamics.py`) | Per-pair signature unchanged; `molecular_dynamics` components: execution settings and the result cache epoch; receptor digest and ligand identity; each group of the software identity as one digest; the adapter as the implementation | Entries without components are still reused; they explain no miss |
| PubChem responses (`crawlers/pubchem`) | Key unchanged; `pubchem:<endpoint>` components: the parameters of the query (threshold, records, property list) and the identifier asked about (SMILES, name, or the CIDs by digest and count); `tools` names the service | Responses already retrieved are still reused; an unreadable or incomplete one is fetched again |
| wwPDB chemical definitions (`structure_selection.component_path`) | File unchanged (`<cache>/ccd/<code>.cif`); the component code is the subject | A retained definition is reused and recorded as a download avoided |

The earlier ADMET recipe used the digest of the whole wrapper file, so any edit
to it discarded every entry. The digest is now that of the calculation
function, and an edit unrelated to the calculation invalidates nothing.

The preparation caches keep their keys: the components read the same request,
as the mapping above prescribes. A file-based cache cannot tell whether the
same compound or receptor was prepared under other settings, so
`checkpoint_ledger.SubjectIndex` keeps, per subject, the components of its
latest entry in `<root>/.subjects`. The index is derived and disposable: losing
it only turns `signature_changed` into `no_candidate`. Receptors are prepared
together in one Chimera session, so the time of one is not measured and the
avoided time is reported as unknown.

Vina, DOCK6, charges, minimizations and MD support all go through
`CalculationCache.restore` and `remember`, and the files that build their keys
(`vina_batch.py`, `vina_session.py`, `dock6_cache.py`, `caad/docking.py`) enter
those keys as direct digests. So the recording lives in `CalculationCache`
itself: the last miss before the computation starts the clock, and `remember`
records the unit. The reason is decided once the metadata is known: another
entry of the same unit under another key is `signature_changed`, with the
difference between the recipes (or the components) when both recorded them.
DOCK6 records no recipe, so its difference stays empty instead of being
guessed. A cache that records its own units turns this recording off
(`structure_cache`). Consensus and pose validation have no unit cache; the
stage components cover them.

One molecular-dynamics pair — the Amber Score simulation, the longest unit the
platform computes — is recorded by the wrapper that drives it
(`wrappers/dynamics.py`), because `md_cache.py` and `md_engine.py` enter the
per-pair signature as direct digests and may not be edited. The wrapper reads
the same request it already hashes a second time, by component, declares it
with `CalculationCache.describe`, and records the pair after `remember`
succeeds: a pair that failed is not a checkpoint and is not recorded. `describe`
keeps the components and the subject (the pair identity) with the entry the
index writes, so the next miss of the same pair is explained by the setting,
input, tool group or adapter that changed. A candidate that existed, in the
project index or among the seeded runs, and whose content did not verify is
`content_changed`. The support checkpoints of a simulation (topology, charges,
cofactors, the periodic kernel) are units of their own and are recorded by
`CalculationCache`; the Amber preparation records no recipe, so, like DOCK6, it
names no difference. The MD analysis and the MD consensus have no unit cache.

**Retrieval.** A cached PubChem response is the service's answer to a question,
so the question identifies it: the endpoint, the parameters of the query and
the identifier it asks about. The code that reads the answer is not part of the
answer, which is why `tools` names the service alone and `implementation` is
empty — the key does not carry them either. The subject is one kind of question
about one identifier (`fastsimilarity_2d/smiles/cids smiles:CCO`), because the
same molecule is asked two different things, and a changed threshold is a
changed signature of the similarity question and not of the molecule. The
components are kept per subject in `<cache>/pubchem/.subjects`, by the same
`SubjectIndex` the preparation caches use. A response that cannot be parsed, or
a property response that does not carry every CID that was asked for, is a miss
(`content_changed`) and is fetched again: the completeness rule is the one
already applied before writing, now applied on reading as well, so an
incomplete response written by an earlier release no longer fails every later
run. ChEMBL, ZINC and the structure downloads keep no response cache and have
no unit to record; the wwPDB chemical definitions do, and a retained one is
recorded as a download this run avoided. Its request has no parameters — it is
the component or nothing — so there is no difference for a reason to name.

**Processing identities.** Stage keys carry `operation_digest` and
`implementation_digest`, and the ligand-preparation key carries a digest per
adapter file. Any edit to those files moves these identities, and every earlier
result stops being reused even when the science does not change. The
platform's answer is an audited alias in `resources/processing_compatibility.json`.
PHASE-08 found that PHASE-05 to 07 moved these identities without one; the
PHASE-08 changes got theirs (one audited entry per PR of the phase, all to the
PHASE-07 values), and `test_processing_identity` now compares the identities
with a reviewed snapshot, including the files other keys hash directly, with no
alias.

**Amendment of 2026-12-08 (#42): the alias asserted less than it appeared to.**
The review of PHASE-04 to 07 found no scientific change — the scope of the eight
identities that moved reduces to twelve files, and every change in them is a
query-plan hint, a memoization, a shallow copy where the caller owns the object,
a deterministic drawing order for a figure, a translation of a legacy selector
that only acts where resolution already failed, or ADR-012's provenance gate,
whose refusal means recomputing with the same code. But measuring the alias
before writing it showed it would have no effect: an alias maps the digest the
installed code *computes*, while a result stores the literal identity of the
code that produced it, and that literal was compared raw. A canonical value is
one value, and cannot coincide with three historical ones. Two things now exist:
`audited_identity` says in one place when a recorded identity is today's through
an audited alias, and `stage_configuration`/`_cache_key` accept a
`processing_version` used **only** to reproduce the key of a result of an
audited earlier identity — everything else in the key still has to match, and
without an alias the stage is recomputed. The same measurement found an older
problem: `compatible_processing_digest` resolves exactly one hop, and 28 alias
targets were neither a current identity nor a key, ending the chain. Fifteen
were re-pointed and the 32 keys that pointed at them were carried to the same
canonical; thirteen remain, either because no audit names the identity they
belong to, or because one digest was audited as two identities that are distinct
today — the map is keyed by digest alone, not by `(operation, digest)`. Measured
on the reference workspace: 433 of the 2,020 recorded identities reach the
installed one again, with 149,414 files and 5,727,882,150 B verified against
their recorded hashes and no mismatch; before, the number was zero. See
`docs/validation/processing_identities_phases_04_07_2026-12-08`.

**Amendment of 2026-12-08 (#78): one digest can belong to several operations,
and a map keyed by the digest alone could not say which.** The 1,587 values #42
left unreachable were traced commit by commit: one worktree per commit between
2026-10-15 and 2026-12-02, with `pathlib.Path.read_bytes` instrumented during
the real `operation_digest` call, so the file list is a byproduct of the digest
the product itself computes. Of the 64 commits, 49 are measurable; the other 15
are from October and cannot have produced a November identity, because
`operation_digest` did not exist yet or that commit's `stage_cache.py` does not
compile. The result split the problem in two. **356 units have an origin
commit** — and 214 of them sit on values that, at the origin commit itself, were
the identity of several operations at once, because their import closures
coincided; such a value cannot name a single canonical in the flat map, and that
was the cause of twelve of the thirteen superseded targets #42 could not
re-point. Hence `operation_aliases`: keyed by operation and then by digest,
consulted before the flat map, which is not rewritten. **1,231 units match no
commit at all**: each value falls strictly between two commits whose digests for
that operation are both different — `similarity` stayed at `951d60b4` from 10-29
to 11-26, and what is recorded on 11-08 is `0fa9e728`. They were produced by
working trees that were never committed, their scope is unrecoverable, and they
are therefore recorded as unknown origin, with no alias: no audit can say
whether the method changed when the code that ran was never stored.

Reviewing the 356 recoverable units classified **three identities as
non-scientific** (`retrieve_pubchem`, `retrieve_structures` and `consensus`) and
**eight as moved by science**: receptor preparation began sanitizing the
structure before Chimera loads it, on 2026-11-13, after those results, and the
receptor docked today is not November's. Consensus is the subtle case:
`generate_consensus`, `consensus_model.py` and `consensus_io.py` are identical
to today byte for byte, and sanitation entered the closure without consensus
ever running it — it reads score tables, whose producers carry identities and
input digests of their own. Measured on the reference workspace: **688 of the
2,020 recorded identities reach the installed one, against 433 before**, and
**631 of those also pass the product's byte gate** (`manifest_matches`), with
193,262 files and 7,273,173,430 B verified against their recorded hashes. The 57
the gate refuses expose an older defect rather than a risk of the alias: in each
one the result's `pdb_codes.csv` was rewritten some 35 minutes after all of its
siblings, by a downstream consumer writing inside the artifact folder of a
finished result. See `docs/validation/november_identities_2026-12-08`.

**Amendment of 2026-12-09 (#85): the consumer identified, and the alias the fix
required.** The downstream consumer of the amendment above is
``perform_redocking``, in the write that reduced the producer folder's
``pdb_codes.csv`` to the pairs that survived preparation. The trace that
identified it: for the same file, in the same execution, the *stage* and the
*batch* record different digests, because a stage re-records its manifest on
every reuse and so picked the truncated file up. It was not the RMSD table of
the ``caad`` layer's engine -- the file on disk has no ``RMSD`` column.

Fixing it touched ``wrappers/redocking.py``, which is in the import closure of
five operations, and moved the identities of ``redocking``,
``prepare_structures``, ``docking_vina``, ``docking_dock6`` and ``consensus``.
The classification is **routing**: the poses, the RMSD values and the pairs that
prepare well or badly are the same; what changed is where the redocking's table
is published and that the producer's folder is no longer rewritten. The earlier
identities keep their scientific contract, through
``audit_2026_12_09_issue_85_producer_index`` -- in the qualified section, because
``09bc2d53`` and ``cd7d74f2`` are each shared by two operations.

What the measurement forced to be fixed alongside: 55 alias targets (48 in the
flat map, 7 under ``consensus``) were the installed identity of a moved
operation and would have been left pointing at a superseded target -- #42's
defect, now a mandatory step of every identity change. None of the 2,020 units
of the reference workspace records the moved identities directly, but 55 entries
reached them.

The caveat recorded in the audit: an old result adopted through these aliases
has no ``Target/pdb_codes.csv`` in its own output, because that table used to be
written into the producer's folder. No consumer reads it -- the only RMSD reader
outside the wrapper is ``get_better_complex``, in a branch that raises
immediately.

## Deviations from the reference specification

| Deviation | Reason |
| --- | --- |
| The five signatures are mapped, not rewritten | Rewriting them would invalidate scientific results already computed; #10 asks for a mapping and for the intentional differences to be documented, which is what this is |
| `schema_version` stays implicit in three of them | Making it explicit would change the key, at the same cost as above |
| The DOCK6 receptor site (spheres and grid) records its reuse but not its first computation | The pre-check in `dock6_cache.restore_site` skips the `restore` when the key has no entry, and it is the `restore` that starts the unit's clock. The two files on that path (`dock6_cache.py` and `caad/docking.py`) have their digest entering the key raw, with no alias possible: fixing the order would invalidate every DOCK6 grid already computed. Measured effect: that unit enters the `CHR` with hits only, and its avoided seconds stay unknown — 1 of 24 units in the PHASE-08 real-engine validation |
