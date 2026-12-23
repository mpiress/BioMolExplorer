# Declaring a new block: contracts, signatures and validators

This guide is for whoever is adding a scientific operation to the pipeline. It
walks through the points where a block declares itself — ports, artifact types,
content contract, cache signature and the record of the reuse decision — and
says what each one guarantees. The names here are the code's: every section
points at the file where the declaration lives.

The decisions behind this model are in the
[ADRs](architecture_decisions.md), chiefly
[ADR-001](adr/0001-artifact-identity-model.md) (identity),
[ADR-004](adr/0004-cache-signature-model.md) (cache signature) and
[ADR-005](adr/0005-dependency-invalidation.md) (invalidation).

## The whole path, in one table

| Step | File | What the declaration guarantees |
| --- | --- | --- |
| 1. The operation exists | `biomolexplorer/operations.py` | The module and function that run, with required and optional parameters and enumerations |
| 2. The input and output ports | `biomolexplorer/artifact_contracts.py` | What the block accepts and publishes, by scientific type; the canvas only offers compatible connections |
| 3. Cardinality and requirement | `INPUT_RULES`, `OUTPUT_CARDINALITY` | A required input does not let the run start without it; a `one_or_many` port accepts a batch and a single occurrence |
| 4. The role of each published file | `ROLE_PORTS` | Every output reaches the right port without guessing from the filename |
| 5. The content contract | `CONTENT_CONTRACTS` + `biomolexplorer/artifact_validation.py` | Invalid content is neither published nor returned as a cache hit |
| 6. The signature of the unit | `biomolexplorer/cache_signature.py` | Two equivalent runs have the same key, and a difference is named by component |
| 7. The record of the decision | `biomolexplorer/checkpoint_ledger.py` | Every reused or recomputed unit leaves a record with its reason |
| 8. The processing identity | `biomolexplorer/stage_cache.py` and `resources/processing_compatibility.json` | Changing the code invalidates what depends on it; an audited alias preserves what did not change method |

## 1. Register the operation

`OPERATIONS` maps the operation's name to an `OperationSpec`: the module, the
function, the required parameters, the optional ones and the accepted
enumerations.

```python
'pose_validation': OperationSpec('wrappers.pose_validation', 'validate_poses',
    ('base_input_path', 'target'),
    ('base_selected_mols', 'pose_inputs', 'strict_filter', 'vdw_clash_scale', ...)),
```

Parameters with rules of their own get a dedicated validator in
`validate_parameters`, in the same file — that is where `pose_validation`
checks its tolerances before any run starts.

From there the CLI, the job service and the editor see the operation. Nothing
else is needed to run it, and that is exactly why the following steps exist:
without them the block runs, but it takes no part in reuse or provenance.

## 2. Declare the ports

`OUTPUT_PORTS` and `INPUT_PORTS` name the ports and the **scientific types** of
each. The type is what the consumer understands, not the file suffix: one
`.mol2` may be `prepared_structures`, `molecular_poses` or `compounds`, and the
difference decides who may consume it.

```python
OUTPUT_PORTS['docking_vina'] = {'docking_results': ('vina','molecular_poses'),
                                'compounds': ('compounds',), 'receptors': ('receptor_pdb',)}
INPUT_PORTS['docking_vina']  = {'base_input_path': ('structures','prepared_structures'),
                                'base_selected_mols': ('compounds','vina','dock6')}
```

If the block produces an artifact of a type that does not exist yet, add it to
`TYPES` with the scientific entity it stands for (`entity_kind`), the required
metadata and the expected columns. The `entity_kind` is what ties the artifact
to the entity in the catalog — it is how a search for a compound finds all of
its poses.

`INTERNAL_PORTS` is there for the case where an output is published,
downloadable and listed, but must **not** be connected on the canvas: it is
what redocking does with the control pose of its own protocol.

## 3. Cardinality and requirement

`INPUT_RULES` declares, per port, the cardinality and whether the input is
required. The requirement may be conditional, written as `field=value`:

```python
'retrieve_pubchem': {'base_input_path': ('one_or_many','reference_source=compounds')},
```

That input is required only when the user chooses `reference_source=compounds`.
Validation happens before running, with the message naming the port.

## 4. The role of each output

A worker that writes `morgan_<input>.csv` and `maccs_<input>.csv` publishes two
files from the same operation. `ROLE_PORTS` says which port each role belongs
to, and it is that table — not the filename — that decides the destination.
Declare the role along with the output; inference from the name exists only for
legacy results and is the last attempt, never the first.

## 5. The content contract

`CONTENT_CONTRACTS` names, for each type, the validator implemented in
`artifact_validation`: `table`, `structure`, `prepared`, `pose`,
`download_list` or `present`. The contract runs **twice**: on publication, so
invalid content never enters the store, and before reuse, so it never comes out
of it as a cache hit.

Each contract is as deep as its type justifies. A score table is checked by its
declared columns, not row by row: reading fifteen thousand rows to publish them
would cost more than it protects. A prepared engine input is checked by the
validators that already exist for it, because native Vina aborts the process on
a malformed PDBQT instead of raising.

A new type needs a function in `artifact_validation` and an entry in
`CONTRACTS`. It raises `InvalidContent` with the message the user will read.

## 6. The signature of the unit

A **unit** is the smallest calculation worth reusing: a receptor–ligand pair, a
prepared ligand, a service response. Its signature is built by component:

```python
from biomolexplorer.cache_signature import components, signature, difference

request = components(operation='pose_validation', operation_version=2,
                     parameters={'tolerance': 0.25}, inputs={'pose_sha256': digest},
                     tools={'rdkit': version}, implementation=implementation_digest(),
                     schema_version=1)
key = signature(request)
```

The seven components are `operation`, `operation_version`, `parameters`,
`inputs`, `tools`, `implementation` and `schema_version`. The separation is not
cosmetic: it is what makes it possible to say **what** changed.
`difference(available, requested)` returns a list of `{component, field,
available, requested}`, and that list is where the sentence the user reads comes
from — "the charge model differs: published `gas`, requested `am1bcc`" —
instead of "the key changed".

Three rules learned in the earlier phases:

- **Inputs enter by content, not by path.** A file digest survives a copy, a
  moved folder and a project migration; an absolute path does not.
- **The code that reads the answer is not part of the answer.** In a unit whose
  product comes from an external service, `tools` names the service and
  `implementation` is empty — because that is what the key already meant.
- **Existing keys are mapped, not rewritten.** Rewriting would invalidate
  scientific results already computed. When the old key does not carry a
  component, it stays implicit, and ADR-004 records the intentional difference.

`CalculationCache` is the ready-made implementation of this mechanism for
whoever writes files: `restore(key, targets)` attempts the reuse,
`remember(key, files)` publishes, `explain(key, components, subject)` says why
there was no hit. A cache whose module cannot be edited — because its digest
goes raw into the key — uses `describe(key, components, subject)` before the
`restore`, and the wrapper records the decision in its place.

## 7. Record the decision

The record is a JSONL file named by `BIOMOL_CHECKPOINT_LEDGER`:

```python
from biomolexplorer.checkpoint_ledger import record
record('pose_validation', key, 'recomputed', reason='signature_changed',
       seconds=elapsed, difference=difference(available, request), subject=code)
```

The outcome is `reused` or `recomputed`; the reason is `reused`,
`no_candidate`, `signature_changed`, `content_changed` or `reuse_disabled`.
`checkpoint_ledger.summarize` reads the file and returns, per module, the
units, the hits, the seconds spent, the seconds avoided and the count per
reason; `reuse_decisions.checkpoints` turns that summary into `CHR` and `ACR`
per module and overall. The Appendix A.5 metrics come from there, not from an
estimate.

Two obligations the model imposes that are easy to miss:

- **One unit, one record.** If the wrapper records, the cache does not record
  again (`cache.ledger = False`). Two records of the same unit spoil the `CHR`.
- **Spent time is measured, not estimated.** Without `seconds` on the computed
  unit the `ACR` is not computable, and the summary reports `unknown_units`
  instead of inventing a number.

`SubjectIndex` keeps the components **per subject** (`<root>/.subjects/…`) so
the next run can compare request against request. Choose the subject carefully:
it is the question, not the object. Two distinct questions about the same
molecule are two subjects; if they share one, each erases the other's memory
and the recorded reason becomes `signature_changed` where it should be
`no_candidate`. The index is derived and disposable: deleting it costs an
explanation, never a recomputation.

## 8. The processing identity

`stage_cache.implementation_digest()` digests the files that implement the
processing; `operation_digest(op)` digests the operation's import closure.
Changing either invalidates what depends on it — which is the correct behavior
when the method changed, and an unnecessary recomputation when it did not.

When the change does **not** alter the method — an added record, a comment, a
helper — add an audited entry to `resources/processing_compatibility.json`,
mapping the new digest to the previous one, and update the guard
`tests/test_processing_identity.py`. The audited entry carries the reason and
the scope of every identity it moves; it is what separates "the method is the
same" from "nobody checked".

Two rules of the map, which #42 found violated and the tests now enforce.
`compatible_processing_digest` resolves **exactly one hop**: if the target you
choose is already the key of another alias, every result that recorded your
digest stops one hop short of the canonical and is recomputed — point at the
canonical, not at the previous link. And a result stores the literal identity of
the code that produced it: `audited_identity` is what reconciles that literal
with the installed one, which is why the audited entry has to exist for every
historical value meant to stay reusable, not only for the most recent.

A third rule, from #78: one digest can be the identity of **several operations
at once**, because their import closures are the same files — on 2026-11-07 a
single value was what `retrieve_structures`, `retrieve_compounds`,
`retrieve_zinc` and `expand_similar_compounds` all computed. Such a value
cannot be aliased in the flat map, which would have to name four canonicals.
`operation_aliases` is the map for those: indexed by operation and then by
digest, consulted before the flat one, so the entry says which operation the
audit is about and applies to no other. The flat map keeps meaning what it
always meant — this value, for any operation that computed it — and is not
rewritten, because its order is the history of the file.

Some files have their digest go **raw** into a checkpoint key, with no alias
possible: the list is `RAW_KEYED`, in `tests/test_processing_identity.py`.
Editing them invalidates results already computed. If the new block needs
something from them, add the behavior in another module.

### How wide the closure is

The closure walk is syntactic: `ast` over the whole file, not over the branch
that runs. An `import` written inside an `if` enters the closure even when the
condition is never true for that operation. And because `input_validation` is
seeded into **every** operation's closure, an import like that, written there,
spreads one engine across eighteen identities.

That is what happened with GNINA (#149) and then with every other kind (#154).
`validate_file` is a dispatcher: one branch per artifact kind, each branch
importing that kind's reader locally — `md_inputs` for the receptor,
`zinc_retrieval` for the download list, `visualizations` for the image,
`structure_selection` for the `.cif`, `gnina_engine` for the pose. With no rule
at all, every identity carries the reader of every kind: a comment in the ZINC
reader moved the identity of `admet`, which can only be given a compound table.
Measured before the rule, 23 files moved 16 or more of the 18 identities.

The contract decides, not an operation's name. `INPUT_PORTS`, in
`artifact_contracts.py`, declares what each operation accepts, `output_kind`
what it produces, and `kind_readers`, in `stage_cache.py`, turns a set of kinds
into the list of who may read one. Two maps say what serves which kind:

- `KIND_MODULES` is module-level: files that exist only to serve their own
  kinds, and therefore stay out of the closure of whoever cannot be given one,
  whatever door leads to them. The `md_*` family and `gnina_engine` are these.
- `DISPATCH_READERS` is door-level: files that serve other purposes too, of
  which only the dispatcher's branch is gated. Blocking them by module would
  hide a dependency that is real at another door, which is the failure that
  serves old results as new. `visualizations`, for one, still moves the identity
  of everything that draws: `admet` imports it through its own wrapper.

An import added to the dispatcher and declared in neither map stays in every
closure. The default errs towards invalidating too much, and
`tests/test_stage_cache.py` (`DispatcherClosureTests`) fails until somebody
declares, on purpose, the kind it serves — or, in `UNGATED`, why it cannot be
gated.

Three things to respect here. Gating a door is only sound where the branch
cannot run: `md_inputs.validate_structure` passes `structures` back into the
dispatcher, but refuses anything but `.pdb` before it, and `read_selected` is
imported only for `.cif`/`.mmcif`. Check the chain at the caller, not the name.
Some branches are reachable from outside the operation's own ports:
`validate_bundle` sends any image inside a bundle of any kind to the
visualization branch, which is why `visualizations` sits in `UNGATED`, declared
and open, with the reason written down. And the boundary case is decided by
reading the code: `consensus` looked like it only passed through the GNINA
engine via input validation, and it does not — with a pose folder and no table
beside it, `consensus_io.read_scores` falls through to
`docking_data.read_results(folder,'gnina')`, and the number that enters the
ranking comes from `pose_metrics`. When in doubt, keep the operation on the
list: invalidating too much costs a recomputation, and serving old results as
new costs trust in the result.

The rule also repairs the opposite direction, which is the worse one. While the
`md_*` exclusion keyed on the name `dynamics_dock6`, it covered less than the
code runs: `gnina_rescoring` and `pose_validation` accept `receptor_pdb` and
`molecular_poses`, both kinds reach `md_inputs.validate_structure`, and
hardening that validation did not invalidate a rescoring made under the loose
rule. An exclusion driven by the kind covers both directions at once.

## What to test

| Verification | Where it lives today |
| --- | --- |
| The signature covers the components and is deterministic | `tests/test_module_signatures.py` |
| A difference names the field that diverged | the same file, one test per dimension |
| The unit is recorded once, with its reason | the same file, one test per cache |
| Processing identities do not move without an audit | `tests/test_processing_identity.py` |
| A kind's reader moves only the identities the contract lets read it | `tests/test_stage_cache.py` (`DispatcherClosureTests`) |
| Hardening a validation moves the identity of whoever runs it | the same file, the direction that serves old results as new |
| The content contract refuses an invalid file | `tests/test_content_store.py` (`ValidationContractTests`) |
| The ports accept and refuse what they declare | `tests/test_strict_pipeline_ports.py`, `tests/test_semantic_artifacts.py` |

A block whose unit records no decision keeps working and keeps reusing. What it
does not do is explain: it appears in neither the `CHR` nor the `ACR`, and a
refusal of its own is indistinguishable from an absence. That is the cost of
skipping step 7, and it is worth saying before somebody finds out by measuring.
