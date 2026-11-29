# ADR-005 — Dependency tracking and invalidation

- **Status:** Accepted
- **Date:** 2026-11-29
- **Phase:** PHASE-04 (#11)
- **Requirements:** REQ-DEP-001, REQ-DEP-002, REQ-DEP-003, REQ-CACHE-004, REQ-CACHE-005, REQ-INT-003, AC-04-01, AC-04-02, AC-04-03, AC-04-04
- **Authors and reviewers:** Michel

## Context

The operation graph and its edges have existed since PHASE-01, and the reuse
decision started recording its reason in PHASE-03. What was missing is the
question a user actually asks before running: **what is this going to
recompute?**

What already existed:

- `execution_order.ordered` orders the DAG from `bindings.dependencies`.
- `PipelineService` reuses completed stages by stage key, and the reuse dialog
  asks whether to reuse — a **global** choice.
- `workspace.save_pipeline` already refuses to save a change that would
  invalidate results without explicit confirmation, and prunes the affected
  results when the confirmation comes.
- Interrupted runs **were already candidates** for reuse on a new submission,
  verified by hash: the candidate query excludes only active runs.

What was missing:

| Gap | Consequence |
| --- | --- |
| No per-block prediction | The reuse choice is global; the user cannot see what will be redone before paying for it |
| No per-operation bypass | Only "reuse everything" or "nothing" |
| No forced recomputation with a cascade | Forcing a block does not force what depends on it |
| No concurrency protection per signature | Two submissions of the same signature compute it twice |
| Resuming an interrupted run with neither an explicit action nor an account | The validated work is reused, but nobody says what was adopted and what was not |

## Alternatives considered

| Alternative | Advantages | Disadvantages | Evidence |
| --- | --- | --- | --- |
| A — A deterministic planner that predicts per block, with bypass and a forced cascade, plus a claim per signature *(selected)* | The user sees the cost first; invalidation stays a marking and never a deletion; the real decision is still recorded | The prediction is not the decision: there can be a hit where it predicted a recomputation | AC-04-01, REQ-CACHE-004 |
| B — Invalidate by deleting the downstream artifacts | Simple to reason about | REQ-DEP-002 forbids it: invalidation marks as stale and never deletes content | 01.4 |
| C — Predict from the full stage key | Maximum precision | The key depends on the **content** of upstream outputs, which do not exist before the run; predicting would require running | `stage_cache.stage_key` |
| D — Lock the signature with a file, as `calculation_cache` does | An existing mechanism | That lock is per cache key of that module, not per operation signature, and does not cross the workspace's workers through the catalog | REQ-CACHE-005 |

## Selected solution

### The planner

`execution_plan.plan` produces, for each block and in execution order, one of
four outcomes:

| Outcome | When |
| --- | --- |
| `reuse` | An adoptable result exists, with its source |
| `recompute` | None does, with the reason |
| `bypassed` | The user bypassed this block's cache |
| `blocked` | Something it depends on is not in the pipeline, or is blocked |

It is **deterministic** for a given state, and the function that consults the
caches is a parameter — which is what makes it testable without a workspace.
The plan is persisted with the run, so what was predicted stays readable beside
what the execution decided.

### The prediction is conservative, and the reason matters

A block whose upstream will be recomputed is predicted as `recompute`, because
its inputs are not known yet. But the signature covers the **content** of its
inputs: if the upstream happens to produce byte-identical output, the execution
still finds a hit. **The plan never promises a reuse it cannot guarantee**, and
a hit where it predicted a recomputation is a better outcome, not a
contradiction.

That is why alternative C was refused: predicting from the full key would
require the content of upstream outputs, that is, it would require running.

### Forcing is not recomputing

A block the user **forces** is recomputed, and so is whatever depends on it —
its result will be produced again, so a descendant that reused the previous one
would be stale (REQ-CACHE-004). But the cascade happens through propagation in
topological order rather than by marking the descendants as "forced": each one
reports `upstream_recomputed`, which is the real cause, instead of claiming the
user asked for a block they never mentioned.

### A unit already completed in the current run is not a cache hit

It is work done. It is adopted even with reuse disabled or the block forced,
because otherwise a pause would redo it and a forced block would loop on every
pause. The bypass and the force refuse the **historical lookup**, which is what
they mean.

### Concurrency: one computation per signature

`operation_claims` records in the catalog who is computing a signature. The
second caller does not compute: it waits and reuses what gets published — the
saving is the computation, not the waiting.

A claim left behind by a dead process must not block the signature forever, so
the row records the host and the process. **The process check decides whenever
it can answer**: a holder that is verifiably alive keeps its claim however long
it stays silent, because a scientific operation sits inside native code for
minutes without touching the catalog, and dispossessing it would have two
workers compute the same thing — exactly the duplication REQ-CACHE-005 exists to
prevent. The timeout governs only what cannot be verified, which are claims from
another host. Opening the workspace clears the orphans.

### Resuming an interrupted run

Approved by the maintainer on 2026-11-29 as **explicitly opt-in, with the
default unchanged**. An interrupted run stays interrupted until someone asks.

`continue_interrupted` **does not resume the run in place**: it starts a run
that adopts the outputs that still verify by hash and recomputes the rest,
forcing the blocks it could not adopt so that whatever depends on them is redone
as well. It is what the stage cache already did, made deliberate and accounted
for: the resume plan says, block by block, what was adopted and why the rest was
not.

Nothing is adopted on the strength of its recorded status: a block that finished
successfully but whose published content was edited afterwards is recomputed,
with the reason `content_changed`.

## Rationale

Alternative B is what intuition suggests and what 01.4 forbids: deleting
scientific results to keep the catalog coherent. C is more precise and
impossible before the run. D already exists and solves a different scope.

What this decision adds is predictability without a false promise: the user sees
what will be redone, per block and with a reason, and can act on a single block.

## Trade-offs

- **The prediction is not the decision.** The plan may predict a recomputation
  where the execution finds a hit. The reverse cannot happen by construction.
- **The preview compares configuration, not signature.** A confirmed
  invalidation prunes the affected results, and the preview then reports
  `no_candidate` rather than `configuration_changed`; the latter covers a change
  whose results were kept.
- **The claim is per host.** A claim from another host is judged by its
  heartbeat, which is the documented limit of ADR-002.
- **The continuation is a new run.** There is no resume under the same run
  identifier, and the report says so instead of implying otherwise.

## Scientific implications

No algorithm, protocol or tolerance changes. Invalidation **marks** and never
deletes: no scientific content is removed by this decision. The exclusion
accounting rules are untouched — an exclusion never becomes a success.

The continuation adopts only outputs whose content verifies by hash, so no
unverified scientific result enters a continued run.

## Migration implications

Additive. Catalog migration 2 creates `operation_claims`; the plan and the
decision are new fields on the stages, persisted with the run. An earlier
release ignores both the fields and the table.

The documented job lifecycle changes in one respect, with the maintainer's
approval: an interrupted run can now be continued by an explicit action.
`docs/architecture.md` records this in both languages.

## Validation requirements

| Criterion | Verification |
| --- | --- |
| AC-04-01 | `test_execution_plan`, `test_incremental_execution` — a localized change leaves upstream and siblings reusing |
| AC-04-02 | `test_incremental_execution.ResumeTests` — hash-verified adoption; an edited output is not adopted |
| AC-04-03 | `test_operation_claims` — eight simultaneous submissions elect one winner |
| REQ-CACHE-004 | Per-block bypass and a forced cascade, through the service |
| REQ-CACHE-005 | Orphan claim recovery; a live process is not dispossessed |
| REQ-DEP-002 | Invalidation deletes no content; result pruning remains the existing `save_pipeline` confirmation |

## Deviations from the reference specification

| Deviation | Reason |
| --- | --- |
| The preview is an invalidation prediction, not a simulation of the signature | The signature depends on the content of upstream outputs; simulating it would require running |
| The continuation starts a new run instead of continuing the same one | Verified reuse already happens per submission; resuming the same identifier would mean reopening the job lifecycle, with no scientific gain |
