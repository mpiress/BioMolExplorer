# ADR-013 — Published results under content-addressed management

- **Status:** Accepted
- **Date:** 2026-12-06
- **Phase:** Follow-up to PHASE-02/PHASE-07 (#52)
- **Requirements:** REQ-STO-001, REQ-STO-003, REQ-STO-006, REQ-CAT-005
- **Authors and reviewers:** Michel

## Context

ADR-003 decided to store content by digest, and deferred one decision with its
reason written down:

> **Published results stay in the run folders.** In this phase managed storage
> holds the calculation checkpoints and whatever the manager registers
> explicitly. Bringing every published result into the store would duplicate
> bytes on a system without reflink; doing it by link would require proving
> every consumer read-only, which #9 itself conditions. That decision belongs
> to ADR-010 (PHASE-07), with retention.

ADR-010 was written and accepted on 2026-12-04 and does not address it: it
covers the retention classes, the two-step cleanup and deleted-project purging.
The destination of the deferral came and went, and the decision was left open
with no owner, which is what
[#52](https://github.com/mpiress/BioMolExplorer/issues/52) records.

What is true today, measured read-only on the reference workspace:
`ArtifactManager.register`, `register_many` and `publish` are called only by
`legacy_index.index_project` and by the tests. A normal run records the identity
and leaves the bytes where the job wrote them. No project has a
`.biomolexplorer/store` directory, and all 34,762 rows of `content_objects` have
a null `storage_ref`. Nothing breaks, because `ArtifactManager.resolve` falls
back to the artifact's origin path and verifies the digest there.

Both conditions ADR-003 set were measured in the
[#52 evidence](../../validation/published_results_management_2026-12-06/README.md)
(in Portuguese, following the validation reports convention):

- **Duplication.** In the large project, 2,182,832,554 of 3,395,636,318 published
  bytes — **64.3%** — are the same content repeated under distinct paths, and
  **19,920 of the 25,154 repeats are inside a single run**. In the other projects
  whose files are on disk: 9.2%, 2.0% and 0.4%.
- **Read-only.** Five code paths can write over a published artifact, and **all**
  of them do it by atomic replacement: temporary file, `fsync`, `rename`. None
  opens the artifact for writing. An `os.replace` replaces the *name* and does
  not write through the inode, so a 0444 hard link survives it. Outside the
  repository, #40 measured a real redocking with its engines against an input
  that was a 0444 hard link: 306.9 s, byte-identical structure.

## Alternatives considered

| Alternative | Advantages | Disadvantages | Evidence |
| --- | --- | --- | --- |
| A — By link, at publication *(selected)* | No extra bytes; recovers 64.3% in the large project; `storage_ref` becomes meaningful for every new row; verification before reuse stops depending on the origin path | Needs link adoption in the store (a new capability) and an explicit `chmod` wherever an object is copied out | The duplication and the read-only condition measured in the #52 evidence |
| B — By link, only at retention time | No risk on the run path | The duplication stays until someone runs the action; `storage_ref` stays null for every new row; the decision depends again on an action nobody is obliged to run | The same ADR-010 two-step mechanism #41 wired for the history |
| C — Never, and drop `project_store` | Honest and cheap; the declaration would match reality | Gives up 2.18 GB in the large project and leaves the catalog recording identity while managing no bytes | The #40 inventory: a declared root no run creates |
| D — By copy, at publication | Does not depend on hard links or on the filesystem | Duplicates every published byte on a system without reflink, which is exactly what ADR-003 refused | `clone_or_copy` falls back to copying: this environment's ext4 has no reflink |

## Selected solution

**A published result becomes a hard link to the object in the project's store,
created at publication.**

1. **Adoption by link.** The store gains the ability to adopt bytes already on
   the same filesystem with `os.link`, verifying the digest in place instead of
   copying: the object and the published path become two names for the same
   inode, 0444. When the source and the store are on different devices, it falls
   back to today's `put`, which copies.
2. **When.** At publication, inside ADR-008's transaction. A result is registered
   and adopted in the same step, so `storage_ref` stops being null for every new
   row.
3. **What stays out.** Anything a consumer opens for writing. Today's enumeration
   has no such case, and the rule is declared: a new consumer that needs to write
   in place must replace atomically, like the five that exist, or ask for an
   isolated materialization (`materialize(..., 'isolated')`, which writes 0600).
4. **Exporting does not freeze.** Every point that copies an object out does an
   explicit `chmod` after the `copy2`, or uses the isolated materialization. #40
   showed the cost of forgetting it: a published DOCK6 grid came out
   `-r--r--r--`.
5. **What is already on disk.** ADR-010's two-step migration, as #41 did for the
   history: a dry run listing what would be adopted and what it returns, a digest
   of that listing, a confirmed application, a row in `lifecycle_actions` and an
   audit file. Never automatic.
6. **`project_store` stays a declared cache root**, and starts existing. The #40
   inventory stops describing a folder no run creates.

## Rationale

A is the only alternative that satisfies both conditions ADR-003 set, now that
both have been measured instead of assumed. The duplication exists and is large
where it matters: 64.3% of the large project's published bytes. The read-only
condition holds — and not by accident, but because ADR-008 already requires
transactional publication and the consumers inherited the discipline.

B defers again, and this ADR exists precisely because a deferral with no owner
was lost. C gives up a measured gain and leaves the catalog recording identity
while managing no bytes. D does what ADR-003 refused, with reason.

## Trade-offs

- **A shared inode is 0444 under both names.** Whoever copies it out carries the
  mode if they use `copy2` without a `chmod`. That is a real trap, already
  observed, which is why it is item 4 of the solution and a validation
  requirement.
- **Adoption by link depends on the filesystem.** Store and result on the same
  device: a link. On different devices: a copy, at the cost ADR-003 described.
  The behaviour is the same either way; only the price differs.
- **`st_nlink` accounting becomes necessary to report bytes honestly.** #40
  already adjusted the lifecycle for it: a link frees nothing while the object
  exists, and the object becomes reclaimable once no name references it.
- **Publication gains an `os.link` and the verification of a digest** it was
  already computing. It does not gain a copying pass.

## Scientific implications

None. The bytes of a published result do not change, the name it is read by does
not change, and the recorded digest is the same. What changes is how many names
point at the same inode. No recipe, parameter, engine setting, template or
validation rule is touched, and no cache key moves: an artifact's identity
(ADR-001) is the digest of its content, which is what adoption verifies.

Traceability improves in one verifiable way: today verification before reuse
depends on the origin path still existing — and the catalog already knows 3,505
paths the disk does not have in one project, and 142 in another. Under
management, verification is against the object.

## Migration implications

Nothing is converted silently. A project from an earlier release opens and works
with a null `storage_ref`, because `ArtifactManager.resolve` still falls back to
the origin path and verifies the digest there. Adopting what is already on disk
is the two-step owner action of item 5, never automatic, and it leaves each file
either as it was or as a verified link to the same content.

The `.bme.zip` does not change: since version 2 (ADR-009) it already stores each
distinct content once under `objects/<sha256>`, which is the same idea applied to
the package.

## Validation requirements

- Adoption by link verifying the digest in place, with the fallback to copying on
  another device; and the refusal to adopt content that does not verify.
- A test proving that an adopted published artifact is still replaced correctly by
  each of the five enumerated consumers, with the new bytes at the published path
  and the old object intact.
- A test proving that exporting an adopted artifact does not produce a read-only
  file.
- The measurement, on a real run, of the bytes before and after adoption and of
  the object's `st_nlink` — as #40 did for the input and for the receptor.
- The two-step migration with the digest of the listing, the audit record, and
  proof that nothing was removed.
- `REQ-CAT-005` stays separate: how many rows the catalog writes per indexed run
  is not the subject of this decision.

## Deviations from the reference specification

None. This ADR takes the decision ADR-003 deferred and ADR-010 did not address,
and takes it against the condition ADR-003 set, measured. The implementation is
[#59](https://github.com/mpiress/BioMolExplorer/issues/59), named here so the decision does not end up without a destination again.
