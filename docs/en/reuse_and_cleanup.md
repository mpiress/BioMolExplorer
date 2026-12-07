# Reuse, recompute, clean up and migrate

This guide answers four practical questions about your data: what the next run
will reuse, how to ask for a fresh calculation, what can be deleted safely, and
what happens when a project comes from another release or another computer.

The decisions behind the behavior are in the
[ADRs](architecture_decisions.md). To build the pipeline step by step see the
[user manual](user_manual.md); for folders, history and teamwork see
[projects and versions](projects.md).

## What is reused

Reuse happens at two levels, and the difference matters when something is not
reused:

| Level | What it is | When it is reused |
| --- | --- | --- |
| **Stage** | The published result of a whole block | The configuration, the inputs and the operation's code are the same, and the published files match the recorded hashes |
| **Unit** | The smallest calculation worth keeping: a receptor–ligand pair, a prepared receptor, a prepared ligand, a service response | The unit's signature is the same and the stored content matches |

That is why a stage can be recomputed **and still** finish in minutes: it redoes
the accounting, but every pair that did not change comes from its checkpoint.
And it is why changing one block's parameter does not throw away the others'
work.

What enters a unit's signature is the whole scientific question: the operation
and its version, the parameters, the inputs **by content** (not by path), the
tools with their versions and the implementation. Moving the project folder,
renaming an input file or copying the project to another computer changes none
of those — and causes no recomputation.

## Seeing what will happen before running

When the project already has results, the run asks whether to reuse them
("Reuse data and results?"). The answer applies to the whole run:

- **Yes, reuse**: every compatible block with intact files is considered
  completed; in redocking, compatible receptors and pairs from completed runs
  are reused, and only new or changed pairs are calculated and added to the
  table.
- **No, run again**: nothing is adopted, **at either level**. Declining reuse
  also disables the verified preparation and calculation checkpoints, not only
  the stage results, and every unit records the decision with the reason
  `reuse_disabled`. The stored files are not deleted: they count again on the
  next run, if you accept reuse.

The run's plan is computed before it starts and persisted with it. It says, per
block, whether the predicted outcome is reuse, recompute, cache bypassed or
blocked for a missing input, and why. The plan is a **conservative
prediction**: a block whose input is going to be recomputed appears as
"recompute", because its inputs are not known yet. If the previous stage
produces byte-identical output, the run still finds a hit — a hit where the plan
predicted a recomputation is a better outcome, not a contradiction.

After the run, the **recorded** decision says what actually happened, with the
reason for every refusal:

| Reason | What it means for you |
| --- | --- |
| `reused` | It came from a verified checkpoint |
| `no_candidate` | Nothing stored has that signature; this calculation is being asked for the first time |
| `signature_changed` | A similar calculation exists with a different signature; the difference says which component changed |
| `content_changed` | A checkpoint with that signature exists, but its content does not match the recorded hash, so it is not adopted |
| `reuse_disabled` | Reuse was turned off for this run |

`signature_changed` comes with the field that diverged — for example "the charge
model differs: published `gas`, requested `am1bcc`". It is the answer to "why is
this being calculated again?".

## Asking for a fresh calculation

There are four paths, from the most local to the broadest:

| What you want | How |
| --- | --- |
| Redo a block and what depends on it | Force the block through the service (`submit(..., forced=[block])`); the cascade reaches the descendants, because a new result changes their inputs |
| Bypass one block's cache, with no cascade | `submit(..., bypass=[block])` |
| Redo everything in this run | Answer "No, run again" in the reuse prompt |
| Delete the results and recompute from scratch | "Remove all results" — it removes the generated results **and the project's preparation caches**, keeping blocks, connections, settings, library, logs and history — or remove one stage's result |

In this release, forcing a block and bypassing one block's cache are available
through the service and the CLI; the interface offers the reuse prompt and
result removal. Worth knowing before looking for a button that is not there.

AMBER results have their own deletion and recomputation flow:
[removing AMBER results](projects.md#removing-amber-results-and-requesting-a-new-calculation).

## Reclaiming space safely

Cleanup is always **two steps**: a dry run that lists what each class would
reclaim, with bytes, and the application, which recomputes the list and
**refuses** if it changed since you looked. Deletion goes through the
transaction journal: files move into the project's `.history` first, the
database commits, and only then are they removed. An interruption on either
side of the commit is recovered on the next open, and every application is
recorded in an audit file.

**What is never deleted**, recomputed on every dry run: the files you uploaded;
every path any run mentions — published results, retrieved inputs, logs —
including active runs; history content that a snapshot refers to; the `.exports`
folder, which holds what you exported on purpose; and the computation
checkpoints, which are reusable scientific work rather than derived data.

**What may be reclaimed**, by class:

| Class | Default | What it is |
| --- | --- | --- |
| `derived_views` | yes | Table indexes and cached images; they are rebuilt when needed |
| `input_views` | yes | Input views no run references |
| `orphaned_objects` | yes | Content-store objects nothing references |
| `interrupted_leftovers` | yes | Leftovers of interrupted operations |
| `orphaned_history` | no | History content no snapshot references |
| `history_snapshots` | no | Old snapshots holding a full copy of the runs, rewritten in the verified compact form |
| `materialized_inputs` | no | Copies of inputs in the run folders that no run references |
| `unreferenced_run_files` | no | Other intermediate files of completed runs that no run references |

The bytes a dry run reports are **the bytes the deletion actually frees**. An
input view is a hard link to an object of the store inside `.input-cache`, so
identical content is stored once however many combinations select it: removing
one view frees nothing while the object is still there, and the object itself
becomes reclaimable — under the same `input_views` class — once no view links
it. A cleanup that removes a view and then its object therefore reports the
bytes in the second step, not the first.

The same holds for a published result, which since this version is one of its
object's names: deleting the published name frees nothing by itself. What you
ask to be removed -- curating a complex, pruning on save, Clear All -- takes the
objects with it and reports how many went.

The dry run's **protected set** answers a different question: not what deleting
one name would free, but how much your project holds. There each file is counted
once however many names it has, and `shared` reports the part the store also
keeps under its own address -- paid once for both names together. The size of a
deleted project, in the purge dry run, follows the same rule, because the whole
folder goes at once.

The four default classes are derived data or leftovers. The other four are
included only if you select them, and the most valuable of those is usually
`history_snapshots`: in the PHASE-07 measurement, the large project's 463
snapshots took 211.7 GB and would fit in 19.6 GB in the compact form, with no
restore lost.

Since this version the compact form is what an audited change **writes**, with
no flag: a snapshot keeps the execution JSON in a content-addressed blob and
refers to it. The runs the full form repeated were two thirds of those 211.7 GB
in the project measured, and that growth stops. The `history_snapshots` class
stays, because it addresses what earlier releases already wrote; it lists only
snapshots in the full form, and it never compacts one without your
confirmation. The full form is still read, so a project written by an older
release keeps opening and restoring, and the `.bme.zip` export keeps the runs
inline because the archive ships no blob for them.

The dry run goes like this, and writes nothing to the workspace:

```bash
python scripts/catalog_maintenance.py plan --project <id> --all-classes --yes
```

**Deleting** what the dry run lists takes the digest it printed, and nothing
else happens by itself:

```bash
python scripts/catalog_maintenance.py clean --project <id> --all-classes --yes --digest <digest>
```

The application recomputes the dry run, refuses if the digest no longer
matches, refuses while a run is active, and removes exactly what was listed --
through the transaction journal, so an interruption is recovered on the next
open. It leaves a row in `lifecycle_actions` and an audit file under
`.history/cleanup/` with every path and every size. The class selection is part
of the listing the digest covers: asking for the application with a different
selection is refused by the digest alone, with no second check needed.

Until #40 this second step existed nowhere -- not here and not in the
interface, which never called `lifecycle.apply`. ADR-010 described two steps
and only the first had an entry point, for every class but `history_snapshots`.
Wiring the removal into the interface is still open, and it is a product
decision: a command asks for the digest, a button does not.

**Rewriting old snapshots** in the compact form has a command of its own,
because it is the migration for anyone whose history was already written in the
full form. It applies one class, `history_snapshots`, and deletes nothing: each
snapshot is replaced by an equivalent whose digest was checked, or left as it
was. Two steps, and the second needs the digest of the first:

```bash
python scripts/catalog_maintenance.py plan --project <id> --classes history_snapshots
python scripts/catalog_maintenance.py compact-history --project <id> --digest <digest> --yes
```

If the project changes between the two steps, the digest does not match and the
application is refused. Each application leaves a row in `lifecycle_actions` and
an audit file in `.history/cleanup/`. With `--verbose` the command reports each
snapshot as it rewrites it.

**Bringing results already on disk under management** is the other migration
with a command of its own, for anyone with results published by a release before
this one. It copies nothing and deletes nothing: each result becomes a name of
its own object, which costs no bytes, and where the same content was stored twice
the duplicate is freed. A result whose bytes no longer match the recorded
identity is **refused and left as it is**. Two steps, and the second needs the
digest of the first:

```bash
python scripts/catalog_maintenance.py plan-adoption --project <id> --yes
python scripts/catalog_maintenance.py adopt-results --project <id> --digest <digest> --yes
```

The dry run reports how many occurrences it examined, how many files they cover,
how many bytes come under management and how many the deduplication frees. Each
application leaves a row in `lifecycle_actions` and an audit in
`.history/adoption/`. An interruption needs no undoing: a result not yet adopted
is still read from its published path with its digest checked there, and running
the command again finishes the migration.

Before either of them, the integrity assessment is worth running, and it only
reads:

```bash
python scripts/catalog_maintenance.py assess --output report.json
```

## Opening a project from another release or another computer

Nothing is converted behind your back and nothing is guessed.

**A project from an earlier release.** It opens and works. On the first open the
catalog is filled from what the runs recorded — an idempotent operation that can
be interrupted and resumed. Files that no longer exist or cannot be read are
**recorded** as a gap, not invented: a result without its output hash stays
visible and downloadable, but is not adopted as a cache hit, because there is no
way to verify it. That is the difference between "it is there" and "it checks
out".

To index an old project in place, when you want that done up front:

```bash
python scripts/catalog_maintenance.py index --project <id> --yes
```

**Another computer.** Export the project and import it at the destination; the
exported archive is deduplicated and verified on import, and the earlier format
is still read. Two projects that share content can be imported into the same
workspace. Import does **not** deduplicate across the destination's projects:
each project keeps its own store, which keeps deleting one project independent
of the others. The export walkthrough is in
[projects and versions](projects.md#move-to-another-computer).

**Paths that changed.** Because inputs enter the signature by content and not by
path, moving the project folder causes no recomputation. References that can no
longer be resolved are recorded as incompatible or ambiguous, and the interface
asks for your choice instead of choosing for you.

## If something does not add up

| Symptom | What to do |
| --- | --- |
| A block recomputes and you do not know why | Read the recorded decision; `signature_changed` names the component that changed |
| An old result is not adopted | It probably has no recorded output hash (a result from an earlier release); it stays visible, but is not reused |
| The project takes more space than it should | Run the cleanup dry run with `--all-classes` and look at the opt-in classes before deciding |
| You suspect a corrupted file | Run `assess`; with `--content` it checks the hashes byte by byte, and only reads |
