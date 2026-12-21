# Docking engines: installation, modes and interpretation

[Documentation portal](../../index_doc.html) · [Português](../docking_engines.md) · [Consensus model](docking_consensus.md) · [Installation](installation.md)

The platform runs three docking engines. This guide describes what each one calculates, how to install and configure GNINA, the difference between scoring, rescoring and full docking, how to assemble a hybrid consensus, and what each number can and cannot support.

**No claim of superior predictive performance is made here.** This repository contains no prospective validation with actives and decoys comparing the three engines; until there is one, "more engines" means more independent evidence to inspect, not a better ranking.

## 1. The three engines

| Engine | What it calculates | `score` column | Direction | Required |
| --- | --- | --- | --- | --- |
| AutoDock Vina | Conformational search with an empirical function | Affinity in kcal/mol | Ascending (lower is better) | Yes |
| DOCK6 6.11 | Anchor-and-grow/grid search, Grid Score and AMBER Score, per-residue footprint | Energy of the chosen score | Ascending | Yes |
| GNINA | Conformational search scored by a convolutional network, or rescoring of existing poses | The metric declared in `ranking_metric` | **Depends on the metric** | No |

`biomolexplorer-check` treats Vina and DOCK6 as required protocols: without them the corresponding groups report as blocked. GNINA is **optional throughout the platform** — a machine without it is not a broken machine, and no existing protocol depends on the answer being yes.

GNINA reads exactly the same prepared files as Vina: receptor and ligand in PDBQT, produced by the same preparation. That is why the engine choice in preparation offers "Vina and GNINA (same PDBQT)" as a single option — there is no GNINA-specific preparation to run.

## 2. The expensive confusion: scoring, rescoring and full docking

The three things below produce numbers that look alike and mean different things.

| | What it does to the geometry | Cost | What the number answers |
| --- | --- | --- | --- |
| **Scoring** (`--score_only`) | Nothing: scores the pose exactly where it is | One evaluation per pose | "What is this pose worth under this function?" |
| **Rescoring** (*Rescore poses with GNINA* block) | Nothing: scoring applied in bulk to poses another engine published | One evaluation per pose, in bulk | "How does the network order the poses Vina/DOCK6 already found?" |
| **Full docking** (*Dock with GNINA* block) | Generates new conformations inside a declared box | One search per compound, orders of magnitude costlier | "Which poses would this engine find, and how does it order them?" |

The practical consequence is the independence of the evidence. Rescoring is **not** an independent measurement of the engine that produced the pose: the geometry is the same, only the scoring function changes. Full docking is a search of its own, and there the poses can genuinely diverge.

That is why the rescoring block accepts only the `rescore` strategy, the one that scores without moving the ligand. GNINA would accept `refinement` and the Metropolis variants, which optimize the conformation while scoring it — but a refined pose is no longer the pose Vina published, and the comparison the block exists to make would become one between a measured pose and an improved one. `none` is excluded for a different reason: without the network the run reports only the empirical affinity, the number Vina already published, so the block would cost one execution per pose to state what the campaign already knew.

### One pose per file

GNINA reads **one** conformation per ligand file. The engines do not publish that way: Vina puts every pose of a compound in a single PDBQT, wrapped in `MODEL`/`ENDMDL`, and GNINA's own docking publishes SD files of several records. The rescoring block cuts out the cited pose before calling the engine, copying the atom lines character for character, and publishes which pose it read, out of how many, in `conformer_index` and `conformers_in_file`.

This is not an implementation detail. Handing over the published file as it stands makes GNINA refuse the PDBQT with `Unknown or inappropriate tag` — the whole campaign fails — and, worse, makes the SD file **succeed**, with the engine answering about every record and the first number published without saying which pose it came from. Both happened on real data before the fix; see [gnina_real_engine_2026-12-21](../validation/gnina_real_engine_2026-12-21/README.md), sections 2 and 3.

In the docking block every strategy is accepted, `none` included: there, moving the ligand is the point, and switching the network off to let the empirical function decide is a legitimate campaign — Vinardo docking, say — not a degenerate one.

## 3. GNINA's metrics and which way each one points

GNINA publishes three numbers per pose, and they do not point the same way:

| Metric | Meaning | Better when |
| --- | --- | --- |
| `CNNscore` | Pose quality predicted by the network | Larger |
| `CNNaffinity` | Binding affinity predicted by the network | Larger |
| `minimizedAffinity` | Empirical docking score, in kcal/mol | Smaller |

`CNNvariance` is recorded when GNINA prints it, and its absence is not malformed output.

The labels were read from GNINA's own source (`gninasrc/main/main.cpp` for the standard output, `gninasrc/lib/result_info.cpp` for pose files), not from its documentation, which does not describe them. The same quantity appears as `Affinity:` on the standard output and `minimizedAffinity` in a pose file; the platform normalizes the name instead of keeping whichever spelling it happened to read.

**All three come from the same forward pass of the same network.** They are correlated by construction, and the platform treats the engine as **one** ranking source. The form ranks by one declared metric; the other two stay recorded per pose, for auditing. Handing two metrics to the consensus as if they were distinct sources would let one model vote twice in a mean that assumes independence, which is why it requires an explicit declaration (see [section 7.1 of the model](docking_consensus.md)).

`CNNaffinity` and `minimizedAffinity` disagree often. Two campaigns that ranked by different metrics produced different sources, even though both are called `gnina` — which is why the metric and its direction travel on every published row.

## 4. Installing GNINA

The engine is the program at [github.com/gnina/gnina](https://github.com/gnina/gnina) — the one whose `--score_only` prints CNNscore, CNNaffinity and Affinity, and whose `--cnn_scoring` accepts `none`, `rescore`, `refinement`, `metrorescore`, `metrorefine` and `all`. A different program of the same name would answer `--version` and then disagree about everything else.

Installation is not handled by `pip` or by `requirements.yml`: GNINA depends on libraries this platform does not manage, which is why it is not declared as a dependency of this repository. There are two routes.

**Through the installer**, which is the recommended one:

```bash
python scripts/setup_gnina.py --check   # can this machine run it?
python scripts/setup_gnina.py           # if it can
```

It installs the binary upstream publishes — one only, `gnina.cuda12.8.static`, for Linux on x86_64 against CUDA 12.8 — with its `sha256` verified against the published one. Preferring the release to HEAD has a reason that is ours and not upstream's: **the version stays identifiable**, and it is the version that goes into `gnina_version` on every published row; a HEAD build would report a development version, and a result that cannot name its engine's version is not reproducible.

Three things that binary teaches about its own name:

- **"Static" does not mean self-contained.** It needs the CUDA 12 runtime and cuDNN 9, about 2.8 GB that do not ship with it. The installer puts them in a conda environment of their own and writes the path into the executable, so no `LD_LIBRARY_PATH` is needed.
- **`ldd` understates that need.** cuDNN 9 loads its parts through `dlopen`, so they never appear as link-time dependencies. The direct consequence: a successful `--version` does not prove the network runs. Only a score with `--cnn_scoring` exercises cuDNN.
- **Writing the path changes the bytes.** The installed binary's digest is never the one upstream publishes. Since it is the installed one that enters the result's runtime record, the `.gnina-install.json` manifest keeps both, and it is what ties provenance back to the release.

**Building it yourself**, following upstream's instructions, works too: the platform does not require the engine to have come from the installer, and there is no manifest in that case — the report gives the version and where it found the executable, claiming neither a release nor an upstream digest.

Either way, the platform finds the executable in this order:

1. The path the administrator configured through `--gnina-path`.
2. The `BIOMOL_GNINA_PATH` environment variable.
3. The `PATH` as the scientific worker sees it — the worker Python's directory first, then the process `PATH`.
4. The usual build directories: `~/progs/gnina/build/bin`, `~/progs/gnina` and `~/gnina`.

Both `--gnina-path` and the variable accept the executable or the folder holding it. A configured path that is absent is **not silently replaced** by another: the answer is "there is no engine", so that the report shows the configuration instead of running a different binary than the one requested.

```bash
# Check what this machine would find
biomolexplorer-check --gnina-path ~/progs/gnina/build/bin/gnina

# Start the interface with the engine configured for every project
biomolexplorer-ui --web --gnina-path ~/progs/gnina/build/bin/gnina
```

The checker never blocks anything because of GNINA. An absent engine is reported as absent, at informational level. A path that was configured and does not run becomes a **warning**, because somebody asked for that engine by name. An executable that runs but refuses to state its version is also a warning: it is usable, but a result that cannot name its engine's version is not reproducible.

### Why the field is read-only in the interface

`gnina_path` is an **administrator installation**, like the DOCK6 root. In the form the field appears filled in and read-only, with the detected version beside it. A project may not name the executable the server will run: on a multi-user web server that would be an arbitrary-execution field for any project editor. If a stage reaches the validator with a path of its own and the server has an engine configured, the server's path replaces the project's; if the server has no engine at all, the stage is refused by name rather than executed.

## 5. CPU and GPU

| Parameter | Effect |
| --- | --- |
| `use_gpu` | Optional **in both directions**: unchecked, the platform passes `--no_gpu`; checked, it uses the GPU |
| `gpu_device` | Which GPU to use when there is more than one; only has effect with the GPU enabled |
| `cpu_count` | Cores per compound (docking) or per pose (rescoring); `0` lets GNINA decide |
| `seed` | The seed the search is given; blank, GNINA draws its own and the result records that there was no seed. **On its own it does not make a run repeatable** — see below |
| `timeout` | A compound or pose exceeding this time is recorded as a failure and does not interrupt the batch |
| `exhaustiveness` | Proportional to runtime. GNINA's default is 8; the platform uses 20, as it does for Vina |
| `num_modes` | How many poses per compound GNINA may return; all of them are kept |

A machine without a GPU runs both blocks on CPU. A machine with one only uses it when the campaign says so, because **which device ran a calculation is part of what has to be reproducible** — every published row records `hardware` as `cpu` or `gpu`. In this release the rescoring block runs on CPU by construction.

The GPU changes runtime, not the meaning of the score. In rescoring, measured against the real engine, it is 2.4× faster and the numbers agree to the fourth decimal — there is no search there, only the pass through the network. In docking the difference is of another kind: 27× faster and **different results**.

**The seed pins the search together with the thread count, not on its own.** Two docking runs on the same device, with the same seed, diverged on 4 compounds out of 5, and between CPU and GPU they diverged on all 5, with the published order changing in every position. With `cpu_count=1` the runs are identical again. What breaks it is parallelism, not the seed.

That is why the docking table records `cpu_threads`, `gpu_device` and `repeatable`, the last true only with a seed, no GPU and a single thread. To repeat a GNINA docking: `cpu_count=1` and no GPU — at the cost of giving up the 27×. The measurements are in [gnina_real_engine_2026-12-21](../validation/gnina_real_engine_2026-12-21/README.md), section 10.

## 6. The search box is declared, never derived

GNINA can infer a box from a reference ligand (`--autobox_ligand`). The platform **does not use** that option. The centre comes from the same `centers.csv` the other engines read, and the dimensions come from the form, with the same meaning as Vina's.

The reason is the consensus: a campaign that gives Vina a centre and a size and GNINA an inferred box has not given the two engines the same site, and the comparison that follows would be between searches of different volumes. A stage that arrives without a centre is refused — docking the ligand into whatever the origin happens to be would produce poses that look valid.

## 7. Hybrid consensus examples

The consensus has one typed port per engine: `base_vina_path`, `base_dock6_path` and `base_gnina_path`. The GNINA port accepts both modes, because both rank compounds against receptors. A connected port is the only declaration that an engine takes part: a `Gnina` folder beside the campaign is not an invitation, and a saved two-engine project publishes exactly what it published.

**Three engines, complete coverage.** The ready-made `Three engines → consensus` template assembles `retrieve_structures → redocking → retrieve_compounds → docking_vina → docking_dock6 → docking_gnina → consensus`. Keep `pairing` at `all`: a compound only gets a row where all three evaluated the same target. It is the most conservative policy and the one that yields the most comparable number.

**Two engines, with GNINA in Vina's place.** DOCK6 + GNINA is a valid consensus and does not require Vina. Wire the two ports; the platform does not look for a `Vina` folder of a campaign that does not exist.

**An engine that joined late.** If GNINA ran on only part of the targets, `pairing='all'` erases the rows where it was missing — possibly all of them. `any-two` keeps a compound seen by at least two sources, with the real coverage declared in the table. Absence stays penalized either way; what changes is who gets a row. [Example 6 of the model](docking_consensus.md) shows the same campaign under both policies, with numbers.

**Rescoring as a second source.** Wiring Vina plus a GNINA rescoring of Vina's own poses is technically possible and scientifically delicate: the two sources share the geometry, and the consensus will treat them as independent. If the goal is to compare scoring functions over the same pose, read the rescoring table, which carries the origin score and GNINA's metrics side by side — that comparison is more direct than a mean.

**Pose precedence.** A consensus row cites one pose, and the order is declared in `pose_order`; the default keeps the historical precedence (`dock6`, then `vina`). The footprint and its provenance come only from the source that speaks for the row, with no fallback: a source without a footprint leaves the row without one, rather than presenting another engine's geometry as this row's.

## 8. What each number is: four kinds of evidence

This section exists because the published table mixes all four, with the same appearance.

**Calculated data.** Pose coordinates, RMSD, empirical energies (Vina, Grid Score, `minimizedAffinity`), contacts and per-residue footprints. These are the deterministic result of a declared function over a declared geometry. They err through the approximation of the function, not through the uncertainty of a fitted model.

**Trained model.** `CNNscore` and `CNNaffinity`. These are the output of a convolutional network fitted to a set of complexes, and they inherit what that set contains and what it omits. The platform records **which model** produced the number (`cnn_model`, empty when it is GNINA's default ensemble) because changing the model changes what the metric means; it does not restate the training composition here, which belongs to GNINA and to the installed release. A predicted affinity is not a measured affinity.

**Platform heuristic.** Rank normalization to [0,1], exponential relevance, the geometric mean across targets, the coverage penalty, the pairing policy and the equal 1/S weights. These are explicit BioMolExplorer choices, documented in the [consensus model](docking_consensus.md), inspired by the published ECR but not identical to it. A consensus value is not an energy, a binding probability, a p-value or calibrated confidence.

**Experimental evidence.** None of it is in this table. Measured activities come from the consulted databases (ChEMBL, PubChem) and from the literature; crystallographic poses come from the PDB. Comparing what the platform calculated with what was measured is the study's work, and it is the only kind of evidence that can support a claim of predictive performance.

## 9. Reproducibility

Every row published by the GNINA blocks records the metric and its direction (`ranking_metric`, `ranking_direction`), the engine version (`gnina_version`), the strategy (`cnn_scoring`), the network model (`cnn_model`), the empirical function (`empirical_scoring`), the device (`hardware`), the seed (`seed`) and, for docking, the search effort (`exhaustiveness`, `num_modes`) and the box (`box_center`, `box_size`), besides `poses_generated` and the index of the cited pose.

To repeat a docking campaign: same engine version, same model, same strategy, same box, same seed **and a single thread, no GPU**. The `repeatable` column says whether the published run meets those conditions; with any of them missing it says `False` instead of suggesting determinism. Rescoring runs no search, so it repeats on any device, down to the network's last decimals.

What is **not** reproducible from the table: the composition of the network's training set and floating-point summation across different devices.

The binary's identity is not in the table, but it is recorded. The `sha256` of the executable that ran goes into the stage's runtime record, under `tools.gnina`, for both blocks; for docking it also enters the cache key, beside the other scientific tools. The practical consequence is that a GNINA rebuilt with other weights is **not** taken for a cache hit of the previous one, even when it answers the same `--version` string — which is exactly the case the version alone would not catch. The installation path is not part of the experiment: the same binary in another folder is the same binary.

Processing identity covers the rest: changing a block's code changes its cache signature, and earlier results stop being reusable as results of the new calculation. See [reuse, recompute, clean up and migrate](reuse_and_cleanup.md).

## 10. Known limitations

- GNINA docking is not repeatable in parallel or on the GPU, even with a seed. The `repeatable` column declares this per row; see section 5.
- There is no prospective comparison of the three engines with actives and decoys. No claim of predictive superiority is made, and none should be derived from the existence of the block.
- The consensus does not penalize disagreement between sources, nor guarantee minimum performance at every target; see examples 4, 5 and 6 of the [model](docking_consensus.md).
- Rescoring does not produce evidence independent of the engine that generated the pose.
- GNINA's metrics are not comparable across models or across engine releases.

## 11. References

- [GNINA](https://github.com/gnina/gnina): source, flags and output labels the platform relies on.
- [AutoDock Vina](https://vina.scripps.edu/): the required empirical engine.
- [DOCK6](https://dock.compbio.ucsf.edu/): Grid Score, AMBER Score and footprints.
- [Consensus mathematical model](docking_consensus.md): normalization, aggregation, pairing and pose precedence.
- [Installation and configuration](installation.md): scientific environment, Chimera, DOCK6 and verification.
- `gnina_tools.py`, `gnina_engine.py`, `gnina_config.py`, `gnina_docking_config.py`, `wrappers/gnina.py` and `wrappers/gnina_docking.py`: authoritative sources for discovery, flags, contracts and published columns.
