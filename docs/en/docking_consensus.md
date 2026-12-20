# Docking consensus: mathematical model and interpretation

[Documentation portal](../../index_doc.html) · [Português](../docking_consensus.md) · [API parameters](backend_usage.md#api-consensus)

**Docking consensus** turns the observations of the connected ranking sources — AutoDock Vina, DOCK6 and GNINA — into one priority list **per compound**. The implemented model is `target-balanced-ecr-v1`, in `consensus_model.py`, with fixed `TAU = 0.1`. This guide explains the current calculation; it does not change the algorithm.

The model takes **any number of sources**. Two ascending sources reproduce the published two-engine table column by column: the generalization is a wider door to the same mathematics, not a new formulation. The sections below therefore say source rather than engine: a source is a named stream of scored observations with a declared ranking direction, and the model assumes neither how many there are nor what the number means.

**Reading the result:** raw score is a source's own output; rank is a compound's relative position within that source; relevance transforms rank into a dimensionless factor; consensus is the mean of the connected sources' factors. **Within each source the better score is whichever its declared direction says; higher relevance/consensus is always better.** Consensus is not an energy, binding probability, p-value or calibrated confidence estimate.

## 1. Purpose and scope

Vina, DOCK6 and GNINA use different scoring functions. Their raw values should not be averaged as if identically calibrated. Two of GNINA's metrics do not even point the same way: `CNNscore` and `CNNaffinity` are better when larger, while an empirical affinity is better when smaller. Target-specific score distributions may also differ. BioMolExplorer ranks compounds **separately for each source/target**, then aggregates those ranks.

For 1,000 compounds evaluated against the same three targets by every connected source, 3,000 observations per source become **1,000 rows**, provided every compound has at least one compound/target pair that satisfies the pairing policy of section 7. No qualifying pair produces the existing no-intersection explanation rather than invented results.

Consensus does not perform docking, structure preparation, minimization or footprint generation. It reads existing scores and structural references.

## 2. Notation and required information

| Symbol | Meaning |
| --- | --- |
| i | Compound identifier, `molecule_chembl_id` |
| e | Ranking source: `vina`, `dock6`, `gnina` or another declared one |
| S | Number of connected sources |
| d_e | Direction of source e: ascending (lower is better) or descending (higher is better) |
| t | Target identifier, `receptor_id` |
| x_iet | Best raw score for compound i, source e, target t, under d_e |
| N_et | Number of distinct observed compounds in that source/target population |
| r_iet | One-based mean tie rank of x_iet |
| q_iet | Rank normalized to [0,1] |
| p_iet | Exponential relevance for that source/target |
| T | Number of targets in the union of every source's input |
| c_ie | Observed fraction of the T targets for that compound/source |
| R_ie | Source relevance after target aggregation |
| C_i | Final consensus: mean of the compound's S source relevances |

Direction belongs to the source, not to the model. Internally a descending source has its scores oriented by `x → -x` before any ordering (`Source.orient`), so that rank 1 keeps meaning "best" in both directions. **The exported raw value is not negated**: the `<source>_raw` column keeps the number the source published, with the sign it published.

Compound/target identifiers and finite scores must be meaningful. Matching uses textual identifiers: the model does not infer that `AChE`, `ACHE` and `4M0E_A` name the same target. Empty/ambiguous target labels prevent sound biological interpretation of that category.

Nonempty supplied isomeric SMILES are canonicalized. Different structures/stereoisomers under the same identifier raise an error. Missing SMILES do not trigger structure reconstruction or establish identity from the identifier alone. Distinct identifiers are not merged automatically.

### Minimal input-format example

To reproduce example 1, tables can reside at `Vina/docking_results.csv` and `Dock6/docking_results.csv` under the input directory. Source names are `vina` and `dock6`. A campaign with GNINA adds `Gnina/docking_results.csv`, wired to the `base_gnina_path` port; its source name is `gnina`.

Vina table:

```csv
molecule_chembl_id,canonical_smiles,receptor_id,engine,score
A,CCO,T,vina,-9
B,CCC,T,vina,-8
C,CCN,T,vina,-7
```

DOCK6 table:

```csv
molecule_chembl_id,canonical_smiles,receptor_id,engine,score
A,CCO,T,dock6,-30
B,CCC,T,dock6,-40
C,CCN,T,dock6,-20
```

GNINA table, ranked by `CNNscore`, where **higher is better**:

```csv
molecule_chembl_id,canonical_smiles,receptor_id,engine,score,ranking_metric,ranking_direction
A,CCO,T,gnina,0.90,CNNscore,descending
B,CCC,T,gnina,0.40,CNNscore,descending
C,CCN,T,gnina,0.95,CNNscore,descending
```

Each table's `score` column is the metric that block ranked by, and `ranking_direction` says which way it points. The consensus **reads the direction from the table itself** (`wrappers/docking.gnina_direction`) instead of asking for it again in the form: a second answer could contradict the numbers already written in the column. A pose directory with no table, or a table without the column, is treated as ascending, which is what the empirical affinity read by `docking_data.score` means. GNINA's other metrics stay in the same table (`CNNscore`, `CNNaffinity`, `minimizedAffinity`, `CNNvariance`) for auditing, but only `score` enters the calculation.

These files demonstrate numeric factors without structural attachments. Real inputs must retain the corresponding files and provenance to open 3D/footprint views. **A missing observation means an absent pair row**, not a blank, NaN or infinite `score` cell; rows with nonnumeric/nonfinite scores are invalid.


## 3. Deduplication and reference populations

For each `(source, target, compound)` key, retain the best raw score under that source's direction. Duplicate poses or repeated imports do not gain extra weight. Equal scores for the same key use structural-path ordering for a deterministic reference, without changing the numeric score.

Ranks use all observed compounds in each source/target, **including compounds that may later be ineligible for the final output**. Final eligibility requires at least one target that satisfies the pairing policy (section 7). Different source populations can therefore produce different relative ranks for a shared compound.

T is the union of target identifiers across **every** source, not only fully paired targets. A target observed in one source alone still affects the coverage policy, and therefore lowers the coverage of the others. Check completeness and identifier correspondence before interpreting rankings.

## 4. Ordinal normalization within each source/target

Raw scores are oriented by the source's direction and sorted ascending: in a descending source it is `-x` that enters the ordering, so that the largest original score comes first. The best receives rank 1; ties receive the mean of the positions they occupy:

```text
r_iet = mean occupied position in ascending score order
q_iet = (r_iet - 1) / max(N_et - 1, 1)
```

For N>1, q=0 is best and q=1 worst. Scores `[-10, -8, -8, -6]` have ranks `[1, 2.5, 2.5, 4]` and q values `[0, 0.5, 0.5, 1]`. Compound identifiers do not break energy ties at this stage.

- **Singleton:** N=1, r=1, q=0; this only means no competitor was observed.
- **Constant scores with N>1:** r=(N+1)/2 and q=0.5 for every compound; no discrimination is possible.
- **Positive score:** remains in ascending ordering; no zero-clipping or absolute-value transform is applied.
- **Missing observation:** receives no fabricated raw energy; target aggregation handles it explicitly.
- **NaN/infinity:** invalid nonfinite scores are rejected.

Strictly increasing score transformations preserve ranks. This reduces dependence on energy units/scales and extreme magnitudes but discards energy-gap information. Adding/removing competitors can change N and normalized ranks. Relevance factors from different screening libraries are not automatically comparable.

## 5. Exponential relevance and the ECR connection

The published ECR method combines exponential rank contributions through summation. Its individual term has the form `(1/σ) × exp(-r/σ)`. BioMolExplorer adapts that idea through rescaled ranks and dimensionless relevance, not a literal reproduction of the original density. Its target aggregation is an additional platform policy. [Primary ECR paper](https://doi.org/10.1038/s41598-019-41594-3).

```text
τ = 0.1
p_iet = exp(-q_iet / τ)
```

For N>1, equivalently `p = exp(-(r-1)/(τ × (N-1)))`: the best rank receives 1, and the original ECR density prefactor is not used.

τ is fixed in the current implementation, not an editable form control or a cutoff discarding 90% of molecules. Every eligible compound remains in the output; exponential decay emphasizes better relative ranks.

| q | p = exp(-q/0.1) |
| --- | --- |
| 0.0 | 1.000000 |
| 0.1 | 0.367879 |
| 0.2 | 0.135335 |
| 0.5 | 0.006738 |
| 1.0 | 0.000045 |

Relevance values do not necessarily sum to 1 and are not probabilities. A singleton receives p=1 without demonstrating affinity. Constant scores with N>1 produce `exp(-5) ≈ 0.006738`, not zero. [Pose/rank consensus research](https://pubs.rsc.org/en/content/articlehtml/2021/ra/d1ra05785e) illustrates a 10%-of-library exponential scale; this is not proof of universal superiority for the current adaptation.

## 6. Target aggregation and missing observations

For each compound/source, count observed targets. A missing target receives **q*=1**, the worst relative rank, without an imputed raw score:

```text
q*_iet = q_iet when observed, otherwise 1
c_ie = observed target count / T
R_ie = c_ie × exp(-sum_t(q*_iet) / (T × τ))
```

Equivalently:

```text
p*_iet = exp(-q*_iet / τ)
R_ie = c_ie × (product_t p*_iet)^(1/T)
```

The implementation sums ranks in the exponent rather than directly multiplying many small values. Targets have equal weight. With complete coverage, R is the geometric mean of target relevance. Missing data both contribute a worst rank and reduce the coverage multiplier.

**This is not an explicit variance or worst-target penalty.** R depends on mean q* and coverage. Different target profiles with equal means and coverage receive equal R; no minimum performance on every target is guaranteed. Example 4 demonstrates this limit.

## 7. Combining the connected sources

The final factor is an equally weighted arithmetic mean over the S sources:

```text
C_i = ( sum_e R_ie ) / S
```

With S=2 this is exactly `(R_i,Vina + R_i,DOCK6)/2`, the published expression. Every source is worth `1/S`: there is no weight per engine, per declared reliability or per kind of score. Adding a third source **lowers** each earlier source's weight from 1/2 to 1/3, so C values from campaigns with different source counts are not comparable with one another.

Higher C means higher priority under this policy. There is no subsequent normalization, hypothesis test or explicit source-disagreement penalty. One source can compensate for the others: `(0.9 + 0.1)/2` and `(0.5 + 0.5)/2` both equal 0.5. Consensus alone does not establish pose agreement or agreement in physical energies.

Output sorts by descending C, then ascending textual compound identifier for exact ties. The implementation does not estimate confidence intervals, standard errors or statistical significance for C.

### 7.1 One source per model, and why GNINA's metrics are one

GNINA publishes three numbers per pose — `CNNscore`, `CNNaffinity` and `minimizedAffinity` — and all of them come from the same forward pass of the same network. Treating them as independent evidence would let **one model vote three times** in a mean that assumes distinct sources. The `base_gnina_path` port therefore produces **one** source named `gnina`, and `gnina_engine.metric_sources` refuses to hand over more than one metric of the same engine unless the caller declares the combination explicitly (`allow_correlated`). Once declared, the sources are named `gnina_CNNscore`, `gnina_CNNaffinity` and so on, so the overrepresentation is visible in the column names instead of hidden inside the mean.

The same reasoning applies to the rescoring block: GNINA rescoring Vina's poses is not an independent measurement of Vina. The two sources share the geometry; only the function that scores it differs.

### 7.2 Pairing policy: how many sources must have seen the compound

A `(target, compound)` pair qualifies according to `pairing`:

| Policy | Rule | What it is for |
| --- | --- | --- |
| `all` (default) | Every one of the S sources observed that pair | The published policy: a compound any source missed gets no row |
| `any-two` | At least `min(2, S)` sources observed that pair | A source absent from part of a campaign does not erase the others' evidence |

A compound reaches the output when **at least one** of its pairs qualifies. Neither policy invents a score: absence still receives q*=1 and still lowers coverage, as in section 6. The policies differ in who gets a row, not in how the row is computed — example 6 shows both over the same data.

With S=1, `any-two` requires one source (`min(2, 1)`), that is, nothing beyond the observation itself: a lone source has nobody to pair with, and the result is that source's own relevance, with no consensus in it. The interface warns when only one engine is connected, precisely because such a row is not a consensus.

### 7.3 Pose precedence: which source speaks for the row

A consensus row cites **one** pose. With two engines that choice was implicit: the exporter wrote `dock6_pose or vina_pose` and the footprint silently followed DOCK6. With three sources no implicit answer is left, so the order is declared in `pose_order`; the default `POSE_ORDER = ('dock6', 'vina')` keeps the published pair's historical precedence, and sources left out of the order stay behind the named ones, in declaration order. An order naming a source nobody declared is refused as a configuration mistake rather than ignored.

The footprint and its provenance come **only** from the source that speaks for the row, with no fallback: a source without a footprint leaves the row without one, rather than borrowing a neighbour's and presenting another engine's geometry as this row's. The other sources' poses remain exported in their own `<source>_pose` columns; what precedence settles is whose pose is cited and whose footprint.

## 8. Worked examples

### Example 1 — one target and three compounds

| Compound | Vina raw score | DOCK6 raw score |
| --- | --- | --- |
| A | -9 | -30 |
| B | -8 | -40 |
| C | -7 | -20 |

Both sources are ascending, and both populations have N=3:

| Compound | Vina q | DOCK6 q | Vina R | DOCK6 R | Consensus C |
| --- | --- | --- | --- | --- | --- |
| A | 0.0 | 0.5 | 1.000000 | 0.006738 | 0.503369 |
| B | 0.5 | 0.0 | 0.006738 | 1.000000 | 0.503369 |
| C | 1.0 | 1.0 | 0.000045 | 0.000045 | 0.000045 |

A and B tie; textual ordering puts A first. Three compounds produce three rows. The UI displays C's factor as `0.000`, although its internal value is positive. Raw `-9` and `-30` were ranked in different source populations rather than directly compared.

### Example 2 — AChE, BChE and BACE1

Assume 11 compounds per source/target, allowing normalized-rank steps of 0.1. Compound X has:

| Target | Vina q | Vina p | DOCK6 q | DOCK6 p |
| --- | --- | --- | --- | --- |
| AChE | 0.0 | 1.000000 | 0.1 | 0.367879 |
| BChE | 0.1 | 0.367879 | 0.2 | 0.135335 |
| BACE1 | 0.2 | 0.135335 | 0.3 | 0.049787 |

Both sources have complete coverage:

```text
R_X,Vina  = exp(-(0.0 + 0.1 + 0.2)/(3 × 0.1)) = exp(-1) = 0.367879
R_X,DOCK6 = exp(-(0.1 + 0.2 + 0.3)/(3 × 0.1)) = exp(-2) = 0.135335
C_X       = (0.3678794412 + 0.1353352832)/2 = 0.2516073622
```

The displayed values are approximately `0.368`, `0.135` and `0.252`. X's three target evaluations become **one row**; target-specific details remain in `target_scores`.

### Example 3 — one missing target

A compound has q=0 for AChE/BChE but no BACE1 observation in one source:

```text
q* = [0, 0, 1]
c = 2/3
R = (2/3) × exp(-(0 + 0 + 1)/(3 × 0.1)) = 0.0237826622
```

If both sources share this pattern, C is also 0.0237826622. If the other source instead has complete coverage and q=0 throughout, its R is 1 and C is 0.5118913311. Missing data are penalized but do not automatically exclude a compound with at least one qualifying pair. A compound whose targets never satisfy the pairing policy is ineligible, even if every source evaluated it on some target.

### Example 4 — breadth-policy limitation

| Complete-coverage profile | Target q values | Mean q | R |
| --- | --- | --- | --- |
| Balanced | 0.3, 0.3, 0.3 | 0.3 | 0.049787 |
| Uneven | 0.0, 0.0, 0.9 | 0.3 | 0.049787 |

There is no additional dispersion penalty. To require minimum relevance for every target, inspect target details and apply a separate, justified scientific selection criterion; consensus does not silently impose that rule.

### Example 5 — three sources, one of them descending

One target T, three compounds, Vina and DOCK6 ascending, GNINA ranking by `CNNscore`, where higher is better:

| Compound | Vina raw score | DOCK6 raw score | GNINA CNNscore |
| --- | --- | --- | --- |
| A | -9 | -30 | 0.90 |
| B | -8 | -40 | 0.40 |
| C | -7 | -20 | 0.95 |

The descending source is oriented by `-x` before sorting, so C is GNINA's best and receives q=0 there. With complete coverage and S=3:

| Compound | Vina q | DOCK6 q | GNINA q | Vina R | DOCK6 R | GNINA R | Consensus C |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | 0.0 | 0.5 | 0.5 | 1.000000 | 0.006738 | 0.006738 | 0.3378252980 |
| B | 0.5 | 0.0 | 1.0 | 0.006738 | 1.000000 | 0.000045 | 0.3355944490 |
| C | 1.0 | 1.0 | 0.0 | 0.000045 | 0.000045 | 1.000000 | 0.3333636000 |

The three compounds land within 0.005 of each other: each is the best under exactly one source and the worst or middling under the others. That is what an equally weighted mean does with total disagreement, and it is **not** a technical tie to be read as equivalence — it is the information that the sources do not agree. Compare example 1, where the same first two sources alone gave A and B factors of 0.503369. The value fell because each source's weight fell from 1/2 to 1/3, not because the compounds got worse.

### Example 6 — both pairing policies over the same data

Vina and DOCK6 evaluated the three compounds at target T; GNINA ran at target U and nowhere else. The union has T=2 targets.

Under `pairing='all'`, no `(target, compound)` pair was seen by all three sources: T has no GNINA, U has neither Vina nor DOCK6. The operation returns **zero rows** and reports no intersection.

Under `pairing='any-two'`, the pairs at T qualify through Vina and DOCK6, and every compound gets a row, with the 1/2 coverage the campaign actually has:

| Compound | Coverage (each source) | Vina R | DOCK6 R | GNINA R | Consensus C |
| --- | --- | --- | --- | --- | --- |
| A | 0.5 | 0.00336897 | 0.00027654 | 0.00027654 | 0.0013073526 |
| B | 0.5 | 0.00027654 | 0.00336897 | 0.00002270 | 0.0012227385 |
| C | 0.5 | 0.00002270 | 0.00002270 | 0.00336897 | 0.0011381245 |

The consensus drops from ~0.33 (example 5, complete coverage) to ~0.001, two orders of magnitude, because half of every source's targets are absent and each absence enters the mean with q*=1 **and** halves the coverage. `paired_target_count` is 1 and `target_count` is 2, so the table states the difference. The policy decides who gets a row; the penalty for absence is identical under both.

This is the situation `any-two` exists for: an engine that joined the campaign late, or ran on only part of the targets, does not erase the evidence the others produced. It is also the situation where the published number misleads most easily, because a C of 0.001 compares badly with anything else — read `target_count`, the coverages and `target_scores` before reading the ranking.

## 9. Final table and traceability

| Field | Meaning |
| --- | --- |
The schema is **derived from the source names**: every connected source `<source>` contributes the same set of columns, and nothing in the table assumes two of them.

| Field | Meaning |
| --- | --- |
| `molecule_chembl_id` | One reference per eligible compound |
| `<source>` | That source's global R, not raw energy (`vina`, `dock6`, `gnina`, …) |
| `normalized_score`, `consensus` | The same final C |
| `consensus_model` | `target-balanced-ecr-v1` |
| `target_count` | T, the target union size across every source |
| `paired_target_count` | Targets of that compound that satisfy the pairing policy |
| `<source>_target_coverage` | That source's coverage in [0,1] |
| `target_scores` | JSON target-specific raw scores, rank fractions and relevance per source; missing values are null |
| `receptor_id`, `<source>_raw` | Representative saved context, not global results |
| `<source>_pose`, `<source>_receptor_file`, `<source>_reference_file` | That source's structural references at the representative target |
| `footprint_file`, `footprint_origin` | Only from the source that speaks for the row (section 7.3), with no fallback |

Inside `target_scores`, each target carries `<source>_raw`, `<source>_rank_fraction` and `<source>_relevance`. A programmatic reader should discover the sources from the column names — the keys `k` for which `k_raw` exists — rather than assuming `vina` and `dock6`; that is how the interface's own results table builds its columns and its 3D buttons.

The representative target is selected among the compound's qualifying targets by the greatest sum of **every** source's relevance at that target, with textual target identifiers breaking ties. This supplies saved structural context and does **not** change global factors. The row's pose, receptor and context all come from that same target, so that a reader following one row never crosses receptors mid-sentence.

The relevance columns and the consensus display three decimal places while calculation, sorting and CSV retain precision. Existing buttons remain, and there is now one per source: multiple targets first open a searchable target combobox for 3D Vina, 3D DOCK6, 3D GNINA and footprint; a single target opens directly. Attachments must match the compound and target. Missing attachments do not justify substituting another target or rerunning docking to create one.

## 10. Alternatives and what is not calculated

The active model uses relative order rather than raw energetic scale. Min-max depends on observed extremes, z-score on population mean/dispersion, and direct energy sums require calibration between sources, which between an energy in kcal/mol and a convolutional-network score is not even defined. These are not calculated by the current model. Rank-based exponential normalization is not universally best for every biological setting.

`repulsion_weight` is a legacy no-op in `consensus_rows`; it neither changes source weights nor corrects the current factor for repulsion. τ is fixed and the weights are always 1/S. No hidden bonus for stereochemistry, lipophilicity, QED, toxicity or similarity is included. Structural identity checking is not an extra stereochemical score.

## 11. Scientific interpretation checklist

1. Check compound/target identifiers, score direction and reference populations.
2. Inspect target count, coverage and shared targets; missing data are not experimental low-affinity measurements.
3. Use unrounded factors for automatic selection; `0.000` may be a positive small value.
4. Inspect per-target details and poses. The global factor does not establish selectivity, contacts or geometric quality.
5. Assess predictive utility using appropriate actives/decoys or experimental references and predefined enrichment criteria. This block does not automatically perform that validation.
6. Do not interpret factors across changed target/library populations as directly calibrated, or translate C into clinical success probabilities or absolute affinity.
7. Check how many sources the run had. C is a mean of 1/S: two consensus runs with different source counts are not comparable, even over the same library and the same targets.
8. Check each source's direction in the origin table's `ranking_direction` column, and which metric was ranked. Two GNINA campaigns that ranked by `CNNaffinity` and by `minimizedAffinity` produced different sources, even though both are called `gnina`.
9. Do not count one model twice. Metrics of the same engine are correlated by construction (section 7.1), and rescoring Vina's poses with GNINA is not a second independent measurement of Vina: the geometry is the same, only the scoring function differs.

## 12. Reproduce aggregation with standard Python

This example receives **already normalized q values**, not raw energies. It uses only the standard library; it is not a new API and does not run docking. Every source's vector must represent the same target union in the same order; use `None` for missing observations. Direction was resolved when q was computed, which is why it does not appear here.

```python
from math import exp, fsum

def relevance(q_values):
    if not q_values:
        raise ValueError("The target union must not be empty")
    if any(q is not None and not 0 <= q <= 1 for q in q_values):
        raise ValueError("Supply normalized ranks between 0 and 1")
    coverage = sum(q is not None for q in q_values) / len(q_values)
    average_rank = fsum(1.0 if q is None else q for q in q_values) / len(q_values)
    return coverage * exp(-average_rank / 0.1)

def consensus(sources):
    factors = {name: relevance(q_values) for name, q_values in sources.items()}
    return factors, fsum(factors.values()) / len(factors)

print(consensus({'vina': [0.0, 0.1, 0.2], 'dock6': [0.1, 0.2, 0.3]}))
print(consensus({'vina': [0.0], 'dock6': [0.5], 'gnina': [0.5]}))
print(consensus({'vina': [0.0, None], 'dock6': [0.5, None], 'gnina': [None, 0.5]}))
```

The three calls reproduce example 2, row A of example 5 and row A of example 6:

```text
({'vina': 0.3678794411714422, 'dock6': 0.13533528323661273}, 0.25160736220402746)
({'vina': 1.0, 'dock6': 0.006737946999085467, 'gnina': 0.006737946999085467}, 0.3378252979993903)
({'vina': 0.0033689734995427335, 'dock6': 0.0002765421850739168, 'gnina': 0.0002765421850739168}, 0.0013073526232301892)
```

The six examples and their coverage variants were checked against the current `consensus_rows` and `ranked_consensus` functions without running Vina, DOCK6 or GNINA and without changing application code. This is arithmetic documentation verification, not predictive or experimental validation.

## 13. Sources and implementation checks

- [ECR, Palacio-Rodríguez et al. (2019)](https://doi.org/10.1038/s41598-019-41594-3): the exponential-rank consensus foundation.
- [Pose/rank consensus study (2021)](https://pubs.rsc.org/en/content/articlehtml/2021/ra/d1ra05785e): an example of a library-relative exponential scale.
- `consensus_model.py`, `consensus_io.py` and `wrappers/docking.py`: authoritative sources for the adaptation, deduplication, coverage, export and finalization behavior. `ranked_consensus` is the general form; `consensus_rows(vina, dock6)` remains the published pair's spelling and is literally the general form with two ascending sources.
- `gnina_engine.py`: the directions of GNINA's metrics, `CORRELATED`, and `metric_sources` refusing two metrics of one engine without an explicit declaration.
- [Docking engines guide](docking_engines.md): installing GNINA, execution modes, hybrid consensus examples and interpretation limits by kind of evidence.
- [Check on real data](../validation/gnina_real_case_2026-12-20/README.md): the general form compared with the published pair over 1,729 rows of a real campaign, and what it does not support.

Normalization to [0,1], geometric target aggregation, coverage penalties, the pairing policy and pose precedence are explicit BioMolExplorer policies, distinguished here from the original published ECR formula. See the [Portuguese guide](../docking_consensus.md) for dated performance evidence; those timings were not remeasured by this documentation update.

## Persistence, performance and earlier evidence

The model has its own scientific identity: legacy consensus results cannot be reused as results of this calculation. Changes to inputs invalidate its cache under the existing contracts. Vina, DOCK6 and GNINA results and their preparations remain reusable because those algorithms did not change.

Tests check the closed-form equation, positive and negative scores, scale invariance, ties, singleton groups, missing coverage, duplication, input order, stereoisomers, structural context and a cardinality of 1,000 compounds across three targets. For the general form they also check the published pair's whole row against its recorded table, column order included; that the mean over N sources is the same mean, so repeating a source changes nothing; the descending direction; both pairing policies; declared pose precedence; and the refusal of an order naming an absent source. These focused checks do not replace prospective validation with actives and decoys. Visible relevance cells and the consensus show three decimals; sorting, calculation and CSV export retain the original precision.

## Execution and finalization

Input transport keeps already authorized absolute references to producing structures. It does not copy every pose to each input; only representative poses are materialized in consensus output. Vina input and its legacy `base_input_path` alias share one preparation. A transport manifest records referenced structural files and their device, inode, size, mtime and ctime signatures so changes can be detected.

When `docking_results.csv` exists at the input root, it is authoritative even if empty; the reader does not traverse pose trees. Legacy directories still use their earlier resolution path. The table is published atomically before the chart. The chart uses Agg directly without a window factory. Visualization failures write `consensus_report.json` without invalidating the calculated table; incomplete or obsolete charts are removed when generation fails.

The worker reports reading, normalization, aggregation, export and completion. Persisted intermediate consensus updates are limited to one every ten seconds. Terminal worker confirmation directly finalizes the block instead of rewriting the whole history in a running state just to publish the last message. Other operations keep their update flow.

A local real-worker check finished 1,729 compounds in about 6.4 seconds using existing scores and attachments, with equivalent calculated factors and unchanged original CSV hashes. That measures the worker, not full UI rendering or publication of the entire pipeline.

## History lookup and memory use

Reuse search for consensus pipelines reads indexed evidence per run and holds at most two decoded runs in memory. The first valid result ends the search; only its presentation descriptors are loaded. Initial result lookup and invalidation preview use this evidence too. Hash, parameter, input, permission and provenance checks remain required.

Pipeline acceptance is captured before scheduler startup so the queue response does not include large reused-result descriptors. During consensus validation the block appears as running with a message about checking available results.

During audit, the full JSON of each consensus run is retained as immutable content under `.history/run-stages`, transferred from SQLite in 1 MiB chunks. Unchanged runs reuse archived content and the previous snapshot is referenced without redecoding. Earlier snapshots and scientific files stay intact. Restoration verifies SHA-256 and reconstructs the same data; explicit export converts compact snapshots to the existing portable format. Initial history conversion costs reading and storage; later runs reuse the blobs.

An additional check read a real history with 18 runs and about 3.4 GB of JSON without writing the original database, retrieving cache from one run. An isolated pipeline with scores for 1,000 compounds across three targets produced exactly 1,000 rows in about 4.2 seconds; cache reuse took 0.28 seconds without starting another worker. These figures cover the test pipeline including audit, not browser rendering.
