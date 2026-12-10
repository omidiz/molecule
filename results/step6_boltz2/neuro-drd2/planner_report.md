# Planner replay: neuro-drd2

ChEMBL human DRD2 (D(2) dopamine receptor) binding: pChEMBL at or above the cut-off (1) vs below it (0) (Step 6 subset: top cheap candidates + controls)

Objectives (all maximized): chemistry, physics, biology; the first 1 known for every molecule (cheap), the others only when evaluated.

- pool: 120 molecules, 120 candidates after the cheap screen (0 screened out)
- true Pareto front of the whole pool: 7 molecules (0 of them removed by the screen, so no method can recall them); hypervolume 0.9920 (reference 0)
- planner: surrogate 'ridge', 24 initial + batches of 8, budget up to 60% of the candidates (72 evaluations), seeds [0, 1, 2]; random baseline averaged over 20 seeds

## Pareto recall (share of the true front evaluated), mean ± sd over seeds

| method | 20% of the pool (24 evaluated) | 40% of the pool (48 evaluated) | 60% of the pool (72 evaluated) |
|---|---|---|---|
| planner:pareto | 0.00 ± 0.00 | 0.62 ± 0.07 | 0.90 ± 0.07 |
| planner:hvi | 0.00 ± 0.00 | 0.57 ± 0.23 | 0.90 ± 0.07 |
| planner:random | 0.00 ± 0.00 | 0.19 ± 0.18 | 0.33 ± 0.18 |
| baseline:random | 0.18 ± 0.12 | 0.39 ± 0.13 | 0.59 ± 0.16 |
| baseline:cheap_only | 0.71 ± 0.00 | 0.86 ± 0.00 | 1.00 ± 0.00 |

## Hypervolume ratio (found front / true front)

| method | 20% of the pool (24 evaluated) | 40% of the pool (48 evaluated) | 60% of the pool (72 evaluated) |
|---|---|---|---|
| planner:pareto | 0.998 | 1.000 | 1.000 |
| planner:hvi | 0.998 | 1.000 | 1.000 |
| planner:random | 0.998 | 0.999 | 0.999 |
| baseline:random | 0.999 | 0.999 | 1.000 |
| baseline:cheap_only | 1.000 | 1.000 | 1.000 |

## Compute saved at a given Pareto recall

Share of the candidate pool NOT evaluated when the mean recall curve first reaches the recall (granularity: one batch).

| method | recall >= 0.5 | recall >= 0.8 | recall >= 0.9 |
|---|---|---|---|
| planner:pareto | 60% (48 evaluated) | 47% (64 evaluated) | 40% (72 evaluated) |
| planner:hvi | 60% (48 evaluated) | 47% (64 evaluated) | 40% (72 evaluated) |
| planner:random | not reached | not reached | not reached |
| baseline:random | 47% (64 evaluated) | not reached | not reached |
| baseline:cheap_only | 80% (24 evaluated) | 67% (40 evaluated) | 53% (56 evaluated) |

## Surrogate check

Error on each batch the surrogate had predicted just before it was evaluated, and how often the truth fell inside predicted mean ± 2 std (nominal ~95%). Objectives in the order of the expensive columns.

| acquisition | RMSE | coverage of mean ± 2 std |
|---|---|---|
| pareto | 0.170, 0.279 | 97%, 99% |
| hvi | 0.184, 0.281 | 95%, 99% |
| random | 0.176, 0.253 | 99%, 100% |

## Reading these numbers

- This is a REPLAY: every expensive score was precomputed and the planner was charged one evaluation per molecule it asked for. It shows how much of the Pareto front of THESE scores is recovered for a given share of the compute; it does not show that the scores predict activity.
- The objectives are the layer scores of a formula fitted on this pool's own labels (in-sample); the Chemistry score is the cheap one.
- Recall is against the true front of the WHOLE pool, so molecules removed by the cheap screen count as missed. Hypervolume ratios depend on the reference point.
- 3 planner seeds: the sd is a rough indication of seed-to-seed variation, not a confidence interval. Planner settings are working defaults, untuned.
