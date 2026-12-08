# Planner replay: neuro-drd2

ChEMBL human DRD2 (D(2) dopamine receptor) binding: pChEMBL at or above the cut-off (1) vs below it (0)

Objectives (all maximized): chemistry, physics, biology; the first 1 known for every molecule (cheap), the others only when evaluated.

- pool: 1000 molecules, 973 candidates after the cheap screen (27 screened out)
- true Pareto front of the whole pool: 15 molecules (0 of them removed by the screen, so no method can recall them); hypervolume 0.2819 (reference 0)
- planner: surrogate 'trees', 64 initial + batches of 32, budget up to 20% of the candidates (195 evaluations), seeds [0, 1, 2]; random baseline averaged over 20 seeds

**Warning: biology is constant over the pool.** It carries no ranking information, so the replay is effectively over fewer objectives (for a single target the ESM-2 features are the same for every molecule; a per-molecule Biology signal needs Boltz-2).

## Pareto recall (share of the true front evaluated), mean ± sd over seeds

| method | 5% of the pool (64 evaluated) | 10% of the pool (128 evaluated) | 20% of the pool (195 evaluated) |
|---|---|---|---|
| planner:pareto | 0.24 ± 0.11 | 0.56 ± 0.03 | 0.60 ± 0.00 |
| planner:hvi | 0.24 ± 0.11 | 0.56 ± 0.03 | 0.60 ± 0.00 |
| planner:uncertainty | 0.24 ± 0.11 | 0.33 ± 0.11 | 0.44 ± 0.17 |
| planner:random | 0.24 ± 0.11 | 0.27 ± 0.09 | 0.31 ± 0.11 |
| baseline:random | 0.07 ± 0.06 | 0.15 ± 0.07 | 0.21 ± 0.11 |
| baseline:cheap_only | 0.40 ± 0.00 | 0.47 ± 0.00 | 0.80 ± 0.00 |

## Hypervolume ratio (found front / true front)

| method | 5% of the pool (64 evaluated) | 10% of the pool (128 evaluated) | 20% of the pool (195 evaluated) |
|---|---|---|---|
| planner:pareto | 0.997 | 0.999 | 0.999 |
| planner:hvi | 0.997 | 0.999 | 0.999 |
| planner:uncertainty | 0.997 | 0.999 | 0.999 |
| planner:random | 0.997 | 0.997 | 0.998 |
| baseline:random | 0.673 | 0.748 | 0.768 |
| baseline:cheap_only | 0.515 | 0.516 | 0.643 |

## Compute saved at a given Pareto recall

Share of the candidate pool NOT evaluated when the mean recall curve first reaches the recall (granularity: one batch).

| method | recall >= 0.5 | recall >= 0.8 | recall >= 0.9 |
|---|---|---|---|
| planner:pareto | 87% (128 evaluated) | not reached | not reached |
| planner:hvi | 87% (128 evaluated) | not reached | not reached |
| planner:uncertainty | not reached | not reached | not reached |
| planner:random | not reached | not reached | not reached |
| baseline:random | not reached | not reached | not reached |
| baseline:cheap_only | 84% (160 evaluated) | 80% (192 evaluated) | not reached |

## Surrogate check

Error on each batch the surrogate had predicted just before it was evaluated, and how often the truth fell inside predicted mean ± 2 std (nominal ~95%). Objectives in the order of the expensive columns.

| acquisition | RMSE | coverage of mean ± 2 std |
|---|---|---|
| pareto | 0.073, 0.000 | 100%, 100% |
| hvi | 0.075, 0.000 | 100%, 100% |
| uncertainty | 0.074, 0.000 | 100%, 100% |
| random | 0.058, 0.000 | 99%, 100% |

## Reading these numbers

- This is a REPLAY: every expensive score was precomputed and the planner was charged one evaluation per molecule it asked for. It shows how much of the Pareto front of THESE scores is recovered for a given share of the compute; it does not show that the scores predict activity.
- The objectives are the layer scores of a formula fitted on this pool's own labels (in-sample); the Chemistry score is the cheap one.
- Recall is against the true front of the WHOLE pool, so molecules removed by the cheap screen count as missed. Hypervolume ratios depend on the reference point.
- 3 planner seeds: the sd is a rough indication of seed-to-seed variation, not a confidence interval. Planner settings are working defaults, untuned.
