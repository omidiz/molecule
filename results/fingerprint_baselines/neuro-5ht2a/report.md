# Benchmark: neuro-5ht2a

ChEMBL human HTR2A (5-hydroxytryptamine receptor 2A) binding: pChEMBL at or above the cut-off (1) vs below it (0)

1000 molecules in 622 Murcko scaffold groups; 833 compatible (label 1), 167 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.833; PR-AUC (incompatible) 0.167.

**Caveat:** the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated threshold; with a single target the ESM-2 target/pocket features are the same for every molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary).

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.648 [0.597, 0.698] | 0.900 [0.869, 0.925] | 0.316 [0.271, 0.392] | 0.134 [0.116, 0.153] | 0.431 [0.385, 0.479] | 0.033 [0.027, 0.066] |
| logreg | 0.626 [0.573, 0.676] | 0.882 [0.854, 0.911] | 0.264 [0.230, 0.343] | 0.137 [0.119, 0.154] | 0.444 [0.398, 0.489] | 0.040 [0.028, 0.067] |
| ecfp4-logreg | 0.785 [0.742, 0.824] | 0.948 [0.930, 0.963] | 0.447 [0.389, 0.533] | 0.118 [0.101, 0.134] | 0.373 [0.327, 0.420] | 0.022 [0.018, 0.051] |
| tanimoto-nn | 0.763 [0.716, 0.808] | 0.932 [0.909, 0.952] | 0.430 [0.374, 0.534] | 0.125 [0.110, 0.140] | 0.402 [0.363, 0.442] | 0.063 [0.043, 0.091] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.648 ± 0.074 | 0.900 ± 0.025 | 0.316 ± 0.053 | 0.134 ± 0.001 | 0.431 ± 0.006 | 0.077 ± 0.006 |
| logreg | 0.626 ± 0.052 | 0.882 ± 0.028 | 0.264 ± 0.055 | 0.137 ± 0.004 | 0.444 ± 0.018 | 0.056 ± 0.023 |
| ecfp4-logreg | 0.785 ± 0.031 | 0.948 ± 0.007 | 0.447 ± 0.099 | 0.118 ± 0.006 | 0.373 ± 0.014 | 0.056 ± 0.010 |
| tanimoto-nn | 0.763 ± 0.041 | 0.932 ± 0.014 | 0.430 ± 0.097 | 0.125 ± 0.012 | 0.402 ± 0.032 | 0.078 ± 0.020 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| logreg | +0.022 [-0.029, 0.074] | +0.017 [-0.008, 0.039] | +0.052 [-0.010, 0.104] | -0.012 [-0.030, 0.004] |
| ecfp4-logreg | -0.137 [-0.193, -0.083] * | -0.049 [-0.073, -0.028] * | -0.131 [-0.208, -0.054] * | +0.058 [0.034, 0.081] * |
| tanimoto-nn | -0.116 [-0.181, -0.052] * | -0.032 [-0.062, -0.007] * | -0.114 [-0.202, -0.040] * | +0.029 [-0.002, 0.061] |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 100 | 0.591 | 0.670 |
| 2 | 100 | 0.770 | 0.730 |
| 3 | 100 | 0.811 | 0.800 |
| 4 | 100 | 0.831 | 0.840 |
| 5 | 100 | 0.850 | 0.810 |
| 6 | 100 | 0.871 | 0.920 |
| 7 | 100 | 0.888 | 0.890 |
| 8 | 100 | 0.902 | 0.840 |
| 9 | 100 | 0.918 | 0.880 |
| 10 | 100 | 0.947 | 0.950 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- fingerprint_baselines: formula, logreg: the tracked out-of-fold predictions of step5_planner, read back as written (not refitted); ecfp4-logreg, tanimoto-nn: fitted here on the same 5 scaffold folds (seed 0) and scored on the same resamples, so paired_vs_reference is the exact difference formula minus the method
- alignment: checked before pairing: 1000 rows and the folds of step5_planner/neuro-5ht2a rebuilt from oof_predictions.csv (fold sizes [208, 202, 197, 197, 196]); every tracked method reproduces its estimate to 8.0e-05; the tracked logreg interval is reproduced to 4.4e-05
