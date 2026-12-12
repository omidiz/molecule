# Benchmark: neuro-drd2

ChEMBL human DRD2 (D(2) dopamine receptor) binding: pChEMBL at or above the cut-off (1) vs below it (0)

1000 molecules in 727 Murcko scaffold groups; 782 compatible (label 1), 218 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.782; PR-AUC (incompatible) 0.218.

**Caveat:** the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated threshold; with a single target the ESM-2 target/pocket features are the same for every molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary).

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.612 [0.567, 0.658] | 0.824 [0.795, 0.864] | 0.325 [0.288, 0.394] | 0.168 [0.152, 0.184] | 0.517 [0.481, 0.555] | 0.053 [0.038, 0.081] |
| logreg | 0.655 [0.612, 0.698] | 0.860 [0.829, 0.891] | 0.358 [0.315, 0.432] | 0.163 [0.148, 0.178] | 0.502 [0.466, 0.539] | 0.027 [0.026, 0.064] |
| ecfp4-logreg | 0.710 [0.668, 0.752] | 0.899 [0.875, 0.921] | 0.413 [0.367, 0.495] | 0.158 [0.142, 0.174] | 0.482 [0.442, 0.527] | 0.055 [0.037, 0.084] |
| tanimoto-nn | 0.684 [0.644, 0.724] | 0.881 [0.855, 0.908] | 0.387 [0.339, 0.461] | 0.161 [0.147, 0.175] | 0.494 [0.462, 0.528] | 0.049 [0.036, 0.077] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.612 ± 0.054 | 0.824 ± 0.022 | 0.325 ± 0.068 | 0.168 ± 0.004 | 0.517 ± 0.010 | 0.086 ± 0.022 |
| logreg | 0.655 ± 0.073 | 0.860 ± 0.032 | 0.358 ± 0.068 | 0.163 ± 0.003 | 0.502 ± 0.012 | 0.077 ± 0.019 |
| ecfp4-logreg | 0.710 ± 0.035 | 0.899 ± 0.020 | 0.413 ± 0.040 | 0.158 ± 0.010 | 0.483 ± 0.025 | 0.077 ± 0.024 |
| tanimoto-nn | 0.684 ± 0.025 | 0.881 ± 0.011 | 0.387 ± 0.028 | 0.161 ± 0.004 | 0.494 ± 0.009 | 0.080 ± 0.016 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| logreg | -0.043 [-0.080, -0.007] * | -0.035 [-0.058, -0.009] * | -0.032 [-0.073, 0.005] | +0.015 [0.006, 0.025] * |
| ecfp4-logreg | -0.097 [-0.146, -0.048] * | -0.074 [-0.100, -0.039] * | -0.088 [-0.157, -0.020] * | +0.035 [0.007, 0.060] * |
| tanimoto-nn | -0.072 [-0.118, -0.027] * | -0.056 [-0.084, -0.024] * | -0.062 [-0.116, -0.011] * | +0.023 [0.006, 0.041] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 100 | 0.628 | 0.680 |
| 2 | 100 | 0.717 | 0.680 |
| 3 | 100 | 0.757 | 0.680 |
| 4 | 100 | 0.780 | 0.730 |
| 5 | 100 | 0.797 | 0.830 |
| 6 | 100 | 0.804 | 0.910 |
| 7 | 100 | 0.812 | 0.810 |
| 8 | 100 | 0.828 | 0.810 |
| 9 | 100 | 0.847 | 0.910 |
| 10 | 100 | 0.871 | 0.780 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- fingerprint_baselines: formula, logreg: the tracked out-of-fold predictions of step5_planner, read back as written (not refitted); ecfp4-logreg, tanimoto-nn: fitted here on the same 5 scaffold folds (seed 0) and scored on the same resamples, so paired_vs_reference is the exact difference formula minus the method
- alignment: checked before pairing: 1000 rows and the folds of step5_planner/neuro-drd2 rebuilt from oof_predictions.csv (fold sizes [198, 194, 203, 198, 207]); every tracked method reproduces its estimate to 6.4e-05; the tracked logreg interval is reproduced to 5.2e-06
