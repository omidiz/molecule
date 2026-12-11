# Benchmark: clintox-approved

ClinTox: FDA-approved (1) vs not approved (0)

1398 molecules in 766 Murcko scaffold groups; 1359 compatible (label 1), 39 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.972; PR-AUC (incompatible) 0.028.

**Caveat:** very few negatives (about 40); 'not approved' also covers drugs that simply never reached approval for non-chemical reasons.

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.659 [0.542, 0.753] | 0.980 [0.966, 0.989] | 0.081 [0.061, 0.170] | 0.027 [0.018, 0.038] | 0.124 [0.092, 0.165] | 0.011 [0.011, 0.025] |
| logreg | 0.749 [0.653, 0.829] | 0.987 [0.977, 0.994] | 0.111 [0.080, 0.210] | 0.027 [0.018, 0.037] | 0.121 [0.087, 0.163] | 0.010 [0.009, 0.023] |
| ecfp4-logreg | 0.711 [0.601, 0.789] | 0.984 [0.969, 0.992] | 0.113 [0.072, 0.200] | 0.027 [0.018, 0.038] | 0.124 [0.089, 0.167] | 0.010 [0.009, 0.023] |
| tanimoto-nn | 0.653 [0.570, 0.746] | 0.980 [0.969, 0.989] | 0.061 [0.046, 0.158] | 0.027 [0.019, 0.038] | 0.127 [0.098, 0.163] | 0.016 [0.011, 0.027] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.659 ± 0.081 | 0.980 ± 0.008 | 0.081 ± 0.031 | 0.029 ± 0.010 | 0.130 ± 0.033 | 0.026 ± 0.005 |
| logreg | 0.749 ± 0.100 | 0.987 ± 0.011 | 0.111 ± 0.047 | 0.028 ± 0.009 | 0.127 ± 0.037 | 0.028 ± 0.010 |
| ecfp4-logreg | 0.711 ± 0.120 | 0.984 ± 0.009 | 0.113 ± 0.063 | 0.029 ± 0.010 | 0.130 ± 0.038 | 0.026 ± 0.008 |
| tanimoto-nn | 0.653 ± 0.139 | 0.980 ± 0.013 | 0.061 ± 0.016 | 0.029 ± 0.009 | 0.133 ± 0.034 | 0.029 ± 0.006 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| logreg | -0.089 [-0.173, -0.010] * | -0.007 [-0.015, 0.001] | -0.030 [-0.095, 0.032] | +0.004 [-0.005, 0.011] |
| ecfp4-logreg | -0.052 [-0.147, 0.033] | -0.004 [-0.009, 0.003] | -0.031 [-0.091, 0.041] | +0.001 [-0.007, 0.007] |
| tanimoto-nn | +0.006 [-0.149, 0.140] | +0.000 [-0.014, 0.011] | +0.020 [-0.057, 0.090] | -0.003 [-0.012, 0.006] |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 140 | 0.908 | 0.914 |
| 2 | 140 | 0.953 | 0.971 |
| 3 | 140 | 0.968 | 0.964 |
| 4 | 140 | 0.969 | 0.964 |
| 5 | 140 | 0.971 | 0.971 |
| 6 | 140 | 0.976 | 0.993 |
| 7 | 140 | 0.978 | 1.000 |
| 8 | 140 | 0.980 | 0.993 |
| 9 | 139 | 0.984 | 0.986 |
| 10 | 139 | 0.988 | 0.964 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- fingerprint_baselines: formula, logreg: the tracked out-of-fold predictions of step4_v3_benchmark, read back as written (not refitted); ecfp4-logreg, tanimoto-nn: fitted here on the same 5 scaffold folds (seed 0) and scored on the same resamples, so paired_vs_reference is the exact difference formula minus the method
- alignment: checked before pairing: 1398 rows and the folds of step4_v3_benchmark/clintox-approved rebuilt from oof_predictions.csv (fold sizes [380, 237, 237, 272, 272]); every tracked method reproduces its estimate to 1.4e-03; the tracked logreg interval is reproduced to 1.9e-04
