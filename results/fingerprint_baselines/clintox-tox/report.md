# Benchmark: clintox-tox

ClinTox: no clinical-trial failure for toxicity (1) vs failed for toxicity (0)

1398 molecules in 766 Murcko scaffold groups; 1295 compatible (label 1), 103 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.926; PR-AUC (incompatible) 0.074.

**Caveat:** few negatives (about 100); ClinTox mixes approved drugs with trial failures that are chemically similar, so the signal is weak and the estimates are noisy.

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.604 [0.530, 0.676] | 0.942 [0.913, 0.960] | 0.142 [0.118, 0.216] | 0.069 [0.054, 0.089] | 0.261 [0.217, 0.322] | 0.021 [0.019, 0.043] |
| logreg | 0.689 [0.617, 0.752] | 0.956 [0.926, 0.971] | 0.232 [0.184, 0.344] | 0.066 [0.051, 0.086] | 0.252 [0.204, 0.316] | 0.021 [0.014, 0.036] |
| ecfp4-logreg | 0.683 [0.604, 0.741] | 0.958 [0.926, 0.971] | 0.232 [0.176, 0.328] | 0.064 [0.050, 0.084] | 0.245 [0.195, 0.309] | 0.016 [0.011, 0.040] |
| tanimoto-nn | 0.614 [0.554, 0.691] | 0.944 [0.926, 0.961] | 0.119 [0.099, 0.223] | 0.068 [0.054, 0.087] | 0.262 [0.223, 0.315] | 0.022 [0.017, 0.043] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.604 ± 0.057 | 0.942 ± 0.015 | 0.142 ± 0.052 | 0.071 ± 0.019 | 0.269 ± 0.054 | 0.044 ± 0.005 |
| logreg | 0.689 ± 0.043 | 0.956 ± 0.017 | 0.232 ± 0.071 | 0.069 ± 0.018 | 0.260 ± 0.058 | 0.045 ± 0.007 |
| ecfp4-logreg | 0.683 ± 0.038 | 0.958 ± 0.014 | 0.232 ± 0.050 | 0.067 ± 0.018 | 0.253 ± 0.056 | 0.037 ± 0.009 |
| tanimoto-nn | 0.614 ± 0.085 | 0.944 ± 0.026 | 0.119 ± 0.034 | 0.071 ± 0.018 | 0.269 ± 0.050 | 0.053 ± 0.009 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| logreg | -0.086 [-0.134, -0.028] * | -0.014 [-0.027, 0.001] | -0.090 [-0.163, -0.027] * | +0.009 [-0.005, 0.022] |
| ecfp4-logreg | -0.079 [-0.147, 0.004] | -0.016 [-0.032, 0.005] | -0.090 [-0.156, -0.020] * | +0.016 [0.002, 0.031] * |
| tanimoto-nn | -0.011 [-0.114, 0.074] | -0.002 [-0.027, 0.013] | +0.023 [-0.051, 0.074] | -0.001 [-0.012, 0.013] |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 140 | 0.821 | 0.857 |
| 2 | 140 | 0.895 | 0.886 |
| 3 | 140 | 0.912 | 0.914 |
| 4 | 140 | 0.921 | 0.914 |
| 5 | 140 | 0.928 | 0.943 |
| 6 | 140 | 0.930 | 0.964 |
| 7 | 140 | 0.936 | 0.986 |
| 8 | 140 | 0.943 | 0.943 |
| 9 | 139 | 0.949 | 0.906 |
| 10 | 139 | 0.959 | 0.950 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- fingerprint_baselines: formula, logreg: the tracked out-of-fold predictions of step4_v3_benchmark, read back as written (not refitted); ecfp4-logreg, tanimoto-nn: fitted here on the same 5 scaffold folds (seed 0) and scored on the same resamples, so paired_vs_reference is the exact difference formula minus the method
- alignment: checked before pairing: 1398 rows and the folds of step4_v3_benchmark/clintox-tox rebuilt from oof_predictions.csv (fold sizes [369, 261, 260, 247, 261]); every tracked method reproduces its estimate to 4.8e-05; the tracked logreg interval is reproduced to 7.0e-06
