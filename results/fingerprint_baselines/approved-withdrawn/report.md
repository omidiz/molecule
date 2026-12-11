# Benchmark: approved-withdrawn

ChEMBL approved small molecules: never withdrawn (1) vs withdrawn (0)

2175 molecules in 1239 Murcko scaffold groups; 1905 compatible (label 1), 270 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.876; PR-AUC (incompatible) 0.124.

**Caveat:** a withdrawal has many causes (toxicity, commercial, regulatory), and withdrawn drugs are older on average, so a model can partly learn drug age instead of toxicity.

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.640 [0.608, 0.687] | 0.928 [0.911, 0.947] | 0.191 [0.157, 0.241] | 0.107 [0.091, 0.125] | 0.364 [0.323, 0.410] | 0.032 [0.026, 0.050] |
| logreg | 0.666 [0.628, 0.708] | 0.930 [0.914, 0.947] | 0.193 [0.163, 0.235] | 0.106 [0.090, 0.123] | 0.360 [0.320, 0.406] | 0.034 [0.026, 0.049] |
| ecfp4-logreg | 0.705 [0.669, 0.740] | 0.939 [0.924, 0.954] | 0.266 [0.215, 0.325] | 0.106 [0.090, 0.122] | 0.357 [0.315, 0.399] | 0.027 [0.022, 0.045] |
| tanimoto-nn | 0.520 [0.489, 0.589] | 0.893 [0.869, 0.923] | 0.137 [0.115, 0.170] | 0.110 [0.094, 0.128] | 0.378 [0.337, 0.422] | 0.040 [0.032, 0.056] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| formula | 0.640 ± 0.056 | 0.928 ± 0.012 | 0.191 ± 0.060 | 0.108 ± 0.013 | 0.367 ± 0.031 | 0.049 ± 0.007 |
| logreg | 0.666 ± 0.031 | 0.930 ± 0.019 | 0.193 ± 0.040 | 0.107 ± 0.014 | 0.363 ± 0.039 | 0.050 ± 0.005 |
| ecfp4-logreg | 0.705 ± 0.039 | 0.939 ± 0.015 | 0.266 ± 0.087 | 0.106 ± 0.012 | 0.359 ± 0.035 | 0.057 ± 0.008 |
| tanimoto-nn | 0.520 ± 0.039 | 0.893 ± 0.015 | 0.137 ± 0.041 | 0.111 ± 0.014 | 0.380 ± 0.035 | 0.056 ± 0.014 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| logreg | -0.025 [-0.050, 0.009] | -0.002 [-0.009, 0.008] | -0.002 [-0.032, 0.029] | +0.004 [-0.004, 0.011] |
| ecfp4-logreg | -0.065 [-0.097, -0.010] * | -0.011 [-0.020, -0.001] * | -0.075 [-0.117, -0.029] * | +0.008 [-0.001, 0.017] |
| tanimoto-nn | +0.120 [0.066, 0.159] * | +0.035 [0.019, 0.049] * | +0.054 [0.026, 0.087] * | -0.013 [-0.019, -0.007] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 218 | 0.767 | 0.885 |
| 2 | 218 | 0.814 | 0.812 |
| 3 | 218 | 0.836 | 0.757 |
| 4 | 218 | 0.851 | 0.844 |
| 5 | 218 | 0.867 | 0.858 |
| 6 | 217 | 0.880 | 0.871 |
| 7 | 217 | 0.896 | 0.871 |
| 8 | 217 | 0.912 | 0.940 |
| 9 | 217 | 0.929 | 0.954 |
| 10 | 217 | 0.955 | 0.968 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- fingerprint_baselines: formula, logreg: the tracked out-of-fold predictions of step4_v3_benchmark, read back as written (not refitted); ecfp4-logreg, tanimoto-nn: fitted here on the same 5 scaffold folds (seed 0) and scored on the same resamples, so paired_vs_reference is the exact difference formula minus the method
- alignment: checked before pairing: 2175 rows and the folds of step4_v3_benchmark/approved-withdrawn rebuilt from oof_predictions.csv (fold sizes [483, 467, 419, 411, 395]); every tracked method reproduces its estimate to 2.8e-05; the tracked logreg interval is reproduced to 4.9e-06
