# Benchmark: clintox-tox

ClinTox: no clinical-trial failure for toxicity (1) vs failed for toxicity (0)

1398 molecules in 766 Murcko scaffold groups; 1295 compatible (label 1), 103 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.926; PR-AUC (incompatible) 0.074.

**Caveat:** few negatives (about 100); ClinTox mixes approved drugs with trial failures that are chemically similar, so the signal is weak and the estimates are noisy.

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.923 [0.896, 0.939] | 0.077 [0.061, 0.104] | 0.069 [0.054, 0.089] | 0.265 [0.221, 0.327] | 0.022 [0.020, 0.049] |
| qed | 0.559 [0.510, 0.620] | 0.936 [0.916, 0.953] | 0.095 [0.081, 0.144] | 0.069 [0.054, 0.089] | 0.265 [0.221, 0.325] | 0.020 [0.017, 0.043] |
| cns_mpo4 | 0.552 [0.491, 0.620] | 0.932 [0.902, 0.952] | 0.105 [0.090, 0.156] | 0.069 [0.054, 0.089] | 0.265 [0.220, 0.328] | 0.026 [0.019, 0.043] |
| formula | 0.604 [0.530, 0.676] | 0.942 [0.913, 0.960] | 0.142 [0.118, 0.216] | 0.069 [0.054, 0.089] | 0.261 [0.217, 0.322] | 0.021 [0.019, 0.043] |
| formula-no-physics | 0.629 [0.545, 0.698] | 0.944 [0.907, 0.962] | 0.156 [0.130, 0.232] | 0.068 [0.053, 0.089] | 0.259 [0.213, 0.322] | 0.027 [0.018, 0.047] |
| formula-no-metabolites | 0.622 [0.552, 0.688] | 0.945 [0.916, 0.962] | 0.142 [0.119, 0.218] | 0.068 [0.054, 0.089] | 0.261 [0.216, 0.321] | 0.022 [0.017, 0.039] |
| formula-baseline | 0.618 [0.534, 0.688] | 0.946 [0.912, 0.962] | 0.159 [0.131, 0.245] | 0.069 [0.054, 0.090] | 0.263 [0.215, 0.329] | 0.021 [0.017, 0.043] |
| logreg | 0.689 [0.617, 0.752] | 0.956 [0.926, 0.971] | 0.232 [0.184, 0.344] | 0.066 [0.051, 0.086] | 0.252 [0.204, 0.316] | 0.021 [0.014, 0.036] |
| gbm | 0.660 [0.597, 0.726] | 0.953 [0.930, 0.969] | 0.233 [0.184, 0.344] | 0.066 [0.052, 0.086] | 0.252 [0.208, 0.310] | 0.019 [0.014, 0.035] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.923 ± 0.022 | 0.077 ± 0.022 | 0.071 ± 0.018 | 0.273 ± 0.053 | 0.048 ± 0.016 |
| qed | 0.559 ± 0.065 | 0.936 ± 0.028 | 0.095 ± 0.030 | 0.071 ± 0.018 | 0.273 ± 0.053 | 0.045 ± 0.009 |
| cns_mpo4 | 0.552 ± 0.091 | 0.932 ± 0.027 | 0.105 ± 0.042 | 0.071 ± 0.018 | 0.273 ± 0.054 | 0.050 ± 0.005 |
| formula | 0.604 ± 0.057 | 0.942 ± 0.015 | 0.142 ± 0.052 | 0.071 ± 0.019 | 0.269 ± 0.054 | 0.044 ± 0.005 |
| formula-no-physics | 0.629 ± 0.087 | 0.944 ± 0.027 | 0.156 ± 0.055 | 0.071 ± 0.019 | 0.267 ± 0.054 | 0.050 ± 0.017 |
| formula-no-metabolites | 0.622 ± 0.065 | 0.945 ± 0.018 | 0.142 ± 0.049 | 0.071 ± 0.019 | 0.268 ± 0.054 | 0.049 ± 0.008 |
| formula-baseline | 0.618 ± 0.065 | 0.946 ± 0.021 | 0.159 ± 0.051 | 0.072 ± 0.019 | 0.271 ± 0.057 | 0.056 ± 0.009 |
| logreg | 0.689 ± 0.043 | 0.956 ± 0.017 | 0.232 ± 0.071 | 0.069 ± 0.018 | 0.260 ± 0.058 | 0.045 ± 0.007 |
| gbm | 0.660 ± 0.095 | 0.953 ± 0.021 | 0.233 ± 0.107 | 0.069 ± 0.017 | 0.259 ± 0.049 | 0.042 ± 0.010 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.104 [0.030, 0.176] * | +0.019 [0.005, 0.035] * | +0.065 [0.041, 0.130] * | -0.004 [-0.011, 0.003] |
| qed | +0.045 [-0.033, 0.110] | +0.007 [-0.014, 0.020] | +0.046 [0.017, 0.097] * | -0.003 [-0.010, 0.004] |
| cns_mpo4 | +0.051 [-0.007, 0.112] | +0.010 [-0.006, 0.026] | +0.037 [0.004, 0.090] * | -0.004 [-0.010, 0.002] |
| formula-no-physics | -0.025 [-0.056, 0.018] | -0.002 [-0.009, 0.012] | -0.014 [-0.035, 0.006] | +0.002 [-0.002, 0.006] |
| formula-no-metabolites | -0.018 [-0.034, 0.005] | -0.003 [-0.007, 0.003] | +0.000 [-0.012, 0.010] | +0.001 [-0.001, 0.003] |
| formula-baseline | -0.014 [-0.058, 0.044] | -0.004 [-0.012, 0.011] | -0.017 [-0.067, 0.019] | -0.002 [-0.010, 0.007] |
| logreg | -0.086 [-0.134, -0.028] * | -0.014 [-0.027, 0.001] | -0.090 [-0.163, -0.027] * | +0.009 [-0.005, 0.022] |
| gbm | -0.056 [-0.111, -0.002] * | -0.011 [-0.024, -0.001] * | -0.091 [-0.168, -0.031] * | +0.009 [0.001, 0.019] * |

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
- layers: {'chemistry': '100% of rows have features', 'physics': '94% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 4, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 52, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 3, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 3, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 3, 'rdkit_strain@c591d05eab5f: cached failure: 21 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 14 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 9 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 4, 'rdkit_strain@c591d05eab5f: cached failure: 13 unspecified stereo elements (> 6):': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 16 unspecified stereo elements (> 6):': 1, "mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1}}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.000 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = total (identity link: no baseline odds).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.82 | 0.05 | 0.001 | gaussian(center 381, width 2.74e+03) |
| chemistry.clogp | 0.82 | 0.06 | 0.000 | gaussian(center 2.95, width 46.5) |
| chemistry.tpsa | 0.82 | 0.05 | 0.001 | gaussian(center 75.3, width 1e+03) |
| chemistry.hbd | 0.82 | 0.05 | 0.001 | gaussian(center 2.5, width 29.8) |
| chemistry.hba | 0.82 | 0.05 | 0.001 | gaussian(center 3.47, width 44.7) |
| chemistry.rotatable_bonds | 0.82 | 0.05 | 0.001 | gaussian(center 7.47, width 74.4) |
| chemistry.formal_charge | 0.82 | 0.05 | 0.000 | gaussian(center 0.197, width 5.28) |
| chemistry.rings | 0.82 | 0.06 | 0.003 | gaussian(center 0.217, width 9.93) |
| chemistry.aromatic_rings | 0.82 | 0.06 | 0.038 | gaussian(center -0.106, width 2.01) |
| chemistry.fsp3 | 0.82 | 0.06 | 0.000 | gaussian(center 0.603, width 5.43) |
| chemistry.stereocenters | 0.82 | 0.06 | 0.000 | gaussian(center 1.91, width 59.6) |
| chemistry.lipinski_violations | 0.82 | 0.05 | 0.001 | sigmoid(midpoint 5.45, slope -0.731) |
| chemistry.qed | 0.82 | 0.05 | 0.001 | sigmoid(midpoint -1.04, slope +2.09) |
| chemistry.cns_mpo4 | 0.82 | 0.05 | 0.001 | sigmoid(midpoint -3.73, slope +0.488) |
| chemistry.n_alerts_pains | 0.82 | 0.05 | 0.004 | sigmoid(midpoint 1.96, slope -1.58) |
| chemistry.n_alerts_brenk | 0.82 | 0.05 | 0.003 | sigmoid(midpoint 4.8, slope -0.697) |
| chemistry.n_alerts_nih | 0.82 | 0.05 | 0.002 | sigmoid(midpoint 3.88, slope -0.929) |
| chemistry.metabolite_max_sim | 0.82 | 0.05 | 0.001 | sigmoid(midpoint -0.458, slope +3.85) |
| chemistry.metabolite_top5_mean_sim | 0.82 | 0.05 | 0.001 | sigmoid(midpoint -0.296, slope +5.33) |
| physics.rdkit_strain_n_conformers | 0.18 | 0.11 | 0.000 | gaussian(center 13.4, width 328) |
| physics.rdkit_strain_median_kcal | 0.18 | 0.09 | 0.003 | sigmoid(midpoint 21.6, slope -0.0759) |
| physics.rdkit_strain_max_kcal | 0.18 | 0.09 | 0.005 | sigmoid(midpoint 53.9, slope -0.0353) |
| physics.rdkit_strain_rgyr_angstrom | 0.18 | 0.12 | 0.010 | gaussian(center 2.04, width 2.62) |
| physics.rdkit_strain_npr1 | 0.18 | 0.11 | 0.000 | gaussian(center 0.356, width 3.27) |
| physics.rdkit_strain_npr2 | 0.18 | 0.11 | 0.001 | gaussian(center 0.888, width 0.565) |
| physics.rdkit_strain_pbf_angstrom | 0.18 | 0.12 | 0.006 | gaussian(center 1.44, width 0.846) |
| physics.mace_strain_median_kcal | 0.18 | 0.09 | 0.003 | sigmoid(midpoint 19.4, slope -0.0818) |
| physics.mace_strain_max_kcal | 0.18 | 0.09 | 0.004 | sigmoid(midpoint 41.7, slope -0.0387) |
| physics.mace_mmff_gap_kcal | 0.18 | 0.07 | 0.000 | sigmoid(midpoint 0.16, slope -0.00922) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
