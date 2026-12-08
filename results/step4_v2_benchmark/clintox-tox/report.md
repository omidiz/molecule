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
| formula | 0.556 [0.493, 0.631] | 0.936 [0.912, 0.955] | 0.123 [0.097, 0.203] | 0.069 [0.054, 0.090] | 0.266 [0.221, 0.327] | 0.024 [0.017, 0.046] |
| logreg | 0.689 [0.617, 0.752] | 0.956 [0.926, 0.971] | 0.232 [0.184, 0.344] | 0.066 [0.051, 0.086] | 0.252 [0.204, 0.316] | 0.021 [0.014, 0.036] |
| gbm | 0.660 [0.597, 0.726] | 0.953 [0.930, 0.969] | 0.233 [0.184, 0.344] | 0.066 [0.052, 0.086] | 0.252 [0.208, 0.310] | 0.019 [0.014, 0.035] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.923 ± 0.022 | 0.077 ± 0.022 | 0.071 ± 0.018 | 0.273 ± 0.053 | 0.048 ± 0.016 |
| qed | 0.559 ± 0.065 | 0.936 ± 0.028 | 0.095 ± 0.030 | 0.071 ± 0.018 | 0.273 ± 0.053 | 0.045 ± 0.009 |
| cns_mpo4 | 0.552 ± 0.091 | 0.932 ± 0.027 | 0.105 ± 0.042 | 0.071 ± 0.018 | 0.273 ± 0.054 | 0.050 ± 0.005 |
| formula | 0.556 ± 0.073 | 0.936 ± 0.019 | 0.123 ± 0.057 | 0.072 ± 0.019 | 0.274 ± 0.056 | 0.046 ± 0.008 |
| logreg | 0.689 ± 0.043 | 0.956 ± 0.017 | 0.232 ± 0.071 | 0.069 ± 0.018 | 0.260 ± 0.058 | 0.045 ± 0.007 |
| gbm | 0.660 ± 0.095 | 0.953 ± 0.021 | 0.233 ± 0.107 | 0.069 ± 0.017 | 0.259 ± 0.049 | 0.042 ± 0.010 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.056 [-0.007, 0.131] | +0.013 [0.001, 0.031] * | +0.046 [0.023, 0.116] * | +0.001 [-0.007, 0.008] |
| qed | -0.003 [-0.075, 0.073] | +0.001 [-0.018, 0.016] | +0.027 [-0.005, 0.084] | +0.001 [-0.006, 0.009] |
| cns_mpo4 | +0.004 [-0.061, 0.087] | +0.004 [-0.011, 0.025] | +0.017 [-0.020, 0.076] | +0.001 [-0.007, 0.008] |
| logreg | -0.133 [-0.201, -0.051] * | -0.020 [-0.035, 0.003] | -0.110 [-0.179, -0.048] * | +0.014 [-0.002, 0.027] |
| gbm | -0.104 [-0.170, -0.037] * | -0.016 [-0.033, -0.001] * | -0.110 [-0.177, -0.050] * | +0.014 [0.005, 0.025] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 140 | 0.828 | 0.871 |
| 2 | 140 | 0.904 | 0.950 |
| 3 | 140 | 0.921 | 0.950 |
| 4 | 140 | 0.928 | 0.936 |
| 5 | 140 | 0.929 | 0.900 |
| 6 | 140 | 0.929 | 0.914 |
| 7 | 140 | 0.930 | 0.893 |
| 8 | 140 | 0.942 | 0.929 |
| 9 | 139 | 0.957 | 0.964 |
| 10 | 139 | 0.972 | 0.957 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '94% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 4, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 52, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 3, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 3, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 3, 'rdkit_strain@c591d05eab5f: cached failure: 21 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 14 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 9 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 4, 'rdkit_strain@c591d05eab5f: cached failure: 13 unspecified stereo elements (> 6):': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 16 unspecified stereo elements (> 6):': 1, "mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1}}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.002 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = r*total / (1 + r*total) with baseline odds r = 41 (a molecule whose total is 1 has probability 0.976).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.94 | 0.05 | 0.001 | gaussian(center 341, width 2.74e+03) |
| chemistry.clogp | 0.94 | 0.05 | 0.000 | gaussian(center 2.48, width 46.5) |
| chemistry.tpsa | 0.94 | 0.05 | 0.001 | gaussian(center 75.7, width 1e+03) |
| chemistry.hbd | 0.94 | 0.04 | 0.001 | gaussian(center 2.17, width 29.8) |
| chemistry.hba | 0.94 | 0.05 | 0.001 | gaussian(center 3.9, width 44.7) |
| chemistry.rotatable_bonds | 0.94 | 0.05 | 0.001 | gaussian(center 4.48, width 74.4) |
| chemistry.formal_charge | 0.94 | 0.05 | 0.000 | gaussian(center 0.0204, width 5.28) |
| chemistry.rings | 0.94 | 0.05 | 0.000 | gaussian(center 2.84, width 29.8) |
| chemistry.aromatic_rings | 0.94 | 0.13 | 0.358 | gaussian(center -4.69, width 1.66) |
| chemistry.fsp3 | 0.94 | 0.05 | 0.000 | gaussian(center 0.472, width 5.43) |
| chemistry.stereocenters | 0.94 | 0.05 | 0.000 | gaussian(center 0.988, width 59.6) |
| chemistry.lipinski_violations | 0.94 | 0.05 | 0.002 | sigmoid(midpoint -0.0227, slope +0.0822) |
| chemistry.qed | 0.94 | 0.05 | 0.001 | sigmoid(midpoint 0.581, slope +0.134) |
| chemistry.cns_mpo4 | 0.94 | 0.05 | 0.001 | sigmoid(midpoint 2.87, slope +0.0298) |
| chemistry.n_alerts_pains | 0.94 | 0.05 | 0.001 | sigmoid(midpoint -0.0105, slope +0.165) |
| chemistry.n_alerts_brenk | 0.94 | 0.05 | 0.003 | sigmoid(midpoint -0.0293, slope -0.113) |
| chemistry.n_alerts_nih | 0.94 | 0.06 | 0.003 | sigmoid(midpoint 0.067, slope +0.229) |
| chemistry.metabolite_max_sim | 0.94 | 0.05 | 0.001 | sigmoid(midpoint 0.273, slope +0.3) |
| chemistry.metabolite_top5_mean_sim | 0.94 | 0.05 | 0.002 | sigmoid(midpoint 0.242, slope +0.598) |
| physics.rdkit_strain_n_conformers | 0.06 | 0.10 | 0.000 | gaussian(center 14.6, width 328) |
| physics.rdkit_strain_median_kcal | 0.06 | 0.10 | 0.000 | sigmoid(midpoint 3.54, slope -0.00352) |
| physics.rdkit_strain_max_kcal | 0.06 | 0.10 | 0.000 | sigmoid(midpoint 9.03, slope -0.0019) |
| physics.rdkit_strain_rgyr_angstrom | 0.06 | 0.10 | 0.000 | gaussian(center 3.8, width 21.4) |
| physics.rdkit_strain_npr1 | 0.06 | 0.10 | 0.000 | gaussian(center 0.285, width 3.31) |
| physics.rdkit_strain_npr2 | 0.06 | 0.10 | 0.000 | gaussian(center 0.868, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.06 | 0.10 | 0.000 | gaussian(center 0.932, width 5.43) |
| physics.mace_strain_median_kcal | 0.06 | 0.10 | 0.000 | sigmoid(midpoint 3.25, slope -0.00413) |
| physics.mace_strain_max_kcal | 0.06 | 0.10 | 0.000 | sigmoid(midpoint 7.74, slope -0.00308) |
| physics.mace_mmff_gap_kcal | 0.06 | 0.10 | 0.000 | sigmoid(midpoint -0.016, slope +0.00422) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
