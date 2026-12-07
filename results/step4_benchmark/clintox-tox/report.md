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
| formula | 0.621 [0.552, 0.690] | 0.945 [0.915, 0.962] | 0.138 [0.118, 0.210] | 0.069 [0.054, 0.089] | 0.261 [0.216, 0.322] | 0.019 [0.016, 0.039] |
| logreg | 0.688 [0.616, 0.752] | 0.956 [0.926, 0.971] | 0.235 [0.185, 0.349] | 0.066 [0.051, 0.086] | 0.252 [0.204, 0.316] | 0.017 [0.013, 0.037] |
| gbm | 0.667 [0.605, 0.736] | 0.955 [0.932, 0.970] | 0.241 [0.188, 0.357] | 0.066 [0.052, 0.086] | 0.251 [0.208, 0.308] | 0.013 [0.013, 0.033] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.923 ± 0.022 | 0.077 ± 0.022 | 0.071 ± 0.018 | 0.273 ± 0.053 | 0.048 ± 0.016 |
| qed | 0.559 ± 0.065 | 0.936 ± 0.028 | 0.095 ± 0.030 | 0.071 ± 0.018 | 0.273 ± 0.053 | 0.045 ± 0.009 |
| cns_mpo4 | 0.552 ± 0.091 | 0.932 ± 0.027 | 0.105 ± 0.042 | 0.071 ± 0.018 | 0.273 ± 0.054 | 0.050 ± 0.005 |
| formula | 0.621 ± 0.064 | 0.945 ± 0.018 | 0.138 ± 0.043 | 0.071 ± 0.019 | 0.269 ± 0.054 | 0.049 ± 0.008 |
| logreg | 0.688 ± 0.043 | 0.956 ± 0.017 | 0.235 ± 0.069 | 0.069 ± 0.018 | 0.260 ± 0.058 | 0.045 ± 0.004 |
| gbm | 0.667 ± 0.093 | 0.955 ± 0.020 | 0.241 ± 0.090 | 0.069 ± 0.017 | 0.258 ± 0.050 | 0.043 ± 0.010 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.121 [0.052, 0.190] * | +0.021 [0.007, 0.037] * | +0.061 [0.042, 0.124] * | -0.004 [-0.012, 0.003] |
| qed | +0.062 [-0.013, 0.126] | +0.009 [-0.011, 0.021] | +0.043 [0.017, 0.088] * | -0.004 [-0.010, 0.003] |
| cns_mpo4 | +0.069 [0.008, 0.124] * | +0.013 [-0.003, 0.028] | +0.033 [0.004, 0.083] * | -0.004 [-0.011, 0.002] |
| logreg | -0.067 [-0.112, -0.017] * | -0.011 [-0.023, 0.002] | -0.096 [-0.168, -0.041] * | +0.009 [-0.005, 0.021] |
| gbm | -0.046 [-0.092, -0.003] * | -0.010 [-0.023, -0.001] * | -0.103 [-0.174, -0.040] * | +0.010 [0.003, 0.019] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 140 | 0.821 | 0.850 |
| 2 | 140 | 0.894 | 0.893 |
| 3 | 140 | 0.911 | 0.929 |
| 4 | 140 | 0.920 | 0.900 |
| 5 | 140 | 0.926 | 0.950 |
| 6 | 140 | 0.931 | 0.943 |
| 7 | 140 | 0.938 | 0.979 |
| 8 | 140 | 0.945 | 0.943 |
| 9 | 139 | 0.952 | 0.935 |
| 10 | 139 | 0.964 | 0.942 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '94% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 4, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 52, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 3, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 3, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 3, 'rdkit_strain@c591d05eab5f: cached failure: 21 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 14 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 9 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 4, 'rdkit_strain@c591d05eab5f: cached failure: 13 unspecified stereo elements (> 6):': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 16 unspecified stereo elements (> 6):': 1, "mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1}}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.000 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

| feature | layer weight | weight in layer | desirability |
|---|---|---|---|
| chemistry.mw | 0.81 | 0.06 | gaussian(center 387, width 2.74e+03) |
| chemistry.clogp | 0.81 | 0.06 | gaussian(center 3.11, width 46.5) |
| chemistry.tpsa | 0.81 | 0.06 | gaussian(center 74.2, width 1e+03) |
| chemistry.hbd | 0.81 | 0.06 | gaussian(center 2.54, width 29.8) |
| chemistry.hba | 0.81 | 0.06 | gaussian(center 3.36, width 44.7) |
| chemistry.rotatable_bonds | 0.81 | 0.06 | gaussian(center 7.8, width 74.4) |
| chemistry.formal_charge | 0.81 | 0.06 | gaussian(center 0.218, width 5.28) |
| chemistry.rings | 0.81 | 0.06 | gaussian(center 0.288, width 9.55) |
| chemistry.aromatic_rings | 0.81 | 0.07 | gaussian(center -0.14, width 2.07) |
| chemistry.fsp3 | 0.81 | 0.06 | gaussian(center 0.6, width 5.43) |
| chemistry.stereocenters | 0.81 | 0.06 | gaussian(center 1.97, width 59.6) |
| chemistry.lipinski_violations | 0.81 | 0.05 | sigmoid(midpoint 5.54, slope -0.734) |
| chemistry.qed | 0.81 | 0.06 | sigmoid(midpoint -1.06, slope +2.11) |
| chemistry.cns_mpo4 | 0.81 | 0.06 | sigmoid(midpoint -3.78, slope +0.494) |
| chemistry.n_alerts_pains | 0.81 | 0.05 | sigmoid(midpoint 2.01, slope -1.58) |
| chemistry.n_alerts_brenk | 0.81 | 0.05 | sigmoid(midpoint 4.86, slope -0.7) |
| chemistry.n_alerts_nih | 0.81 | 0.05 | sigmoid(midpoint 3.92, slope -0.937) |
| physics.rdkit_strain_n_conformers | 0.19 | 0.11 | gaussian(center 14.3, width 328) |
| physics.rdkit_strain_median_kcal | 0.19 | 0.09 | sigmoid(midpoint 22.6, slope -0.0815) |
| physics.rdkit_strain_max_kcal | 0.19 | 0.09 | sigmoid(midpoint 54.5, slope -0.0364) |
| physics.rdkit_strain_rgyr_angstrom | 0.19 | 0.11 | gaussian(center 2.19, width 3.51) |
| physics.rdkit_strain_npr1 | 0.19 | 0.12 | gaussian(center 0.534, width 0.372) |
| physics.rdkit_strain_npr2 | 0.19 | 0.12 | gaussian(center 0.903, width 0.25) |
| physics.rdkit_strain_pbf_angstrom | 0.19 | 0.11 | gaussian(center 1.37, width 1.13) |
| physics.mace_strain_median_kcal | 0.19 | 0.09 | sigmoid(midpoint 20.2, slope -0.0856) |
| physics.mace_strain_max_kcal | 0.19 | 0.09 | sigmoid(midpoint 43.8, slope -0.0407) |
| physics.mace_mmff_gap_kcal | 0.19 | 0.07 | sigmoid(midpoint 0.0582, slope -0.00922) |
