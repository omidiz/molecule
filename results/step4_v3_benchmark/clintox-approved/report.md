# Benchmark: clintox-approved

ClinTox: FDA-approved (1) vs not approved (0)

1398 molecules in 766 Murcko scaffold groups; 1359 compatible (label 1), 39 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.972; PR-AUC (incompatible) 0.028.

**Caveat:** very few negatives (about 40); 'not approved' also covers drugs that simply never reached approval for non-chemical reasons.

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.970 [0.958, 0.980] | 0.030 [0.020, 0.042] | 0.027 [0.018, 0.038] | 0.129 [0.095, 0.169] | 0.013 [0.010, 0.024] |
| qed | 0.569 [0.484, 0.664] | 0.979 [0.968, 0.988] | 0.055 [0.037, 0.102] | 0.027 [0.018, 0.038] | 0.128 [0.094, 0.169] | 0.012 [0.009, 0.023] |
| cns_mpo4 | 0.581 [0.473, 0.682] | 0.979 [0.966, 0.988] | 0.061 [0.042, 0.122] | 0.027 [0.018, 0.038] | 0.127 [0.092, 0.168] | 0.012 [0.009, 0.024] |
| formula | 0.659 [0.542, 0.753] | 0.980 [0.966, 0.989] | 0.081 [0.061, 0.170] | 0.027 [0.018, 0.038] | 0.124 [0.092, 0.165] | 0.011 [0.011, 0.025] |
| formula-no-physics | 0.690 [0.587, 0.768] | 0.984 [0.968, 0.992] | 0.086 [0.064, 0.170] | 0.027 [0.018, 0.038] | 0.122 [0.090, 0.162] | 0.013 [0.010, 0.024] |
| formula-no-metabolites | 0.661 [0.542, 0.758] | 0.979 [0.965, 0.989] | 0.082 [0.063, 0.170] | 0.027 [0.018, 0.038] | 0.125 [0.092, 0.165] | 0.012 [0.011, 0.024] |
| formula-baseline | 0.691 [0.586, 0.765] | 0.984 [0.969, 0.991] | 0.088 [0.062, 0.161] | 0.027 [0.018, 0.038] | 0.123 [0.090, 0.164] | 0.012 [0.009, 0.023] |
| logreg | 0.749 [0.653, 0.829] | 0.987 [0.977, 0.994] | 0.111 [0.080, 0.210] | 0.027 [0.018, 0.037] | 0.121 [0.087, 0.163] | 0.010 [0.009, 0.023] |
| gbm | 0.685 [0.589, 0.766] | 0.984 [0.970, 0.992] | 0.114 [0.071, 0.219] | 0.027 [0.018, 0.038] | 0.122 [0.089, 0.162] | 0.007 [0.007, 0.020] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.970 ± 0.010 | 0.030 ± 0.010 | 0.029 ± 0.010 | 0.134 ± 0.035 | 0.028 ± 0.004 |
| qed | 0.569 ± 0.069 | 0.979 ± 0.005 | 0.055 ± 0.040 | 0.029 ± 0.009 | 0.133 ± 0.034 | 0.029 ± 0.006 |
| cns_mpo4 | 0.581 ± 0.036 | 0.979 ± 0.003 | 0.061 ± 0.028 | 0.029 ± 0.009 | 0.133 ± 0.035 | 0.028 ± 0.005 |
| formula | 0.659 ± 0.081 | 0.980 ± 0.008 | 0.081 ± 0.031 | 0.029 ± 0.010 | 0.130 ± 0.033 | 0.026 ± 0.005 |
| formula-no-physics | 0.690 ± 0.080 | 0.984 ± 0.010 | 0.086 ± 0.036 | 0.029 ± 0.009 | 0.128 ± 0.033 | 0.023 ± 0.008 |
| formula-no-metabolites | 0.661 ± 0.089 | 0.979 ± 0.009 | 0.082 ± 0.035 | 0.029 ± 0.009 | 0.130 ± 0.033 | 0.026 ± 0.005 |
| formula-baseline | 0.691 ± 0.080 | 0.984 ± 0.010 | 0.088 ± 0.053 | 0.029 ± 0.009 | 0.129 ± 0.035 | 0.023 ± 0.003 |
| logreg | 0.749 ± 0.100 | 0.987 ± 0.011 | 0.111 ± 0.047 | 0.028 ± 0.009 | 0.127 ± 0.037 | 0.028 ± 0.010 |
| gbm | 0.685 ± 0.118 | 0.984 ± 0.009 | 0.114 ± 0.080 | 0.028 ± 0.009 | 0.127 ± 0.031 | 0.025 ± 0.007 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.159 [0.042, 0.253] * | +0.010 [0.000, 0.020] * | +0.052 [0.033, 0.136] * | -0.004 [-0.012, 0.002] |
| qed | +0.091 [-0.056, 0.197] | +0.001 [-0.009, 0.011] | +0.026 [-0.000, 0.095] | -0.003 [-0.010, 0.003] |
| cns_mpo4 | +0.078 [-0.066, 0.186] | +0.001 [-0.009, 0.012] | +0.020 [-0.024, 0.095] | -0.003 [-0.009, 0.004] |
| formula-no-physics | -0.031 [-0.083, 0.009] | -0.004 [-0.008, 0.001] | -0.005 [-0.018, 0.016] | +0.002 [-0.000, 0.005] |
| formula-no-metabolites | -0.002 [-0.026, 0.020] | +0.001 [-0.001, 0.004] | -0.001 [-0.008, 0.007] | -0.000 [-0.001, 0.000] |
| formula-baseline | -0.031 [-0.123, 0.057] | -0.004 [-0.012, 0.006] | -0.007 [-0.045, 0.050] | +0.001 [-0.006, 0.008] |
| logreg | -0.090 [-0.173, -0.010] * | -0.007 [-0.015, 0.001] | -0.030 [-0.095, 0.032] | +0.004 [-0.005, 0.011] |
| gbm | -0.026 [-0.110, 0.041] | -0.004 [-0.010, 0.002] | -0.033 [-0.096, 0.033] | +0.003 [-0.003, 0.009] |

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
- layers: {'chemistry': '100% of rows have features', 'physics': '94% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 4, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 52, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 3, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 3, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 3, 'rdkit_strain@c591d05eab5f: cached failure: 21 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 14 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 9 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 4, 'rdkit_strain@c591d05eab5f: cached failure: 13 unspecified stereo elements (> 6):': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 16 unspecified stereo elements (> 6):': 1, "mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1}}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.000 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = total (identity link: no baseline odds).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.88 | 0.05 | 0.001 | gaussian(center 327, width 2.74e+03) |
| chemistry.clogp | 0.88 | 0.06 | 0.000 | gaussian(center 1.43, width 46.5) |
| chemistry.tpsa | 0.88 | 0.05 | 0.001 | gaussian(center 90, width 1e+03) |
| chemistry.hbd | 0.88 | 0.05 | 0.001 | gaussian(center 2.64, width 29.8) |
| chemistry.hba | 0.88 | 0.05 | 0.001 | gaussian(center 4.47, width 44.7) |
| chemistry.rotatable_bonds | 0.88 | 0.05 | 0.001 | gaussian(center 6.04, width 74.4) |
| chemistry.formal_charge | 0.88 | 0.05 | 0.000 | gaussian(center 0.126, width 5.28) |
| chemistry.rings | 0.88 | 0.06 | 0.004 | gaussian(center 0.939, width 8.52) |
| chemistry.aromatic_rings | 0.88 | 0.06 | 0.022 | gaussian(center 0.266, width 2.53) |
| chemistry.fsp3 | 0.88 | 0.06 | 0.000 | gaussian(center 0.657, width 5.43) |
| chemistry.stereocenters | 0.88 | 0.06 | 0.000 | gaussian(center 2.94, width 59.6) |
| chemistry.lipinski_violations | 0.88 | 0.05 | 0.001 | sigmoid(midpoint 5.68, slope -0.825) |
| chemistry.qed | 0.88 | 0.05 | 0.001 | sigmoid(midpoint -1.17, slope +2.41) |
| chemistry.cns_mpo4 | 0.88 | 0.05 | 0.001 | sigmoid(midpoint -4.27, slope +0.557) |
| chemistry.n_alerts_pains | 0.88 | 0.05 | 0.003 | sigmoid(midpoint 2.37, slope -1.89) |
| chemistry.n_alerts_brenk | 0.88 | 0.05 | 0.004 | sigmoid(midpoint 4.47, slope -0.918) |
| chemistry.n_alerts_nih | 0.88 | 0.05 | 0.002 | sigmoid(midpoint 3.97, slope -1.1) |
| chemistry.metabolite_max_sim | 0.88 | 0.05 | 0.001 | sigmoid(midpoint -0.424, slope +4.25) |
| chemistry.metabolite_top5_mean_sim | 0.88 | 0.05 | 0.001 | sigmoid(midpoint -0.292, slope +5.89) |
| physics.rdkit_strain_n_conformers | 0.12 | 0.11 | 0.000 | gaussian(center 12.5, width 328) |
| physics.rdkit_strain_median_kcal | 0.12 | 0.09 | 0.002 | sigmoid(midpoint 27.9, slope -0.102) |
| physics.rdkit_strain_max_kcal | 0.12 | 0.08 | 0.003 | sigmoid(midpoint 65.5, slope -0.0381) |
| physics.rdkit_strain_rgyr_angstrom | 0.12 | 0.11 | 0.000 | gaussian(center 3.46, width 21.4) |
| physics.rdkit_strain_npr1 | 0.12 | 0.11 | 0.000 | gaussian(center 0.342, width 3.31) |
| physics.rdkit_strain_npr2 | 0.12 | 0.11 | 0.000 | gaussian(center 0.841, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.12 | 0.11 | 0.000 | gaussian(center 0.933, width 5.43) |
| physics.mace_strain_median_kcal | 0.12 | 0.09 | 0.002 | sigmoid(midpoint 24.6, slope -0.117) |
| physics.mace_strain_max_kcal | 0.12 | 0.08 | 0.003 | sigmoid(midpoint 54, slope -0.0441) |
| physics.mace_mmff_gap_kcal | 0.12 | 0.08 | 0.005 | sigmoid(midpoint 4.75, slope -0.434) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
