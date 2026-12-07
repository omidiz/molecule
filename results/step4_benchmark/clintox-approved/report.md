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
| formula | 0.663 [0.547, 0.748] | 0.981 [0.966, 0.990] | 0.077 [0.057, 0.155] | 0.027 [0.019, 0.038] | 0.125 [0.093, 0.165] | 0.012 [0.011, 0.024] |
| logreg | 0.746 [0.654, 0.822] | 0.987 [0.977, 0.994] | 0.112 [0.081, 0.217] | 0.027 [0.018, 0.037] | 0.121 [0.087, 0.163] | 0.008 [0.008, 0.023] |
| gbm | 0.702 [0.611, 0.787] | 0.986 [0.974, 0.993] | 0.127 [0.085, 0.253] | 0.027 [0.018, 0.037] | 0.120 [0.088, 0.160] | 0.008 [0.008, 0.021] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.970 ± 0.010 | 0.030 ± 0.010 | 0.029 ± 0.010 | 0.134 ± 0.035 | 0.028 ± 0.004 |
| qed | 0.569 ± 0.069 | 0.979 ± 0.005 | 0.055 ± 0.040 | 0.029 ± 0.009 | 0.133 ± 0.034 | 0.029 ± 0.006 |
| cns_mpo4 | 0.581 ± 0.036 | 0.979 ± 0.003 | 0.061 ± 0.028 | 0.029 ± 0.009 | 0.133 ± 0.035 | 0.028 ± 0.005 |
| formula | 0.663 ± 0.077 | 0.981 ± 0.009 | 0.077 ± 0.031 | 0.029 ± 0.009 | 0.130 ± 0.033 | 0.025 ± 0.008 |
| logreg | 0.746 ± 0.093 | 0.987 ± 0.011 | 0.112 ± 0.047 | 0.028 ± 0.009 | 0.127 ± 0.036 | 0.028 ± 0.008 |
| gbm | 0.702 ± 0.138 | 0.986 ± 0.008 | 0.127 ± 0.063 | 0.028 ± 0.009 | 0.125 ± 0.031 | 0.028 ± 0.008 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.163 [0.047, 0.248] * | +0.010 [0.000, 0.021] * | +0.047 [0.031, 0.121] * | -0.003 [-0.011, 0.003] |
| qed | +0.094 [-0.035, 0.178] | +0.002 [-0.008, 0.011] | +0.022 [-0.003, 0.083] | -0.003 [-0.009, 0.003] |
| cns_mpo4 | +0.081 [-0.051, 0.174] | +0.002 [-0.008, 0.011] | +0.016 [-0.025, 0.078] | -0.002 [-0.008, 0.004] |
| logreg | -0.084 [-0.166, -0.004] * | -0.006 [-0.016, 0.002] | -0.036 [-0.108, 0.013] | +0.004 [-0.004, 0.011] |
| gbm | -0.039 [-0.115, 0.014] | -0.006 [-0.011, -0.000] * | -0.051 [-0.128, -0.006] * | +0.005 [0.000, 0.010] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 140 | 0.898 | 0.914 |
| 2 | 140 | 0.952 | 0.979 |
| 3 | 140 | 0.964 | 0.964 |
| 4 | 140 | 0.970 | 0.957 |
| 5 | 140 | 0.973 | 0.979 |
| 6 | 140 | 0.975 | 0.986 |
| 7 | 140 | 0.979 | 0.979 |
| 8 | 140 | 0.981 | 1.000 |
| 9 | 139 | 0.985 | 0.993 |
| 10 | 139 | 0.989 | 0.971 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '94% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 4, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 52, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 3, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 3, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 3, 'rdkit_strain@c591d05eab5f: cached failure: 21 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 14 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 9 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 4, 'rdkit_strain@c591d05eab5f: cached failure: 13 unspecified stereo elements (> 6):': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 16 unspecified stereo elements (> 6):': 1, "mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1}}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.000 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

| feature | layer weight | weight in layer | desirability |
|---|---|---|---|
| chemistry.mw | 0.91 | 0.06 | gaussian(center 329, width 2.74e+03) |
| chemistry.clogp | 0.91 | 0.06 | gaussian(center 1.55, width 46.5) |
| chemistry.tpsa | 0.91 | 0.06 | gaussian(center 89.7, width 1e+03) |
| chemistry.hbd | 0.91 | 0.06 | gaussian(center 2.64, width 29.8) |
| chemistry.hba | 0.91 | 0.06 | gaussian(center 4.43, width 44.7) |
| chemistry.rotatable_bonds | 0.91 | 0.06 | gaussian(center 6.29, width 74.4) |
| chemistry.formal_charge | 0.91 | 0.06 | gaussian(center 0.137, width 5.28) |
| chemistry.rings | 0.91 | 0.06 | gaussian(center 0.944, width 8.46) |
| chemistry.aromatic_rings | 0.91 | 0.07 | gaussian(center 0.216, width 2.67) |
| chemistry.fsp3 | 0.91 | 0.06 | gaussian(center 0.693, width 5.43) |
| chemistry.stereocenters | 0.91 | 0.06 | gaussian(center 3.23, width 59.6) |
| chemistry.lipinski_violations | 0.91 | 0.05 | sigmoid(midpoint 5.79, slope -0.833) |
| chemistry.qed | 0.91 | 0.06 | sigmoid(midpoint -1.2, slope +2.43) |
| chemistry.cns_mpo4 | 0.91 | 0.06 | sigmoid(midpoint -4.37, slope +0.562) |
| chemistry.n_alerts_pains | 0.91 | 0.05 | sigmoid(midpoint 2.43, slope -1.9) |
| chemistry.n_alerts_brenk | 0.91 | 0.06 | sigmoid(midpoint 4.44, slope -0.933) |
| chemistry.n_alerts_nih | 0.91 | 0.06 | sigmoid(midpoint 3.91, slope -1.11) |
| physics.rdkit_strain_n_conformers | 0.09 | 0.11 | gaussian(center 12.9, width 328) |
| physics.rdkit_strain_median_kcal | 0.09 | 0.10 | sigmoid(midpoint 26.4, slope -0.0977) |
| physics.rdkit_strain_max_kcal | 0.09 | 0.09 | sigmoid(midpoint 62.3, slope -0.0358) |
| physics.rdkit_strain_rgyr_angstrom | 0.09 | 0.11 | gaussian(center 3.51, width 21.4) |
| physics.rdkit_strain_npr1 | 0.09 | 0.11 | gaussian(center 0.338, width 3.31) |
| physics.rdkit_strain_npr2 | 0.09 | 0.11 | gaussian(center 0.843, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.09 | 0.11 | gaussian(center 0.942, width 5.43) |
| physics.mace_strain_median_kcal | 0.09 | 0.10 | sigmoid(midpoint 23.1, slope -0.112) |
| physics.mace_strain_max_kcal | 0.09 | 0.09 | sigmoid(midpoint 50.1, slope -0.0418) |
| physics.mace_mmff_gap_kcal | 0.09 | 0.07 | sigmoid(midpoint 0.205, slope -0.00922) |
