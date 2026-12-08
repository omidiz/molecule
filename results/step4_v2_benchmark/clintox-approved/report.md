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
| formula | 0.611 [0.513, 0.706] | 0.978 [0.965, 0.988] | 0.051 [0.039, 0.093] | 0.027 [0.018, 0.038] | 0.127 [0.094, 0.169] | 0.008 [0.008, 0.023] |
| logreg | 0.749 [0.653, 0.829] | 0.987 [0.977, 0.994] | 0.111 [0.080, 0.210] | 0.027 [0.018, 0.037] | 0.121 [0.087, 0.163] | 0.010 [0.009, 0.023] |
| gbm | 0.685 [0.589, 0.766] | 0.984 [0.970, 0.992] | 0.114 [0.071, 0.219] | 0.027 [0.018, 0.038] | 0.122 [0.089, 0.162] | 0.007 [0.007, 0.020] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.970 ± 0.010 | 0.030 ± 0.010 | 0.029 ± 0.010 | 0.134 ± 0.035 | 0.028 ± 0.004 |
| qed | 0.569 ± 0.069 | 0.979 ± 0.005 | 0.055 ± 0.040 | 0.029 ± 0.009 | 0.133 ± 0.034 | 0.029 ± 0.006 |
| cns_mpo4 | 0.581 ± 0.036 | 0.979 ± 0.003 | 0.061 ± 0.028 | 0.029 ± 0.009 | 0.133 ± 0.035 | 0.028 ± 0.005 |
| formula | 0.611 ± 0.074 | 0.978 ± 0.010 | 0.051 ± 0.014 | 0.029 ± 0.010 | 0.134 ± 0.038 | 0.024 ± 0.006 |
| logreg | 0.749 ± 0.100 | 0.987 ± 0.011 | 0.111 ± 0.047 | 0.028 ± 0.009 | 0.127 ± 0.037 | 0.028 ± 0.010 |
| gbm | 0.685 ± 0.118 | 0.984 ± 0.009 | 0.114 ± 0.080 | 0.028 ± 0.009 | 0.127 ± 0.031 | 0.025 ± 0.007 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.111 [0.013, 0.206] * | +0.007 [0.000, 0.017] * | +0.021 [0.013, 0.059] * | -0.001 [-0.005, 0.004] |
| qed | +0.042 [-0.069, 0.129] | -0.001 [-0.010, 0.008] | -0.004 [-0.028, 0.024] | -0.000 [-0.005, 0.005] |
| cns_mpo4 | +0.030 [-0.091, 0.132] | -0.001 [-0.010, 0.009] | -0.010 [-0.052, 0.020] | +0.000 [-0.004, 0.006] |
| logreg | -0.138 [-0.230, -0.035] * | -0.009 [-0.019, 0.001] | -0.061 [-0.138, -0.023] * | +0.007 [-0.001, 0.014] |
| gbm | -0.074 [-0.178, 0.029] | -0.006 [-0.016, 0.003] | -0.064 [-0.157, -0.008] * | +0.006 [-0.002, 0.015] |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 140 | 0.938 | 0.957 |
| 2 | 140 | 0.970 | 0.971 |
| 3 | 140 | 0.972 | 0.971 |
| 4 | 140 | 0.973 | 0.957 |
| 5 | 140 | 0.974 | 0.957 |
| 6 | 140 | 0.974 | 0.964 |
| 7 | 140 | 0.974 | 0.971 |
| 8 | 140 | 0.980 | 0.986 |
| 9 | 139 | 0.986 | 0.993 |
| 10 | 139 | 0.992 | 0.993 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '94% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 4, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 52, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 3, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 3, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 3, 'rdkit_strain@c591d05eab5f: cached failure: 21 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 14 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 9 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 4, 'rdkit_strain@c591d05eab5f: cached failure: 13 unspecified stereo elements (> 6):': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: 16 unspecified stereo elements (> 6):': 1, "mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1}}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.000 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = r*total / (1 + r*total) with baseline odds r = 1.28e+04 (a molecule whose total is 1 has probability 1.000).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.96 | 0.03 | 0.000 | gaussian(center 371, width 2.74e+03) |
| chemistry.clogp | 0.96 | 0.03 | 0.000 | gaussian(center 2.62, width 46.5) |
| chemistry.tpsa | 0.96 | 0.03 | 0.001 | gaussian(center 94.4, width 1e+03) |
| chemistry.hbd | 0.96 | 0.03 | 0.001 | gaussian(center 2.89, width 29.8) |
| chemistry.hba | 0.96 | 0.03 | 0.001 | gaussian(center 4.93, width 44.7) |
| chemistry.rotatable_bonds | 0.96 | 0.03 | 0.000 | gaussian(center 4.53, width 74.4) |
| chemistry.formal_charge | 0.96 | 0.03 | 0.000 | gaussian(center 0.0392, width 5.28) |
| chemistry.rings | 0.96 | 0.04 | 0.482 | gaussian(center -15.6, width 1.76) |
| chemistry.aromatic_rings | 0.96 | 0.03 | 0.001 | gaussian(center -0.395, width 8.87) |
| chemistry.fsp3 | 0.96 | 0.06 | 0.539 | gaussian(center 2.65, width 0.236) |
| chemistry.stereocenters | 0.96 | 0.03 | 0.000 | gaussian(center 1.04, width 59.6) |
| chemistry.lipinski_violations | 0.96 | 0.03 | 0.000 | sigmoid(midpoint -0.0996, slope -0.00909) |
| chemistry.qed | 0.96 | 0.03 | 0.000 | sigmoid(midpoint 0.604, slope +0.0638) |
| chemistry.cns_mpo4 | 0.96 | 0.03 | 0.000 | sigmoid(midpoint 2.92, slope +0.0248) |
| chemistry.n_alerts_pains | 0.96 | 0.03 | 0.000 | sigmoid(midpoint -0.0482, slope -0.0236) |
| chemistry.n_alerts_brenk | 0.96 | 0.15 | 0.184 | sigmoid(midpoint 0.828, slope -2.1) |
| chemistry.n_alerts_nih | 0.96 | 0.03 | 0.000 | sigmoid(midpoint -0.11, slope -0.0116) |
| chemistry.metabolite_max_sim | 0.96 | 0.25 | 0.330 | sigmoid(midpoint 0.438, slope +14.8) |
| chemistry.metabolite_top5_mean_sim | 0.96 | 0.03 | 0.006 | sigmoid(midpoint 0.235, slope -2.22) |
| physics.rdkit_strain_n_conformers | 0.04 | 0.10 | 0.000 | gaussian(center 17.2, width 328) |
| physics.rdkit_strain_median_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 2.93, slope -0.00544) |
| physics.rdkit_strain_max_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 7.79, slope -0.00131) |
| physics.rdkit_strain_rgyr_angstrom | 0.04 | 0.10 | 0.000 | gaussian(center 3.87, width 21.4) |
| physics.rdkit_strain_npr1 | 0.04 | 0.10 | 0.000 | gaussian(center 0.262, width 3.31) |
| physics.rdkit_strain_npr2 | 0.04 | 0.10 | 0.000 | gaussian(center 0.872, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.04 | 0.10 | 0.000 | gaussian(center 0.931, width 5.43) |
| physics.mace_strain_median_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 2.73, slope -0.00692) |
| physics.mace_strain_max_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 6.74, slope -0.00189) |
| physics.mace_mmff_gap_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint -0.137, slope -0.0374) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
