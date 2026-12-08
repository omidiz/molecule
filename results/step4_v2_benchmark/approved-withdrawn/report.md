# Benchmark: approved-withdrawn

ChEMBL approved small molecules: never withdrawn (1) vs withdrawn (0)

2175 molecules in 1239 Murcko scaffold groups; 1905 compatible (label 1), 270 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.876; PR-AUC (incompatible) 0.124.

**Caveat:** a withdrawal has many causes (toxicity, commercial, regulatory), and withdrawn drugs are older on average, so a model can partly learn drug age instead of toxicity.

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.874 [0.853, 0.902] | 0.126 [0.098, 0.147] | 0.109 [0.092, 0.128] | 0.376 [0.333, 0.424] | 0.054 [0.023, 0.053] |
| qed | 0.392 [0.312, 0.432] | 0.843 [0.820, 0.879] | 0.099 [0.080, 0.126] | 0.107 [0.091, 0.126] | 0.367 [0.324, 0.416] | 0.018 [0.016, 0.039] |
| cns_mpo4 | 0.387 [0.319, 0.421] | 0.846 [0.820, 0.881] | 0.098 [0.081, 0.122] | 0.107 [0.091, 0.125] | 0.367 [0.325, 0.414] | 0.016 [0.015, 0.037] |
| formula | 0.600 [0.565, 0.663] | 0.914 [0.895, 0.939] | 0.178 [0.144, 0.224] | 0.109 [0.093, 0.127] | 0.372 [0.330, 0.421] | 0.029 [0.023, 0.048] |
| logreg | 0.666 [0.628, 0.708] | 0.930 [0.914, 0.947] | 0.193 [0.163, 0.235] | 0.106 [0.090, 0.123] | 0.360 [0.320, 0.406] | 0.034 [0.026, 0.049] |
| gbm | 0.691 [0.652, 0.736] | 0.935 [0.919, 0.950] | 0.228 [0.193, 0.301] | 0.105 [0.089, 0.122] | 0.355 [0.316, 0.399] | 0.016 [0.014, 0.035] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.874 ± 0.021 | 0.126 ± 0.021 | 0.110 ± 0.016 | 0.379 ± 0.042 | 0.076 ± 0.015 |
| qed | 0.392 ± 0.030 | 0.843 ± 0.030 | 0.099 ± 0.018 | 0.108 ± 0.016 | 0.370 ± 0.041 | 0.046 ± 0.010 |
| cns_mpo4 | 0.387 ± 0.029 | 0.846 ± 0.029 | 0.098 ± 0.019 | 0.108 ± 0.016 | 0.370 ± 0.042 | 0.046 ± 0.008 |
| formula | 0.600 ± 0.066 | 0.914 ± 0.010 | 0.178 ± 0.058 | 0.110 ± 0.012 | 0.374 ± 0.028 | 0.051 ± 0.019 |
| logreg | 0.666 ± 0.031 | 0.930 ± 0.019 | 0.193 ± 0.040 | 0.107 ± 0.014 | 0.363 ± 0.039 | 0.050 ± 0.005 |
| gbm | 0.691 ± 0.032 | 0.935 ± 0.020 | 0.228 ± 0.057 | 0.106 ± 0.014 | 0.358 ± 0.038 | 0.046 ± 0.013 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.100 [0.065, 0.163] * | +0.040 [0.029, 0.053] * | +0.052 [0.036, 0.088] * | -0.004 [-0.013, 0.005] |
| qed | +0.208 [0.147, 0.335] * | +0.071 [0.048, 0.090] * | +0.078 [0.051, 0.113] * | +0.005 [-0.004, 0.013] |
| cns_mpo4 | +0.213 [0.157, 0.323] * | +0.069 [0.047, 0.089] * | +0.079 [0.054, 0.113] * | +0.005 [-0.004, 0.014] |
| logreg | -0.065 [-0.091, -0.025] * | -0.016 [-0.024, -0.002] * | -0.016 [-0.044, 0.014] | +0.012 [0.003, 0.019] * |
| gbm | -0.090 [-0.116, -0.042] * | -0.021 [-0.031, -0.005] * | -0.051 [-0.121, -0.023] * | +0.017 [0.008, 0.025] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 218 | 0.726 | 0.844 |
| 2 | 218 | 0.814 | 0.830 |
| 3 | 218 | 0.844 | 0.858 |
| 4 | 218 | 0.858 | 0.807 |
| 5 | 218 | 0.872 | 0.858 |
| 6 | 217 | 0.885 | 0.857 |
| 7 | 217 | 0.897 | 0.912 |
| 8 | 217 | 0.910 | 0.908 |
| 9 | 217 | 0.928 | 0.940 |
| 10 | 217 | 0.960 | 0.945 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '96% of rows have features'}
- layer_failures: {'physics': {'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 76, 'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 9, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 1, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 2}}
- label_source: {'chembl_db_version': 'ChEMBL_37'}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.174 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = r*total / (1 + r*total) with baseline odds r = 1.21e+04 (a molecule whose total is 1 has probability 1.000).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.97 | 0.03 | 0.000 | gaussian(center 539, width 2.68e+03) |
| chemistry.clogp | 0.97 | 0.03 | 0.000 | gaussian(center 1.37, width 43.9) |
| chemistry.tpsa | 0.97 | 0.07 | 0.691 | gaussian(center 706, width 55.9) |
| chemistry.hbd | 0.97 | 0.07 | 0.323 | gaussian(center -3.89, width 1.98) |
| chemistry.hba | 0.97 | 0.06 | 0.108 | gaussian(center 19.8, width 4.52) |
| chemistry.rotatable_bonds | 0.97 | 0.02 | 0.000 | gaussian(center 8.05, width 74.4) |
| chemistry.formal_charge | 0.97 | 0.02 | 0.000 | gaussian(center 0.155, width 4.83) |
| chemistry.rings | 0.97 | 0.03 | 0.000 | gaussian(center 5.72, width 20.4) |
| chemistry.aromatic_rings | 0.97 | 0.03 | 0.000 | gaussian(center 2.04, width 14.9) |
| chemistry.fsp3 | 0.97 | 0.09 | 0.268 | gaussian(center 1.24, width 0.255) |
| chemistry.stereocenters | 0.97 | 0.10 | 0.068 | gaussian(center 6.89, width 3.98) |
| chemistry.lipinski_violations | 0.97 | 0.02 | 0.000 | sigmoid(midpoint 0.908, slope -0.00909) |
| chemistry.qed | 0.97 | 0.02 | 0.000 | sigmoid(midpoint 0.178, slope +0.049) |
| chemistry.cns_mpo4 | 0.97 | 0.02 | 0.000 | sigmoid(midpoint 1.11, slope +0.00873) |
| chemistry.n_alerts_pains | 0.97 | 0.03 | 0.001 | sigmoid(midpoint 0.212, slope -0.199) |
| chemistry.n_alerts_brenk | 0.97 | 0.15 | 0.108 | sigmoid(midpoint 0.427, slope -1.15) |
| chemistry.n_alerts_nih | 0.97 | 0.02 | 0.000 | sigmoid(midpoint 0.594, slope -0.0251) |
| chemistry.metabolite_max_sim | 0.97 | 0.15 | 0.185 | sigmoid(midpoint 1.11, slope +7.73) |
| chemistry.metabolite_top5_mean_sim | 0.97 | 0.04 | 0.012 | sigmoid(midpoint 0.163, slope -3.61) |
| physics.rdkit_strain_n_conformers | 0.03 | 0.42 | 0.084 | gaussian(center 226, width 18) |
| physics.rdkit_strain_median_kcal | 0.03 | 0.06 | 0.000 | sigmoid(midpoint 9.38, slope -0.00215) |
| physics.rdkit_strain_max_kcal | 0.03 | 0.05 | 0.000 | sigmoid(midpoint 20.6, slope -0.000864) |
| physics.rdkit_strain_rgyr_angstrom | 0.03 | 0.07 | 0.000 | gaussian(center 5.75, width 21.5) |
| physics.rdkit_strain_npr1 | 0.03 | 0.08 | 0.000 | gaussian(center -0.239, width 3.22) |
| physics.rdkit_strain_npr2 | 0.03 | 0.08 | 0.000 | gaussian(center 0.733, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.03 | 0.08 | 0.000 | gaussian(center 1.35, width 5.52) |
| physics.mace_strain_median_kcal | 0.03 | 0.06 | 0.000 | sigmoid(midpoint 8.01, slope -0.00276) |
| physics.mace_strain_max_kcal | 0.03 | 0.05 | 0.000 | sigmoid(midpoint 17.1, slope -0.00469) |
| physics.mace_mmff_gap_kcal | 0.03 | 0.05 | 0.000 | sigmoid(midpoint 0.593, slope -0.0102) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
