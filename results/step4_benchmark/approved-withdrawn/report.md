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
| formula | 0.651 [0.618, 0.698] | 0.931 [0.915, 0.949] | 0.198 [0.163, 0.248] | 0.107 [0.091, 0.125] | 0.364 [0.324, 0.410] | 0.033 [0.025, 0.053] |
| logreg | 0.661 [0.624, 0.705] | 0.930 [0.913, 0.947] | 0.190 [0.160, 0.231] | 0.106 [0.090, 0.124] | 0.361 [0.321, 0.407] | 0.029 [0.024, 0.048] |
| gbm | 0.674 [0.638, 0.730] | 0.933 [0.914, 0.950] | 0.206 [0.178, 0.258] | 0.105 [0.089, 0.123] | 0.358 [0.316, 0.405] | 0.023 [0.020, 0.044] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.874 ± 0.021 | 0.126 ± 0.021 | 0.110 ± 0.016 | 0.379 ± 0.042 | 0.076 ± 0.015 |
| qed | 0.392 ± 0.030 | 0.843 ± 0.030 | 0.099 ± 0.018 | 0.108 ± 0.016 | 0.370 ± 0.041 | 0.046 ± 0.010 |
| cns_mpo4 | 0.387 ± 0.029 | 0.846 ± 0.029 | 0.098 ± 0.019 | 0.108 ± 0.016 | 0.370 ± 0.042 | 0.046 ± 0.008 |
| formula | 0.651 ± 0.066 | 0.931 ± 0.014 | 0.198 ± 0.062 | 0.108 ± 0.013 | 0.366 ± 0.031 | 0.052 ± 0.008 |
| logreg | 0.661 ± 0.034 | 0.930 ± 0.018 | 0.190 ± 0.041 | 0.107 ± 0.014 | 0.364 ± 0.039 | 0.047 ± 0.011 |
| gbm | 0.674 ± 0.032 | 0.933 ± 0.016 | 0.206 ± 0.053 | 0.106 ± 0.014 | 0.360 ± 0.034 | 0.050 ± 0.011 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.151 [0.118, 0.198] * | +0.056 [0.042, 0.070] * | +0.073 [0.055, 0.113] * | -0.012 [-0.019, -0.006] * |
| qed | +0.259 [0.198, 0.366] * | +0.087 [0.062, 0.106] * | +0.099 [0.072, 0.137] * | -0.003 [-0.011, 0.005] |
| cns_mpo4 | +0.264 [0.212, 0.357] * | +0.085 [0.061, 0.104] * | +0.100 [0.073, 0.137] * | -0.003 [-0.010, 0.004] |
| logreg | -0.009 [-0.036, 0.022] | +0.001 [-0.006, 0.010] | +0.008 [-0.019, 0.037] | +0.003 [-0.004, 0.008] |
| gbm | -0.023 [-0.061, 0.008] | -0.002 [-0.008, 0.007] | -0.008 [-0.057, 0.023] | +0.007 [0.001, 0.012] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 218 | 0.777 | 0.858 |
| 2 | 218 | 0.820 | 0.807 |
| 3 | 218 | 0.839 | 0.748 |
| 4 | 218 | 0.854 | 0.862 |
| 5 | 218 | 0.867 | 0.862 |
| 6 | 217 | 0.880 | 0.908 |
| 7 | 217 | 0.892 | 0.871 |
| 8 | 217 | 0.906 | 0.912 |
| 9 | 217 | 0.921 | 0.963 |
| 10 | 217 | 0.939 | 0.968 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '96% of rows have features'}
- layer_failures: {'physics': {'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 76, 'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 9, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 1, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 2}}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.000 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

| feature | layer weight | weight in layer | desirability |
|---|---|---|---|
| chemistry.mw | 0.90 | 0.06 | gaussian(center 498, width 2.68e+03) |
| chemistry.clogp | 0.90 | 0.06 | gaussian(center 2.54, width 43.9) |
| chemistry.tpsa | 0.90 | 0.07 | gaussian(center 198, width 111) |
| chemistry.hbd | 0.90 | 0.06 | gaussian(center 3.11, width 29.8) |
| chemistry.hba | 0.90 | 0.06 | gaussian(center 10.3, width 6.52) |
| chemistry.rotatable_bonds | 0.90 | 0.06 | gaussian(center 6.62, width 74.4) |
| chemistry.formal_charge | 0.90 | 0.06 | gaussian(center 0.0977, width 4.83) |
| chemistry.rings | 0.90 | 0.06 | gaussian(center 4.31, width 29.8) |
| chemistry.aromatic_rings | 0.90 | 0.06 | gaussian(center 2.03, width 14.9) |
| chemistry.fsp3 | 0.90 | 0.07 | gaussian(center 0.774, width 0.423) |
| chemistry.stereocenters | 0.90 | 0.06 | gaussian(center 3.37, width 44.7) |
| chemistry.lipinski_violations | 0.90 | 0.05 | sigmoid(midpoint 5.59, slope -0.785) |
| chemistry.qed | 0.90 | 0.05 | sigmoid(midpoint -1.09, slope +2.44) |
| chemistry.cns_mpo4 | 0.90 | 0.05 | sigmoid(midpoint -4.92, slope +0.544) |
| chemistry.n_alerts_pains | 0.90 | 0.05 | sigmoid(midpoint 1.71, slope -1.82) |
| chemistry.n_alerts_brenk | 0.90 | 0.05 | sigmoid(midpoint 4.97, slope -0.728) |
| chemistry.n_alerts_nih | 0.90 | 0.05 | sigmoid(midpoint 4.1, slope -1.04) |
| physics.rdkit_strain_n_conformers | 0.10 | 0.11 | gaussian(center 16.6, width 313) |
| physics.rdkit_strain_median_kcal | 0.10 | 0.09 | sigmoid(midpoint 4.2, slope -0.00156) |
| physics.rdkit_strain_max_kcal | 0.10 | 0.09 | sigmoid(midpoint 10.6, slope -0.000754) |
| physics.rdkit_strain_rgyr_angstrom | 0.10 | 0.11 | gaussian(center 4.16, width 22) |
| physics.rdkit_strain_npr1 | 0.10 | 0.11 | gaussian(center 0.257, width 3.22) |
| physics.rdkit_strain_npr2 | 0.10 | 0.11 | gaussian(center 0.868, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.10 | 0.11 | gaussian(center 0.943, width 5.52) |
| physics.mace_strain_median_kcal | 0.10 | 0.09 | sigmoid(midpoint 3.81, slope -0.00182) |
| physics.mace_strain_max_kcal | 0.10 | 0.09 | sigmoid(midpoint 8.75, slope -0.00092) |
| physics.mace_mmff_gap_kcal | 0.10 | 0.09 | sigmoid(midpoint 0.0598, slope -0.0101) |
