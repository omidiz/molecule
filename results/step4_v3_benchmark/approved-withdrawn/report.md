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
| formula | 0.640 [0.608, 0.687] | 0.928 [0.911, 0.947] | 0.191 [0.157, 0.241] | 0.107 [0.091, 0.125] | 0.364 [0.323, 0.410] | 0.032 [0.026, 0.050] |
| formula-no-physics | 0.645 [0.610, 0.693] | 0.929 [0.912, 0.947] | 0.194 [0.159, 0.245] | 0.107 [0.091, 0.124] | 0.363 [0.323, 0.409] | 0.028 [0.024, 0.050] |
| formula-no-metabolites | 0.649 [0.618, 0.695] | 0.930 [0.914, 0.949] | 0.197 [0.163, 0.248] | 0.107 [0.091, 0.125] | 0.365 [0.324, 0.411] | 0.033 [0.028, 0.053] |
| formula-baseline | 0.642 [0.608, 0.687] | 0.924 [0.907, 0.943] | 0.193 [0.156, 0.242] | 0.108 [0.092, 0.126] | 0.367 [0.326, 0.414] | 0.032 [0.024, 0.050] |
| logreg | 0.666 [0.628, 0.708] | 0.930 [0.914, 0.947] | 0.193 [0.163, 0.235] | 0.106 [0.090, 0.123] | 0.360 [0.320, 0.406] | 0.034 [0.026, 0.049] |
| gbm | 0.691 [0.652, 0.736] | 0.935 [0.919, 0.950] | 0.228 [0.193, 0.301] | 0.105 [0.089, 0.122] | 0.355 [0.316, 0.399] | 0.016 [0.014, 0.035] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.874 ± 0.021 | 0.126 ± 0.021 | 0.110 ± 0.016 | 0.379 ± 0.042 | 0.076 ± 0.015 |
| qed | 0.392 ± 0.030 | 0.843 ± 0.030 | 0.099 ± 0.018 | 0.108 ± 0.016 | 0.370 ± 0.041 | 0.046 ± 0.010 |
| cns_mpo4 | 0.387 ± 0.029 | 0.846 ± 0.029 | 0.098 ± 0.019 | 0.108 ± 0.016 | 0.370 ± 0.042 | 0.046 ± 0.008 |
| formula | 0.640 ± 0.056 | 0.928 ± 0.012 | 0.191 ± 0.060 | 0.108 ± 0.013 | 0.367 ± 0.031 | 0.049 ± 0.007 |
| formula-no-physics | 0.645 ± 0.053 | 0.929 ± 0.012 | 0.194 ± 0.058 | 0.108 ± 0.013 | 0.366 ± 0.031 | 0.050 ± 0.006 |
| formula-no-metabolites | 0.649 ± 0.068 | 0.930 ± 0.014 | 0.197 ± 0.063 | 0.108 ± 0.013 | 0.367 ± 0.031 | 0.052 ± 0.005 |
| formula-baseline | 0.642 ± 0.030 | 0.924 ± 0.016 | 0.193 ± 0.050 | 0.109 ± 0.012 | 0.370 ± 0.032 | 0.050 ± 0.017 |
| logreg | 0.666 ± 0.031 | 0.930 ± 0.019 | 0.193 ± 0.040 | 0.107 ± 0.014 | 0.363 ± 0.039 | 0.050 ± 0.005 |
| gbm | 0.691 ± 0.032 | 0.935 ± 0.020 | 0.228 ± 0.057 | 0.106 ± 0.014 | 0.358 ± 0.038 | 0.046 ± 0.013 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.140 [0.108, 0.187] * | +0.054 [0.039, 0.067] * | +0.066 [0.049, 0.106] * | -0.012 [-0.019, -0.004] * |
| qed | +0.248 [0.187, 0.360] * | +0.085 [0.059, 0.103] * | +0.092 [0.066, 0.130] * | -0.003 [-0.011, 0.005] |
| cns_mpo4 | +0.253 [0.200, 0.349] * | +0.082 [0.058, 0.101] * | +0.093 [0.068, 0.132] * | -0.003 [-0.010, 0.005] |
| formula-no-physics | -0.004 [-0.012, 0.008] | -0.001 [-0.002, 0.001] | -0.003 [-0.010, 0.005] | +0.001 [-0.001, 0.003] |
| formula-no-metabolites | -0.009 [-0.017, -0.000] * | -0.002 [-0.005, -0.000] * | -0.006 [-0.017, 0.003] | -0.000 [-0.002, 0.001] |
| formula-baseline | -0.002 [-0.027, 0.023] | +0.004 [-0.003, 0.012] | -0.002 [-0.019, 0.021] | -0.003 [-0.008, 0.002] |
| logreg | -0.025 [-0.050, 0.009] | -0.002 [-0.009, 0.008] | -0.002 [-0.032, 0.029] | +0.004 [-0.004, 0.011] |
| gbm | -0.050 [-0.076, -0.010] * | -0.007 [-0.015, 0.003] | -0.037 [-0.111, -0.007] * | +0.009 [0.001, 0.017] * |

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
- layers: {'chemistry': '100% of rows have features', 'physics': '96% of rows have features'}
- layer_failures: {'physics': {'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 76, 'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 9, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 1, 'rdkit_strain@c591d05eab5f: cached failure: none of the possible stereoisomers co': 2}}
- label_source: {'chembl_db_version': 'ChEMBL_37'}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.001 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = total (identity link: no baseline odds).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.91 | 0.05 | 0.000 | gaussian(center 490, width 2.68e+03) |
| chemistry.clogp | 0.91 | 0.05 | 0.000 | gaussian(center 2.54, width 43.9) |
| chemistry.tpsa | 0.91 | 0.06 | 0.028 | gaussian(center 197, width 108) |
| chemistry.hbd | 0.91 | 0.05 | 0.000 | gaussian(center 3.04, width 29.8) |
| chemistry.hba | 0.91 | 0.06 | 0.018 | gaussian(center 10.3, width 6.17) |
| chemistry.rotatable_bonds | 0.91 | 0.05 | 0.000 | gaussian(center 6.48, width 74.4) |
| chemistry.formal_charge | 0.91 | 0.05 | 0.000 | gaussian(center 0.0909, width 4.83) |
| chemistry.rings | 0.91 | 0.05 | 0.000 | gaussian(center 4.22, width 29.8) |
| chemistry.aromatic_rings | 0.91 | 0.05 | 0.000 | gaussian(center 2.02, width 14.9) |
| chemistry.fsp3 | 0.91 | 0.07 | 0.029 | gaussian(center 0.773, width 0.409) |
| chemistry.stereocenters | 0.91 | 0.05 | 0.000 | gaussian(center 3.26, width 44.7) |
| chemistry.lipinski_violations | 0.91 | 0.05 | 0.001 | sigmoid(midpoint 5.51, slope -0.775) |
| chemistry.qed | 0.91 | 0.05 | 0.001 | sigmoid(midpoint -1.07, slope +2.4) |
| chemistry.cns_mpo4 | 0.91 | 0.05 | 0.001 | sigmoid(midpoint -4.81, slope +0.537) |
| chemistry.n_alerts_pains | 0.91 | 0.05 | 0.005 | sigmoid(midpoint 1.67, slope -1.81) |
| chemistry.n_alerts_brenk | 0.91 | 0.05 | 0.003 | sigmoid(midpoint 4.9, slope -0.72) |
| chemistry.n_alerts_nih | 0.91 | 0.05 | 0.001 | sigmoid(midpoint 4.01, slope -1.03) |
| chemistry.metabolite_max_sim | 0.91 | 0.05 | 0.001 | sigmoid(midpoint -0.395, slope +4.56) |
| chemistry.metabolite_top5_mean_sim | 0.91 | 0.05 | 0.001 | sigmoid(midpoint -0.257, slope +6.41) |
| physics.rdkit_strain_n_conformers | 0.09 | 0.11 | 0.000 | gaussian(center 16.4, width 313) |
| physics.rdkit_strain_median_kcal | 0.09 | 0.09 | 0.000 | sigmoid(midpoint 4.2, slope -0.00156) |
| physics.rdkit_strain_max_kcal | 0.09 | 0.09 | 0.000 | sigmoid(midpoint 10.6, slope -0.000754) |
| physics.rdkit_strain_rgyr_angstrom | 0.09 | 0.11 | 0.000 | gaussian(center 4.16, width 22) |
| physics.rdkit_strain_npr1 | 0.09 | 0.11 | 0.000 | gaussian(center 0.257, width 3.22) |
| physics.rdkit_strain_npr2 | 0.09 | 0.11 | 0.000 | gaussian(center 0.868, width 2.16) |
| physics.rdkit_strain_pbf_angstrom | 0.09 | 0.11 | 0.000 | gaussian(center 0.943, width 5.52) |
| physics.mace_strain_median_kcal | 0.09 | 0.09 | 0.000 | sigmoid(midpoint 3.81, slope -0.00182) |
| physics.mace_strain_max_kcal | 0.09 | 0.09 | 0.000 | sigmoid(midpoint 8.72, slope -0.00092) |
| physics.mace_mmff_gap_kcal | 0.09 | 0.09 | 0.000 | sigmoid(midpoint 0.0543, slope -0.0101) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
