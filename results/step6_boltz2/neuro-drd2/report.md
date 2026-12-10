# Benchmark: neuro-drd2

ChEMBL human DRD2 (D(2) dopamine receptor) binding: pChEMBL at or above the cut-off (1) vs below it (0)

120 molecules in 110 Murcko scaffold groups; 103 compatible (label 1), 17 incompatible (label 0). 3-fold nested scaffold cross-validation, seed 0; 500 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.858; PR-AUC (incompatible) 0.142.

**Caveat:** the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated threshold; with a single target the ESM-2 target/pocket features are the same for every molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary).

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.856 [0.794, 0.912] | 0.144 [0.088, 0.206] | 0.122 [0.082, 0.167] | 0.411 [0.309, 0.524] | 0.108 [0.054, 0.125] |
| qed | 0.412 [0.257, 0.595] | 0.828 [0.754, 0.922] | 0.150 [0.110, 0.291] | 0.120 [0.079, 0.164] | 0.399 [0.293, 0.513] | 0.041 [0.057, 0.145] |
| cns_mpo4 | 0.360 [0.213, 0.515] | 0.810 [0.739, 0.906] | 0.149 [0.097, 0.294] | 0.118 [0.077, 0.163] | 0.399 [0.287, 0.518] | 0.086 [0.063, 0.146] |
| formula | 0.825 [0.710, 0.911] | 0.967 [0.937, 0.988] | 0.461 [0.288, 0.713] | 0.110 [0.072, 0.152] | 0.348 [0.232, 0.481] | 0.075 [0.043, 0.141] |
| logreg | 0.757 [0.638, 0.865] | 0.949 [0.905, 0.981] | 0.399 [0.262, 0.602] | 0.133 [0.090, 0.180] | 0.436 [0.306, 0.586] | 0.091 [0.070, 0.177] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.856 ± 0.028 | 0.144 ± 0.028 | 0.124 ± 0.020 | 0.415 ± 0.049 | 0.153 ± 0.028 |
| qed | 0.412 ± 0.019 | 0.828 ± 0.058 | 0.150 ± 0.034 | 0.121 ± 0.017 | 0.402 ± 0.042 | 0.148 ± 0.020 |
| cns_mpo4 | 0.360 ± 0.125 | 0.810 ± 0.070 | 0.149 ± 0.063 | 0.120 ± 0.020 | 0.403 ± 0.065 | 0.114 ± 0.019 |
| formula | 0.825 ± 0.077 | 0.967 ± 0.024 | 0.461 ± 0.059 | 0.111 ± 0.014 | 0.352 ± 0.073 | 0.118 ± 0.046 |
| logreg | 0.757 ± 0.153 | 0.949 ± 0.043 | 0.399 ± 0.263 | 0.135 ± 0.036 | 0.444 ± 0.144 | 0.149 ± 0.049 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.325 [0.210, 0.411] * | +0.110 [0.062, 0.163] * | +0.317 [0.177, 0.549] * | -0.063 [-0.146, 0.037] |
| qed | +0.413 [0.184, 0.600] * | +0.139 [0.052, 0.211] * | +0.311 [0.118, 0.540] * | -0.051 [-0.129, 0.039] |
| cns_mpo4 | +0.465 [0.285, 0.635] * | +0.156 [0.069, 0.221] * | +0.312 [0.128, 0.526] * | -0.051 [-0.142, 0.055] |
| logreg | +0.068 [-0.069, 0.207] | +0.017 [-0.015, 0.055] | +0.062 [-0.124, 0.244] | -0.088 [-0.189, 0.016] |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 12 | 0.428 | 0.583 |
| 2 | 12 | 0.689 | 0.833 |
| 3 | 12 | 0.781 | 0.583 |
| 4 | 12 | 0.855 | 0.833 |
| 5 | 12 | 0.914 | 0.833 |
| 6 | 12 | 0.950 | 1.000 |
| 7 | 12 | 0.973 | 1.000 |
| 8 | 12 | 0.986 | 0.917 |
| 9 | 12 | 0.997 | 1.000 |
| 10 | 12 | 0.999 | 1.000 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '100% of rows have features', 'biology': '99% of rows have features'}
- layer_failures: {'biology': {'boltz2@6ecdf7bf1a0c: cached failure: boltz produced no affinity_pair_a83f38f1222': 1}}
- target: {'name': 'DRD2', 'identifier': 'P14416', 'key': 'protein:P14416#da2ca23163', 'sequence_length': 443, 'n_pocket_residues': 4, 'tags': ['cns']}
- label_source: {'chembl_db_version': 'ChEMBL_37', 'target_chembl_id': 'CHEMBL217', 'active_pchembl': '6.0', 'inactive_pchembl': '6.0', 'n_grey_zone': '0'}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: off. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = total (identity link: no baseline odds).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.02 | 0.06 | 0.000 | gaussian(center 518, width 1.2e+03) |
| chemistry.clogp | 0.02 | 0.06 | 0.000 | gaussian(center 4.85, width 21.4) |
| chemistry.tpsa | 0.02 | 0.05 | 0.000 | gaussian(center 70.4, width 366) |
| chemistry.hbd | 0.02 | 0.06 | 0.000 | gaussian(center 1.43, width 18.6) |
| chemistry.hba | 0.02 | 0.06 | 0.000 | gaussian(center 5.48, width 29.8) |
| chemistry.rotatable_bonds | 0.02 | 0.05 | 0.000 | gaussian(center 8.57, width 29.8) |
| chemistry.rings | 0.02 | 0.06 | 0.000 | gaussian(center 4.88, width 14.9) |
| chemistry.aromatic_rings | 0.02 | 0.06 | 0.000 | gaussian(center 2.96, width 14.9) |
| chemistry.fsp3 | 0.02 | 0.06 | 0.000 | gaussian(center 0.458, width 2.39) |
| chemistry.stereocenters | 0.02 | 0.06 | 0.000 | gaussian(center 1.22, width 29.8) |
| chemistry.lipinski_violations | 0.02 | 0.06 | 0.000 | sigmoid(midpoint -3.53, slope +0.781) |
| chemistry.qed | 0.02 | 0.06 | 0.000 | sigmoid(midpoint 1.5, slope -3.29) |
| chemistry.cns_mpo4 | 0.02 | 0.06 | 0.000 | sigmoid(midpoint 4.51, slope -1.34) |
| chemistry.n_alerts_brenk | 0.02 | 0.06 | 0.000 | sigmoid(midpoint -3.66, slope +0.781) |
| chemistry.n_alerts_nih | 0.02 | 0.06 | 0.000 | sigmoid(midpoint -1.42, slope +2.46) |
| chemistry.metabolite_max_sim | 0.02 | 0.06 | 0.000 | sigmoid(midpoint 0.482, slope -14.1) |
| chemistry.metabolite_top5_mean_sim | 0.02 | 0.06 | 0.000 | sigmoid(midpoint 0.442, slope -15.1) |
| physics.rdkit_strain_n_conformers | 0.45 | 0.01 | 0.001 | gaussian(center 29.2, width 14.9) |
| physics.rdkit_strain_median_kcal | 0.45 | 0.83 | 0.195 | sigmoid(midpoint 3.54, slope +1.64) |
| physics.rdkit_strain_max_kcal | 0.45 | 0.02 | 0.000 | sigmoid(midpoint -32, slope +0.113) |
| physics.rdkit_strain_rgyr_angstrom | 0.45 | 0.02 | 0.000 | gaussian(center 6.36, width 17) |
| physics.rdkit_strain_npr1 | 0.45 | 0.02 | 0.000 | gaussian(center 0.158, width 1.11) |
| physics.rdkit_strain_npr2 | 0.45 | 0.02 | 0.000 | gaussian(center 0.931, width 0.84) |
| physics.rdkit_strain_pbf_angstrom | 0.45 | 0.02 | 0.000 | gaussian(center 1.13, width 3.33) |
| physics.mace_strain_median_kcal | 0.45 | 0.02 | 0.000 | sigmoid(midpoint -16.5, slope +0.228) |
| physics.mace_strain_max_kcal | 0.45 | 0.02 | 0.000 | sigmoid(midpoint -30.9, slope +0.12) |
| physics.mace_mmff_gap_kcal | 0.45 | 0.02 | 0.000 | sigmoid(midpoint -5.22, slope +1.02) |
| biology.boltz2_affinity_pred_value | 0.53 | 0.11 | 0.243 | sigmoid(midpoint -0.913, slope -11.6) |
| biology.boltz2_affinity_probability_binary | 0.53 | 0.74 | 0.238 | sigmoid(midpoint 0.33, slope +43.8) |
| biology.boltz2_confidence_score | 0.53 | 0.04 | 0.000 | sigmoid(midpoint 0.882, slope -52.8) |
| biology.boltz2_iptm | 0.53 | 0.04 | 0.000 | sigmoid(midpoint 1.2, slope -26.1) |
| biology.boltz2_ligand_iptm | 0.53 | 0.04 | 0.000 | sigmoid(midpoint 1.2, slope -26.1) |
| biology.boltz2_complex_iplddt | 0.53 | 0.04 | 0.000 | sigmoid(midpoint 1.1, slope -18.7) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
