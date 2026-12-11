# Benchmark: neuro-5ht2a

ChEMBL human HTR2A (5-hydroxytryptamine receptor 2A) binding: pChEMBL at or above the cut-off (1) vs below it (0)

120 molecules in 86 Murcko scaffold groups; 102 compatible (label 1), 18 incompatible (label 0). 3-fold nested scaffold cross-validation, seed 0; 500 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.850; PR-AUC (incompatible) 0.150.

**Caveat:** the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated threshold; with a single target the ESM-2 target/pocket features are the same for every molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary).

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.850 [0.787, 0.904] | 0.150 [0.096, 0.213] | 0.127 [0.089, 0.171] | 0.423 [0.326, 0.530] | 0.057 [0.049, 0.119] |
| qed | 0.580 [0.447, 0.704] | 0.880 [0.833, 0.943] | 0.424 [0.243, 0.599] | 0.130 [0.090, 0.175] | 0.458 [0.347, 0.607] | 0.105 [0.084, 0.180] |
| cns_mpo4 | 0.435 [0.317, 0.563] | 0.856 [0.799, 0.916] | 0.205 [0.115, 0.381] | 0.140 [0.097, 0.188] | 0.471 [0.358, 0.599] | 0.159 [0.116, 0.215] |
| formula | 0.858 [0.756, 0.941] | 0.970 [0.933, 0.992] | 0.567 [0.445, 0.797] | 0.099 [0.066, 0.140] | 0.313 [0.214, 0.435] | 0.056 [0.039, 0.133] |
| logreg | 0.693 [0.561, 0.817] | 0.931 [0.874, 0.973] | 0.335 [0.221, 0.554] | 0.125 [0.084, 0.174] | 0.438 [0.286, 0.636] | 0.109 [0.053, 0.162] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.850 ± 0.000 | 0.150 ± 0.000 | 0.128 ± 0.000 | 0.423 ± 0.000 | 0.150 ± 0.030 |
| qed | 0.580 ± 0.291 | 0.880 ± 0.092 | 0.424 ± 0.277 | 0.130 ± 0.017 | 0.458 ± 0.105 | 0.178 ± 0.014 |
| cns_mpo4 | 0.435 ± 0.223 | 0.856 ± 0.084 | 0.205 ± 0.118 | 0.140 ± 0.010 | 0.471 ± 0.040 | 0.212 ± 0.005 |
| formula | 0.858 ± 0.074 | 0.970 ± 0.019 | 0.567 ± 0.103 | 0.099 ± 0.015 | 0.313 ± 0.061 | 0.097 ± 0.023 |
| logreg | 0.693 ± 0.122 | 0.931 ± 0.027 | 0.335 ± 0.172 | 0.125 ± 0.017 | 0.438 ± 0.050 | 0.110 ± 0.032 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.358 [0.256, 0.441] * | +0.120 [0.075, 0.174] * | +0.417 [0.303, 0.660] * | -0.110 [-0.177, -0.039] * |
| qed | +0.278 [0.087, 0.447] * | +0.090 [0.029, 0.137] * | +0.143 [-0.045, 0.389] | -0.145 [-0.255, -0.056] * |
| cns_mpo4 | +0.423 [0.250, 0.571] * | +0.114 [0.054, 0.165] * | +0.362 [0.174, 0.577] * | -0.158 [-0.246, -0.078] * |
| logreg | +0.165 [0.043, 0.306] * | +0.038 [0.003, 0.086] * | +0.232 [0.084, 0.413] * | -0.125 [-0.273, -0.010] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 12 | 0.413 | 0.500 |
| 2 | 12 | 0.642 | 0.583 |
| 3 | 12 | 0.799 | 0.667 |
| 4 | 12 | 0.850 | 0.917 |
| 5 | 12 | 0.911 | 1.000 |
| 6 | 12 | 0.953 | 0.917 |
| 7 | 12 | 0.973 | 0.917 |
| 8 | 12 | 0.984 | 1.000 |
| 9 | 12 | 0.989 | 1.000 |
| 10 | 12 | 0.993 | 1.000 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '100% of rows have features', 'biology': '100% of rows have features'}
- target: {'name': 'HTR2A', 'identifier': 'P28223', 'key': 'protein:P28223#ab97d5f8b2', 'sequence_length': 471, 'n_pocket_residues': 2, 'tags': ['cns']}
- label_source: {'chembl_db_version': 'ChEMBL_37', 'target_chembl_id': 'CHEMBL224', 'active_pchembl': '6.0', 'inactive_pchembl': '6.0', 'n_grey_zone': '0'}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: off. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = total (identity link: no baseline odds).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.08 | 0.06 | 0.000 | gaussian(center 390, width 2.14e+03) |
| chemistry.clogp | 0.08 | 0.06 | 0.000 | gaussian(center 4.21, width 16.1) |
| chemistry.tpsa | 0.08 | 0.06 | 0.000 | gaussian(center 44.4, width 415) |
| chemistry.hbd | 0.08 | 0.06 | 0.000 | gaussian(center 1, width 10.3) |
| chemistry.hba | 0.08 | 0.06 | 0.000 | gaussian(center 3.12, width 33.5) |
| chemistry.rotatable_bonds | 0.08 | 0.06 | 0.000 | gaussian(center 5.02, width 63.3) |
| chemistry.rings | 0.08 | 0.06 | 0.000 | gaussian(center 4, width 14.9) |
| chemistry.aromatic_rings | 0.08 | 0.06 | 0.000 | gaussian(center 1.96, width 14.9) |
| chemistry.fsp3 | 0.08 | 0.06 | 0.000 | gaussian(center 0.507, width 4.33) |
| chemistry.stereocenters | 0.08 | 0.06 | 0.000 | gaussian(center 1.14, width 29.8) |
| chemistry.lipinski_violations | 0.08 | 0.05 | 0.000 | sigmoid(midpoint 2, slope -1.29) |
| chemistry.qed | 0.08 | 0.06 | 0.000 | sigmoid(midpoint 0.0181, slope +3.24) |
| chemistry.cns_mpo4 | 0.08 | 0.06 | 0.000 | sigmoid(midpoint -0.239, slope +0.805) |
| chemistry.n_alerts_brenk | 0.08 | 0.05 | 0.000 | sigmoid(midpoint 2.63, slope -0.902) |
| chemistry.n_alerts_nih | 0.08 | 0.06 | 0.001 | sigmoid(midpoint 0.986, slope -2.36) |
| chemistry.metabolite_max_sim | 0.08 | 0.06 | 0.001 | sigmoid(midpoint 0.378, slope -14.4) |
| chemistry.metabolite_top5_mean_sim | 0.08 | 0.05 | 0.001 | sigmoid(midpoint 0.339, slope -16.3) |
| physics.rdkit_strain_n_conformers | 0.07 | 0.11 | 0.000 | gaussian(center 22.6, width 372) |
| physics.rdkit_strain_median_kcal | 0.07 | 0.10 | 0.000 | sigmoid(midpoint 32.9, slope -0.103) |
| physics.rdkit_strain_max_kcal | 0.07 | 0.08 | 0.002 | sigmoid(midpoint 60.9, slope -0.0503) |
| physics.rdkit_strain_rgyr_angstrom | 0.07 | 0.11 | 0.000 | gaussian(center 4.98, width 35.4) |
| physics.rdkit_strain_npr1 | 0.07 | 0.11 | 0.000 | gaussian(center 0.171, width 3.71) |
| physics.rdkit_strain_npr2 | 0.07 | 0.11 | 0.000 | gaussian(center 0.908, width 2.68) |
| physics.rdkit_strain_pbf_angstrom | 0.07 | 0.11 | 0.000 | gaussian(center 0.883, width 3.81) |
| physics.mace_strain_median_kcal | 0.07 | 0.10 | 0.000 | sigmoid(midpoint 29.9, slope -0.114) |
| physics.mace_strain_max_kcal | 0.07 | 0.09 | 0.001 | sigmoid(midpoint 58, slope -0.0557) |
| physics.mace_mmff_gap_kcal | 0.07 | 0.08 | 0.001 | sigmoid(midpoint 2.01, slope -1.49) |
| biology.boltz2_affinity_pred_value | 0.84 | 0.25 | 0.262 | sigmoid(midpoint -0.744, slope -4.32) |
| biology.boltz2_affinity_probability_binary | 0.84 | 0.15 | 0.069 | sigmoid(midpoint 0.405, slope +9.02) |
| biology.boltz2_confidence_score | 0.84 | 0.22 | 0.030 | sigmoid(midpoint 0.754, slope +114) |
| biology.boltz2_iptm | 0.84 | 0.12 | 0.002 | sigmoid(midpoint 0.856, slope +51.7) |
| biology.boltz2_ligand_iptm | 0.84 | 0.12 | 0.002 | sigmoid(midpoint 0.856, slope +51.7) |
| biology.boltz2_complex_iplddt | 0.84 | 0.13 | 0.001 | sigmoid(midpoint 0.421, slope +14.7) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
