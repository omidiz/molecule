# Benchmark: neuro-5ht2a

ChEMBL human HTR2A (5-hydroxytryptamine receptor 2A) binding: pChEMBL at or above the cut-off (1) vs below it (0)

1000 molecules in 622 Murcko scaffold groups; 833 compatible (label 1), 167 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.833; PR-AUC (incompatible) 0.167.

**Caveat:** the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated threshold; with a single target the ESM-2 target/pocket features are the same for every molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary).

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.833 [0.803, 0.859] | 0.167 [0.141, 0.197] | 0.139 [0.121, 0.158] | 0.451 [0.408, 0.496] | 0.016 [0.021, 0.054] |
| qed | 0.546 [0.493, 0.603] | 0.839 [0.808, 0.876] | 0.234 [0.201, 0.306] | 0.139 [0.121, 0.157] | 0.452 [0.408, 0.497] | 0.038 [0.031, 0.071] |
| cns_mpo4 | 0.477 [0.423, 0.536] | 0.815 [0.782, 0.856] | 0.215 [0.178, 0.285] | 0.140 [0.122, 0.159] | 0.454 [0.411, 0.501] | 0.050 [0.039, 0.080] |
| formula | 0.648 [0.597, 0.698] | 0.900 [0.869, 0.925] | 0.316 [0.271, 0.392] | 0.134 [0.116, 0.153] | 0.431 [0.385, 0.479] | 0.033 [0.027, 0.066] |
| logreg | 0.626 [0.573, 0.676] | 0.882 [0.854, 0.911] | 0.264 [0.230, 0.343] | 0.137 [0.119, 0.154] | 0.444 [0.398, 0.489] | 0.040 [0.028, 0.067] |
| gbm | 0.663 [0.612, 0.713] | 0.900 [0.871, 0.924] | 0.330 [0.280, 0.413] | 0.132 [0.116, 0.150] | 0.428 [0.386, 0.475] | 0.028 [0.023, 0.060] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.833 ± 0.009 | 0.167 ± 0.009 | 0.139 ± 0.006 | 0.451 ± 0.014 | 0.084 ± 0.018 |
| qed | 0.546 ± 0.088 | 0.839 ± 0.041 | 0.234 ± 0.060 | 0.139 ± 0.006 | 0.452 ± 0.016 | 0.072 ± 0.014 |
| cns_mpo4 | 0.477 ± 0.091 | 0.815 ± 0.044 | 0.215 ± 0.052 | 0.140 ± 0.006 | 0.454 ± 0.016 | 0.073 ± 0.020 |
| formula | 0.648 ± 0.074 | 0.900 ± 0.025 | 0.316 ± 0.053 | 0.134 ± 0.001 | 0.431 ± 0.006 | 0.077 ± 0.006 |
| logreg | 0.626 ± 0.052 | 0.882 ± 0.028 | 0.264 ± 0.055 | 0.137 ± 0.004 | 0.444 ± 0.018 | 0.056 ± 0.023 |
| gbm | 0.663 ± 0.065 | 0.900 ± 0.022 | 0.330 ± 0.074 | 0.132 ± 0.008 | 0.428 ± 0.022 | 0.059 ± 0.020 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.148 [0.097, 0.198] * | +0.067 [0.045, 0.089] * | +0.149 [0.112, 0.223] * | -0.020 [-0.040, -0.002] * |
| qed | +0.102 [0.026, 0.168] * | +0.061 [0.026, 0.083] * | +0.082 [0.012, 0.146] * | -0.021 [-0.040, -0.002] * |
| cns_mpo4 | +0.171 [0.090, 0.246] * | +0.084 [0.046, 0.111] * | +0.101 [0.035, 0.168] * | -0.023 [-0.043, -0.005] * |
| logreg | +0.022 [-0.029, 0.074] | +0.017 [-0.008, 0.039] | +0.052 [-0.010, 0.103] | -0.012 [-0.030, 0.004] |
| gbm | -0.016 [-0.062, 0.037] | -0.001 [-0.023, 0.020] | -0.014 [-0.072, 0.038] | +0.003 [-0.012, 0.020] |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 100 | 0.591 | 0.670 |
| 2 | 100 | 0.770 | 0.730 |
| 3 | 100 | 0.811 | 0.800 |
| 4 | 100 | 0.831 | 0.840 |
| 5 | 100 | 0.850 | 0.810 |
| 6 | 100 | 0.871 | 0.920 |
| 7 | 100 | 0.888 | 0.890 |
| 8 | 100 | 0.902 | 0.840 |
| 9 | 100 | 0.918 | 0.880 |
| 10 | 100 | 0.947 | 0.950 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '99% of rows have features', 'biology': '100% of rows have features'}
- layer_failures: {'physics': {'rdkit_strain@c591d05eab5f: cached failure: 10 unspecified stereo elements (> 6):': 1, 'rdkit_strain@c591d05eab5f: cached failure: 8 unspecified stereo elements (> 6): ': 2, 'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 2, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 1}}
- target: {'name': 'HTR2A', 'identifier': 'P28223', 'key': 'protein:P28223#ab97d5f8b2', 'sequence_length': 471, 'n_pocket_residues': 2, 'tags': ['cns']}
- label_source: {'chembl_db_version': 'ChEMBL_37', 'target_chembl_id': 'CHEMBL224', 'active_pchembl': '6.0', 'inactive_pchembl': '6.0', 'n_grey_zone': '0'}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.492 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = r*total / (1 + r*total) with baseline odds r = 33.5 (a molecule whose total is 1 has probability 0.971).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.92 | 0.02 | 0.000 | gaussian(center 411, width 1.68e+03) |
| chemistry.clogp | 0.92 | 0.25 | 0.425 | gaussian(center 4.89, width 0.988) |
| chemistry.tpsa | 0.92 | 0.02 | 0.000 | gaussian(center 50.6, width 433) |
| chemistry.hbd | 0.92 | 0.21 | 0.240 | gaussian(center 0.938, width 0.643) |
| chemistry.hba | 0.92 | 0.02 | 0.000 | gaussian(center 3.97, width 29.8) |
| chemistry.rotatable_bonds | 0.92 | 0.02 | 0.000 | gaussian(center 5.9, width 44.7) |
| chemistry.formal_charge | 0.92 | 0.02 | 0.001 | gaussian(center 0.000669, width 0.635) |
| chemistry.rings | 0.92 | 0.02 | 0.000 | gaussian(center 4.01, width 29.8) |
| chemistry.aromatic_rings | 0.92 | 0.02 | 0.000 | gaussian(center 1.96, width 14.9) |
| chemistry.fsp3 | 0.92 | 0.10 | 0.380 | gaussian(center 1.05, width 0.15) |
| chemistry.stereocenters | 0.92 | 0.13 | 0.344 | gaussian(center 2.16, width 0.812) |
| chemistry.lipinski_violations | 0.92 | 0.02 | 0.000 | sigmoid(midpoint 0.00253, slope -0.0289) |
| chemistry.qed | 0.92 | 0.02 | 0.001 | sigmoid(midpoint 0.65, slope +0.415) |
| chemistry.cns_mpo4 | 0.92 | 0.02 | 0.000 | sigmoid(midpoint 2.76, slope +0.0273) |
| chemistry.n_alerts_pains | 0.92 | 0.02 | 0.000 | sigmoid(midpoint 0.00178, slope -0.154) |
| chemistry.n_alerts_brenk | 0.92 | 0.02 | 0.001 | sigmoid(midpoint -0.0113, slope -0.141) |
| chemistry.n_alerts_nih | 0.92 | 0.02 | 0.001 | sigmoid(midpoint 0.00105, slope -0.399) |
| chemistry.metabolite_max_sim | 0.92 | 0.02 | 0.001 | sigmoid(midpoint 0.216, slope +2) |
| chemistry.metabolite_top5_mean_sim | 0.92 | 0.02 | 0.001 | sigmoid(midpoint 0.197, slope +2.82) |
| physics.rdkit_strain_n_conformers | 0.04 | 0.10 | 0.000 | gaussian(center 27.4, width 223) |
| physics.rdkit_strain_median_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 6.68, slope -0.00388) |
| physics.rdkit_strain_max_kcal | 0.04 | 0.10 | 0.001 | sigmoid(midpoint 12, slope -0.00938) |
| physics.rdkit_strain_rgyr_angstrom | 0.04 | 0.10 | 0.000 | gaussian(center 5.19, width 28.1) |
| physics.rdkit_strain_npr1 | 0.04 | 0.10 | 0.000 | gaussian(center 0.15, width 2.84) |
| physics.rdkit_strain_npr2 | 0.04 | 0.10 | 0.000 | gaussian(center 0.926, width 2.08) |
| physics.rdkit_strain_pbf_angstrom | 0.04 | 0.10 | 0.000 | gaussian(center 0.925, width 3.8) |
| physics.mace_strain_median_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 5.87, slope -0.00376) |
| physics.mace_strain_max_kcal | 0.04 | 0.10 | 0.001 | sigmoid(midpoint 9.95, slope -0.0094) |
| physics.mace_mmff_gap_kcal | 0.04 | 0.10 | 0.000 | sigmoid(midpoint 0.00413, slope -0.0397) |
| biology.esm2_entropy_mean | 0.04 | 0.50 | 0.000 | sigmoid(midpoint 0.911, slope +3.86e+12) |
| biology.esm2_pocket_entropy_mean | 0.04 | 0.50 | 0.000 | sigmoid(midpoint 0.00473, slope +9.88e+14) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
