# Benchmark: neuro-drd2

ChEMBL human DRD2 (D(2) dopamine receptor) binding: pChEMBL at or above the cut-off (1) vs below it (0)

1000 molecules in 727 Murcko scaffold groups; 782 compatible (label 1), 218 incompatible (label 0). 5-fold nested scaffold cross-validation, seed 0; 1000 scaffold-cluster bootstrap resamples. No scaffold is in two folds, and hyperparameters are chosen only inside each training fold.

Chance levels: ROC-AUC 0.5; PR-AUC (compatible) 0.782; PR-AUC (incompatible) 0.218.

**Caveat:** the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated threshold; with a single target the ESM-2 target/pocket features are the same for every molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary).

## Cross-validated metrics, 95% scaffold-cluster bootstrap interval

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 [0.500, 0.500] | 0.782 [0.754, 0.809] | 0.218 [0.191, 0.246] | 0.171 [0.155, 0.186] | 0.525 [0.490, 0.560] | 0.022 [0.022, 0.055] |
| qed | 0.412 [0.366, 0.460] | 0.748 [0.714, 0.789] | 0.195 [0.176, 0.246] | 0.168 [0.153, 0.184] | 0.517 [0.483, 0.553] | 0.026 [0.027, 0.066] |
| cns_mpo4 | 0.392 [0.346, 0.438] | 0.728 [0.694, 0.767] | 0.190 [0.169, 0.241] | 0.167 [0.151, 0.182] | 0.515 [0.478, 0.550] | 0.039 [0.030, 0.069] |
| formula | 0.612 [0.567, 0.658] | 0.824 [0.795, 0.864] | 0.325 [0.288, 0.394] | 0.168 [0.152, 0.184] | 0.517 [0.481, 0.555] | 0.053 [0.038, 0.081] |
| logreg | 0.655 [0.612, 0.698] | 0.860 [0.829, 0.891] | 0.358 [0.315, 0.432] | 0.163 [0.148, 0.178] | 0.502 [0.466, 0.539] | 0.027 [0.026, 0.064] |
| gbm | 0.655 [0.614, 0.698] | 0.873 [0.846, 0.899] | 0.324 [0.288, 0.398] | 0.164 [0.149, 0.179] | 0.504 [0.469, 0.539] | 0.019 [0.022, 0.059] |

Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking metrics use the raw score.

## Per-fold mean ± standard deviation

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | log loss | ECE |
|---|---|---|---|---|---|---|
| prevalence | 0.500 ± 0.000 | 0.782 ± 0.011 | 0.218 ± 0.011 | 0.171 ± 0.006 | 0.525 ± 0.014 | 0.077 ± 0.037 |
| qed | 0.412 ± 0.042 | 0.748 ± 0.037 | 0.195 ± 0.021 | 0.168 ± 0.006 | 0.518 ± 0.014 | 0.068 ± 0.025 |
| cns_mpo4 | 0.392 ± 0.058 | 0.728 ± 0.046 | 0.190 ± 0.021 | 0.167 ± 0.006 | 0.515 ± 0.015 | 0.094 ± 0.022 |
| formula | 0.612 ± 0.054 | 0.824 ± 0.022 | 0.325 ± 0.068 | 0.168 ± 0.004 | 0.517 ± 0.010 | 0.086 ± 0.022 |
| logreg | 0.655 ± 0.073 | 0.860 ± 0.032 | 0.358 ± 0.068 | 0.163 ± 0.003 | 0.502 ± 0.012 | 0.077 ± 0.019 |
| gbm | 0.655 ± 0.018 | 0.873 ± 0.019 | 0.324 ± 0.034 | 0.164 ± 0.006 | 0.504 ± 0.013 | 0.071 ± 0.030 |

## Paired differences: formula minus the method (95% interval)

A difference is only supported when its interval excludes 0 (marked *). For log loss, negative means the reference is better.

| method | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ log loss |
|---|---|---|---|---|
| prevalence | +0.112 [0.067, 0.158] * | +0.043 [0.020, 0.075] * | +0.107 [0.079, 0.166] * | -0.007 [-0.019, 0.004] |
| qed | +0.200 [0.119, 0.281] * | +0.077 [0.035, 0.121] * | +0.130 [0.072, 0.189] * | -0.000 [-0.011, 0.011] |
| cns_mpo4 | +0.220 [0.141, 0.300] * | +0.097 [0.057, 0.140] * | +0.135 [0.078, 0.190] * | +0.003 [-0.010, 0.015] |
| logreg | -0.043 [-0.080, -0.007] * | -0.035 [-0.058, -0.009] * | -0.032 [-0.073, 0.005] | +0.015 [0.006, 0.025] * |
| gbm | -0.043 [-0.081, -0.009] * | -0.048 [-0.071, -0.020] * | +0.001 [-0.049, 0.044] | +0.013 [0.002, 0.026] * |

## Calibration of formula (pooled out-of-fold)

| bin (equal count, low to high) | n | mean predicted | observed rate |
|---|---|---|---|
| 1 | 100 | 0.628 | 0.680 |
| 2 | 100 | 0.717 | 0.680 |
| 3 | 100 | 0.757 | 0.680 |
| 4 | 100 | 0.780 | 0.730 |
| 5 | 100 | 0.797 | 0.830 |
| 6 | 100 | 0.804 | 0.910 |
| 7 | 100 | 0.812 | 0.810 |
| 8 | 100 | 0.828 | 0.810 |
| 9 | 100 | 0.847 | 0.910 |
| 10 | 100 | 0.871 | 0.780 |

## Reading these numbers

- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks with a few dozen negatives have wide uncertainty, and the per-fold standard deviations above are the real spread between train/test splits.
- These labels are proxies (see the caveat); a good score here is not evidence that a candidate is compatible with a target.
- layers: {'chemistry': '100% of rows have features', 'physics': '99% of rows have features', 'biology': '100% of rows have features'}
- layer_failures: {'physics': {"mace@dea5bc57ebeb: cached failure: MACE-OFF23 does not cover element(s) ['Si']": 1, 'rdkit_strain@c591d05eab5f: cached failure: MMFF94 has no parameters for this mol': 2, 'rdkit_strain@c591d05eab5f: cached failure: 7 unspecified stereo elements (> 6): ': 1, 'rdkit_strain@c591d05eab5f: cached failure: conformer embedding exceeded the 120s': 1, 'mace@dea5bc57ebeb: cached failure: MACE-OFF23 was trained on neutral molecules; ': 1}}
- target: {'name': 'DRD2', 'identifier': 'P14416', 'key': 'protein:P14416#da2ca23163', 'sequence_length': 443, 'n_pocket_residues': 4, 'tags': ['cns']}
- label_source: {'chembl_db_version': 'ChEMBL_37', 'target_chembl_id': 'CHEMBL217', 'active_pchembl': '6.0', 'inactive_pchembl': '6.0', 'n_grey_zone': '0'}
- metabolite_reference: {'source': 'auto', 'n_reference': 2837, 'n_skipped': 0, 'exclude_identical': True}

## Final formula (fitted on all rows; in-sample, not a performance estimate)

Veto gate: soft, penalty 0.017 per vetoing layer. Total = weighted geometric mean of the layers that have features for a molecule, times the gate factor.

Probability of compatible = r*total / (1 + r*total) with baseline odds r = 17.7 (a molecule whose total is 1 has probability 0.947).

| feature | layer weight | weight in layer | effect | desirability |
|---|---|---|---|---|
| chemistry.mw | 0.06 | 0.05 | 0.001 | gaussian(center 428, width 1.52e+03) |
| chemistry.clogp | 0.06 | 0.05 | 0.000 | gaussian(center 4.03, width 23.5) |
| chemistry.tpsa | 0.06 | 0.05 | 0.002 | gaussian(center 54.3, width 419) |
| chemistry.hbd | 0.06 | 0.05 | 0.002 | gaussian(center 1.02, width 14.9) |
| chemistry.hba | 0.06 | 0.05 | 0.000 | gaussian(center 4.01, width 44.7) |
| chemistry.rotatable_bonds | 0.06 | 0.05 | 0.001 | gaussian(center 7.05, width 44.7) |
| chemistry.formal_charge | 0.06 | 0.11 | 0.185 | gaussian(center -0.0257, width 0.0739) |
| chemistry.rings | 0.06 | 0.05 | 0.000 | gaussian(center 4, width 14.9) |
| chemistry.aromatic_rings | 0.06 | 0.05 | 0.000 | gaussian(center 3, width 14.9) |
| chemistry.fsp3 | 0.06 | 0.05 | 0.000 | gaussian(center 0.417, width 2.29) |
| chemistry.stereocenters | 0.06 | 0.05 | 0.000 | gaussian(center 1.01, width 29.8) |
| chemistry.lipinski_violations | 0.06 | 0.05 | 0.001 | sigmoid(midpoint -0.000587, slope +0.00263) |
| chemistry.qed | 0.06 | 0.05 | 0.001 | sigmoid(midpoint 0.589, slope -0.0349) |
| chemistry.cns_mpo4 | 0.06 | 0.05 | 0.001 | sigmoid(midpoint 2.58, slope -0.0309) |
| chemistry.n_alerts_pains | 0.06 | 0.05 | 0.001 | sigmoid(midpoint 0.000334, slope +0.00401) |
| chemistry.n_alerts_brenk | 0.06 | 0.05 | 0.001 | sigmoid(midpoint 0.00705, slope +0.0363) |
| chemistry.n_alerts_nih | 0.06 | 0.05 | 0.001 | sigmoid(midpoint -0.00218, slope -0.2) |
| chemistry.metabolite_max_sim | 0.06 | 0.05 | 0.001 | sigmoid(midpoint 0.217, slope -0.485) |
| chemistry.metabolite_top5_mean_sim | 0.06 | 0.05 | 0.001 | sigmoid(midpoint 0.197, slope -0.874) |
| physics.rdkit_strain_n_conformers | 0.88 | 0.04 | 0.001 | gaussian(center 29.4, width 74.4) |
| physics.rdkit_strain_median_kcal | 0.88 | 0.04 | 0.000 | sigmoid(midpoint 7.26, slope -0.00181) |
| physics.rdkit_strain_max_kcal | 0.88 | 0.13 | 0.219 | sigmoid(midpoint 24.2, slope -0.135) |
| physics.rdkit_strain_rgyr_angstrom | 0.88 | 0.14 | 0.249 | gaussian(center 9.83, width 1.54) |
| physics.rdkit_strain_npr1 | 0.88 | 0.04 | 0.000 | gaussian(center 0.131, width 1.71) |
| physics.rdkit_strain_npr2 | 0.88 | 0.04 | 0.000 | gaussian(center 0.943, width 1.18) |
| physics.rdkit_strain_pbf_angstrom | 0.88 | 0.04 | 0.000 | gaussian(center 0.979, width 3.51) |
| physics.mace_strain_median_kcal | 0.88 | 0.04 | 0.001 | sigmoid(midpoint 6.31, slope +0.0183) |
| physics.mace_strain_max_kcal | 0.88 | 0.33 | 0.273 | sigmoid(midpoint 23.4, slope +0.231) |
| physics.mace_mmff_gap_kcal | 0.88 | 0.17 | 0.086 | sigmoid(midpoint 2.23, slope -1.47) |
| biology.esm2_wt_logprob_mean | 0.05 | 0.33 | 0.007 | sigmoid(midpoint -0.293, slope +2.12e+12) |
| biology.esm2_entropy_mean | 0.05 | 0.33 | 0.007 | sigmoid(midpoint 0.912, slope +7.06e+11) |
| biology.esm2_pocket_wt_logprob_mean | 0.05 | 0.33 | 0.007 | sigmoid(midpoint -0.325, slope +4.24e+12) |

effect = standard deviation of the feature's contribution to log(total) over the training rows; near 0 means the feature does not move the score, whatever its weight.
