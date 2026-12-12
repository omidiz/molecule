### Boltz-2 features against the binder label on the Step 6 subsets, with bootstrap intervals

| Task | Boltz-2 feature or comparison | Better when | ROC-AUC, all subset [95% CI] | All subset (binders / non-binders) | ROC-AUC, controls [95% CI] | Controls (binders / non-binders) |
|---|---|---|---|---|---|---|
| DRD2 binders | affinity_pred_value | lower | 0.855 [0.771, 0.928] | 102 / 17 | 0.875 [0.733, 0.983] | 22 / 8 |
|  | affinity_probability_binary | higher | 0.706 [0.574, 0.829] | 102 / 17 | 0.858 [0.688, 0.989] | 22 / 8 |
|  | confidence_score | higher | 0.475 [0.325, 0.627] | 102 / 17 | 0.528 [0.284, 0.773] | 22 / 8 |
|  | iptm | higher | 0.459 [0.313, 0.597] | 102 / 17 | 0.591 [0.364, 0.807] | 22 / 8 |
|  | ligand_iptm | higher | 0.459 [0.313, 0.597] | 102 / 17 | 0.591 [0.364, 0.807] | 22 / 8 |
|  | complex_iplddt | higher | 0.401 [0.262, 0.544] | 102 / 17 | 0.494 [0.256, 0.733] | 22 / 8 |
|  | affinity_pred_value minus iptm (paired) |  | +0.396 [+0.231, +0.559] * | 102 / 17 | +0.284 [-0.006, +0.568] | 22 / 8 |
| 5-HT2A binders | affinity_pred_value | lower | 0.885 [0.806, 0.946] | 102 / 18 | 0.875 [0.692, 1.000] | 26 / 4 |
|  | affinity_probability_binary | higher | 0.794 [0.676, 0.892] | 102 / 18 | 0.683 [0.471, 0.875] | 26 / 4 |
|  | confidence_score | higher | 0.560 [0.411, 0.714] | 102 / 18 | 0.654 [0.423, 0.865] | 26 / 4 |
|  | iptm | higher | 0.581 [0.425, 0.739] | 102 / 18 | 0.760 [0.510, 0.962] | 26 / 4 |
|  | ligand_iptm | higher | 0.581 [0.425, 0.739] | 102 / 18 | 0.760 [0.510, 0.962] | 26 / 4 |
|  | complex_iplddt | higher | 0.556 [0.400, 0.708] | 102 / 18 | 0.490 [0.269, 0.702] | 26 / 4 |
|  | affinity_pred_value minus iptm (paired) |  | +0.304 [+0.130, +0.468] * | 102 / 18 | +0.115 [-0.173, +0.404] | 26 / 4 |

- Directional ROC-AUC as in the signal table (affinity_pred_value is lower-is-better and is negated, so above 0.5 is signal), with a 95% percentile interval from a stratified bootstrap: binders and non-binders are resampled separately, 2000 resamples, seed 0. A minus row is the difference of two features on the same resamples (paired); * marks an interval that excludes 0.
- The point estimates are recomputed from the per-molecule boltz2_features.csv and equal the signal table's to its four stored decimals. The only comparison tabulated, the affinity value against ipTM, was fixed before the intervals were computed; no correction for multiple comparisons is applied to the other rows.
- Molecules are resampled one by one, not by scaffold (the Step 4 and 5 intervals resample scaffolds), so analogue series count as independent and these intervals are probably too narrow.
- The controls hold only a handful of non-binders (counts shown): the bootstrap distribution is coarse there and its percentile interval is a rough guide, not a guarantee.
- The all-subset rows are a BIASED sample (the top of the cheap Pareto ranking plus random controls); the controls are the unbiased rows. Boltz-2's affinity head was trained on public affinity data that include ChEMBL and BindingDB, and the filtered training record list is unpublished (Passaro et al., 2025), so overlap of these ChEMBL-derived molecules with its training data cannot be ruled out: a high ROC-AUC here is not evidence of zero-shot generalization.
- iptm and ligand_iptm have identical intervals: their values coincide here.
- Shown at three decimals from the unrounded value, whereas the signal table rounds its stored four-decimal value a second time, so one cell differs in the last digit: 5-HT2A binders, affinity_pred_value, all subset: 0.885 here, 0.884 in the signal table.
