### Boltz-2 features against the binder label on the Step 6 subsets

| Task | Boltz-2 feature | Better when | Directional ROC-AUC, all subset | Directional ROC-AUC, controls | Controls (binders / non-binders) | Plain ROC-AUC, all / controls |
|---|---|---|---|---|---|---|
| DRD2 binders | affinity_pred_value | lower | 0.855 | 0.875 | 22 / 8 | 0.145 / 0.125 |
| DRD2 binders | affinity_probability_binary | higher | 0.706 | 0.858 | 22 / 8 | 0.706 / 0.858 |
| DRD2 binders | confidence_score | higher | 0.475 | 0.528 | 22 / 8 | 0.475 / 0.528 |
| DRD2 binders | iptm | higher | 0.459 | 0.591 | 22 / 8 | 0.459 / 0.591 |
| DRD2 binders | ligand_iptm | higher | 0.459 | 0.591 | 22 / 8 | 0.459 / 0.591 |
| DRD2 binders | complex_iplddt | higher | 0.401 | 0.494 | 22 / 8 | 0.401 / 0.494 |
| 5-HT2A binders | affinity_pred_value | lower | 0.884 | 0.875 | 26 / 4 | 0.116 / 0.125 |
| 5-HT2A binders | affinity_probability_binary | higher | 0.794 | 0.683 | 26 / 4 | 0.794 / 0.683 |
| 5-HT2A binders | confidence_score | higher | 0.560 | 0.654 | 26 / 4 | 0.560 / 0.654 |
| 5-HT2A binders | iptm | higher | 0.581 | 0.760 | 26 / 4 | 0.581 / 0.760 |
| 5-HT2A binders | ligand_iptm | higher | 0.581 | 0.760 | 26 / 4 | 0.581 / 0.760 |
| 5-HT2A binders | complex_iplddt | higher | 0.556 | 0.490 | 26 / 4 | 0.556 / 0.490 |

- Directional ROC-AUC orients each feature so that its expected direction ranks binders first: affinity_pred_value is lower-is-better and is negated (its plain ROC-AUC is 1 minus the directional one, so a plain value far below 0.5 is a strong signal, not a weak one); the other features are used as stored. 0.5 is no signal.
- The subset is the top of the cheap Pareto ranking plus random controls, a BIASED sample; the controls (random, chosen without labels or Boltz-2 scores) are the unbiased rows. Each target has only a handful of non-binders among its controls (counts shown), so the control ROC-AUCs are imprecise: no significance claim.
- iptm and ligand_iptm carry identical values in these runs.
