# Step 6: Boltz-2 on a bounded subset (true per-molecule Biology)

Each task's subset is the top of the CHEAP Pareto ranking plus random controls (chosen without labels or Boltz-2 scores). It is a BIASED sample: benchmark numbers below are not estimates for the pool, and the formula is fitted on the subset's own labels, so the planner replay is in-sample. Boltz-2 affinity values are raw model output (lower = tighter binding).

## neuro-drd2

Pool 1000 molecules (967 selectable); subset 90 top + 30 controls; cheap objectives chemistry, physics.

| Boltz-2 feature | better when | directional ROC-AUC, all subset | directional ROC-AUC, controls only | plain ROC-AUC, all / controls |
|---|---|---|---|---|
| biology.boltz2_affinity_pred_value | lower | 0.855 (n=119: 102 pos, 17 neg) | 0.875 (n=30: 22 pos, 8 neg) | 0.145 / 0.125 |
| biology.boltz2_affinity_probability_binary | higher | 0.706 (n=119: 102 pos, 17 neg) | 0.858 (n=30: 22 pos, 8 neg) | 0.706 / 0.858 |
| biology.boltz2_confidence_score | higher | 0.475 (n=119: 102 pos, 17 neg) | 0.528 (n=30: 22 pos, 8 neg) | 0.475 / 0.528 |
| biology.boltz2_iptm | higher | 0.459 (n=119: 102 pos, 17 neg) | 0.591 (n=30: 22 pos, 8 neg) | 0.459 / 0.591 |
| biology.boltz2_ligand_iptm | higher | 0.459 (n=119: 102 pos, 17 neg) | 0.591 (n=30: 22 pos, 8 neg) | 0.459 / 0.591 |
| biology.boltz2_complex_iplddt | higher | 0.401 (n=119: 102 pos, 17 neg) | 0.494 (n=30: 22 pos, 8 neg) | 0.401 / 0.494 |

Directional ROC-AUC orients each feature so that its expected direction ranks the compatible class first (label 1, a binder): `affinity_pred_value` is negated (a lower value = a tighter predicted binder), every other feature is used as stored. 0.5 = no signal, 1 = perfect. The plain ROC-AUC is that of the stored value, so for a lower-is-better feature it is 1 minus the directional one: a plain 0.145 on `affinity_pred_value` is a directional 0.855, a strong signal and not a weak one. The controls are random molecules chosen without labels, the unbiased part of the subset; their ROC-AUCs rest on the few negatives counted above and are imprecise.

Planner replay over the subset (120 candidates, true front 7, objectives chemistry, physics, biology): recall at 60% evaluated.

| method | recall | hypervolume ratio |
|---|---|---|
| baseline:cheap_only | 1.00 | 1.000 |
| baseline:random | 0.59 | 1.000 |
| planner:hvi | 0.90 | 1.000 |
| planner:pareto | 0.90 | 1.000 |
| planner:random | 0.33 | 0.999 |

## neuro-5ht2a

Pool 1000 molecules (972 selectable); subset 90 top + 30 controls; cheap objectives chemistry, physics.

| Boltz-2 feature | better when | directional ROC-AUC, all subset | directional ROC-AUC, controls only | plain ROC-AUC, all / controls |
|---|---|---|---|---|
| biology.boltz2_affinity_pred_value | lower | 0.884 (n=120: 102 pos, 18 neg) | 0.875 (n=30: 26 pos, 4 neg) | 0.116 / 0.125 |
| biology.boltz2_affinity_probability_binary | higher | 0.794 (n=120: 102 pos, 18 neg) | 0.683 (n=30: 26 pos, 4 neg) | 0.794 / 0.683 |
| biology.boltz2_confidence_score | higher | 0.560 (n=120: 102 pos, 18 neg) | 0.654 (n=30: 26 pos, 4 neg) | 0.560 / 0.654 |
| biology.boltz2_iptm | higher | 0.581 (n=120: 102 pos, 18 neg) | 0.760 (n=30: 26 pos, 4 neg) | 0.581 / 0.760 |
| biology.boltz2_ligand_iptm | higher | 0.581 (n=120: 102 pos, 18 neg) | 0.760 (n=30: 26 pos, 4 neg) | 0.581 / 0.760 |
| biology.boltz2_complex_iplddt | higher | 0.556 (n=120: 102 pos, 18 neg) | 0.490 (n=30: 26 pos, 4 neg) | 0.556 / 0.490 |

Directional ROC-AUC orients each feature so that its expected direction ranks the compatible class first (label 1, a binder): `affinity_pred_value` is negated (a lower value = a tighter predicted binder), every other feature is used as stored. 0.5 = no signal, 1 = perfect. The plain ROC-AUC is that of the stored value, so for a lower-is-better feature it is 1 minus the directional one: a plain 0.145 on `affinity_pred_value` is a directional 0.855, a strong signal and not a weak one. The controls are random molecules chosen without labels, the unbiased part of the subset; their ROC-AUCs rest on the few negatives counted above and are imprecise.

Planner replay over the subset (120 candidates, true front 19, objectives chemistry, physics, biology): recall at 60% evaluated.

| method | recall | hypervolume ratio |
|---|---|---|
| baseline:cheap_only | 0.74 | 1.000 |
| baseline:random | 0.57 | 0.999 |
| planner:hvi | 0.75 | 1.000 |
| planner:pareto | 0.67 | 1.000 |
| planner:random | 0.65 | 1.000 |
