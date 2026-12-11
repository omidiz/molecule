# Step 6: Boltz-2 on a bounded subset (true per-molecule Biology)

Each task's subset is the top of the CHEAP Pareto ranking plus random controls (chosen without labels or Boltz-2 scores). It is a BIASED sample: benchmark numbers below are not estimates for the pool, and the formula is fitted on the subset's own labels, so the planner replay is in-sample. Boltz-2 affinity values are raw model output (lower = tighter binding).

## neuro-drd2

Pool 1000 molecules (967 selectable); subset 90 top + 30 controls; cheap objectives chemistry, physics.

| Boltz-2 feature | ROC-AUC (all subset) | ROC-AUC (controls only) |
|---|---|---|
| biology.boltz2_affinity_pred_value | 0.145 (n=119) | 0.125 (n=30) |
| biology.boltz2_affinity_probability_binary | 0.706 (n=119) | 0.858 (n=30) |
| biology.boltz2_confidence_score | 0.475 (n=119) | 0.528 (n=30) |
| biology.boltz2_iptm | 0.459 (n=119) | 0.591 (n=30) |
| biology.boltz2_ligand_iptm | 0.459 (n=119) | 0.591 (n=30) |
| biology.boltz2_complex_iplddt | 0.401 (n=119) | 0.494 (n=30) |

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

| Boltz-2 feature | ROC-AUC (all subset) | ROC-AUC (controls only) |
|---|---|---|
| biology.boltz2_affinity_pred_value | 0.116 (n=120) | 0.125 (n=30) |
| biology.boltz2_affinity_probability_binary | 0.794 (n=120) | 0.683 (n=30) |
| biology.boltz2_confidence_score | 0.560 (n=120) | 0.654 (n=30) |
| biology.boltz2_iptm | 0.581 (n=120) | 0.760 (n=30) |
| biology.boltz2_ligand_iptm | 0.581 (n=120) | 0.760 (n=30) |
| biology.boltz2_complex_iplddt | 0.556 (n=120) | 0.490 (n=30) |

Planner replay over the subset (120 candidates, true front 19, objectives chemistry, physics, biology): recall at 60% evaluated.

| method | recall | hypervolume ratio |
|---|---|---|
| baseline:cheap_only | 0.74 | 1.000 |
| baseline:random | 0.57 | 0.999 |
| planner:hvi | 0.75 | 1.000 |
| planner:pareto | 0.67 | 1.000 |
| planner:random | 0.65 | 1.000 |
