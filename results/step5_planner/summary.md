# Step 5: neuroscience benchmark and tiered planner

Benchmark: cross-validated estimates (ranking metrics: mean over scaffold folds), with 95% scaffold-cluster bootstrap intervals. Planner: a REPLAY against precomputed scores (see each task's `planner_report.md` for what it can and cannot claim).

## neuro-drd2

1000 molecules (218 non-binders), 5 folds, seed 0. Target: DRD2.

| method | ROC-AUC | PR-AUC (compatible) | Brier |
|---|---|---|---|
| cns_mpo4 | 0.392 [0.346, 0.438] | 0.728 [0.694, 0.767] | 0.167 [0.151, 0.182] |
| formula | 0.612 [0.567, 0.658] | 0.824 [0.795, 0.864] | 0.168 [0.152, 0.184] |
| gbm | 0.655 [0.614, 0.698] | 0.873 [0.846, 0.899] | 0.164 [0.149, 0.179] |
| logreg | 0.655 [0.612, 0.698] | 0.860 [0.829, 0.891] | 0.163 [0.148, 0.178] |
| prevalence | 0.500 [0.500, 0.500] | 0.782 [0.754, 0.809] | 0.171 [0.155, 0.186] |
| qed | 0.412 [0.366, 0.460] | 0.748 [0.714, 0.789] | 0.168 [0.153, 0.184] |

Planner replay (973 candidates, true front 15): Pareto recall at 20% of the pool evaluated (mean over seeds).

| method | recall | hypervolume ratio |
|---|---|---|
| baseline:cheap_only | 0.80 | 0.643 |
| baseline:random | 0.21 | 0.768 |
| planner:hvi | 0.60 | 0.999 |
| planner:pareto | 0.60 | 0.999 |
| planner:random | 0.31 | 0.998 |
| planner:uncertainty | 0.44 | 0.999 |

Constant objective(s): biology (no ranking information).

## neuro-5ht2a

1000 molecules (167 non-binders), 5 folds, seed 0. Target: HTR2A.

| method | ROC-AUC | PR-AUC (compatible) | Brier |
|---|---|---|---|
| cns_mpo4 | 0.477 [0.423, 0.536] | 0.815 [0.782, 0.856] | 0.140 [0.122, 0.159] |
| formula | 0.648 [0.597, 0.698] | 0.900 [0.869, 0.925] | 0.134 [0.116, 0.153] |
| gbm | 0.663 [0.612, 0.713] | 0.900 [0.871, 0.924] | 0.132 [0.116, 0.150] |
| logreg | 0.626 [0.573, 0.676] | 0.882 [0.854, 0.911] | 0.137 [0.119, 0.154] |
| prevalence | 0.500 [0.500, 0.500] | 0.833 [0.803, 0.859] | 0.139 [0.121, 0.158] |
| qed | 0.546 [0.493, 0.603] | 0.839 [0.808, 0.876] | 0.139 [0.121, 0.157] |

Planner replay (978 candidates, true front 17): Pareto recall at 20% of the pool evaluated (mean over seeds).

| method | recall | hypervolume ratio |
|---|---|---|
| baseline:cheap_only | 0.71 | 0.999 |
| baseline:random | 0.23 | 0.917 |
| planner:hvi | 0.71 | 0.999 |
| planner:pareto | 0.71 | 0.999 |
| planner:random | 0.27 | 0.949 |
| planner:uncertainty | 0.18 | 0.879 |

Constant objective(s): biology (no ranking information).
