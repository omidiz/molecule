### Feature-group and link ablations

| Task | Variant | ROC-AUC | Δ ROC-AUC | Δ PR-AUC (incompatible) | Δ Log loss |
|---|---|---|---|---|---|
| ClinTox (toxicity) | Formula without Physics | 0.629 [0.545, 0.698] | +0.025 [-0.018, +0.056] | +0.014 [-0.006, +0.035] | -0.002 [-0.006, +0.002] |
|  | Formula without metabolites | 0.622 [0.552, 0.688] | +0.018 [-0.005, +0.034] | -0.000 [-0.010, +0.012] | -0.001 [-0.003, +0.001] |
|  | Formula, baseline link | 0.618 [0.534, 0.688] | +0.014 [-0.044, +0.058] | +0.017 [-0.019, +0.067] | +0.002 [-0.007, +0.010] |
| ClinTox (FDA approval) | Formula without Physics | 0.690 [0.587, 0.768] | +0.031 [-0.009, +0.083] | +0.005 [-0.016, +0.018] | -0.002 [-0.005, +0.000] |
|  | Formula without metabolites | 0.661 [0.542, 0.758] | +0.002 [-0.020, +0.026] | +0.001 [-0.007, +0.008] | +0.000 [-0.000, +0.001] |
|  | Formula, baseline link | 0.691 [0.586, 0.765] | +0.031 [-0.057, +0.123] | +0.007 [-0.050, +0.045] | -0.001 [-0.008, +0.006] |
| Approved vs withdrawn | Formula without Physics | 0.645 [0.610, 0.693] | +0.004 [-0.008, +0.012] | +0.003 [-0.005, +0.010] | -0.001 [-0.003, +0.001] |
|  | Formula without metabolites | 0.649 [0.618, 0.695] | +0.009 [+0.000, +0.017] * | +0.006 [-0.003, +0.017] | +0.000 [-0.001, +0.002] |
|  | Formula, baseline link | 0.642 [0.608, 0.687] | +0.002 [-0.023, +0.027] | +0.002 [-0.021, +0.019] | +0.003 [-0.002, +0.008] |

- Each variant is the formula with one thing changed, fitted on the same folds as the full formula, so the differences are paired (variant minus full formula, 95% scaffold-cluster bootstrap interval). * marks an interval that excludes 0.
- A negative ROC-AUC difference means the full formula ranks better, i.e. what was removed helped; for log loss a positive difference means the same.
