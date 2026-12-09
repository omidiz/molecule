### The formula across Step 4 versions

| Task | Formula version | ROC-AUC | PR-AUC (incompatible) | Brier | Log loss | ECE |
|---|---|---|---|---|---|---|
| ClinTox (toxicity) | v1: identity link, one setting | **0.621** [0.552, 0.690] | 0.138 [0.118, 0.210] | **0.069** [0.054, 0.089] | **0.261** [0.216, 0.322] | **0.019** [0.016, 0.039] |
|  | v2: baseline link, log-loss grid | 0.556 [0.493, 0.631] | 0.123 [0.097, 0.203] | **0.069** [0.054, 0.090] | 0.266 [0.221, 0.327] | 0.024 [0.017, 0.046] |
|  | v3: identity link, anchored inner-CV grid, no calibration | 0.604 [0.530, 0.676] | **0.142** [0.118, 0.216] | **0.069** [0.054, 0.089] | **0.261** [0.217, 0.322] | 0.021 [0.019, 0.043] |
| ClinTox (FDA approval) | v1: identity link, one setting | **0.663** [0.547, 0.748] | 0.077 [0.057, 0.155] | **0.027** [0.019, 0.038] | 0.125 [0.093, 0.165] | 0.012 [0.011, 0.024] |
|  | v2: baseline link, log-loss grid | 0.611 [0.513, 0.706] | 0.051 [0.039, 0.093] | **0.027** [0.018, 0.038] | 0.127 [0.094, 0.169] | **0.008** [0.008, 0.023] |
|  | v3: identity link, anchored inner-CV grid, no calibration | 0.659 [0.542, 0.753] | **0.081** [0.061, 0.170] | **0.027** [0.018, 0.038] | **0.124** [0.092, 0.165] | 0.011 [0.011, 0.025] |
| Approved vs withdrawn | v1: identity link, one setting | **0.651** [0.618, 0.698] | **0.198** [0.163, 0.248] | **0.107** [0.091, 0.125] | **0.364** [0.324, 0.410] | 0.033 [0.025, 0.053] |
|  | v2: baseline link, log-loss grid | 0.600 [0.565, 0.663] | 0.178 [0.144, 0.224] | 0.109 [0.093, 0.127] | 0.372 [0.330, 0.421] | **0.029** [0.023, 0.048] |
|  | v3: identity link, anchored inner-CV grid, no calibration | 0.640 [0.608, 0.687] | 0.191 [0.157, 0.241] | **0.107** [0.091, 0.125] | **0.364** [0.323, 0.410] | 0.032 [0.026, 0.050] |

- Each version is a separate run on the same scaffold folds, so these intervals are not paired and a difference between versions is supported only when the intervals are clearly apart.
- v1 to v2 changed the probability link and the hyperparameter selection together and added the metabolite features, so that step does not isolate any one of them; the feature-group ablations below do.
