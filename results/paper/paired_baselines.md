### The formula against the baselines: paired differences

| Task | Baseline | Δ ROC-AUC | Δ PR-AUC (compatible) | Δ PR-AUC (incompatible) | Δ Log loss |
|---|---|---|---|---|---|
| ClinTox (toxicity) | QED | +0.045 [-0.033, +0.110] | +0.007 [-0.014, +0.020] | +0.046 [+0.017, +0.097] * | -0.003 [-0.010, +0.004] |
|  | CNS MPO4 | +0.051 [-0.007, +0.112] | +0.010 [-0.006, +0.026] | +0.037 [+0.004, +0.090] * | -0.004 [-0.010, +0.002] |
|  | Logistic regression | -0.086 [-0.134, -0.028] * | -0.014 [-0.027, +0.001] | -0.090 [-0.163, -0.027] * | +0.009 [-0.005, +0.022] |
|  | Gradient boosting | -0.056 [-0.111, -0.002] * | -0.011 [-0.024, -0.001] * | -0.091 [-0.168, -0.031] * | +0.009 [+0.001, +0.019] * |
| ClinTox (FDA approval) | QED | +0.091 [-0.056, +0.197] | +0.001 [-0.009, +0.011] | +0.026 [-0.000, +0.095] | -0.003 [-0.010, +0.003] |
|  | CNS MPO4 | +0.078 [-0.066, +0.186] | +0.001 [-0.009, +0.012] | +0.020 [-0.024, +0.095] | -0.003 [-0.009, +0.004] |
|  | Logistic regression | -0.090 [-0.173, -0.010] * | -0.007 [-0.015, +0.001] | -0.030 [-0.095, +0.032] | +0.004 [-0.005, +0.011] |
|  | Gradient boosting | -0.026 [-0.110, +0.041] | -0.004 [-0.010, +0.002] | -0.033 [-0.096, +0.033] | +0.003 [-0.003, +0.009] |
| Approved vs withdrawn | QED | +0.248 [+0.187, +0.360] * | +0.085 [+0.059, +0.103] * | +0.092 [+0.066, +0.130] * | -0.003 [-0.011, +0.005] |
|  | CNS MPO4 | +0.253 [+0.200, +0.349] * | +0.082 [+0.058, +0.101] * | +0.093 [+0.068, +0.132] * | -0.003 [-0.010, +0.005] |
|  | Logistic regression | -0.025 [-0.050, +0.009] | -0.002 [-0.009, +0.008] | -0.002 [-0.032, +0.029] | +0.004 [-0.004, +0.011] |
|  | Gradient boosting | -0.050 [-0.076, -0.010] * | -0.007 [-0.015, +0.003] | -0.037 [-0.111, -0.007] * | +0.009 [+0.001, +0.017] * |
| DRD2 binders | QED | +0.200 [+0.119, +0.281] * | +0.077 [+0.035, +0.121] * | +0.130 [+0.072, +0.189] * | -0.000 [-0.011, +0.011] |
|  | CNS MPO4 | +0.220 [+0.141, +0.300] * | +0.097 [+0.057, +0.140] * | +0.135 [+0.078, +0.190] * | +0.003 [-0.010, +0.015] |
|  | Logistic regression | -0.043 [-0.080, -0.007] * | -0.035 [-0.058, -0.009] * | -0.032 [-0.073, +0.005] | +0.015 [+0.006, +0.025] * |
|  | Gradient boosting | -0.043 [-0.081, -0.009] * | -0.048 [-0.071, -0.020] * | +0.001 [-0.049, +0.044] | +0.013 [+0.002, +0.026] * |
| 5-HT2A binders | QED | +0.102 [+0.026, +0.168] * | +0.061 [+0.026, +0.083] * | +0.082 [+0.012, +0.146] * | -0.021 [-0.040, -0.002] * |
|  | CNS MPO4 | +0.171 [+0.090, +0.246] * | +0.084 [+0.046, +0.111] * | +0.101 [+0.035, +0.168] * | -0.023 [-0.043, -0.005] * |
|  | Logistic regression | +0.022 [-0.029, +0.074] | +0.017 [-0.008, +0.039] | +0.052 [-0.010, +0.103] | -0.012 [-0.030, +0.004] |
|  | Gradient boosting | -0.016 [-0.062, +0.037] | -0.001 [-0.023, +0.020] | -0.014 [-0.072, +0.038] | +0.003 [-0.012, +0.020] |

- Each cell is the formula minus the baseline, from the same scaffold-cluster bootstrap resamples (95% interval, paired). * marks an interval that excludes 0.
- Read the sign by metric: for the three AUCs a positive value means the formula ranks better, for log loss a negative value does. QED and CNS MPO4 are fixed scores; logistic regression and gradient boosting are fitted on the same feature table as the formula.
- The intervals resample scaffolds of the out-of-fold predictions (the models are not refitted per resample), so they reflect test-set sampling only, from one 5-fold partition per task. No correction for multiple comparisons is applied across tasks, baselines and metrics: a lone * is suggestive, not confirmed.
- The labels are proxies (see the master table), so a difference is a difference in ranking those labels, not in compatibility.
