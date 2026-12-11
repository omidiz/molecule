# Fingerprint baselines: summary

ECFP4 (Morgan radius 2, 2048 bits) baselines on the same molecules, scaffold folds and bootstrap resamples as the tracked Step 4 v3 / Step 5 runs. `formula` and `logreg` below are the tracked out-of-fold predictions, read back unchanged. A paired difference is `formula` minus the method: positive ROC-AUC means the formula ranks better; * marks a 95% scaffold-cluster bootstrap interval that excludes 0.

## approved-withdrawn

2175 molecules, 270 incompatible, 5 folds, seed 0, 1000 resamples.

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | formula minus method: ROC-AUC |
|---|---|---|---|---|
| ecfp4-logreg | 0.705 [0.669, 0.740] | 0.939 [0.924, 0.954] | 0.266 [0.215, 0.325] | -0.065 [-0.097, -0.010] * |
| formula | 0.640 [0.608, 0.687] | 0.928 [0.911, 0.947] | 0.191 [0.157, 0.241] | reference |
| logreg | 0.666 [0.628, 0.708] | 0.930 [0.914, 0.947] | 0.193 [0.163, 0.235] | -0.025 [-0.050, +0.009] |
| tanimoto-nn | 0.520 [0.489, 0.589] | 0.893 [0.869, 0.923] | 0.137 [0.115, 0.170] | +0.120 [+0.066, +0.159] * |

## clintox-approved

1398 molecules, 39 incompatible, 5 folds, seed 0, 1000 resamples.

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | formula minus method: ROC-AUC |
|---|---|---|---|---|
| ecfp4-logreg | 0.711 [0.601, 0.789] | 0.984 [0.969, 0.992] | 0.113 [0.072, 0.200] | -0.052 [-0.147, +0.033] |
| formula | 0.659 [0.542, 0.753] | 0.980 [0.966, 0.989] | 0.081 [0.061, 0.170] | reference |
| logreg | 0.749 [0.653, 0.829] | 0.987 [0.977, 0.994] | 0.111 [0.080, 0.210] | -0.089 [-0.173, -0.010] * |
| tanimoto-nn | 0.653 [0.570, 0.746] | 0.980 [0.969, 0.989] | 0.061 [0.046, 0.158] | +0.006 [-0.149, +0.140] |

## clintox-tox

1398 molecules, 103 incompatible, 5 folds, seed 0, 1000 resamples.

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | formula minus method: ROC-AUC |
|---|---|---|---|---|
| ecfp4-logreg | 0.683 [0.604, 0.741] | 0.958 [0.926, 0.971] | 0.232 [0.176, 0.328] | -0.079 [-0.147, +0.004] |
| formula | 0.604 [0.530, 0.676] | 0.942 [0.913, 0.960] | 0.142 [0.118, 0.216] | reference |
| logreg | 0.689 [0.617, 0.752] | 0.956 [0.926, 0.971] | 0.232 [0.184, 0.344] | -0.086 [-0.134, -0.028] * |
| tanimoto-nn | 0.614 [0.554, 0.691] | 0.944 [0.926, 0.961] | 0.119 [0.099, 0.223] | -0.011 [-0.114, +0.074] |

## neuro-5ht2a

1000 molecules, 167 incompatible, 5 folds, seed 0, 1000 resamples.

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | formula minus method: ROC-AUC |
|---|---|---|---|---|
| ecfp4-logreg | 0.785 [0.742, 0.824] | 0.948 [0.930, 0.963] | 0.447 [0.389, 0.533] | -0.137 [-0.193, -0.083] * |
| formula | 0.648 [0.597, 0.698] | 0.900 [0.869, 0.925] | 0.316 [0.271, 0.392] | reference |
| logreg | 0.626 [0.573, 0.676] | 0.882 [0.854, 0.911] | 0.264 [0.230, 0.343] | +0.022 [-0.029, +0.074] |
| tanimoto-nn | 0.763 [0.716, 0.808] | 0.932 [0.909, 0.952] | 0.430 [0.374, 0.534] | -0.116 [-0.181, -0.052] * |

## neuro-drd2

1000 molecules, 218 incompatible, 5 folds, seed 0, 1000 resamples.

| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | formula minus method: ROC-AUC |
|---|---|---|---|---|
| ecfp4-logreg | 0.710 [0.668, 0.752] | 0.899 [0.875, 0.921] | 0.413 [0.367, 0.495] | -0.097 [-0.146, -0.048] * |
| formula | 0.612 [0.567, 0.658] | 0.824 [0.795, 0.864] | 0.325 [0.288, 0.394] | reference |
| logreg | 0.655 [0.612, 0.698] | 0.860 [0.829, 0.891] | 0.358 [0.315, 0.432] | -0.043 [-0.080, -0.007] * |
| tanimoto-nn | 0.684 [0.644, 0.724] | 0.881 [0.855, 0.908] | 0.387 [0.339, 0.461] | -0.072 [-0.118, -0.027] * |
