### Feature-group and link ablations


- No ablation variant has been run yet: add formula-no-physics and formula-no-metabolites (and formula-baseline) to the Step 4 --methods.
- Each variant is the formula with one thing changed, fitted on the same folds as the full formula, so the differences are paired (variant minus full formula, 95% scaffold-cluster bootstrap interval). * marks an interval that excludes 0.
- A negative ROC-AUC difference means the full formula ranks better, i.e. what was removed helped; for log loss a positive difference means the same.
