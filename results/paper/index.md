# Publication artifacts

Built by `scripts/build_paper_artifacts.py` from the tracked `results/`; nothing here is re-run or invented, and a missing input skips its table or figure (listed below). The one computation is the seeded bootstrap behind `boltz2_intervals`, over the tracked per-molecule `boltz2_features.csv`.

## Sources

- clintox-tox: `results/step4_v3_benchmark/clintox-tox/benchmark.json`
- clintox-approved: `results/step4_v3_benchmark/clintox-approved/benchmark.json`
- approved-withdrawn: `results/step4_v3_benchmark/approved-withdrawn/benchmark.json`
- neuro-drd2: `results/step5_planner/neuro-drd2/benchmark.json`
- neuro-5ht2a: `results/step5_planner/neuro-5ht2a/benchmark.json`
- approved-withdrawn (ECFP4 baselines): `results/fingerprint_baselines/approved-withdrawn/benchmark.json`
- clintox-approved (ECFP4 baselines): `results/fingerprint_baselines/clintox-approved/benchmark.json`
- clintox-tox (ECFP4 baselines): `results/fingerprint_baselines/clintox-tox/benchmark.json`
- neuro-5ht2a (ECFP4 baselines): `results/fingerprint_baselines/neuro-5ht2a/benchmark.json`
- neuro-drd2 (ECFP4 baselines): `results/fingerprint_baselines/neuro-drd2/benchmark.json`

## Caveats that go with the figures

- Replay over precomputed scores of a formula fitted on the pool's own labels (in-sample): it shows how fast the planner recovers the Pareto front for a given amount of expensive evaluation, not that the scores predict activity.
- ECFP4 baselines (Morgan radius 2, 2048 bits): fitted on the SMILES only, on the same molecules and 5 scaffold folds as the Step 4 / Step 5 run, and paired with the tracked formula's out-of-fold predictions (read back, not refitted) over the same bootstrap resamples. The neuro pool is the 1000-molecule Step 5 sample.
- `tanimoto-nn` scores a molecule by its highest ECFP4 Tanimoto similarity to the training-fold molecules of the compatible class (label 1; the majority class on the ClinTox and approved-vs-withdrawn tasks, where it is weak by construction); the AUCs use the raw similarity and its Brier, log loss and ECE use a Platt calibration fitted on the training fold.
- Scaffold-grouped folds keep each Murcko scaffold on one side of a split but not close analogues with another scaffold, which can favour similarity-based methods.
- Step 5 pools: one target per task, so the ESM-2 Biology objective is the same for every molecule and carries no ranking information; Boltz-2 (Step 6) is what varies per molecule.
- neuro-drd2: constant objective(s) biology.
- neuro-5ht2a: constant objective(s) biology.
- Step 6 subsets: the top of the cheap Pareto ranking plus random controls, so a BIASED sample, with Boltz-2 run on that subset only. Benchmark numbers on it are not estimates for the pool and are left out of the master table.
- Boltz-2 `affinity_pred_value` is lower-is-better, so its PLAIN ROC-AUC against the binder label is below 0.5 when it works; `results/step6_boltz2/summary.md` reports the directional ROC-AUC (1 minus the plain one for that feature) next to it, with the class counts: the controls hold only a handful of non-binders, so those values are imprecise.
- `boltz2_intervals` puts stratified-bootstrap intervals on those values: they resample molecules, not scaffolds, and the controls hold 4-8 non-binders, so they are rough guides. Boltz-2's affinity head was trained on public affinity data that include ChEMBL and BindingDB (unpublished filtered record list; Passaro et al., 2025), so overlap of these ChEMBL-derived molecules with its training data cannot be ruled out and the signal is not evidence of zero-shot generalization.
- The 3-D Pareto figures start each axis at the 5th percentile of the candidates (every front member is always inside the box); the caption on each figure counts the dominated candidates left outside it.

## Files

- `ablation_groups.md`
- `ablation_groups.tex`
- `ablation_versions.md`
- `ablation_versions.tex`
- `boltz2_intervals.md`
- `boltz2_intervals.tex`
- `boltz2_signal.md`
- `boltz2_signal.tex`
- `fig_pareto2d_step5_planner_neuro-5ht2a.pdf`
- `fig_pareto2d_step5_planner_neuro-5ht2a.svg`
- `fig_pareto2d_step5_planner_neuro-drd2.pdf`
- `fig_pareto2d_step5_planner_neuro-drd2.svg`
- `fig_pareto2d_step6_boltz2_neuro-5ht2a.pdf`
- `fig_pareto2d_step6_boltz2_neuro-5ht2a.svg`
- `fig_pareto2d_step6_boltz2_neuro-drd2.pdf`
- `fig_pareto2d_step6_boltz2_neuro-drd2.svg`
- `fig_pareto3d_step6_boltz2_neuro-5ht2a.pdf`
- `fig_pareto3d_step6_boltz2_neuro-5ht2a.png`
- `fig_pareto3d_step6_boltz2_neuro-5ht2a.svg`
- `fig_pareto3d_step6_boltz2_neuro-drd2.pdf`
- `fig_pareto3d_step6_boltz2_neuro-drd2.png`
- `fig_pareto3d_step6_boltz2_neuro-drd2.svg`
- `fig_planner_efficiency_step5_planner.pdf`
- `fig_planner_efficiency_step5_planner.svg`
- `fig_planner_efficiency_step6_boltz2.pdf`
- `fig_planner_efficiency_step6_boltz2.svg`
- `master_benchmark.csv`
- `master_benchmark.md`
- `master_benchmark.tex`
- `paired_baselines.md`
- `paired_baselines.tex`
- `tasks.md`
- `tasks.tex`
- `top_candidates_step5_planner_neuro-5ht2a.csv`
- `top_candidates_step5_planner_neuro-5ht2a.md`
- `top_candidates_step5_planner_neuro-drd2.csv`
- `top_candidates_step5_planner_neuro-drd2.md`
- `top_candidates_step6_boltz2_neuro-5ht2a.csv`
- `top_candidates_step6_boltz2_neuro-5ht2a.md`
- `top_candidates_step6_boltz2_neuro-drd2.csv`
- `top_candidates_step6_boltz2_neuro-drd2.md`

## Skipped

- pareto/step5_planner/neuro-5ht2a/3d: needs three varying objectives, found 2 (chemistry, physics)
- pareto/step5_planner/neuro-drd2/3d: needs three varying objectives, found 2 (chemistry, physics)
