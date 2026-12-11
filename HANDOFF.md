# Handoff

Read this first in a fresh session (then `CLAUDE.md` for the rules and layout). Update it when a
milestone lands.

## State: engineering and Kaggle GPU runs are complete (v1.0.0, on `main`)

All planned work, Steps 1-6, has been implemented, run on real data and tracked in Git. **No
further Kaggle or GPU run is needed.** The next phase is manuscript drafting and presentation, from
the tracked results below. `git pull` on `main` and everything is there; nothing else has to be
attached, downloaded or recomputed.

- Verification at the last code change: `ruff check .` and `ruff format --check .` clean,
  `python -m pytest` green (the session report quotes the count). Tests are offline, on fixtures
  and fakes; the real Boltz-2 / GPU path ran on Kaggle only.
- Version 1.0.0 means "planned scope complete", not "validated": the formula's shapes and every
  fitted number are working values, and the benchmark labels are proxies (see `CLAUDE.md`).

## Where the final results are

| What | Where |
|---|---|
| Step 4 benchmark, v3 (anchored identity link) | `results/step4_v3_benchmark/summary.md` (+ one directory per task with `report.md`, `benchmark.json`, `formula.json`); earlier versions in `results/step4_benchmark/` (v1) and `results/step4_v2_benchmark/` |
| Step 5 neuro benchmark + planner replay | `results/step5_planner/summary.md`, `<task>/planner_report.md` |
| Step 6 Boltz-2 subsets (DRD2, 5-HT2A) | `results/step6_boltz2/summary.md`, `<task>/boltz2_signal.csv`, `<task>/pareto_front.csv`, `<task>/planner_report.md`, `environment.json` (run record) |
| Publication tables and figures (md, tex, svg, pdf, png) | `results/paper/index.md` lists every file and the caveats that go with the figures |
| Cached features (compact, append-only) and dataset snapshots | `artifacts/cache/{rdkit_strain,mace,esm2,boltz2}/`, `artifacts/snapshots/` |
| Kaggle run records | `results/kaggle_runs/*.json` |

Rebuild the paper files from the tracked results at any time (offline, seconds):
`python scripts/build_paper_artifacts.py`. If the Step 6 signal tables ever need re-deriving:
`python scripts/run_step6_boltz2_kaggle.py --refresh-reports --out results/step6_boltz2`.

## What the results say (and do not), for the manuscript

`README.md` ("Results so far") has the same numbers with their intervals.

**Step 4 v3 ROC-AUC** (clintox-tox / clintox-approved / approved-withdrawn): formula 0.604 / 0.659 /
0.640; v2 0.556 / 0.611 / 0.600; v1 0.621 / 0.663 / 0.651 (separate runs, not paired).
- Clearly better than QED / CNS-MPO4 only on approved-withdrawn (both baselines rank below chance
  there, 0.39); on ClinTox the paired intervals include 0.
- **Not** better than the learned baselines: logreg and gbm win on point estimates everywhere, and
  the paired difference excludes 0 for logreg on both ClinTox tasks and for gbm on clintox-tox and
  approved-withdrawn. The formula is the interpretable score, not the best ranker.
- Ablations: removing Physics changes ROC-AUC by +0.025 / +0.031 / +0.004 (all intervals include 0);
  removing the metabolite features by +0.018 / +0.002 / +0.009 (only the last excludes 0). So no
  measurable benefit from Physics on these linear toxicity / approval labels; the signal there is
  the Chemistry descriptors. No chemistry-only / physics-only variant exists.

**Step 5** (pools of 1000): formula ROC-AUC 0.612 (DRD2) / 0.648 (5-HT2A), logreg 0.655 / 0.626, gbm
0.655 / 0.663, QED 0.412 / 0.546. The Biology objective is constant (one target, ESM-2), so the
fronts have two varying objectives. Replay at 20%: 5-HT2A `planner:hvi` = `planner:pareto` =
cheap-only = 0.71 recall (random sampling 0.23); DRD2 0.60 against 0.80 for cheap-only, but
hypervolume ratio 0.999 against 0.643.

**Step 6** (biased subsets of 120 per target; the replays are in-sample):
- Boltz-2 `affinity_pred_value` is lower-is-better, so its plain ROC-AUC (0.145 / 0.116) is a
  directional **0.855 / 0.884** on all subset rows and **0.875 / 0.875** on the random controls. It
  has the highest point estimate in every column, and is clearly above ipTM and ipLDDT on the full
  subset. The controls hold only 22 / 8 (DRD2) and 26 / 4 (5-HT2A) binders / non-binders, so 0.875
  is imprecise (a one-off stratified bootstrap, not tracked, gave roughly 0.74-0.98 and
  0.69-1.00): on DRD2 the binary affinity probability (0.858) is as good, on 5-HT2A ipTM (0.760) is
  not distinguishable from it.
- DRD2 front: 7 members, 7 binders, but 86% of the subset are binders (about a third of random
  7-picks would also be all binders); 5-HT2A front: 19 members, 15 binders (79%, subset 85%). Not
  evidence of enrichment. Among front members the Boltz-2 Biology objective varies (DRD2
  0.608-1.000, 5-HT2A 0.376-0.998) and Physics hardly does (0.997-1.000, 0.968-0.982), so the data
  do not show Physics driving the trade-offs.
- Planner replay at 60% of the subset: DRD2 (front 7) `hvi` / `pareto` 0.90 ± 0.07, cheap-only 1.00;
  5-HT2A (front 19) `hvi` 0.75 ± 0.02, cheap-only 0.74, `pareto` 0.67 ± 0.14, random sampling
  0.57 ± 0.11. `hvi` ties cheap-only on 5-HT2A (0.01 = a fifth of one front member) and cheap-only
  is ahead at 20% / 40%; it is also favoured by construction (the subset is the top of the cheap
  ranking). Supported: planner and cheap-only recover the front far faster than random sampling.
  Not supported: that the planner beats cheap-only.

## Run record (Step 6, two Tesla T4s, run by the owner on Kaggle)

- Per target: seed phase 9-10 min, then the two GPU workers about 6.0-6.2 h; the whole task 6.2 h
  (DRD2) and 6.4 h (5-HT2A), about 3.0 min per complex of wall clock (the earlier one-GPU smoke test
  took 6.8 min per molecule), consistent with both GPUs working; the per-GPU shard directories were
  not inspected. Both targets together (about 12.6 h) do not fit one 12 h Kaggle commit, hence one
  target per run (`--targets drd2`, later `--targets 5ht2a`, same `--out`).
- 240 complexes cached, 239 with features; one DRD2 pair is a cached failure (n = 119 in the DRD2
  statistics). A shared MSA file was written for each target (`environment.json`,
  `tasks.<task>.boltz_msa`).

## Manuscript notes

- `results/paper/` is the source of truth for tables and figures; each table's notes and
  `index.md` carry the caveats (in-sample replays, constant Step 5 Biology objective, biased Step 6
  subset, plain vs directional ROC-AUC, 3-D plots cropped at the 5th percentile with the cropped
  count on the figure).
- `paired_baselines.md` (formula minus QED, CNS MPO4, logreg, gbm, paired scaffold-bootstrap
  intervals) and `boltz2_intervals.md` (stratified-bootstrap intervals on the Step 6 signal, molecule
  resampling, so probably too narrow) complete the statistics; neither has a multiplicity correction.
- Step 6 ran `logreg` (not `gbm`) next to the formula, QED and CNS MPO4, and it is fitted on ALL 43
  feature columns of the subset (24 Chemistry, 13 Physics, 6 Boltz-2: `affinity_pred_value`,
  `affinity_probability_binary`, `confidence_score`, `iptm`, `ligand_iptm`, `complex_iplddt`), so
  it sees Boltz-2. Its Step 6 AUC is a mean over 3 folds on a biased subset; the single-feature
  directional AUCs of the signal table are pooled over rows: do not set them side by side as if
  comparable.
- Report fold spread and say when a difference is not supported; Step 6 numbers are never pool
  estimates; the neuro binder cut-offs (pChEMBL) are working defaults.
- The 2-D and planner-efficiency figures were built with matplotlib 3.10.0 on Kaggle, the 3-D
  figures and the Boltz-2 signal table with 3.11.2; a rebuild with another version rewrites the
  former byte-wise without changing what they show.

## Open items (none blocks the manuscript)

- Optional, if a tighter Boltz-2 estimate is wanted: more random controls (`--control-fraction`, or
  a larger `--n-molecules`) so that the control ROC-AUC rests on more than 4-8 non-binders; about
  3 min per complex on two T4s, so 60 extra controls per target is about 3 h on Kaggle.
- Optional, not implemented: a wall-clock budget for Step 6 (stop cleanly before the 12 h limit and
  keep what was computed; the cache already makes a re-run resume).
- Never exercised against a real `boltz`: the batch-failure fallback on a real crash, a single-GPU
  Step 6 run, and `--no-warm` (which also turns the seed phase off).
- `save()` in `reporting/figures.py` builds file names with `Path.with_suffix`, so a figure base
  name that contains a dot would lose its tail; the current names have none.
