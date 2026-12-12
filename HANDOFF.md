# Handoff

## Current research · MolCompat V2

**[Resume V2 in a new Codex session](research/RESUME.md) · [Copy the start prompt](research/RESUME.md#prompt-for-a-new-codex-session) · [Data feasibility proposal](research/DATA-FEASIBILITY.md)**

Start with the [current stage and open question](research/README.md), then its linked record
and [decision log](research/DECISIONS.md). These are the handoff for V2. A new stage follows
interpretation and an explicit research decision. A returned file alone cannot advance it.
Keep downloads, real data processing, fitting and benchmarks on Kaggle.
See the [notebook workflow](research/KAGGLE.md) and [repository conventions](CLAUDE.md).

## V1 archive · completed experiments and manuscript notes

The following is the historical handoff for v1.0.0. Its completed runs and pending writing
belong to V1. Resume that work if requested. The V1 models are available for comparison.

Every computational experiment is finished and tracked in Git: Step 4 v3, Step 5, Step 6 Boltz-2
(DRD2 and 5-HT2A) and the CPU-only fingerprint baselines (Kaggle run
`results/kaggle_runs/20261211T094211Z_baselines.json`, commit `d4ffad1`). All `results/paper/`
tables and figures (42 files, listed in `results/paper/index.md`) are built from them. **No
further Kaggle or GPU run is planned.** Nothing has to be attached, downloaded or recomputed;
`git pull` has everything. The only open work is writing (below).

- Verification at the last code change: `ruff check .` and `ruff format --check .` clean,
  `python -m pytest` green (the session report quotes the count). Tests are offline, on fixtures
  and fakes; the real Boltz-2 / GPU path and the real fingerprint run ran on Kaggle only.
- Version 1.0.0 means "planned scope complete", not "validated": the formula's shapes and every
  fitted number are working values, and the benchmark labels are proxies (see `CLAUDE.md`).

## V1 manuscript task

Draft a clean, journal-agnostic LaTeX manuscript under `manuscript/` (nothing exists there yet;
shortlist *JCIM*, *Journal of Cheminformatics* or *JCAMD*; keep the template swap trivial). Pull
tables and figures from `../results/paper/*.tex` / `*.pdf` directly (`\input` / `\includegraphics`,
no copies) and numbers from the tracked files; invent nothing. Strict scientific honesty:
- the formula is the interpretable score, NOT the best ranker: logreg / gbm and, now, a plain ECFP4
  logistic regression beat it on point estimates everywhere (see the fingerprint results below);
- no measurable benefit from Physics on the Step 4 labels; constant ESM-2 Biology objective in
  Step 5; replays are in-sample; Step 6 is a biased subset; labels and pChEMBL cut-offs are proxies;
- report every interval, fold spread and "not supported" differences; no multiplicity correction;
- Boltz-2: never "zero-shot" (Passaro et al., 2025 note, "Manuscript notes" below).

## Where the final results are

| What | Where |
|---|---|
| Step 4 benchmark, v3 (anchored identity link) | `results/step4_v3_benchmark/summary.md` (+ one directory per task with `report.md`, `benchmark.json`, `formula.json`); earlier versions in `results/step4_benchmark/` (v1) and `results/step4_v2_benchmark/` |
| Step 5 neuro benchmark + planner replay | `results/step5_planner/summary.md`, `<task>/planner_report.md` |
| Step 6 Boltz-2 subsets (DRD2, 5-HT2A) | `results/step6_boltz2/summary.md`, `<task>/boltz2_signal.csv`, `<task>/pareto_front.csv`, `<task>/planner_report.md`, `environment.json` (run record) |
| Fingerprint baselines (ECFP4 + logreg, nearest-active Tanimoto), paired with the tracked formula | `results/fingerprint_baselines/summary.md`, `<task>/report.md`, `benchmark.json`, `environment.json` |
| Publication tables and figures (md, tex, svg, pdf, png) | `results/paper/index.md` lists every file and the caveats that go with the figures |
| Cached features (compact, append-only) and dataset snapshots | `artifacts/cache/{rdkit_strain,mace,esm2,boltz2}/`, `artifacts/snapshots/` |
| Kaggle run records | `results/kaggle_runs/*.json` |

Rebuild the paper files from the tracked results at any time (offline, seconds):
`python scripts/build_paper_artifacts.py`. If the Step 6 signal tables ever need re-deriving:
`python scripts/run_step6_boltz2_kaggle.py --refresh-reports --out results/step6_boltz2`.

## Fingerprint baselines (CPU-only; run complete)

Two standard cheminformatics baselines, so that a reviewer's first question ("does a plain
structural fingerprint do as well?") has a tracked answer: `ecfp4-logreg` (RDKit Morgan / ECFP4,
radius 2, 2048 binary bits, L2 logistic regression, `C` in {0.01, 0.1, 1, 10} chosen by an inner
3-fold scaffold CV inside the training fold, log loss; a probability method) and `tanimoto-nn` (the
highest ECFP4 Tanimoto similarity to the TRAINING fold's compatible / active molecules; a ranking
score, so the AUCs use the raw similarity and Brier / log loss / ECE use a Platt calibration fitted
on the training fold, as for QED and CNS-MPO4; a molecule is never its own neighbour). Code:
`src/molcompat/benchmark/{fingerprint,baselines}.py`, runner `scripts/run_fingerprint_baselines.py`.

**Same splits, exactly paired.** The runner reads the molecules, scaffolds and labels from the
TRACKED `results/step4_v3_benchmark/<task>/oof_predictions.csv` (clintox-tox, clintox-approved,
approved-withdrawn) and `results/step5_planner/<task>/oof_predictions.csv` (neuro-drd2, neuro-5ht2a;
the 1000-molecule Step 5 sample), with the tracked seed 0, 5 folds and 1000 bootstrap resamples. It
does not download a dataset. Before anything is fitted it CHECKS the alignment and stops (exit 1,
nothing written) if it fails: one row per SMILES; row, class and scaffold counts equal
`benchmark.json`; the scaffold 5-fold rebuilt from the file has the tracked fold sizes and no
scaffold in two folds; every tracked method's tracked estimate is reproduced on those folds (the
checks on real files, read-only, matched to <= 5e-5 for the formula). The tracked `formula`
(reference) and `logreg` out-of-fold predictions are read back as written, NOT refitted, into the
same `run_cv`, so `paired_vs_reference` is the exact paired scaffold-cluster bootstrap difference
formula minus method on the tracked resamples; the tracked `logreg` interval against the formula
must be reproduced (that proves the resamples are the tracked ones). Nothing under
`results/step4_v3_benchmark/` or `results/step5_planner/` is written (the runner refuses an `--out`
inside them); the new files are `results/fingerprint_baselines/<task>/{benchmark.json,report.md,
summary.csv,oof_predictions.csv,run.json}`, `summary.md` and `environment.json`.

**The exact Kaggle command (already run; kept for reproduction)** (a CPU notebook is enough; no GPU, no dataset, no feature cache;
expected to take minutes (not measured); Internet on and the `GITHUB_TOKEN` secret attached, as for the other runs). The stage is
deliberately NOT part of `--stage all` (which would regenerate the Step 4 / 5 predictions it reads):

```python
!git clone https://github.com/omidiz/molecule.git && cd molecule && \
    pip install -q -e ".[chem,fit,ml,parquet]"
!cd molecule && python scripts/kaggle_run.py --stage baselines --dry-run   # plan + alignment check, nothing fitted
!cd molecule && python scripts/kaggle_run.py --stage baselines             # all five tasks on every core, rebuild results/paper, push
```

Until this work is merged to `main`, clone its branch (`git clone -b claude/beautiful-lamport-vuiugz ...`;
the push then goes to that branch). The runner alone: `python scripts/run_fingerprint_baselines.py
[--dry-run] [--tasks neuro-drd2 ...] [--methods tanimoto-nn]`; `--smoke` (80 rows, 3 folds, 30
resamples, `results/_smoke/baselines`) is a plumbing check whose numbers are not results.

**Result** (run on Kaggle, 4 CPU workers, 143.6 s; `environment.json` / `run.json`). Alignment passed on
all five tasks before pairing: rebuilt fold sizes equal the tracked ones, every tracked method's
estimate reproduced (formula to <= 5e-5, the worst other method CNS-MPO4 on clintox-approved to
1.4e-3, limit 5e-3), and the tracked `logreg` interval reproduced to <= 2e-4 (limit 5e-3).
`results/paper/` was rebuilt by the stage: master and paired tables carry the ECFP4 rows, nothing
was skipped except the two 3-D Step 5 figures (only two varying objectives, as before).

ROC-AUC [95% scaffold-bootstrap CI] and the paired difference formula minus method (* excludes 0):

| task | formula | ecfp4-logreg | formula - ecfp4-logreg | tanimoto-nn | formula - tanimoto-nn |
|---|---|---|---|---|---|
| clintox-tox | 0.604 | 0.683 [0.604, 0.741] | -0.079 [-0.147, +0.004] | 0.614 [0.554, 0.691] | -0.011 [-0.114, +0.074] |
| clintox-approved | 0.659 | 0.711 [0.601, 0.789] | -0.052 [-0.147, +0.033] | 0.653 [0.570, 0.746] | +0.006 [-0.149, +0.140] |
| approved-withdrawn | 0.640 | 0.705 [0.669, 0.740] | -0.065 [-0.097, -0.010] * | 0.520 [0.489, 0.589] | +0.120 [+0.066, +0.159] * |
| neuro-drd2 | 0.612 | 0.710 [0.668, 0.752] | -0.097 [-0.146, -0.048] * | 0.684 [0.644, 0.724] | -0.072 [-0.118, -0.027] * |
| neuro-5ht2a | 0.648 | 0.785 [0.742, 0.824] | -0.137 [-0.193, -0.083] * | 0.763 [0.716, 0.808] | -0.116 [-0.181, -0.052] * |

Read it with these in mind:
- ECFP4 logreg has a higher ROC-AUC than the formula on all five tasks; the paired interval excludes
  0 on approved-withdrawn, DRD2 and 5-HT2A, includes 0 on clintox-approved and (barely, +0.004) on
  clintox-tox. This must be said plainly in the manuscript: the formula's case is interpretability,
  not ranking accuracy. No paired test of ECFP4 logreg against the descriptor `logreg` / `gbm` exists.
- `tanimoto-nn` beats the formula on both neuro tasks. The +0.120 on approved-withdrawn is NOT a
  win for the formula: label 1 is the MAJORITY class on ClinTox and approved-withdrawn, so the
  method measures similarity to the majority (0.520 is near chance). It is a fair test only on the
  neuro tasks.
- Scaffold folds keep each Murcko scaffold on one side of a split but not close analogues with
  another scaffold, which can favour similarity methods. The fingerprint models see only the
  SMILES; the formula sees descriptors. The neuro pools are the 1000-molecule Step 5 samples.
- The scikit-learn `C` `FutureWarning` (removed in 1.14) applies to `ecfp4-logreg` as to `logreg`
  and was left alone.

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
- **Boltz-2 and its training data (literature check by the owner, Passaro et al., 2025; recorded
  here, not re-verified in the Claude session):** the affinity regression head was trained on public
  affinity datasets that include ChEMBL and BindingDB, and the exact filtered training record list is
  unpublished, so per-molecule overlap with our DRD2 / 5-HT2A subsets (ChEMBL-derived) cannot be
  ruled out. **Never call Step 6 "zero-shot"**; say "Boltz-2 run on a ChEMBL-derived subset, whose
  overlap with its training data is unknown". `affinity_pred_value` is designed for intra-series
  potency ranking, whereas `affinity_probability_binary` targets binder-versus-decoy screening; that
  matches the observed ordering on our ChEMBL weak-binder negatives (the binary probability as good
  as the value on DRD2), an interpretation that the controls (4-8 non-binders) cannot test.
- Report fold spread and say when a difference is not supported; Step 6 numbers are never pool
  estimates; the neuro binder cut-offs (pChEMBL) are working defaults.
- The 2-D and planner-efficiency figures were built with matplotlib 3.10.0 on Kaggle, the 3-D
  figures and the Boltz-2 signal table with 3.11.2; a rebuild with another version rewrites the
  former byte-wise without changing what they show.

## Open items (none blocks the manuscript)

- None of the experiments is open. (The earlier "fingerprint baselines run pending" item is done.)
- The Step 6 / `boltz2_intervals` caveat that said training-data overlap "was not checked" now
  states the Passaro et al., 2025 overlap note (paper.py, boltz_intervals.py, regenerated tables).
- The Kaggle rebuild rewrote only the six 3-D Step 6 Pareto figure files (`fig_pareto3d_step6_*`,
  matplotlib version differs from the one that made them); what they show is unchanged.

- Optional, if a tighter Boltz-2 estimate is wanted: more random controls (`--control-fraction`, or
  a larger `--n-molecules`) so that the control ROC-AUC rests on more than 4-8 non-binders; about
  3 min per complex on two T4s, so 60 extra controls per target is about 3 h on Kaggle.
- Optional, not implemented: a wall-clock budget for Step 6 (stop cleanly before the 12 h limit and
  keep what was computed; the cache already makes a re-run resume).
- Never exercised against a real `boltz`: the batch-failure fallback on a real crash, a single-GPU
  Step 6 run, and `--no-warm` (which also turns the seed phase off).
- `save()` in `reporting/figures.py` builds file names with `Path.with_suffix`, so a figure base
  name that contains a dot would lose its tail; the current names have none.
