# Handoff

Where the project stands and what to do next. Read this first in a fresh session; update it when a
milestone lands (the rules and layout stay in `CLAUDE.md`). The numbers below are read from the
tracked `results/`; `README.md` ("Results so far") has the same numbers with their intervals.

## State

- Branch `claude/tender-carson-63mitn`. Kaggle result commits: `885df15` (cache + snapshots
  migrated into `artifacts/`), `032fa47` (Step 4 v3 + ablations + paper files), `c8c2817` (Step 6
  DRD2) and `56dc431` (Step 6 5-HT2A; 240 Boltz-2 complexes in `artifacts/cache/boltz2/`). The code
  commit on top of them is the publication polish below.
- Steps 1-6 are all run on real data. Everything in `src/` and `scripts/` is tested offline on
  fixtures and fakes (a fake `boltz`, a fake `uv`, temporary directories for `/kaggle/input`); the
  real Boltz-2 / GPU path ran on Kaggle only. The suite is `python -m pytest` (the session report
  quotes the exact count), `ruff check .` and `ruff format --check .` are clean.

## Done

| Milestone | Where |
|---|---|
| Steps 1-3: feature backends (`rdkit_strain`, `mace`, `esm2`, `boltz2`) + offline cache, unified formula + scaffold-CV benchmark | `backends/`, `formula/`, `benchmark/` |
| Step 4: ClinTox / approved-vs-withdrawn benchmark, v1, v2 and **v3** (anchored identity link) | `results/step4_benchmark`, `results/step4_v2_benchmark`, `results/step4_v3_benchmark` |
| Step 5: DRD2 / 5-HT2A neuro tasks, Pareto optimization, tiered planner | `results/step5_planner` |
| GitOps: tracked compact cache `artifacts/` + 8 dataset snapshots (no Kaggle attachments needed) | `molcompat.artifacts`, `scripts/kaggle_run.py` |
| Step 6: Boltz-2 on a 120-molecule subset per target, two T4s (seed phase, then one worker per GPU), one shared MSA file per target, one target per Kaggle commit, merged `summary.md` / `environment.json` | `scripts/run_step6_boltz2_kaggle.py`, `results/step6_boltz2` |
| Publication polish: SMILES in code spans in `top_candidates_*.md`; directional ROC-AUC + class counts in the Step 6 signal (`boltz2_signal.csv`, `summary.md`, new paper table `boltz2_signal.md`); 3-D Pareto plots cropped to the 5th percentile with the number of cropped dominated candidates on the figure; figure font pinned to DejaVu Sans (a machine's matplotlibrc could change it); `--refresh-reports` | `reporting/`, `run_step6_boltz2_kaggle.py` |
| Test isolation fix: the tracked `artifacts/` cache is hidden from module-scoped fixtures too (session-scoped fixture in `tests/conftest.py`) | `tests/conftest.py`, `tests/test_artifacts.py` |

## What the results say (and do not)

**Step 4 v3 ROC-AUC** (clintox-tox / clintox-approved / approved-withdrawn): formula 0.604 / 0.659 /
0.640; v2 0.556 / 0.611 / 0.600; v1 0.621 / 0.663 / 0.651 (separate runs, not paired).
- Clearly better than QED / CNS-MPO4 only on approved-withdrawn (both baselines rank below chance
  there, 0.39); on ClinTox the paired intervals include 0.
- **Not** better than the learned baselines: logreg and gbm win on point estimates everywhere, and
  the paired difference excludes 0 for logreg on both ClinTox tasks and for gbm on clintox-tox and
  approved-withdrawn. The formula is the interpretable score.
- Ablations: removing Physics changes ROC-AUC by +0.025 / +0.031 / +0.004 (all intervals include 0);
  removing the metabolite features by +0.018 / +0.002 / +0.009 (only the last excludes 0). So no
  measurable benefit from Physics on these linear toxicity / approval labels; the signal there is
  the Chemistry descriptors. No chemistry-only / physics-only variant exists.

**Step 5** (pools of 1000): formula ROC-AUC 0.612 (DRD2) / 0.648 (5-HT2A), logreg 0.655 / 0.626, gbm
0.655 / 0.663, QED 0.412 / 0.546. The Biology objective is constant (one target, ESM-2), so the
fronts are two-objective. Replay at 20%: 5-HT2A `planner:hvi` = `planner:pareto` = cheap-only = 0.71
recall (random sampling 0.23); DRD2 0.60 against 0.80 for cheap-only, but hypervolume ratio 0.999
against 0.643.

**Step 6** (biased subsets; replays are in-sample):
- Boltz-2 `affinity_pred_value` is lower-is-better, so its plain ROC-AUC (0.145 / 0.116) is a
  directional **0.855 / 0.884** on all subset rows and **0.875 / 0.875** on the random controls. It
  has the highest point estimate in every column, above ipTM and ipLDDT on the full subset. The
  controls hold only 22 / 8 (DRD2) and 26 / 4 (5-HT2A) binders / non-binders, so 0.875 is
  imprecise (a one-off stratified bootstrap during the polish session gave roughly 0.74-0.98 and
  0.69-1.00; not tracked): on DRD2 the binary affinity probability (0.858) is as good, on 5-HT2A
  ipTM (0.760) is not distinguishable from it.
- DRD2 front: 7 members, 7 binders, but 86% of the subset are binders (about a third of random
  7-picks would also be all binders); 5-HT2A front: 19 members, 15 binders (79%, subset 85%). Not
  evidence of enrichment. Among front members the Boltz-2 Biology objective varies (DRD2 0.608-1.000,
  5-HT2A 0.376-0.998) and Physics hardly does (0.997-1.000, 0.968-0.982), so the data do not show
  Physics driving the trade-offs.
- Planner replay at 60% of the subset: DRD2 (front 7) `hvi` / `pareto` 0.90 ± 0.07, cheap-only 1.00;
  5-HT2A (front 19) `hvi` 0.75 ± 0.02, cheap-only 0.74, `pareto` 0.67 ± 0.14, random sampling
  0.57 ± 0.11. `hvi` ties cheap-only on 5-HT2A (0.01 = a fifth of one front member) and cheap-only
  is ahead at 20% / 40%; it is also favoured by construction (the subset is the top of the cheap
  ranking). Supported: planner and cheap-only recover the front far faster than random sampling.
  Not supported: that the planner beats cheap-only.

## Run record (Step 6, two Tesla T4s, owner-run on Kaggle)

- Per target: seed phase 9-10 min, then the two GPU workers about 6.0-6.2 h; the whole task 6.2 h
  (DRD2) and 6.4 h (5-HT2A). That is about 3.0 min per complex of wall clock, against the earlier
  one-GPU smoke test's 6.8 min per molecule, i.e. consistent with both GPUs working. The per-GPU
  shard directories were not inspected from here.
- Earlier estimate (6.8 h per target) was close; both targets together (about 12.6 h) do not fit
  one 12 h commit, hence one target per run.
- 240 rows cached, 239 with features; one DRD2 pair is a cached failure (n = 119 in the DRD2 stats).
- A shared MSA file was written for each target (`environment.json`, `tasks.<task>.boltz_msa`:
  7.6 MB and 6.1 MB). The "MSA reuse OK" log line is not in the tracked results.

## Next steps

- Writing: `results/paper/` (tables as md + tex, figures as svg / pdf / png) is the source of
  truth for the paper; `results/paper/index.md` lists the caveats that go with each figure.
- If a tighter Boltz-2 estimate is wanted: more random controls (`--control-fraction`, or a larger
  `--n-molecules`) so that the control ROC-AUC rests on more than 4-8 non-binders; at about 3 min
  per complex on two T4s, 60 extra controls per target is about 3 h.
- Optional, not implemented: a wall-clock budget for Step 6 (stop cleanly before the 12 h limit and
  keep what was computed; the cache already makes a re-run resume).
- A rebuild of `results/paper/` in a different matplotlib version rewrites the 2-D and
  planner-efficiency figures byte-wise without changing what they show (they were last built with
  matplotlib 3.10.0 on Kaggle, the polished 3-D ones and the new table here with 3.11.2).

## Open items

- Never exercised against a real `boltz`: the batch-failure fallback on a real crash, a single-GPU
  Step 6 run, and `--no-warm` (which also turns the seed phase off).
- `save()` in `reporting/figures.py` builds file names with `Path.with_suffix`, so a figure base
  name that contains a dot would lose its tail; the current names have none.
