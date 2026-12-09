# Handoff

Where the project stands and what to do next. Read this first in a fresh session; update it when a
milestone lands (the rules and layout stay in `CLAUDE.md`).

## State

- Branch `claude/tender-carson-63mitn`. Latest code commit: **`7400f2d`** ("Read attached notebook
  outputs, keep Step 6 off the pool, build Boltz-2 on Python 3.12"); a docs-only handoff commit sits
  on top of it. At `7400f2d`: `python -m pytest` = `1168 passed in 209.61s`, `ruff check .` clean.
- Everything below was verified **offline on fixtures and fakes only** (fake `boltz`, fake `uv`,
  temporary directories standing in for `/kaggle/input`). No real GPU, MACE, Boltz-2, uv install or
  Kaggle mount has been exercised from this repository.

## Done

| Milestone | Where |
|---|---|
| Steps 1-3: feature backends (`rdkit_strain`, `mace`, `esm2`, `boltz2`) + offline cache, unified formula + scaffold-CV benchmark | `backends/`, `formula/`, `benchmark/` |
| Step 4: ClinTox / approved-vs-withdrawn benchmark (v1 and v2 results tracked) | `results/step4_benchmark`, `results/step4_v2_benchmark` |
| Step 5: DRD2 / 5-HT2A neuro tasks, Pareto optimization, tiered planner (results tracked) | `results/step5_planner` |
| Step 6 code: Boltz-2 on a bounded subset, 3-objective replay | `scripts/run_step6_boltz2_kaggle.py` (no real results yet) |
| GitOps: tracked compact cache `artifacts/` + snapshots, one entry point | `molcompat.artifacts`, `scripts/kaggle_run.py` |
| Step 4 formula fix: anchored identity-link inner-CV selection (the "v3" code path) | `benchmark/methods.py`, `formula/` |
| Paper artifacts built from tracked results | `results/paper/`, `scripts/build_paper_artifacts.py` |
| Attached notebook outputs (`/kaggle/input/notebooks/...`) read, and migrated into `artifacts/` (`--stage migrate`) | `runtime.attached_roots`, `artifacts.py` |
| Step 6 never computes MACE for the pool (`--max-molecules`, subset-only physics) | `run_step6_boltz2_kaggle.py` |
| Boltz-2 venv on Kaggle's Python 3.13 via `uv` + Python 3.12; `--no_kernels` on pre-Ampere GPUs (T4); one MSA per target | `backends/biology/boltz_env.py`, `boltz2.py` |

Real results so far (tracked, formula ROC-AUC): v1 0.621 / 0.663 / 0.651 and v2 0.556 / 0.611 / 0.600
for clintox-tox / clintox-approved / approved-withdrawn. v2 regressed; the anchored selection is the
fix and has **not been run on real data yet**. `artifacts/` holds only its README: no cache has been
migrated into Git yet.

## Next step (on Kaggle, then analyse here)

In a Kaggle notebook (Internet on, `GITHUB_TOKEN` in Kaggle Secrets, the Step 4 / Step 5 notebook
outputs still attached), on this branch:

```python
!git clone -b claude/tender-carson-63mitn https://github.com/omidiz/molecule.git
%cd molecule
!python scripts/kaggle_run.py --stage migrate --dry-run      # what attached caches would move into artifacts/
!python scripts/kaggle_run.py --stage migrate                # do it once, push; the attachments can go
# Step 4 v3. --out keeps v1 (results/step4_benchmark) from being overwritten:
!python scripts/kaggle_run.py --stage step4 --step4-args "--out results/step4_v3_benchmark"
# Step 6: look at the plan, a tiny end-to-end check, then the full run
!python scripts/kaggle_run.py --stage step6 --dry-run --step6-args "--max-molecules 1000 --auto-venv"
!python scripts/kaggle_run.py --stage step6 --smoke --step6-args "--auto-venv"
!python scripts/kaggle_run.py --stage step6 --step6-args "--max-molecules 1000 --auto-venv --boltz-msa-server"
```

Each stage exports new cache rows to `artifacts/`, rebuilds `results/paper/` and pushes
`results/` + `artifacts/` (files over 25 MB are skipped). `--smoke` writes to `results/_smoke`
(git-ignored). `--boltz-msa-server` is opt-in because it sends the (public UniProt) target sequences
to the public MSA server; without it Boltz runs single-sequence.

What to check on the first real run (each is an unverified assumption):
1. `step6 --dry-run`: `expensive_plan` should show 0 pending MACE if the Step 5 caches were found.
2. `boltz_env`: the uv route builds a 3.12 venv and installs `boltz[cuda]` (or the `boltz` fallback).
3. Boltz output layout: MSAs under `<results>/msa/<id>_*.csv`. A miss only logs a warning and falls
   back to one server call per pair; look for "no MSA could be collected".
4. T4: `--no_kernels` appears in the `boltz predict` command line only if `boltz predict --help`
   lists it; if Boltz-2 still fails on a T4, try `--boltz-kernels off`, then look at precision.

Then, in a **fresh Claude Code session**: `git pull`, read `results/kaggle_runs/*`,
`results/step4_v3_benchmark/*/benchmark.json` against v1 / v2 (separate runs, not paired),
`results/step6_boltz2/summary.md` and `<task>/boltz2_signal.csv`, and `results/paper/index.md`.
Report fold spread and say when a difference is not supported; Step 6 numbers are a biased subset
and an in-sample replay, never pool estimates.

## Open items

- `VERSION_LABELS[3]` in `reporting/tables.py` reads "identity link, inner-CV grid, calibrated", but
  calibration is opt-in (`--calibrate`) and the default v3 run is the anchored selection without it.
  Decide the label (or the flag) before building the paper tables from a v3 run.
- Boltz-2 on a T4 (no native bf16, 16 GB): speed, memory and precision were not looked at.
