# Handoff

Where the project stands and what to do next. Read this first in a fresh session; update it when a
milestone lands (the rules and layout stay in `CLAUDE.md`).

## State

- Branch `claude/tender-carson-63mitn`. Last Kaggle commits: `885df15` (migrated cache + snapshots
  into `artifacts/`) and `032fa47` (Step 4 v3 + ablations + paper files). The code commit on top of
  them adds the four Step 6 improvements below; its verification line is in the commit message and
  in the session report (`python -m pytest` green, `ruff check .` / `ruff format --check .` clean).
- Everything under "Done" was verified **offline on fixtures and fakes** (fake `boltz`, fake `uv`,
  temporary directories standing in for `/kaggle/input`). The real Boltz-2 / GPU path has been run
  exactly once, as the Kaggle T4 smoke test described below.

## Done

| Milestone | Where |
|---|---|
| Steps 1-3: feature backends (`rdkit_strain`, `mace`, `esm2`, `boltz2`) + offline cache, unified formula + scaffold-CV benchmark | `backends/`, `formula/`, `benchmark/` |
| Step 4: ClinTox / approved-vs-withdrawn benchmark, v1, v2 and **v3** results tracked | `results/step4_benchmark`, `results/step4_v2_benchmark`, `results/step4_v3_benchmark` |
| Step 5: DRD2 / 5-HT2A neuro tasks, Pareto optimization, tiered planner (results tracked) | `results/step5_planner` |
| GitOps: tracked compact cache `artifacts/` (8,680 rows migrated: ESM-2, MACE, RDKit) + 8 dataset snapshots; no Kaggle attachments needed any more | `molcompat.artifacts`, `scripts/kaggle_run.py` |
| Paper artifacts (20 files) built from tracked results | `results/paper/`, `scripts/build_paper_artifacts.py` |
| Step 6 code: Boltz-2 on a bounded subset, 3-objective replay; venv on Kaggle's Python 3.13 via `uv` + Python 3.12; `--no_kernels` on pre-Ampere GPUs | `scripts/run_step6_boltz2_kaggle.py`, `backends/biology/boltz_env.py`, `boltz2.py` |
| Boltz-2 on ALL GPUs: seed phase (one pair, GPU 0, fetches weights + the shared MSA), then one worker per GPU on an even share, each with its own shard dir | `parallel.plan_precompute` / `warm_backends`, `FeatureBackend.needs_seed()`, `precompute.pending_molecules` |
| Boltz-2 batching audit + robust MSA discovery (recursive, validated, logged `MSA reuse OK` / `FAILED`) | `boltz2.find_msa_files`, `_harvest`, `_recover` |
| Incremental per-target Step 6 runs: `--targets drd2`, later `--targets 5ht2a`, same `--out`, merged `summary.md` / `environment.json` | `run_step6_boltz2_kaggle.read_previous` / `merge_results` |
| Paper table label for v3 corrected (anchored identity-link selection, no calibration) | `reporting/tables.py` `VERSION_LABELS[3]` |

Real results so far (tracked, formula ROC-AUC, clintox-tox / clintox-approved / approved-withdrawn):
v1 0.621 / 0.663 / 0.651; v2 0.556 / 0.611 / 0.600; **anchored v3 0.604 / 0.659 / 0.640**
(+0.040 to +0.048 over v2; v1 / v2 / v3 are separate runs, not paired). v3 ran in 18.5 min.

Step 6 smoke test on a Kaggle T4 (reported by the owner, not reproducible from here): `uv` + Python
3.12 + `boltz[cuda]` + `--no_kernels` + train + planner all exited 0 for 24 DRD2 + 24 5-HT2A
molecules. 48 molecules took **344.7 min (about 6.8 min / molecule)**, and only `boltz2/gpu0` ran:
`gpu1` idled (2x Tesla T4). That is what the seed phase fixes (never run on two real GPUs yet).

## Time budget for the full Step 6 run (an ESTIMATE from the smoke test, not a measurement)

Default subset is 120 molecules per target, so 240 in all. At ~6.8 min / molecule on ONE GPU that is
27 h. Perfectly split over two T4s: about 6.8 h per target, about 13.6 h for both, which is over
Kaggle's 12 h commit limit. Hence **one target per commit run** (the incremental mode below). The
smoke figure may not carry over (it includes the one-time venv build and model download, and a
single-GPU worker pays the seed pair separately); if the first target runs much slower than 6.8 h,
lower `--n-molecules` instead of retrying. No wall-clock budget flag exists yet.

## Next step (on Kaggle, then analyse here)

In a Kaggle notebook (Internet on, `GITHUB_TOKEN` in Kaggle Secrets, accelerator = GPU T4 x2; no
dataset / notebook attachments needed), on this branch:

```python
!git clone -b claude/tender-carson-63mitn https://github.com/omidiz/molecule.git
%cd molecule
# 1. read the plan first: it prints `biology_plan` = seed phase, then boltz2/gpu0 and boltz2/gpu1
!python scripts/kaggle_run.py --stage step6 --dry-run --step6-args "--max-molecules 1000 --auto-venv --boltz-msa-server --targets drd2"
# 2. DRD2 (about 6.8 h on two T4s, estimate); exports the new Boltz-2 rows to artifacts/ and pushes
!python scripts/kaggle_run.py --stage step6 --step6-args "--max-molecules 1000 --auto-venv --boltz-msa-server --targets drd2 --out results/step6_boltz2"
# 3. a LATER notebook run: 5-HT2A into the same directory (the DRD2 results are kept and merged)
!python scripts/kaggle_run.py --stage step6 --step6-args "--max-molecules 1000 --auto-venv --boltz-msa-server --targets 5ht2a --out results/step6_boltz2"
```

`--boltz-msa-server` is opt-in because it sends the (public UniProt) target sequences to the public
MSA server; without it Boltz runs single-sequence. `--smoke` writes to `results/_smoke`
(git-ignored). A re-run of a target that already completed is skipped and never replaces it.

### Checklist for the first two-GPU run (each is an unverified assumption on real hardware)

1. `--dry-run`: `biology_plan` lists a `boltz2/seed` phase and then `boltz2/gpu0`, `boltz2/gpu1`
   with a roughly even split of the pending molecules; `expensive_plan` shows 0 pending MACE.
2. After the seed pair the log prints an `[msa]` line and `MSA reuse OK` (the MSA was found under
   the seed run's output and written to `<cache root>/msa`). If it says `MSA reuse FAILED (it
   holds: ...)`, every other pair asks the MSA server again (slow, and rate-limited): send that
   listing back so `find_msa_files` can learn the real layout, or pass `--boltz-msa-dir`.
3. Both GPUs are busy (`nvidia-smi`; both `shard_000` and `shard_001` under the task's
   `biology/<task>` cache root keep growing).
4. `results/step6_boltz2/environment.json`: `tasks.<task>.boltz_msa` holds the shared-MSA state
   (file, bytes, directory), `tasks` lists every target run so far and `task_runs.<task>` the run
   (commit, GPUs, timings, arguments) that produced each.
5. `artifacts/cache/boltz2/` (scalar affinity features only) was exported and pushed after the run.
6. T4: `--no_kernels` appears in the `boltz predict` command only if `boltz predict --help` lists
   it; if Boltz-2 still fails on a T4, try `--boltz-kernels off`, then look at precision.

### Never exercised against a real `boltz` (fakes only)

- The server-mode MSA layout that `find_msa_files` searches (found by recursive search of the seed
  run's whole output; verified only on fake layouts).
- The seed phase and the two-GPU split (`CUDA_VISIBLE_DEVICES=0/1`) on two real GPUs.
- The batch-failure fallback on a real crash (salvage of predictions the crashed run wrote, then
  pair-by-pair re-run).
- With `--no-warm` the seed phase is off too (nothing is known about the backends then); with one
  GPU in server mode the first batch pays the seed's model load twice.

Then, in a **fresh Claude Code session**: `git pull`, read `results/kaggle_runs/*`,
`results/step6_boltz2/summary.md` and `<task>/boltz2_signal.csv`, and `results/paper/index.md`.
Report fold spread and say when a difference is not supported; Step 6 numbers are a biased subset
and an in-sample replay, never pool estimates.

## Open items

- Boltz-2 on a T4 (no native bf16, 16 GB): speed, memory and precision are only known from the
  one smoke run above.
- Optional, not implemented: a wall-clock budget for the Step 6 run (stop cleanly before the 12 h
  limit and keep what was computed; the cache already makes a re-run resume).
- Test isolation note: `tests/conftest.py` points `MOLCOMPAT_ARTIFACTS_DIR` at an empty folder per
  test AND per session. The session-scoped part matters: module-scoped fixtures (the Step 5 / 6
  smoke runs) are set up before any function-scoped fixture and used to read the real
  `artifacts/cache`, which made `test_a_rerun_reuses_the_cache_and_gives_identical_numbers` fail
  once the Kaggle cache had been committed. Guarded by
  `tests/test_artifacts.py::test_module_scoped_fixtures_see_an_empty_tracked_cache`.
