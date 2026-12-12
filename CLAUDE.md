# molcompat

Start with [the active research record](research/README.md) and its current stage.
Read [the decisions](research/DECISIONS.md) before assuming a next step. For V2, let the
reviewed evidence and the project owner's decision determine the next question.
The scientific choices in V1 apply to reproducing V1. V2 has no inherited formula,
feature list, validation split or sequence of experiments.

[HANDOFF.md](HANDOFF.md) preserves the completed v1.0.0 experiments and paper notes.
The layout and scientific conventions below describe that implementation. The
[GitHub and Kaggle workflow](research/KAGGLE.md) applies to both research tracks.

## Verification: mandatory, after EVERY change

1. Run `python -m pytest` after every code, config, or `pyproject.toml` change. No exceptions for
   "small" edits.
2. Do not report a task done, commit, or push until the suite is green. Quote the pass/fail
   summary line in your report; if anything fails, say so and show the output.
3. New behavior ships with a test in the same change. A bug fix starts with a failing regression test.
4. Never make tests green by skipping, xfail-ing, deleting, or loosening them. Fix the code, or
   change the test and explain why the old expectation was wrong.
5. If you cannot run the suite, say so explicitly. Never assume it passes.

## Workflow: verify small here, run heavy on Kaggle (permanent)

To save Claude Code usage and limits, the scope of local verification is deliberately small:

1. Verify with fast offline `pytest` on tiny fixtures (`tests/data/`, synthetic tables) in ONE
   Python environment, then commit and push. Do NOT run here: full real-data runs, large
   calibrations or benchmarks, multi-Python-version matrices, or GPU-heavy precompute. A tiny
   smoke run of a script on a fixture is fine.
2. All heavy work (data prep, feature precompute, training / CV benchmarks) runs on Kaggle through
   scripts under `scripts/`. They saturate the machine on their own: `os.cpu_count()` worker
   processes and every visible GPU (a dual T4 runs two workers, one per `CUDA_VISIBLE_DEVICES`,
   each on its own shard of the molecules), with `--dry-run` (print the plan) and `--smoke`
   (tiny end-to-end check). A new heavy workflow gets such a script, tested on a fixture.
3. Results come back through git: lightweight outputs under `results/<experiment>/` (JSON
   metrics, learned formula weights, summary CSVs, plots, markdown reports) are tracked; raw
   datasets, model weights and large caches stay ignored (`.gitignore` allowlists only json, csv,
   md, png, svg, txt, pdf, tex under `results/`). `scripts/kaggle_push_results.py` commits and
   pushes `results/` plus the exported compact caches under `artifacts/` with `GITHUB_TOKEN` from
   the environment or Kaggle Secrets (never printed, never in argv or `.git/config`, never
   committed). It skips (with a warning) any file over 25 MB and refuses anything that is not a
   whitelisted lightweight format. `scripts/kaggle_run.py --stage step4|step5|step6|all` is the
   one entry point on Kaggle: setup checks, the stage runners, cache export, push. `--stage
   baselines` (CPU-only fingerprint baselines on the tracked Step 4 / 5 predictions) is also run
   there; it is not part of `all`.
4. Say plainly in reports what was NOT run here (the real-data and GPU paths) and what was
   verified only on fixtures. Never present fixture numbers as results.

## Commands

```bash
pip install -e ".[dev]"      # first-time setup (src layout; includes RDKit for chem/data tests)
python -m pytest             # full suite (the verification step above)
python -m pytest -m "not gpu and not slow"   # fast CPU-only loop
ruff check . && ruff format .                # lint + format (run before committing)
molcompat env                # runtime/GPU/Kaggle diagnostics
molcompat data prepare clintox   # also: approved_drugs, metabolites (add --path for offline files)
molcompat features list          # backends + whether their deps/weights are available here
molcompat features precompute --backend rdkit_strain --molecules m.csv   # fill the feature cache
molcompat features inspect       # what a cache holds (providers, counts, config, versions)
molcompat train --task clintox-tox --folds 5 --jobs -1   # nested scaffold-CV benchmark + final formula
molcompat evaluate --task clintox-tox --formula formula.json    # score a saved formula vs QED/CNS-MPO4
molcompat train --task neuro-drd2 --folds 5 --jobs -1    # target-bound task (also neuro-5ht2a)
python scripts/run_step4_kaggle.py --dry-run   # Kaggle: full Step 4 benchmark (see the workflow above)
python scripts/run_step5_kaggle.py --dry-run   # Kaggle: Step 5 neuro benchmark + planner replay
python scripts/run_step6_boltz2_kaggle.py --dry-run   # Kaggle: Boltz-2 on a bounded subset, 3-objective replay
python scripts/kaggle_run.py --stage all --dry-run   # Kaggle: setup + every stage + export + push, one command
python scripts/kaggle_run.py --stage baselines --dry-run   # Kaggle, CPU only: ECFP4 + Tanimoto baselines on the tracked splits (plan + alignment check)
python scripts/run_fingerprint_baselines.py --smoke   # the same runner, tiny plumbing check -> results/_smoke/baselines
python scripts/kaggle_push_results.py --dry-run   # Kaggle: what would be pushed from results/ + artifacts/
python scripts/build_paper_artifacts.py       # tables (md/tex) + figures (svg/pdf) from results/ -> results/paper/
```

## Layout

- `research/` holds the active V2 record, stage template, decision history and diagrams.

- `src/molcompat/layers/`: one module per layer (`physics`, `chemistry`, `biology`), each
  implementing `Layer` (`base.py`): `score(molecule, target=None) -> LayerResult`
  (`score` in [0, 1], `features` dict, optional `veto` + `veto_reasons`).
  `ChemistryLayer` is direct RDKit; `PhysicsLayer` / `BiologyLayer` are assembled from feature
  backends (`layers/backend_layer.py`) and have no default veto rules.
- `src/molcompat/backends/`: `FeatureBackend` (`base.py`: name, scope molecule|target|pair,
  prefixed `feature_names`, `config` -> `fingerprint`), `cache.py` (`FeatureCache`: append-only
  jsonl/parquet shards, read-only roots), `wrappers.py` (`CacheBackend` offline reader,
  `CachingBackend` read/write-through), `precompute.py`, `registry.py`. Compute backends:
  `physics/` (`rdkit_strain` ETKDG+MMFF anywhere; `mace` MACE-OFF, GPU), `biology/` (`esm2`
  target/pocket; `boltz2` affinity via an isolated `boltz` CLI: ONE `boltz predict` per batch,
  and only a FAILED batch is re-run pair by pair (`BoltzRunFailed`; predictions the crashed run
  wrote are kept; if nothing runs it propagates uncached). `FeatureBackend.needs_seed()`: whether
  one item must run alone before parallel workers start (Boltz-2: weights not supplied, or the
  MSA server is on)).
- `src/molcompat/target.py`: `Target` (protein/tissue context; tag `"cns"` = `Target.is_cns`).
- `src/molcompat/scoring.py`: `CompatibilityScorer` combines layers; `CompatibilityResult.features`
  / `feature_table()` expose flat features for fitting weights. Without a formula `combine()` is
  a placeholder weighted mean and vetoes are reported, never folded into `total`. With
  `CompatibilityScorer(layers, formula=...)` the total is the formula's, and only its `VetoGate`
  (`off`/`soft`/`hard`) lets vetoes change it.
- `src/molcompat/formula/`: `CompatibilityFormula` (`model.py`): per-feature desirabilities
  (`desirability.py`: `Sigmoid` monotone, `Gaussian` Goldilocks) -> per-layer weighted geometric
  mean -> weighted geometric mean over the layers that have features for that molecule -> times
  the veto-gate factor (`gate.py`). NaN/absent feature = missing; any subset of layers works.
  `spec.py` (`FormulaSpec`, `DEFAULT_SHAPES`: shapes, never thresholds), `fit.py`
  (`FormulaFitter`: weighted BCE + penalty, analytic gradients, scipy L-BFGS; `baseline=True`
  fits the link `P = r*total/(1+r*total)` with `baseline_log_odds`, `baseline=False` the identity
  link `P = total`; `weight_penalty` multiple of `l2`, optional free sigmoid directions, bounded
  widths), `symbolic.py` (optional PySR hook; needs Julia; only tested with a fake regressor).
  The benchmark's `FormulaMethod` (default: identity link, Step 4 v1) picks `l2`, weight penalty
  and directions ONLY by the inner CV: log loss under the identity link, with the v1 setting
  (`ANCHOR`: l2 1e-3, penalty 1, strict) as an incumbent that a candidate must beat by two
  standard errors (`anchor_z`) of its per-row out-of-fold advantage (`select_candidate(anchor=...)`),
  mean inner-fold AUC under the baseline link. A monotone Platt calibration
  `P = sigmoid(a + k*log total)` (`CompatibilityFormula.with_link`, `link_slope`) on the inner
  out-of-fold predictions is OPT-IN (`calibrate=True`): on synthetic fixtures it worsened log loss
  and ECE under the identity link.
  Why: Step 4 v2 (baseline link, log-loss selection over 28 candidates) lost 0.05 ROC-AUC on the
  rare-class tasks; with a free offset flat and informative formulas have the same log loss, so
  the minimum was noise. CLI: `--l2-grid`, `--weight-penalties`, `--directions`,
  `--baseline-link` (the v2 link), `--selection auto|auc|log_loss`, `--calibrate`, `--no-anchor`; methods
  `formula-baseline`, `formula-no-physics`, `formula-no-metabolites` (ablations, paired against
  `formula`).
- `src/molcompat/benchmark/`: `metrics` (ROC/PR-AUC for both classes, Brier, log loss, ECE, Platt,
  scaffold-cluster bootstrap), `tasks` (`clintox-tox`, `clintox-approved`, `approved-withdrawn`,
  `neuro-drd2` / `neuro-5ht2a` (target-bound: the task carries its UniProt `Target`), csv; label 1 =
  compatible), `table` (`FeatureTable`, `build_table`), `methods` (qed, cns_mpo4,
  formula, logreg, gbm, symbolic, prevalence), `cv` (nested scaffold CV), `report`, `pipeline`
  (what `molcompat train` / `evaluate` and the Kaggle script call).
  `fingerprint` (`ecfp4-logreg`: Morgan radius 2, 2048 bits + L2 logistic regression with `C` by an
  inner scaffold CV; `tanimoto-nn`: max ECFP4 Tanimoto to the TRAINING compatible molecules, a
  molecule never its own neighbour; both read `FeatureTable.smiles` only; registered in
  `methods.FINGERPRINT_METHODS`, not in the defaults) and `baselines` (runs them on the tracked
  Step 4 v3 / Step 5 splits: `load_tracked` reads `oof_predictions.csv` + `benchmark.json`,
  `check_alignment` proves the rows and rebuilt scaffold folds are the benchmark's before anything
  is paired, the tracked `formula` / `logreg` predictions enter `run_cv` read-only as
  `TrackedPredictions`, `check_pairing` reproduces the tracked logreg interval, `run_task` writes
  `results/fingerprint_baselines/<task>/` and refuses to write into the tracked experiments).
- `src/molcompat/optimization.py`: Pareto ranking for maximized objectives (`non_dominated_sort`,
  `crowding_distance`, `pareto_ranking`, `nsga2_select`) and exact `hypervolume` (+ contributions,
  improvement); `pareto.py` keeps the plain `non_dominated_mask`.
- `src/molcompat/planner/`: tiered active-learning planner. `surrogate` (bootstrap ensembles:
  ridge / extra trees, mean + std), `loop` (`run_planner`, `PlannerConfig`; acquisitions `pareto`,
  `hvi`, `uncertainty`, `random`; the cheap tier is the Chemistry score, the oracle gives the
  expensive Physics / Biology scores), `metrics` (`TruthFront`, random / cheap-only baselines,
  compute-to-reach), `replay` (`run_replay` over precomputed scores, `write_replay`).
- `src/molcompat/parallel.py`: what the Kaggle scripts share: GPU detection, `plan_precompute`
  (CPU worker per core, GPU worker per GPU), `discover_attached_shards` (read caches attached
  under `/kaggle/input/datasets/<user>/<slug>/` AND `/kaggle/input/notebooks/<user>/<slug>/`, the
  latter being another notebook's `/kaggle/working`: `cache/step4`, `cache/step5`, ...; see
  `runtime.attached_roots`), `Plan.without_backends` (idle backends get no worker), `warm_backends`
  (fetch weights once before workers start; backends expose a `prepare()` hook), `plan_with_warmup`,
  `cache_report`, `run_phase`, `git_commit`. SEEDED backends (`needs_seed()`, or weights that cannot
  be pre-fetched) get a one-molecule `<backend>/seed` phase on GPU 0 (the first still-PENDING
  molecule, `precompute.pending_molecules`), then one worker per GPU on an even share of the rest,
  each with its own shard dir (the seed writes to `shard_000`, like GPU 0). Before this, an unready
  backend got ONE worker for good and the second GPU idled; `serial=` still asks for that.
  `--no-warm` also turns the seed off (nothing is known about the backends then).
- `src/molcompat/artifacts.py`: the tracked GitOps cache. `export_cache` writes only the NEW rows of
  the compact backends (`rdkit_strain`, `mace`, `esm2`, scalar `boltz2` features) as immutable
  per-step files `artifacts/cache/<backend>/shards/shard_<step>/<provider>@<fp>/part-*.jsonl`;
  `export_snapshots` / `stage_snapshots` copy the compact dataset snapshots (`artifacts/snapshots/`:
  clintox, ChEMBL approved drugs, DRD2 / 5-HT2A activities, UniProt JSON) into the working cache
  before the loaders run; `setup_runner` is what every runner calls first (reads the repo
  caches and `/kaggle/input/datasets/<user>/<slug>/` attachments). Weights, logs and raw Boltz
  MSA / CIF are never tracked. `MOLCOMPAT_ARTIFACTS_DIR` redirects the directory; `tests/conftest.py`
  points it at an empty one (per session AND per test: module-scoped fixtures run before any
  function-scoped one, so a per-test fixture alone let them read the real `artifacts/cache`) so
  committed Kaggle caches never change a test.
- `src/molcompat/planner/select.py`: `select_subset` (NSGA-II top of the cheap ranking + seeded
  random controls, label-blind) for Step 6. `src/molcompat/backends/biology/boltz_env.py`:
  `ensure_boltz_env` / `resolve_boltz_command` (Boltz-2 in an isolated venv, never the notebook's).
- `src/molcompat/reporting/`: `tables` (master benchmark table, version and ablation tables, the
  Boltz-2 signal table, the paired formula-vs-baselines table; md + LaTeX from one structure),
  `boltz_intervals` (seeded stratified-bootstrap 95% intervals of the directional Boltz-2 ROC-AUC
  and the paired affinity-minus-ipTM difference, from the tracked `boltz2_features.csv`, checked
  against `boltz2_signal.csv`; molecules, not scaffolds, are resampled), `figures` (planner efficiency, 2D / 3D
  Pareto plots; deterministic svg / pdf, font pinned to DejaVu Sans; the 3D view is cropped by
  `zoom_box` to the 5th percentile per axis, front members always inside, and the figure states
  how many dominated candidates fall outside), `paper.build_paper` (what
  `scripts/build_paper_artifacts.py` calls; SMILES go into Markdown tables as code spans via
  `code_span`). Reads tracked `results/` only; the one computation is that seeded bootstrap.
  `tables.fingerprint_runs` merges the two ECFP4 rows of `results/fingerprint_baselines/` into the
  master and paired tables only when that run matches the chosen Step 4 / 5 run (same molecules,
  folds, seed, resamples and formula ROC-AUC; else a reported problem and left out); absent, the
  tables are unchanged and `index.md` lists it as skipped.
- `scripts/`: Kaggle entry points (`kaggle_run.py`, `run_step4_kaggle.py`, `run_step5_kaggle.py`,
  `run_step6_boltz2_kaggle.py`, `run_fingerprint_baselines.py` (CPU only), `kaggle_push_results.py`)
  and `build_paper_artifacts.py`; they are
  tested by importing them from `tests/`. `results/<experiment>/`: small tracked outputs;
  `results/paper/`: the publication tables and figures.
- `src/molcompat/chem/`: RDKit helpers (`standardize`, `scaffold`, `descriptors`, `alerts`,
  `similarity`) plus RDKit-free `cns` (CNS MPO desirability functions).
- `src/molcompat/data/`: `fetch` (locate/download + SHA-256; `get_json` and downloads retry
  transient 5xx / network errors with exponential backoff), `datasets` (loaders: `clintox`,
  `approved_drugs`, `metabolites`, `neuro_drd2`, `neuro_5ht2a`), `neuro` (ChEMBL binding data +
  UniProt sequence / binding site -> labelled dataset and `Target`), `preprocess`, `splits` (Murcko scaffold split and
  `scaffold_kfold`), `records`.
- `src/molcompat/pareto.py`: `non_dominated_mask`; scorer `.objectives()` produces its input.
- `src/molcompat/runtime.py`: Kaggle detection, data/output/cache paths, seeding, env report.
- `src/molcompat/cli.py`: the `molcompat` console script (also `python -m molcompat`).
- `tests/`: mirrors the package; toy layers via `make_layer`; real-excerpt fixtures in `tests/data/`.
- `data/`, `outputs/`, `checkpoints/`, `weights/`: git-ignored; never commit data or weights.

## Conventions for the existing implementation

- Layers are independent: they never import each other. Only `scoring.py` composes them.
- Do not invent scientific content (constants, coefficients, formulas). Leave a clear
  `NotImplementedError`/TODO and ask the owner. Shipped working values (e.g. `ConformerConfig`
  defaults, `DEFAULT_STRAIN_RAMPS`) are placeholders labelled as such, never validated thresholds.
- Feature backends: features are a pure function of the cache key (canonical SMILES of the
  standardized parent, `Target.key`), never of how the input was spelled; anything that changes the
  numbers goes in `config` (fingerprint); when an algorithm changes, bump its version constant (e.g.
  `CONFORMER_ALGORITHM`). Error taxonomy: `BackendError` = deterministic per-input failure (cached),
  `ContractViolation` = bug (abort, never cached), `BackendUnavailable` = missing lib/weights/exe,
  anything else (OOM, crash) propagates uncached. Cache shards are append-only; never edit by hand.
- Backend tests are offline and need no GPU or weights: inject the model (`energy_fn`,
  `log_probs`, Boltz `runner`) or a `FakeBackend`; only verified-real runs are described as such.
  Load weights only from sources you trust (MACE-OFF `.model` files are pickles; ESM-2 loads
  safetensors only). Boltz pins old numpy/scipy: install it in its own venv, never the notebook's.
- Data pipeline: never drop rows silently (every drop reason is counted in `PreprocessReport`);
  duplicate-label merge rules are explicit per label. Pinned SHA-256s in `data/datasets.py` change
  only when upstream legitimately changes. Tests must stay offline: use `tests/data/` fixtures,
  `file://` URLs, or faked network functions, never the real internet.
- Splits are always by Murcko scaffold with an explicit seed. When scoring molecules that are in the
  metabolite reference, use `exclude_identical_metabolites=True` to avoid leakage.
- Kaggle compatibility: Python >=3.11 syntax only. Keep core deps minimal and never pin or require
  `torch`/`numpy` upper bounds (Kaggle preinstalls them). Heavy optional deps (torch, rdkit) are
  declared as extras and never imported by `import molcompat`; only `molcompat.chem.*`/`data` and
  `ChemistryLayer()`/`RDKitStrainBackend` need RDKit and fail with an install hint when it is
  missing.
- Formula and benchmark: the shapes in `DEFAULT_SHAPES` and every fitted number are working
  values to be fitted, never validated thresholds. Benchmarks are nested scaffold CV
  (`scaffold_kfold`, leakage-guarded); hyperparameters are chosen only by an inner CV inside the
  training fold, never on a test fold or on benchmark numbers. Ranking metrics are the MEAN OVER
  FOLDS (pooling fold models' predictions makes a constant predictor score far below 0.5);
  calibration metrics are pooled; intervals are scaffold-cluster bootstraps and methods are
  compared by paired differences. Report fold spread and say when a difference is not supported.
  A formula scored on its own training molecules is in-sample and is flagged as such.
- Neuro tasks: the binder cut-offs (`active_pchembl`, `inactive_pchembl`) are labelled working
  defaults, not validated thresholds; every rejected measurement / dropped molecule is counted, and
  ChEMBL's target-to-UniProt mapping is checked. With ONE target the ESM-2 target features are
  constant over molecules (the fitter drops them): say so in reports; only per-molecule backends
  (Boltz-2) vary.
- Planner results are REPLAYS over precomputed scores of a formula fitted on the pool's own labels
  (in-sample): they show Pareto recall vs. compute spent, never that the scores predict activity.
  Planner / acquisition settings are untuned working defaults. Synthetic pools in tests are never
  results.
- Attached Kaggle inputs (datasets and notebook outputs) are read for feature shards and for the
  dataset snapshots (`data.fetch.MOUNT_SNAPSHOT_SUBDIRS`). `kaggle_run.py` exports what the tracked
  cache lacks from them into `artifacts/` (rows as `shard_attached`, snapshots by family name and
  data-format suffix, nothing above 25 MB); `--stage migrate` does only that (`--dry-run` lists it),
  `--no-export-attached` skips it.
- Step 6 (`results/step6_boltz2/`): Boltz-2 runs on a bounded subset (default 120 per target: the
  top of the cheap Pareto ranking plus 25% random controls, chosen without labels). The pool is
  `--max-molecules` (same seeded subsample as Step 5; 1000 = the pool Step 5 cached). The rank tier
  computes NOTHING for the pool: Chemistry directly, Physics only read from caches, and only when
  they cover `--cheap-physics-coverage` (0.9) of it, otherwise a Chemistry-only ranking; `rdkit_strain`
  / MACE then run for the selected subset only (cached rows reused, idle backends get no worker). The subset is a
  BIASED sample, so its benchmark numbers are not estimates for the pool (never in the master
  table) and its replay is in-sample. Boltz-2 runs only through an isolated `boltz` executable
  (`--boltz-cmd`, `--boltz-venv` / `--auto-venv`); its raw affinity value is never rescaled. Boltz
  needs Python 3.10-3.12 and `numpy<2`: on a newer interpreter (Kaggle's 3.13) `boltz_env` builds
  a 3.12 venv with `uv` (installed on demand), `boltz[cuda]` with a fallback to `boltz`. On a GPU
  older than Ampere (T4, compute capability < 8.0) `--no_kernels` is added when `boltz predict
  --help` lists it (`--boltz-kernels auto|on|off`; not in the cache fingerprint). With
  `--boltz-msa-server` ONE MSA is fetched per target and reused for every ligand: the seed pair
  asks the server, the MSA is saved to a directory the processes share (`--boltz-msa-dir`, default
  `<cache root>/msa`; not in the fingerprint), and every other pair, in every GPU process, gets
  `msa: <file>`. `find_msa_files` searches the seed run's WHOLE output recursively for a valid
  `.a3m` / `.csv` named after the record; every outcome is logged (`MSA reuse OK` / `FAILED`, the
  latter listing what the output held) and printed as an `[msa]` line after the seed run; default
  is single-sequence mode. With 2+ GPUs Boltz-2 runs a seed phase, then `boltz2/gpu0` and
  `boltz2/gpu1`; `--dry-run` prints that as `biology_plan`. One target per run is supported:
  `--targets drd2`, later `--targets 5ht2a`, same `--out`: a run writes only its own task
  directories and MERGES `summary.md` / `environment.json` with what is already there
  (`environment.json`: `tasks` = every target, `task_runs` = the run that made each, `tasks_this_run`;
  a skipped re-run never replaces a completed target). The venv / uv / `--no_kernels` path, the
  seed phase + two-GPU split and the server-mode shared MSA ran for real on two Kaggle T4s (DRD2
  and 5-HT2A, about 6.2-6.4 h each); the batch-failure fallback on a real crash and a single-GPU
  Step 6 run never did. Only compact scalar features enter the tracked cache. Tests use a fake
  `boltz` script: the real Boltz-2 / GPU path is verified only on Kaggle. `boltz2_signal.csv` holds
  each feature's `direction` (from `DEFAULT_SHAPES`; only `affinity_pred_value` is lower-is-better),
  the PLAIN ROC-AUC of the stored value and the DIRECTIONAL one (negated for lower-is-better, so 0.5
  is no signal and above is signal: a plain 0.145 is a directional 0.855), and the class counts;
  report both and the counts, since the controls hold only a handful of non-binders.
  `--refresh-reports --out results/step6_boltz2` rewrites that file and `summary.md` from the tracked
  `boltz2_features.csv` without any recomputation.
- Fingerprint baselines (`results/fingerprint_baselines/`): run on the tracked splits, never on a
  re-derived partition: `check_alignment` must pass first (a failure writes nothing); the tracked
  formula is read back, not refitted; the outputs of `step4_v3_benchmark` / `step5_planner` are
  never written. `tanimoto-nn` on ClinTox / approved-withdrawn measures similarity to the MAJORITY
  class (label 1): say so. Scaffold folds do not remove close analogues with other scaffolds.
  Fixture runs (192 synthetic molecules) are plumbing, never results; the real numbers come from
  the Kaggle `--stage baselines` run.
- Boltz-2 and its training data: the affinity head was trained on public affinity data including
  ChEMBL and BindingDB with an unpublished filtered record list (Passaro et al., 2025; the
  owner's literature check), so overlap with the ChEMBL-derived DRD2 / 5-HT2A subsets cannot be
  ruled out: never call Step 6 "zero-shot".
- Paper artifacts (`results/paper/`): built from tracked results, never invented. Bold in the
  master table is the best point estimate, not a significance claim; the ablation table uses the
  paired intervals. Version differences (v1 / v2 / v3) come from separate runs and are not paired.
  `paired_baselines` shows the stored formula-minus-baseline differences unflipped (the ablation
  table flips them to variant-minus-formula). `boltz2_intervals` resamples molecules, not
  scaffolds, and shows unrounded values (one cell differs from `boltz2_signal` in the last digit
  because the signal file stores four decimals; the table says which).
- Heavy scripts take one cache root PER TARGET for target / pair backends (their worker files are
  named by shard number only); molecule-scope backends share one root across tasks.
- No hardcoded paths: use `molcompat.runtime.data_dir()` / `output_dir()`.
- Randomness: call `runtime.set_seed(seed)` and pass the returned `np.random.Generator` around;
  no unseeded global RNG calls in library code.
- Tests that need a GPU carry `@pytest.mark.gpu` and are run on Kaggle; slow ones, `@pytest.mark.slow`.
- Commit only source, small fixtures (`tests/data/`, tiny) and lightweight `results/`. Large
  artifacts go to Kaggle Datasets / GitHub Releases. Never put a token in argv, a file, a log or
  `.git/config`; pass git credentials through its environment (`GIT_CONFIG_*`, appended to any
  existing entries) and scrub every message that could echo them.
