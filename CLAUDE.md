# molcompat

Research framework: a 3-layer (Physics, Chemistry, Biology) molecular compatibility score plus
multi-objective Pareto optimization. Developed here, pushed to GitHub, then pulled and run
(GPU-heavy work) on Kaggle notebooks.

## Verification: mandatory, after EVERY change

1. Run `python -m pytest` after every code, config, or `pyproject.toml` change. No exceptions for
   "small" edits.
2. Do not report a task done, commit, or push until the suite is green. Quote the pass/fail
   summary line in your report; if anything fails, say so and show the output.
3. New behavior ships with a test in the same change. A bug fix starts with a failing regression test.
4. Never make tests green by skipping, xfail-ing, deleting, or loosening them. Fix the code, or
   change the test and explain why the old expectation was wrong.
5. If you cannot run the suite, say so explicitly. Never assume it passes.

## Commands

```bash
pip install -e ".[dev]"      # first-time setup (src layout; includes RDKit for chem/data tests)
python -m pytest             # full suite (the verification step above)
python -m pytest -m "not gpu and not slow"   # fast CPU-only loop
ruff check . && ruff format .                # lint + format (run before committing)
molcompat env                # runtime/GPU/Kaggle diagnostics
molcompat data prepare clintox   # also: approved_drugs, metabolites (add --path for offline files)
```

## Layout

- `src/molcompat/layers/`: one module per layer (`physics`, `chemistry`, `biology`), each
  implementing `Layer` (`base.py`): `score(molecule, target=None) -> LayerResult`
  (`score` in [0, 1], `features` dict, optional `veto` + `veto_reasons`).
  `ChemistryLayer` is implemented; `PhysicsLayer` and `BiologyLayer` are still stubs.
- `src/molcompat/target.py`: `Target` (protein/tissue context; tag `"cns"` = `Target.is_cns`).
- `src/molcompat/scoring.py`: `CompatibilityScorer` combines layers; `CompatibilityResult.features`
  / `feature_table()` expose flat features for fitting weights. `combine()` is a placeholder
  weighted mean, to be replaced by the real formula. Vetoes are reported, never folded into `total`.
- `src/molcompat/chem/`: RDKit helpers (`standardize`, `scaffold`, `descriptors`, `alerts`,
  `similarity`) plus RDKit-free `cns` (CNS MPO desirability functions).
- `src/molcompat/data/`: `fetch` (locate/download + SHA-256), `datasets` (loaders: `clintox`,
  `approved_drugs`, `metabolites`), `preprocess`, `splits` (Murcko scaffold split), `records`.
- `src/molcompat/pareto.py`: `non_dominated_mask`; scorer `.objectives()` produces its input.
- `src/molcompat/runtime.py`: Kaggle detection, data/output/cache paths, seeding, env report.
- `src/molcompat/cli.py`: the `molcompat` console script (also `python -m molcompat`).
- `tests/`: mirrors the package; toy layers via `make_layer`; real-excerpt fixtures in `tests/data/`.
- `data/`, `outputs/`, `checkpoints/`, `weights/`: git-ignored; never commit data or weights.

## Conventions

- Layers are independent: they never import each other. Only `scoring.py` composes them.
- Do not invent scientific content (constants, coefficients, formulas). Leave a clear
  `NotImplementedError`/TODO and ask the owner.
- Data pipeline: never drop rows silently (every drop reason is counted in `PreprocessReport`);
  duplicate-label merge rules are explicit per label. Pinned SHA-256s in `data/datasets.py` change
  only when upstream legitimately changes. Tests must stay offline: use `tests/data/` fixtures,
  `file://` URLs, or faked network functions, never the real internet.
- Splits are always by Murcko scaffold with an explicit seed. When scoring molecules that are in the
  metabolite reference, use `exclude_identical_metabolites=True` to avoid leakage.
- Kaggle compatibility: Python >=3.11 syntax only. Keep core deps minimal and never pin or require
  `torch`/`numpy` upper bounds (Kaggle preinstalls them). Heavy optional deps (torch, rdkit) are
  declared as extras and never imported by `import molcompat`; only `molcompat.chem.*`/`data` and
  `ChemistryLayer()` need RDKit and fail with an install hint when it is missing.
- No hardcoded paths: use `molcompat.runtime.data_dir()` / `output_dir()`.
- Randomness: call `runtime.set_seed(seed)` and pass the returned `np.random.Generator` around;
  no unseeded global RNG calls in library code.
- Tests that need a GPU carry `@pytest.mark.gpu` and are run on Kaggle; slow ones, `@pytest.mark.slow`.
- Commit only source and small fixtures (`tests/data/`, tiny). Large artifacts go to Kaggle
  Datasets / GitHub Releases.
