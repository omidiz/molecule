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
pip install -e ".[dev]"      # first-time setup (src layout: tests need the package installed)
python -m pytest             # full suite (the verification step above)
python -m pytest -m "not gpu and not slow"   # fast CPU-only loop
ruff check . && ruff format .                # lint + format (run before committing)
molcompat env                # runtime/GPU/Kaggle diagnostics
```

## Layout

- `src/molcompat/layers/`: one module per layer (`physics`, `chemistry`, `biology`), each
  implementing `Layer` (`base.py`): `score(a, b) -> float` in [0, 1].
- `src/molcompat/scoring.py`: `CompatibilityScorer` combines layers. `combine()` is a placeholder
  weighted mean, to be replaced by the real formula.
- `src/molcompat/pareto.py`: `non_dominated_mask`; scorer `.objectives()` produces its input.
- `src/molcompat/runtime.py`: Kaggle detection, data/output paths, seeding, env report.
- `src/molcompat/cli.py`: the `molcompat` console script (also `python -m molcompat`).
- `tests/`: mirrors the package; toy layers via the `make_layer` fixture, never real science.
- `data/`, `outputs/`, `checkpoints/`, `weights/`: git-ignored; never commit data or weights.

## Conventions

- Layers are independent: they never import each other. Only `scoring.py` composes them.
- Do not invent scientific content (constants, coefficients, formulas). Leave a clear
  `NotImplementedError`/TODO and ask the owner.
- Kaggle compatibility: Python >=3.11 syntax only. Keep core deps minimal and never pin or require
  `torch`/`numpy` upper bounds (Kaggle preinstalls them). Heavy optional deps (torch, rdkit) are
  imported lazily inside the function that needs them and declared as extras.
- No hardcoded paths: use `molcompat.runtime.data_dir()` / `output_dir()`.
- Randomness: call `runtime.set_seed(seed)` and pass the returned `np.random.Generator` around;
  no unseeded global RNG calls in library code.
- Tests that need a GPU carry `@pytest.mark.gpu` and are run on Kaggle; slow ones, `@pytest.mark.slow`.
- Commit only source and small fixtures (`tests/data/`, tiny). Large artifacts go to Kaggle
  Datasets / GitHub Releases.
