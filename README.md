# molcompat

Modular research framework for a three-layer (**Physics / Chemistry / Biology**) molecular
compatibility score and multi-objective **Pareto** optimization.

> Status: scaffold. The layer formulas are not implemented yet; the scoring/Pareto plumbing,
> CLI, and Kaggle-aware runtime helpers are in place and tested.

## Install

```bash
pip install -e ".[dev]"        # local development (adds pytest, ruff)
pip install -e ".[chem]"       # optional: RDKit
python -m pytest
```

## Run on Kaggle

In a notebook with Internet enabled (use a Kaggle Secret + token URL if the repo is private):

```python
!pip install -q git+https://github.com/omidiz/molecule.git
!molcompat env          # confirms GPU, Python, and the data/output directories
```

Attach big inputs as Kaggle Datasets (read from `/kaggle/input`); write results to
`/kaggle/working`. `molcompat.runtime.data_dir()` / `output_dir()` pick the right place
automatically, or override with `MOLCOMPAT_DATA_DIR` / `MOLCOMPAT_OUTPUT_DIR`.
Data and model weights are git-ignored by design; do not commit them.

## Usage sketch

The three layers raise `NotImplementedError` until their formulas are written.

```python
from molcompat import CompatibilityScorer, Molecule, non_dominated_mask
from molcompat.layers import BiologyLayer, ChemistryLayer, PhysicsLayer

scorer = CompatibilityScorer([PhysicsLayer(), ChemistryLayer(), BiologyLayer()])
objectives = scorer.objectives(pairs)  # (n_pairs, 3) array of per-layer scores
front = non_dominated_mask(objectives)  # Pareto-optimal pairs (all objectives maximized)
```

See `CLAUDE.md` for the repository layout and development rules.
