# molcompat

Modular research framework for a three-layer (**Physics / Chemistry / Biology**) molecular
compatibility score and multi-objective **Pareto** optimization.

> Status: scaffold. `ChemistryLayer`, the dataset pipeline and scaffold splits are implemented;
> `PhysicsLayer` and `BiologyLayer` are stubs. The combining formula in `CompatibilityScorer`
> is a placeholder weighted mean.

## Install

```bash
pip install -e ".[dev]"        # local development (adds pytest, ruff, RDKit)
pip install -e ".[chem]"       # RDKit only (chemistry layer + dataset pipeline)
python -m pytest
```

## Run on Kaggle

In a notebook with Internet enabled (use a Kaggle Secret + token URL if the repo is private):

```python
!pip install -q "molcompat[chem] @ git+https://github.com/omidiz/molecule.git"
!molcompat env          # confirms GPU, Python, RDKit, and the data/output/cache directories
```

Attach big inputs as Kaggle Datasets (read from `/kaggle/input`); write results to
`/kaggle/working`. `molcompat.runtime.data_dir()` / `output_dir()` pick the right place
automatically, or override with `MOLCOMPAT_DATA_DIR` / `MOLCOMPAT_OUTPUT_DIR`.
Data and model weights are git-ignored by design; do not commit them.

## Datasets

```bash
molcompat data prepare clintox          # FDA-approved vs. clinical-trial toxicity failures
molcompat data prepare approved_drugs   # ChEMBL approved small molecules (snapshot)
molcompat data prepare metabolites      # human metabolites (Human-GEM v2.1.1; see caveat)
```

Each command locates (or downloads and checksum-verifies) the raw file, standardizes the
molecules (salts, charges, dummy atoms, duplicates), assigns Murcko scaffolds and a seeded
scaffold split, and writes `<name>.csv` plus a `<name>.report.json` that accounts for every
dropped row. Offline (e.g. Kaggle without Internet): attach the raw files as a Kaggle Dataset or
pass `--path`. In Python: `from molcompat.data import load_clintox, scaffold_split`.

## Usage sketch

```python
from molcompat import CompatibilityScorer, Molecule, Target
from molcompat.chem.similarity import MetaboliteReference
from molcompat.data import load_metabolites
from molcompat.layers import ChemistryLayer

reference = MetaboliteReference(load_metabolites().smiles, standardize_input=False)
scorer = CompatibilityScorer([ChemistryLayer(metabolite_reference=reference)])

result = scorer.score(
    Molecule("CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "diazepam"),
    Target("brain", kind="tissue", tags={"cns"}),
)
result.layer_scores  # {"chemistry": 0.84}
result.vetoed  # False (a PAINS alert would set this and list result.veto_reasons)
result.features  # flat {"chemistry.qed": ..., "chemistry.cns_mpo4": ...} for fitting weights
```

`PhysicsLayer` and `BiologyLayer` raise `NotImplementedError` until their formulas are written.
The chemistry score is a transparent baseline (QED, or QED + CNS-MPO for a CNS target), and
`cns_mpo4` uses the four RDKit-computable terms of Wager et al.'s CNS MPO (see `chem/cns.py`).

**Caveat on the metabolite set:** Human-GEM is a metabolic network, so it is mostly endogenous but
also contains some xenobiotic/drug metabolism (diazepam, acetaminophen, metformin; about 4% of its
structures are approved drugs). Use `exclude_identical_metabolites=True` when scoring molecules
that are part of the reference, and curate the set if you need a strictly endogenous one.

See `CLAUDE.md` for the repository layout and development rules.
