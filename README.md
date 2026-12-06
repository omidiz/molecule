# molcompat

Modular research framework for a three-layer (**Physics / Chemistry / Biology**) molecular
compatibility score and multi-objective **Pareto** optimization.

> Status: research scaffold. `ChemistryLayer`, the dataset pipeline and scaffold splits, and the
> `PhysicsLayer` / `BiologyLayer` feature-backend architecture (offline cache + RDKit, MACE,
> ESM-2 and Boltz-2 backends) are implemented. The combining formula in `CompatibilityScorer` and
> the physics/biology score mappings are placeholders to be replaced once weights are fitted.

## Install

```bash
pip install -e ".[dev]"        # local development (adds pytest, ruff, RDKit)
pip install -e ".[chem]"       # RDKit only (chemistry layer, dataset pipeline, RDKit strain)
pip install -e ".[parquet]"    # pyarrow, for the parquet feature cache (jsonl needs nothing)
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

The chemistry score is a transparent baseline (QED, or QED + CNS-MPO for a CNS target), and
`cns_mpo4` uses the four RDKit-computable terms of Wager et al.'s CNS MPO (see `chem/cns.py`).

## Physics and Biology features: backends + offline cache

`PhysicsLayer` and `BiologyLayer` do no heavy lifting themselves. A *feature backend* computes
numbers for a molecule, a target, or a (molecule, target) pair; a *feature cache* stores them; a
layer reads whichever backends you give it. So the GPU work happens once on Kaggle, and formula
fitting and tests run anywhere from the cache, with no GPU, weights or Internet.

| backend | layer | scope | needs | verified here |
| --- | --- | --- | --- | --- |
| `rdkit_strain` | physics | molecule | RDKit (CPU) | run on 397 ChEMBL approved drugs |
| `mace` | physics | molecule | torch, `mace-torch`, ASE (GPU) | ASE glue run with a stand-in calculator; **MACE-OFF weights never run** |
| `esm2` | biology | target | torch, transformers | run for real with ESM-2 8M on CPU; the 650M default was not run |
| `boltz2` | biology | pair | `boltz` CLI in its own venv, GPU, weights | adapter written to the Boltz 2.0.3 source; **never run** (tests inject a runner) |

`molcompat features list` shows which are usable in the current environment and why not.
`rdkit_strain` is *ligand-only* strain: MMFF energy above the molecule's own lowest ETKDG
conformer, not the strain of a bound pose. Molecules whose SMILES leave stereochemistry open are
pinned to one deterministically chosen stereoisomer (reported in `n_unspecified_stereo`). `mace`
re-evaluates the same conformers with MACE-OFF23 (non-commercial licence). `esm2` summarizes how
"expected" and how constrained the residues of the pocket look to the language model; `boltz2`
returns the predicted affinity and confidence of the co-folded pair.

**Precompute on Kaggle (GPU), resumable:** re-running the same command skips what is cached and
results are flushed after every batch, so a preempted session loses at most one batch.

```python
!pip install -q "molcompat[chem,parquet] @ git+https://github.com/omidiz/molecule.git" mace-torch
!molcompat features list
!molcompat features precompute --backend rdkit_strain --backend mace:model=medium \
    --molecules approved_drugs.csv --cache-dir /kaggle/working/features --format parquet
!molcompat features precompute --backend esm2 --targets targets.json \
    --cache-dir /kaggle/working/features
```

`--molecules` is a CSV with a `smiles` column (e.g. from `molcompat data prepare`); `--targets` is
a JSON list of `{"name", "sequence", "pocket_residues", ...}`. Save `/kaggle/working/features` as a
Kaggle Dataset to reuse it; attach one to a notebook (or download it) and pass `--read-dir` /
`FeatureCache(read_roots=[...])`. Boltz-2 pins old `numpy`/`scipy`: install `boltz` in its own venv
and pass `--backend boltz2:command=/path/to/venv/bin/boltz` instead of installing it into the notebook.
`molcompat features inspect` summarizes a cache (provider, counts, config, library versions).

**Use the cache offline** (reads only; a missing entry raises `CacheMiss` naming the molecule and
the command that fills it):

```python
from molcompat import CompatibilityScorer, Molecule
from molcompat.backends import CacheBackend, FeatureCache
from molcompat.layers import PhysicsLayer
from molcompat.scoring import feature_table

cache = FeatureCache("feats")  # or FeatureCache.default(), read_roots=[...] for attached datasets
physics = PhysicsLayer([CacheBackend(cache, "rdkit_strain")])  # reads, never computes
scorer = CompatibilityScorer([physics])

results = scorer.score_many([Molecule("CCCCCC", "hexane"), Molecule("CC(=O)Oc1ccccc1C(=O)O")])
names, matrix = feature_table(results)  # flat features for fitting weights
```

Cache entries are keyed by the canonical SMILES of the standardized parent (and `Target.key`), so
any spelling of a molecule finds the same entry, and by a *provider id* (`name@fingerprint`) that
changes whenever a setting that affects the numbers (model, seed, conformer count, algorithm
version) changes, so stale results are never mixed in. Layers return `features` plus an optional
veto; **no veto rules ship by default**. Add your own with
`from molcompat.layers import VetoRule` and
`BiologyLayer(..., veto_rules=[VetoRule("boltz2_iptm", min=YOUR_THRESHOLD)])`. The default physics
score ramps `rdkit_strain_median_kcal` from 1 (at 0.5 kcal/mol) to 0 (at 10); these anchors sit
near the 10th/90th percentiles (0.11 / 11.0 kcal/mol) of a 397-molecule approved-drug sample: a
loosely chosen normalization, not a fitted or physical threshold, so recalibrate on your data
(`strain_ramp=`).

**Caveat on the metabolite set:** Human-GEM is a metabolic network, so it is mostly endogenous but
also contains some xenobiotic/drug metabolism (diazepam, acetaminophen, metformin; about 4% of its
structures are approved drugs). Use `exclude_identical_metabolites=True` when scoring molecules
that are part of the reference, and curate the set if you need a strictly endogenous one.

See `CLAUDE.md` for the repository layout and development rules.
