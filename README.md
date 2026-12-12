# molcompat

## MolCompat V2 · Current research

**[Start here](research/README.md) · [Architecture and diagrams](research/ARCHITECTURE.md) · [Kaggle workflow](research/KAGGLE.md) · [Decision log](research/DECISIONS.md)**

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

V2 is an open research track. [The current record](research/README.md) identifies the
question under review and whether a Kaggle run is needed. The team interprets the evidence
before choosing another step. The scoring method, inputs, targets and evaluation design
are open. V2 is a research name. The installed package remains at 1.0.0.

```mermaid
flowchart TD
    Q["Define one question"] --> E{"Which evidence is needed?"}
    E -->|Existing reports or literature| R["Review evidence and limitations"]
    E -->|New computation| S["Prepare a scoped script in GitHub"]
    S --> K["Run the script on Kaggle"]
    K --> G["Return compact outputs to GitHub"]
    G --> R
    R --> D{"Research decision"}
    D -->|Continue or revise| Q
    D -->|Pause or finish| A["Record the reason"]
```

## MolCompat V1 · implementation and results

The remainder documents V1, including its original formula and Kaggle commands.
The [V1 evidence review](research/V1-EVIDENCE.md) explains what can be carried forward.

Modular research framework for a three-layer (**Physics / Chemistry / Biology**) molecular
compatibility score and multi-objective **Pareto** optimization.

> Status: research framework. `ChemistryLayer`, the dataset pipeline and scaffold splits, the
> `PhysicsLayer` / `BiologyLayer` feature-backend architecture (offline cache + RDKit, MACE,
> ESM-2 and Boltz-2 backends), the unified `CompatibilityFormula` with data-driven fitting, and a
> scaffold-CV benchmark against QED, CNS-MPO4 and ML references are implemented. The formula's
> desirability shapes are defaults to be fitted, not validated thresholds, and the benchmark
> labels are proxies for compatibility (see below). Step 5 adds target-bound neuroscience tasks
> (ChEMBL binding data + UniProt sequence / binding site, so the Biology layer has a real target),
> Pareto ranking / hypervolume across the layer scores (`molcompat.optimization`) and a tiered
> active-learning planner (`molcompat.planner`) that is *replayed* over precomputed scores. Step 6
> runs Boltz-2 on bounded subsets so that the Biology objective varies per molecule.
>
> Version 1.0.0 means the planned Steps 1-6, the Kaggle runs behind them and the publication tables
> and figures are complete and tracked (`results/`, `artifacts/`); it does not mean the formula's
> shapes are validated thresholds. The numbers, with their caveats, are under "Results so far".

## Results so far

Everything here is read from the tracked `results/` (nothing is re-run), so each number can be
checked in the file named next to it. Steps 4 and 5 are scaffold-CV estimates (ranking metrics are
the mean over folds, 95% scaffold-cluster bootstrap intervals in brackets); Step 6 is a replay on a
biased 120-molecule subset per target. Labels are proxies for "compatible" (ClinTox toxicity / FDA
approval, approved vs withdrawn, ChEMBL binder at a working pChEMBL cut-off), and the formula's
shapes are fitted working values, not validated thresholds.

**Step 4 (v3 = anchored identity-link selection), ROC-AUC**, `results/step4_v3_benchmark/summary.md`:

| task | formula | QED | CNS-MPO4 | logreg | gbm |
|---|---|---|---|---|---|
| clintox-tox | 0.604 [0.530, 0.676] | 0.559 | 0.552 | 0.689 | 0.660 |
| clintox-approved | 0.659 [0.542, 0.753] | 0.569 | 0.581 | 0.749 | 0.685 |
| approved-withdrawn | 0.640 [0.608, 0.687] | 0.392 | 0.387 | 0.666 | 0.691 |

- v3 recovers +0.040 to +0.048 ROC-AUC over v2 (0.556 / 0.611 / 0.600) and its point estimates lie inside
  the v1 intervals (0.621 / 0.663 / 0.651). v1, v2 and v3 are separate runs, so these are not paired.
- Against QED and CNS-MPO4 the formula is clearly better only on approved-withdrawn (paired
  +0.248 [+0.187, +0.360] and +0.253 [+0.200, +0.349]; both baselines rank *below* chance there).
  On the two ClinTox tasks the paired intervals include 0.
- The formula does **not** beat the learned baselines: logreg is better on clintox-tox (paired
  formula - logreg -0.086 [-0.134, -0.028]) and clintox-approved (-0.090 [-0.173, -0.010]), gbm on
  clintox-tox (-0.056 [-0.111, -0.002]) and approved-withdrawn (-0.050 [-0.076, -0.010]). It is the
  interpretable score, not the best ranker.
- Ablations (`results/paper/ablation_groups.md`, paired, variant minus full formula): dropping
  Physics changes ROC-AUC by +0.025 [-0.018, +0.056], +0.031 [-0.009, +0.083] and +0.004
  [-0.008, +0.012]; dropping the metabolite features by +0.018, +0.002 and +0.009 (only the last
  excludes 0, at [+0.000, +0.017]). So the Physics features show **no measurable benefit** for
  these linear toxicity / approval labels (the point estimates even favour dropping them), and the
  ranking signal there comes from the Chemistry-layer descriptors. No chemistry-only or
  physics-only variant was run, so this says nothing about what Physics could add on other labels.

**Step 5 (DRD2 / 5-HT2A pools of 1000), ROC-AUC**, `results/step5_planner/summary.md`: formula
0.612 [0.567, 0.658] / 0.648 [0.597, 0.698]; logreg 0.655 / 0.626; gbm 0.655 / 0.663; QED 0.412 /
0.546; CNS-MPO4 0.392 / 0.477. With one target the ESM-2 Biology objective is constant, so these
fronts have two varying objectives (Chemistry, Physics). Planner replay at 20% of the pool: on
5-HT2A `planner:hvi` and `planner:pareto` recall 0.71 of the true front, the same as the
cheap-only ranking (0.71) and far above random sampling (0.23); on DRD2 they recall 0.60 against
0.80 for cheap-only (and 0.21 for random sampling), with hypervolume ratio 0.999 against 0.643.

**Fingerprint baselines (CPU only, Kaggle run `results/kaggle_runs/20261211T094211Z_baselines.json`)**,
`results/fingerprint_baselines/summary.md`: ECFP4 (Morgan radius 2, 2048 bits) on the same molecules,
the same seed-0 5 scaffold folds and the same bootstrap resamples as the tracked runs (alignment
verified before pairing on all five tasks; the tracked formula is read back, not refitted). ROC-AUC
with 95% intervals, and the paired difference formula minus method (* = interval excludes 0; no
multiplicity correction):

| task | formula | ecfp4-logreg | formula - ecfp4-logreg | tanimoto-nn | formula - tanimoto-nn |
|---|---|---|---|---|---|
| clintox-tox | 0.604 | 0.683 [0.604, 0.741] | -0.079 [-0.147, +0.004] | 0.614 [0.554, 0.691] | -0.011 [-0.114, +0.074] |
| clintox-approved | 0.659 | 0.711 [0.601, 0.789] | -0.052 [-0.147, +0.033] | 0.653 [0.570, 0.746] | +0.006 [-0.149, +0.140] |
| approved-withdrawn | 0.640 | 0.705 [0.669, 0.740] | -0.065 [-0.097, -0.010] * | 0.520 [0.489, 0.589] | +0.120 [+0.066, +0.159] * |
| neuro-drd2 | 0.612 | 0.710 [0.668, 0.752] | -0.097 [-0.146, -0.048] * | 0.684 [0.644, 0.724] | -0.072 [-0.118, -0.027] * |
| neuro-5ht2a | 0.648 | 0.785 [0.742, 0.824] | -0.137 [-0.193, -0.083] * | 0.763 [0.716, 0.808] | -0.116 [-0.181, -0.052] * |

- A plain ECFP4 logistic regression has a higher ROC-AUC than the formula on all five tasks; the
  paired interval excludes 0 on approved-withdrawn, DRD2 and 5-HT2A. On the two ClinTox tasks it
  includes 0 (clintox-tox only just: up to +0.004). The formula is the interpretable score, not the
  best ranker, and on the neuro tasks a structural fingerprint ranks clearly better.
- Nearest-active Tanimoto beats the formula on both neuro tasks (excludes 0). On clintox-tox /
  clintox-approved it is indistinguishable from it. Its +0.120 on approved-withdrawn is not a
  win for the formula: label 1 (approved) is the majority class there, so `tanimoto-nn` measures
  similarity to the majority and sits near chance (0.520); the same holds for ClinTox.
- These are SMILES-only baselines on scaffold folds, which keep a scaffold on one side of a split
  but not close analogues with another scaffold, so they may flatter similarity methods. The neuro
  pools are the 1000-molecule Step 5 samples. The ECFP4 model was not compared with the
  descriptor `logreg` in a paired test.

**Step 6 (Boltz-2 on a bounded subset, two Tesla T4s)**, `results/step6_boltz2/summary.md`: 120
complexes per target, 6.2 h (DRD2) and 6.4 h (5-HT2A) of wall clock including the seed phase; one
shared MSA file per target was collected (`environment.json`, `boltz_msa`); 239 of the 240
complexes produced features (one DRD2 pair failed and is cached as a failure, hence n=119 there). ROC-AUC against the binder label,
**directional** (a lower-is-better feature is negated, so above 0.5 always means signal; the
affinity value's *plain* ROC-AUC is 0.145 / 0.116, which is a strong signal read the wrong way
round, not a weak one), `results/paper/boltz2_signal.md`:

| feature | DRD2 all subset | DRD2 controls (22 / 8) | 5-HT2A all subset | 5-HT2A controls (26 / 4) |
|---|---|---|---|---|
| `affinity_pred_value` (lower = tighter) | **0.855** | **0.875** | **0.884** | **0.875** |
| `affinity_probability_binary` | 0.706 | 0.858 | 0.794 | 0.683 |
| `ipTM` | 0.459 | 0.591 | 0.581 | 0.760 |
| `complex_ipLDDT` | 0.401 | 0.494 | 0.556 | 0.490 |
| `confidence_score` | 0.475 | 0.528 | 0.560 | 0.654 |

- The affinity value has the highest point estimate in every column and is clearly above ipTM and
  ipLDDT on the full subset. The controls (random molecules chosen without labels) are the
  unbiased rows, but they hold only 8 and 4 non-binders, so their 0.875 values are imprecise: on
  DRD2 the binary affinity probability (0.858) is as good, and on 5-HT2A ipTM (0.760) is not
  distinguishable from 0.875.
- With 95% stratified-bootstrap intervals (`results/paper/boltz2_intervals.md`; molecules are
  resampled one by one, not by scaffold, so they are probably too narrow): the affinity value minus
  ipTM, paired on the same resamples, is +0.40 [+0.23, +0.56] (DRD2) and +0.30 [+0.13, +0.47]
  (5-HT2A) on the full subsets, but only +0.28 [-0.01, +0.57] and +0.12 [-0.17, +0.40] on the
  controls, whose intervals include 0. That table shows 0.885 where the table above shows 0.884 for
  the 5-HT2A full-subset affinity value: the exact value is 0.88453, the signal file stores 0.8845,
  and rounding that a second time gives 0.884.
- Pareto fronts of the three-objective replay (in-sample, formula fitted on the subset's own
  labels): the DRD2 front has 7 members, all binders (7/7), but 86% of the subset are binders, so
  roughly a third of random 7-member picks would be all binders too; the 5-HT2A front has 19
  members, 15 of them binders (79%, against 85% in the subset). The fronts are spread along the
  Boltz-2 Biology objective (DRD2 0.608-1.000, 5-HT2A 0.376-0.998 among front members) while the
  Physics objective is almost flat there (0.997-1.000 and 0.968-0.982).
- Planner replay at 60% of the subset evaluated (3 seeds): on DRD2 (front 7) `planner:hvi` and
  `planner:pareto` recall 0.90 ± 0.07, cheap-only 1.00, random acquisition 0.33 ± 0.18, random
  sampling 0.59 ± 0.16. On 5-HT2A (front 19) `planner:hvi` recalls 0.75 ± 0.02, cheap-only 0.74,
  `planner:pareto` 0.67 ± 0.14, random acquisition 0.65 ± 0.02, random sampling 0.57 ± 0.11. That is
  a tie with cheap-only, not a win (a difference of 0.01 is a fifth of one front member), and
  cheap-only is ahead at 20% and 40% of the budget; it is also favoured by construction, because
  the subset is the top of the cheap ranking. What the replay supports is that the planner and
  cheap-only both recover the front far faster than random sampling, not that the scores predict
  activity.

## Install

```bash
pip install -e ".[dev]"        # local development (adds pytest, ruff, RDKit)
pip install -e ".[chem]"       # RDKit only (chemistry layer, dataset pipeline, RDKit strain)
pip install -e ".[parquet]"    # pyarrow, for the parquet feature cache (jsonl needs nothing)
pip install -e ".[fit,ml]"     # scipy (formula fitting) + scikit-learn (logreg/GBM references)
pip install -e ".[symbolic]"   # optional PySR hook (also needs Julia; not tested against real PySR)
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

```bash
molcompat data prepare neuro_drd2       # human DRD2 binders vs. non-binders (ChEMBL; see below)
molcompat data prepare neuro_5ht2a      # human 5-HT2A, likewise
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

| backend | layer | scope | needs | status |
| --- | --- | --- | --- | --- |
| `rdkit_strain` | physics | molecule | RDKit (CPU) | **ran on Kaggle**: 4339 molecules |
| `mace` | physics | molecule | torch, `mace-torch`, ASE (GPU) | **ran on Kaggle**: MACE-OFF23 `medium` only, 4339 molecules |
| `esm2` | biology | target | torch, transformers | **ran on Kaggle**: the 650M model, 2 targets |
| `boltz2` | biology | pair | `boltz` CLI in its own venv, GPU, weights | **ran on Kaggle** (two Tesla T4s): 240 complexes, Step 6 only |

"Ran" is read from the tracked caches (`artifacts/cache/<backend>/`; each manifest holds the
config and library versions) and run records (`results/kaggle_runs/*.json`,
`results/*/environment.json`). The unit tests never load a real model (they inject fakes or a fake
`boltz` script), so `pytest` exercises none of these real paths.

- `rdkit_strain`: 4339 molecules (what the Step 4 and Step 5 runs needed), 4295 with features and
  44 cached per-molecule failures (18 too many unspecified stereocentres, 16 without MMFF94
  parameters, 5 over the 120 s embedding budget, 5 with no embeddable stereoisomer). RDKit 2026.09.3,
  30 ETKDG conformers, seed 42.
- `mace`: the same 4339 molecules, 4208 with features and 131 cached failures (88 net-charged
  molecules and 17 with elements MACE-OFF23 does not cover, the rest stereo / embedding / MMFF94
  failures). MACE-OFF23 `medium`, float64, no relaxation, mace-torch 0.3.17, ASE 3.30.0, torch
  2.11.0+cu130. Only `medium` has tracked results.
- `esm2`: `facebook/esm2_t33_650M_UR50D` (float32, transformers 5.20.2), one row for each target
  used, DRD2 (P14416) and 5-HT2A (P28223).
- `boltz2`: 120 molecules for each of DRD2 and 5-HT2A (the biased Step 6 subsets); 239 complexes
  have features and one DRD2 pair is a cached failure (Boltz wrote no affinity file). Isolated
  venv, a seed phase then one worker per GPU, the public MSA server (one MSA per target, reused),
  1 diffusion sample, seed 0. The Boltz version installed in that venv is not recorded in the
  tracked files (the adapter follows the 2.0.3 source).
- No tracked real run: the batch-failure fallback of `boltz2` after a real crash, a single-GPU
  Step 6 run, `--no-warm`, MACE-OFF23 `small` / `large`, and ESM-2 for any other target.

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

## The unified formula, fitting and benchmark

`CompatibilityFormula` maps each raw layer feature to a desirability in [0, 1] (`Sigmoid` for
monotone features, `Gaussian` for Goldilocks ones), combines a layer's features by a weighted
geometric mean, and combines the layers **that have features for that molecule** by another
weighted geometric mean (weights renormalized), so it works with all three layers on Kaggle or
with chemistry plus CPU RDKit physics locally. A `VetoGate` (`off` / `soft` / `hard`) multiplies
the total by `exp(-penalty * n_vetoing_layers)` (soft), zeroes it (hard) or only reports. Scores
from different layer subsets are on different scales and are not comparable with each other.

```python
from molcompat import CompatibilityScorer
from molcompat.formula import CompatibilityFormula

formula = CompatibilityFormula.load("formula.json")  # written by `molcompat train`
scorer = CompatibilityScorer(layers, formula=formula)  # total = the formula's score
```

`molcompat train` runs the benchmark and fits the final formula; `molcompat evaluate` scores a
saved formula on a task and flags it as **in-sample** if it saw those molecules:

```bash
molcompat train --task clintox-tox --folds 5 --jobs -1 --out results/clintox-tox
molcompat train --csv mine.csv --label ok --methods qed,cns_mpo4,formula,logreg,gbm
molcompat train --task clintox-tox --physics rdkit_strain      # add the CPU physics layer
molcompat evaluate --task clintox-approved --formula results/clintox-tox/formula.json
```

Tasks: `clintox-tox`, `clintox-approved`, `approved-withdrawn` (ChEMBL approved drugs; its only
"failure" label is the withdrawn flag) or your own CSV; label 1 always means compatible. They are
**proxies**: ClinTox has only about 100 / 40 negatives and a weak chemical signal, and a
withdrawal has many non-toxicity causes and a drug-age confound. Methods: `prevalence` (base
rate), `qed`, `cns_mpo4`, `formula`, and the ablations `formula-hard` (hard veto),
`formula-baseline` (the Step 4 v2 link), `formula-no-physics`, `formula-no-metabolites` (the same
formula without that feature group, compared with `formula` by paired differences), `logreg`,
`gbm`, `symbolic`.

The fit is a weighted log loss with a shrinkage penalty, and three choices matter for how well the
interpretable formula can follow the data (all chosen only by the inner CV, never on a test fold):
the **link** (default: the identity link `P = total`, the original Step 4 v1 model;
`--baseline-link` gives `P = r * total / (1 + r * total)` with a fitted baseline odds `r`, the
Step 4 v2 model), the **weight penalty** (`--weight-penalties`, a multiple of `l2`: how strongly
layer-internal weights are pulled towards equal, so a few strong features may dominate) and the
**directions** (`--directions strict|free|both`: whether a sigmoid keeps the up/down prior of its
default shape or learns its sign). Widths are bounded so an unused Gaussian cannot become flat and
dilute the layer; `--l2-grid` sets the shape-penalty grid. The report lists each fitted feature's
effect.

*Why the default went back to the identity link (Step 4 v2 regression).* Step 4 v2 lost 0.05-0.06
ROC-AUC on the three rare-class tasks. The cause was the combination of the baseline link and the
log-loss selection over a 28-candidate grid: with a free offset a flat formula and an informative
one have almost the same log loss (both predict the base rate), differences are a few thousandths
of a nat, and the minimum is mostly noise (and often over-regularized). Now the identity link makes
log loss informative again, the grid brackets the value v1 always chose, and the Step 4 v1
setting is an *incumbent*: another candidate replaces it only if its per-row out-of-fold log-loss
advantage exceeds two standard errors (`--selection`, `--no-anchor`). A monotone Platt map
`sigmoid(a + k*log total)` fitted on the inner out-of-fold predictions is available as `--calibrate`
(it cannot change the ranking); it is off by default because on synthetic fixtures it made log loss
and ECE worse under the identity link. Everything uses training rows only.
On synthetic rare-class fixtures (never real results) the fixed method ranks like v1 (ROC-AUC
within 0.01, and identical whenever it keeps the incumbent) and 0.03-0.07 ROC-AUC better than v2
in the weak-signal regimes; it does **not** beat v1 there. In a strong-signal regime (ROC-AUC
about 0.88) v2's baseline link was better (about +0.017 ROC-AUC, lower log loss) and the fixed
method only matched v1. The real effect was measured by re-running Step 4 on Kaggle (the
ablation methods `formula-baseline`, `formula-no-physics`, `formula-no-metabolites` are in the
default method list): v3 gives ROC-AUC 0.604 / 0.659 / 0.640 against v2's 0.556 / 0.611 / 0.600
(see "Results so far").
Human-GEM metabolite-likeness features (`chemistry.metabolite_*`, identical metabolites excluded)
are part of the Chemistry layer of every benchmark unless `--no-metabolites` is given.

How it is evaluated: nested **Murcko-scaffold** cross-validation (`scaffold_kfold`, no scaffold in
two folds, a guard re-checks it); every hyperparameter (formula `l2`, logistic `C`, GBM grid) is
chosen by an inner scaffold CV inside the training fold only. Reported are ROC-AUC and PR-AUC
(compatible *and* incompatible class), Brier, log loss, ECE and a reliability table, each with a
scaffold-cluster bootstrap interval, the per-fold mean and standard deviation, and *paired*
differences against the formula. Ranking metrics are averaged over folds (pooling the predictions
of different fold models would rank by fold offset); calibration metrics are pooled; QED and
CNS-MPO4 are Platt-recalibrated on the training fold for the calibration columns. Read the paired
intervals: with a few dozen negatives, a difference whose interval contains 0 is not a result.

`molcompat.formula.symbolic` is a thin hook for equation discovery with PySR (a ranking score, then
calibrated like QED). It is only tested with a fake regressor; PySR itself was never run.

## Neuroscience targets, Pareto optimization and the tiered planner

**Target-bound tasks.** `neuro-drd2` and `neuro-5ht2a` (`molcompat train --task neuro-drd2`) label
molecules by their ChEMBL binding data against ONE human target: median pChEMBL of binding
measurements (Ki / Kd / IC50 with `=` relation, no validity flag, no duplicate flag) at or above
`--active-pchembl` (working default 6.0, **not** a validated threshold) is a binder (label 1); below
`--inactive-pchembl` (default: the same cut) a non-binder; between the two, the molecule is dropped
and counted. Every rejected measurement and every dropped molecule is counted in the report. The
UniProt record supplies the sequence and the annotated "Binding site" residues
(`Target.pocket_residues`), tagged `cns`, and ChEMBL's own target-to-UniProt mapping is checked so a
wrong accession pair fails instead of pairing a protein with another protein's ligands. Offline:
`--path` (ChEMBL snapshot) and `--uniprot-path`; snapshots written by the first download can be
attached as a Kaggle Dataset.

*Caveat:* with a single target the ESM-2 target features are the same for every molecule, so the
fitter drops them and the Biology layer carries no per-molecule signal; only a pair backend
(Boltz-2) varies, and it is slow (use `--max-molecules` for a seeded subsample). The planner report
says when an objective is constant.

**Pareto ranking** (`molcompat.optimization`, all objectives maximized by default): `pareto_ranking`
(non-dominated sorting, crowding distance, NSGA-II order), `nsga2_select`, exact `hypervolume`,
`hypervolume_contributions` and `hypervolume_improvement`, e.g. over the per-layer scores of a
fitted formula (`formula.layer_scores(columns)`). The hypervolume reference defaults to 0 for scores
in [0, 1].

**Tiered planner** (`molcompat.planner`): the Chemistry score is cheap and known for every molecule,
the Physics / Biology scores are expensive. `run_planner` screens the pool by Chemistry, trains a
bootstrap-ensemble surrogate (ridge, or extra trees) of the expensive scores on the cheap features,
and evaluates batches chosen by a Pareto (NSGA-II over mean + beta * std), hypervolume-improvement,
uncertainty or random acquisition, recording after every round the compute spent and, when the truth
is known, Pareto recall / precision and the hypervolume ratio, plus the surrogate's own error and
interval coverage. `run_replay` replays it against precomputed scores, next to random sampling and
cheap-only screening, and reports the compute saved at a given recall. This is a REPLAY: it measures
how much of the Pareto front of THESE scores is recovered for a share of the compute, not that the
scores predict activity (the objectives come from a formula fitted on the pool's own labels, so they
are in-sample). `run_planner(oracle=...)` accepts a live oracle (a function that runs MACE / Boltz-2
on the chosen rows), but the script does not wire one in.

## Kaggle: run the full benchmark and send results back

Heavy runs happen on Kaggle, not locally. In a notebook with Internet on (add a Kaggle Secret
`GITHUB_TOKEN`, fine-grained to this repo with Contents read/write, and attach it to the notebook):

```python
!git clone https://github.com/omidiz/molecule.git && cd molecule && \
    pip install -q -e ".[chem,fit,ml,parquet]"
!cd molecule && python scripts/run_step4_kaggle.py --dry-run      # the plan: shards, workers, GPUs
!cd molecule && python scripts/run_step4_kaggle.py                # everything
!cd molecule && python scripts/kaggle_push_results.py             # push eligible results/ and artifacts/
```

`run_step4_kaggle.py` precomputes Physics features with one worker process per CPU core
(`os.cpu_count()`; `rdkit_strain`) and, when a GPU exists, one worker per GPU (a dual T4 gets
two, each pinned with `CUDA_VISIBLE_DEVICES` and given its share of the molecules; `mace` is added
automatically, ESM-2 / Boltz-2 with `--biology` and `--targets-file`), then runs all three tasks
with the cross-validation folds spread over every core, reading features from the cache only.
It is resumable (a re-run skips whatever any shard already holds) and writes small files to
`results/step4_benchmark/`: per task `report.md`, `benchmark.json`, `summary.csv`,
`oof_predictions.csv`, `formula.json`, `run.json`, plus `summary.md` and `environment.json`
(hardware, timings, skipped backends). Feature caches stay in the cache directory, outside git.

`kaggle_push_results.py` commits eligible changes in `results/` and `artifacts/` by default.
It pushes the current branch and can rebase on remote changes. It never force-pushes.
Use `--dry-run` to preview the files and `--no-artifacts` to limit the scope to results.
The script skips files over the per-file limit with a warning and checks the total size,
file formats and secrets before committing. The token is passed to git through its
environment, never on a command line, in `.git/config` or in any output. If you cloned with a
token in the URL, run `git remote set-url origin https://github.com/omidiz/molecule.git` first.
`.gitignore` tracks those lightweight formats under `results/` and ignores weights, datasets and caches.

**One command, everything tracked** (`scripts/kaggle_run.py`): it checks the setup (imports, GPUs,
token), runs the stages in order, exports the new feature rows and dataset snapshots into the
repository's `artifacts/` and pushes `results/` + `artifacts/` (files over 25 MB are skipped with a
warning; weights, logs and raw Boltz MSA / CIF are never tracked):

```python
!cd molecule && python scripts/kaggle_run.py --stage all --dry-run   # the plan for every stage
!cd molecule && python scripts/kaggle_run.py --stage step4           # or step5, step6, all
```

`--stage baselines` is a fifth, CPU-only stage that is not part of `all`: ECFP4 + logistic
regression and nearest-active Tanimoto on the tracked Step 4 v3 / Step 5 scaffold folds (it reads
their `oof_predictions.csv`; no dataset, GPU or feature cache), paired against the tracked formula
into `results/fingerprint_baselines/`. It checks that the rebuilt folds are the benchmark's before
it fits anything. **Status: run on Kaggle (143.6 s on 4 CPU workers); results in `results/fingerprint_baselines/`.**

```python
!cd molecule && python scripts/kaggle_run.py --stage baselines --dry-run   # plan + alignment check
!cd molecule && python scripts/kaggle_run.py --stage baselines             # fit, rebuild results/paper, push
```

`artifacts/cache/<backend>/shards/shard_<step>/...` holds compact feature caches (`rdkit_strain`,
`mace`, `esm2`, scalar `boltz2` features; immutable per-step files, only new rows are exported) and
`artifacts/snapshots/` the compact dataset snapshots (ClinTox, ChEMBL approved drugs, DRD2 / 5-HT2A
activities, UniProt). Every runner reads them (and `/kaggle/input/datasets/<user>/<slug>/`
attachments) before computing anything and copies the snapshots into the working cache before the
loaders run, so a fresh notebook neither recomputes features nor re-downloads from ChEMBL (whose
fetching also resumes and retries on transient errors). Stages exit 0 (ok), 1 (a stage failed),
2 (setup failed) or 3 (push failed); a `--smoke` run is never exported or pushed.

**Step 5** (`scripts/run_step5_kaggle.py`) does the same for the neuroscience tasks and then
replays the planner: it precomputes Physics once for the union of the molecules and Biology per
target (each in its own cache root), trains `neuro-drd2` / `neuro-5ht2a` from the cache, replays the
planner on the per-layer scores of the final formula (acquisition x seed runs spread over every
core) and writes `results/step5_planner/` (per task: benchmark files, `planner.json`,
`planner_curves.csv`, `planner_curve.svg`, `planner_report.md`, `pareto_front.csv`; plus
`summary.md`, `environment.json`):

```python
!cd molecule && python scripts/run_step5_kaggle.py --dry-run      # the plan and what the caches hold
!cd molecule && python scripts/run_step5_kaggle.py --max-molecules 3000    # DRD2 + 5-HT2A
!cd molecule && python scripts/run_step5_kaggle.py --boltz2 --max-molecules 500   # per-molecule Biology
!cd molecule && python scripts/kaggle_push_results.py
```

**Step 6** (`scripts/run_step6_boltz2_kaggle.py`) makes the Biology objective vary per molecule:
Boltz-2 is far too slow for a pool, so it runs on a bounded subset (default 120 molecules per
target, `--n-molecules`) of `neuro-drd2` / `neuro-5ht2a`: the top of the cheap (Chemistry +
Physics) Pareto ranking under the Step 5 formula plus 25% random controls, chosen without looking
at labels (`--max-molecules 1000` is the pool whose Physics Step 5 cached; nothing is computed for
the pool, Physics is only read from the caches, and `rdkit_strain` / MACE run for the subset
only). Boltz-2 runs in an isolated virtualenv (`--boltz-cmd /path/to/boltz`, or
`--boltz-venv DIR` / `--auto-venv` to create `/tmp/boltz_venv`; on Kaggle's Python 3.13 that is a
Python 3.12 venv built with `uv`; the notebook's numpy>=2 / mace-torch stack is never touched). On a
T4, `--no_kernels` is added when this boltz lists it (`--boltz-kernels auto|on|off`).
`--boltz-msa-server` asks the public MSA server ONCE per target (the sequences leave the machine)
and reuses that MSA for every ligand; `--boltz-msa-dir` keeps it for later runs. Only the compact
scalar features reach the tracked cache, and the planner is replayed with three real objectives. Results: `results/step6_boltz2/<task>/`
(`selection.csv`, `boltz2_features.csv`, `boltz2_signal.csv`, `objectives.csv`, the benchmark files,
`planner.*`, `pareto_front.csv`). The subset is a *biased* sample, so its benchmark numbers are not
estimates for the pool and the planner replay is in-sample. The unit tests use a fake `boltz`
executable; the real path ran on Kaggle (two T4s, one target per run: `--targets drd2`, later
`--targets 5ht2a` with the same `--out`, which merges the two). `boltz2_signal.csv` carries each
feature's direction, the directional and the plain ROC-AUC and the class counts;
`python scripts/run_step6_boltz2_kaggle.py --refresh-reports --out results/step6_boltz2` rewrites it
and `summary.md` from the tracked `boltz2_features.csv` (nothing is recomputed).

**Publication artifacts** (`scripts/build_paper_artifacts.py`, offline, reads the tracked
`results/`): `results/paper/` gets the master benchmark table over all five tasks (95% scaffold
bootstrap intervals), the formula-version table (v1 / v2 / v3) and the paired feature-group
ablation table (no Physics, no metabolites, baseline link, hard veto), each as Markdown and
LaTeX; SVG + PDF figures of the planner efficiency curves (Pareto recall and hypervolume ratio vs.
compute fraction) and of the 2D / 3D Pareto fronts with the top candidates highlighted
(`top_candidates_*.md`, SMILES in code spans so `[C@H]` / `[N+]` are not read as links); the
Boltz-2 signal table (`boltz2_signal.md`, directional and plain ROC-AUC with class counts); the
paired differences of the formula against QED, CNS MPO4, logistic regression and gradient boosting
(`paired_baselines.md`, from the paired intervals stored in each `benchmark.json`; once
`results/fingerprint_baselines/` exists, the master and paired tables also carry the two ECFP4
baselines); the Boltz-2
signal table with 95% stratified-bootstrap intervals and the paired affinity-minus-ipTM difference
(`boltz2_intervals.md`; the one computation in the build: a seeded bootstrap over the tracked
`boltz2_features.csv`, checked against `boltz2_signal.csv`); and an `index.md` that lists the sources and the caveats (in-sample
replays, constant Step 5 Biology objective, biased Step 6 subset). A table or figure whose input
is missing is skipped and listed. The 3-D Pareto plots start each axis at the 5th percentile of the
candidates (every front member stays inside the box) and say on the figure how many dominated
candidates fall outside it. `pip install -e ".[paper]"` for matplotlib.

Everything on Kaggle goes through one entry point, which also rebuilds `results/paper/` and pushes:

```python
!cd molecule && python scripts/kaggle_run.py --stage step6 --step6-args "--max-molecules 1000 --auto-venv --boltz-msa-server"
!cd molecule && python scripts/kaggle_run.py --stage migrate --dry-run   # what attached caches would move into artifacts/
!cd molecule && python scripts/kaggle_run.py --stage migrate             # ...then do it, once; the attachments can go
```

Notebook outputs attached to a notebook (`/kaggle/input/notebooks/<user>/<slug>/cache/step4`, `.../step5`,
and the snapshot JSON / CSV files directly under `.../cache/`) are read like Datasets
(`/kaggle/input/datasets/<user>/<slug>/`); a stage run exports their rows and snapshots into
`artifacts/` too (`--no-export-attached` to skip), so one run retires the attachments for good.

Reliability on Kaggle: ChEMBL / UniProt / dataset downloads retry transient HTTP 5xx and network
errors with exponential backoff (a mid-pagination 500 no longer kills a run); model weights (MACE,
ESM-2, Boltz-2) are fetched once in the main process before the GPU workers start, so the two T4
workers never race to download the same file (a backend whose weights cannot be fetched is skipped
with the reason, one that cannot be pre-fetched runs as a single worker); and feature caches
attached under `/kaggle/input/...` (for example `molcompat-step4-cache/cache`) are discovered and
read automatically, so nothing already computed is computed again (`--attached-cache DIR` adds
more; `--dry-run` shows how much is reused). Heavy runs belong on Kaggle: verification here is
offline `pytest` on tiny fixtures.

Verified on real hardware (Kaggle, owner-reported and recorded in `results/`): the isolated `boltz`
venv via `uv` + Python 3.12, `--no_kernels` on a T4, the seed phase followed by one Boltz-2 worker
per GPU on two T4s, and one shared MSA file collected through the MSA server, for both targets.
Not verified from this repository: the MACE and ESM-2 paths (their rows come from Kaggle runs), the batch-failure fallback of
`boltz2` on a real crash (never observed), a single-GPU Step 6 run, the real ChEMBL / UniProt
downloads from this repository, the Kaggle `/kaggle/input` mounts (faked with temporary
directories in the tests), and any full-size real-data run from this repository (only synthetic
pools and tiny fixtures here). The formula-selection fix was verified on synthetic fixtures first,
then on the Step 4 v3 run above.
