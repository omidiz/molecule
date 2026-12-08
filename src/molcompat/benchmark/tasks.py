"""Benchmark tasks: a labelled set of molecules where ``y = 1`` means "compatible".

Every task is a binary label from a public dataset, re-oriented so that 1 is the good outcome.
They are PROXIES for compatibility, each with a caveat that is printed with the results:

* ``clintox-tox``: no clinical-trial failure for toxicity (1) vs failed for toxicity (0).
* ``clintox-approved``: FDA-approved (1) vs not approved (0).
* ``approved-withdrawn``: ChEMBL approved small molecules never withdrawn (1) vs withdrawn (0).
  The only "failure" label the ChEMBL approved-drug snapshot has is its withdrawn flag.
* ``neuro-drd2`` / ``neuro-5ht2a``: potent binder (1) vs weak binder (0) of ONE human CNS
  receptor, from ChEMBL binding data. Unlike the tasks above these carry a `Target` (UniProt
  sequence and binding-site residues), which the Biology layer scores against.
* ``csv``: your own file (``smiles`` column plus a 0/1 label column).
"""

import csv
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from pathlib import Path

import numpy as np

from molcompat.data.datasets import load_approved_drugs, load_clintox
from molcompat.data.neuro import NEURO_TARGETS, load_neuro
from molcompat.data.preprocess import RawRow, preprocess
from molcompat.data.records import MoleculeDataset
from molcompat.data.splits import scaffolds_of
from molcompat.molecule import Molecule
from molcompat.target import Target


@dataclass(frozen=True)
class TaskSpec:
    """A built-in task. ``loader(path)`` returns the dataset; a target-bound task has
    ``target_loader(path, target_path=..., **options)`` instead, returning ``(dataset, Target)``
    (the label thresholds in ``options`` are that loader's)."""

    name: str
    loader: Callable[..., MoleculeDataset] | None
    label: str
    positive_value: int  # the raw label value that means "compatible"
    description: str
    caveat: str
    target_loader: Callable[..., tuple[MoleculeDataset, Target]] | None = None


NEURO_CAVEAT = (
    "the label is potency at ONE receptor (a proxy for target compatibility, not drug-likeness "
    "or safety); ChEMBL is literature-biased, so the weak binders are mostly less-optimized "
    "analogues of the same chemotypes, and a model can learn medicinal-chemistry series instead "
    "of binding; the pChEMBL cut-off is a working default (6.0 = 1 uM), not a validated "
    "threshold; with a single target the ESM-2 target/pocket features are the same for every "
    "molecule and carry no ranking signal (only per-molecule backends such as Boltz-2 vary)"
)


TASKS: dict[str, TaskSpec] = {
    spec.name: spec
    for spec in (
        TaskSpec(
            "clintox-tox",
            load_clintox,
            "ct_tox",
            0,
            "ClinTox: no clinical-trial failure for toxicity (1) vs failed for toxicity (0)",
            "few negatives (about 100); ClinTox mixes approved drugs with trial failures that "
            "are chemically similar, so the signal is weak and the estimates are noisy",
        ),
        TaskSpec(
            "clintox-approved",
            load_clintox,
            "fda_approved",
            1,
            "ClinTox: FDA-approved (1) vs not approved (0)",
            "very few negatives (about 40); 'not approved' also covers drugs that simply never "
            "reached approval for non-chemical reasons",
        ),
        TaskSpec(
            "approved-withdrawn",
            load_approved_drugs,
            "withdrawn",
            0,
            "ChEMBL approved small molecules: never withdrawn (1) vs withdrawn (0)",
            "a withdrawal has many causes (toxicity, commercial, regulatory), and withdrawn "
            "drugs are older on average, so a model can partly learn drug age instead of toxicity",
        ),
        *(
            TaskSpec(
                f"neuro-{key}",
                None,
                "active",
                1,
                f"ChEMBL human {target.gene} ({target.protein}) binding: pChEMBL at or above the "
                "cut-off (1) vs below it (0)",
                NEURO_CAVEAT,
                target_loader=partial(load_neuro, key),
            )
            for key, target in NEURO_TARGETS.items()
        ),
    )
}


@dataclass(frozen=True)
class TaskData:
    """Molecules, labels (1 = compatible) and scaffold groups of one task."""

    name: str
    molecules: tuple[Molecule, ...]
    y: np.ndarray
    groups: tuple[str, ...]
    notes: dict
    caveat: str = ""
    description: str = ""
    target: Target | None = None  # the protein of a target-bound task (e.g. neuro-drd2)


def _finish(
    name: str, dataset: MoleculeDataset, label: str, positive_value: int, **extra: str
) -> TaskData:
    raw = dataset.labels(label)
    labelled = ~np.isnan(raw)
    keep = np.flatnonzero(labelled)
    if len(keep) == 0:
        raise ValueError(f"no molecule in {dataset.name!r} has a {label!r} label")
    y = (raw[keep] == positive_value).astype(float)
    smiles = [dataset.records[i].smiles for i in keep]
    notes = {
        "dataset": dataset.name,
        "label": label,
        "positive_value": positive_value,
        "n_dataset": len(dataset),
        "n_unlabelled_dropped": int((~labelled).sum()),
        "preprocess": dataset.report.to_dict(),
        "provenance": dict(dataset.provenance),
    }
    return TaskData(
        name,
        tuple(Molecule(s, name=dataset.records[i].name) for s, i in zip(smiles, keep, strict=True)),
        y,
        tuple(scaffolds_of(smiles)),
        notes,
        **extra,
    )


def load_task(
    name: str,
    path: str | Path | None = None,
    *,
    target_path: str | Path | None = None,
    **options: float,
) -> TaskData:
    """Load a built-in task. ``path`` points at a local raw file (offline / Kaggle Dataset).

    A target-bound task (``neuro-*``) also reads the UniProt record from ``target_path`` (default:
    find or download it) and takes the label thresholds ``active_pchembl`` / ``inactive_pchembl``
    as ``options``; the resulting `TaskData` carries the `Target`.
    """
    if name not in TASKS:
        raise ValueError(f"unknown task {name!r}; choose from {sorted(TASKS)} or use a csv")
    spec = TASKS[name]
    target = None
    if spec.target_loader is not None:
        dataset, target = spec.target_loader(path, target_path=target_path, **options)
    else:
        if target_path is not None or options:
            raise ValueError(f"task {name!r} is not target-bound: it takes no target path/options")
        assert spec.loader is not None
        dataset = spec.loader(path)
    data = _finish(
        name,
        dataset,
        spec.label,
        spec.positive_value,
        caveat=spec.caveat,
        description=spec.description,
        target=target,
    )
    if target is not None:
        data.notes["target"] = target_summary(target)
    return data


def target_summary(target: Target) -> dict:
    """A compact, JSON-able description of a target for run notes."""
    return {
        "name": target.name,
        "identifier": target.identifier,
        "key": target.key,
        "sequence_length": len(target.sequence) if target.sequence else 0,
        "n_pocket_residues": len(target.pocket_residues),
        "tags": sorted(target.tags),
    }


def load_csv_task(
    path: str | Path,
    *,
    label: str,
    smiles_column: str = "smiles",
    invert: bool = False,
    on_conflict: str = "min",
    name: str | None = None,
) -> TaskData:
    """Your own labelled molecules: a CSV with a SMILES column and a 0/1 ``label`` column.

    ``label`` is read as 1 = compatible; pass ``invert=True`` if your column marks the BAD
    outcome (e.g. ``toxic``). SMILES are standardized and de-duplicated like the built-in
    datasets; when duplicates disagree ``on_conflict`` picks ``min`` (any failure wins, the
    default) or ``max``. Conflicts are counted in the notes.
    """
    if on_conflict not in ("min", "max"):
        raise ValueError("on_conflict must be 'min' or 'max'")
    merge = {label: min if on_conflict == "min" else max}
    rows: list[RawRow] = []
    bad_label = Counter()
    path = Path(path)
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        for column in (smiles_column, label):
            if reader.fieldnames is None or column not in reader.fieldnames:
                raise ValueError(f"{path.name} has no column {column!r}; has {reader.fieldnames}")
        for index, row in enumerate(reader):
            text = (row[label] or "").strip()
            try:
                value: float | None = float(text)
            except ValueError:
                value = None
            if value not in (0.0, 1.0):
                bad_label["label is not 0/1"] += 1
                value = None
            rows.append(RawRow(str(index), None, row[smiles_column], {label: value}))
    records, report = preprocess(rows, path.stem, None, merge)  # type: ignore[arg-type]
    dataset = MoleculeDataset(path.stem, records, report, {"raw_file": path.name})
    data = _finish(name or f"csv:{path.stem}", dataset, label, 0 if invert else 1)
    data.notes["bad_labels"] = dict(bad_label)
    return data
