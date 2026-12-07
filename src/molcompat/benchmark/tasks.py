"""Benchmark tasks: a labelled set of molecules where ``y = 1`` means "compatible".

Every task is a binary label from a public dataset, re-oriented so that 1 is the good outcome.
They are PROXIES for compatibility, each with a caveat that is printed with the results:

* ``clintox-tox``: no clinical-trial failure for toxicity (1) vs failed for toxicity (0).
* ``clintox-approved``: FDA-approved (1) vs not approved (0).
* ``approved-withdrawn``: ChEMBL approved small molecules never withdrawn (1) vs withdrawn (0).
  The only "failure" label the ChEMBL approved-drug snapshot has is its withdrawn flag.
* ``csv``: your own file (``smiles`` column plus a 0/1 label column).
"""

import csv
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from molcompat.data.datasets import load_approved_drugs, load_clintox
from molcompat.data.preprocess import RawRow, preprocess
from molcompat.data.records import MoleculeDataset
from molcompat.data.splits import scaffolds_of
from molcompat.molecule import Molecule


@dataclass(frozen=True)
class TaskSpec:
    name: str
    loader: Callable[..., MoleculeDataset]
    label: str
    positive_value: int  # the raw label value that means "compatible"
    description: str
    caveat: str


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


def load_task(name: str, path: str | Path | None = None) -> TaskData:
    """Load a built-in task. ``path`` points at a local raw file (offline / Kaggle Dataset)."""
    if name not in TASKS:
        raise ValueError(f"unknown task {name!r}; choose from {sorted(TASKS)} or use a csv")
    spec = TASKS[name]
    dataset = spec.loader(path)
    return _finish(
        name,
        dataset,
        spec.label,
        spec.positive_value,
        caveat=spec.caveat,
        description=spec.description,
    )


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
