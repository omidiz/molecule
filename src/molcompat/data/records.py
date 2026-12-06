"""Plain-Python containers for datasets (no pandas needed; `to_rows()` feeds a DataFrame)."""

import csv
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from molcompat.molecule import Molecule

Label = int | float | str | None


@dataclass(frozen=True, eq=False)
class MoleculeRecord:
    """One standardized molecule with its source id and dataset-specific labels."""

    smiles: str  # standardized, canonical (see molcompat.chem.standardize)
    source: str
    source_id: str | None = None
    name: str | None = None
    labels: Mapping[str, Label] = field(default_factory=dict)

    def to_molecule(self) -> Molecule:
        return Molecule(self.smiles, name=self.name)


@dataclass
class PreprocessReport:
    """Accounting for a preprocessing run: ``n_input == n_kept + sum(dropped.values())``."""

    source: str
    n_input: int
    n_kept: int
    dropped: dict[str, int]  # reason -> count; includes "duplicate"
    label_conflicts: dict[str, int] = field(default_factory=dict)  # label -> disagreeing duplicates

    def to_dict(self) -> dict:
        return {
            "source": self.source,
            "n_input": self.n_input,
            "n_kept": self.n_kept,
            "dropped": dict(sorted(self.dropped.items())),
            "label_conflicts": dict(sorted(self.label_conflicts.items())),
        }


@dataclass
class MoleculeDataset:
    name: str
    records: list[MoleculeRecord]
    report: PreprocessReport
    provenance: dict[str, str] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.records)

    def __iter__(self) -> Iterator[MoleculeRecord]:
        return iter(self.records)

    @property
    def smiles(self) -> list[str]:
        return [r.smiles for r in self.records]

    def molecules(self) -> list[Molecule]:
        return [r.to_molecule() for r in self.records]

    def labels(self, name: str, default: float = float("nan")) -> np.ndarray:
        """One numeric label column as a float array (``default`` where missing)."""
        values = [r.labels.get(name) for r in self.records]
        return np.asarray([default if v is None else float(v) for v in values], dtype=float)

    def subset(self, indices: Sequence[int]) -> "MoleculeDataset":
        return MoleculeDataset(
            self.name, [self.records[i] for i in indices], self.report, dict(self.provenance)
        )

    def to_rows(self, extra: Mapping[str, Sequence] | None = None) -> list[dict]:
        """Flat dicts (``smiles, source, source_id, name, <labels>, <extra columns>``)."""
        extra = extra or {}
        for column, values in extra.items():
            if len(values) != len(self.records):
                raise ValueError(
                    f"extra column {column!r} has {len(values)} values, need {len(self)}"
                )
        rows = []
        for i, r in enumerate(self.records):
            row = {"smiles": r.smiles, "source": r.source, "source_id": r.source_id, "name": r.name}
            row.update(r.labels)
            row.update({column: values[i] for column, values in extra.items()})
            rows.append(row)
        return rows

    def to_csv(self, path: str | Path, extra: Mapping[str, Sequence] | None = None) -> Path:
        path = Path(path)
        rows = self.to_rows(extra)
        columns = ["smiles", "source", "source_id", "name"]
        for row in rows:
            columns.extend(c for c in row if c not in columns)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, restval="")
            writer.writeheader()
            writer.writerows({k: "" if v is None else v for k, v in row.items()} for row in rows)
        return path
