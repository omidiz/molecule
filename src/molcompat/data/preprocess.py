"""Standardize, validate and de-duplicate raw rows into `MoleculeRecord`s."""

from collections import Counter
from collections.abc import Callable, Iterable, Mapping
from dataclasses import replace
from typing import NamedTuple

from molcompat.chem.standardize import StandardizeConfig, standardize
from molcompat.data.records import Label, MoleculeRecord, PreprocessReport

DUPLICATE = "duplicate"
MergeFn = Callable[[Label, Label], Label]


class RawRow(NamedTuple):
    """One unprocessed source row."""

    source_id: str | None
    name: str | None
    smiles: str | None
    labels: Mapping[str, Label]


def _merge_labels(
    kept: Mapping[str, Label], new: Mapping[str, Label], merge: Mapping[str, MergeFn]
) -> tuple[dict[str, Label], list[str]]:
    """Merge a duplicate's labels into the kept record's: fill gaps, and where both are set
    and disagree, apply that label's ``merge`` function (default: keep the first value).
    Returns ``(merged, names of disagreeing labels)``."""
    merged = dict(kept)
    conflicts: list[str] = []
    for key, value in new.items():
        old = merged.get(key)
        if old is None:
            merged[key] = value
        elif value is not None and value != old:
            conflicts.append(key)
            if key in merge:
                merged[key] = merge[key](old, value)
    return merged, conflicts


def preprocess(
    rows: Iterable[RawRow],
    source: str,
    config: StandardizeConfig | None = None,
    merge: Mapping[str, MergeFn] | None = None,
) -> tuple[list[MoleculeRecord], PreprocessReport]:
    """Standardize every row; drop failures and duplicates (by canonical SMILES), keeping input
    order. Nothing is dropped silently: the report counts every drop reason.

    ``merge`` says how a label is combined when duplicates disagree, e.g. ``max`` for a flag
    that must survive if set on any duplicate (``{"ct_tox": max}``), ``min`` for a first-approval
    year. Labels without a rule keep the first value. Disagreements are counted per label.
    """
    config = config or StandardizeConfig()
    merge = merge or {}
    kept: dict[str, MoleculeRecord] = {}
    dropped: Counter[str] = Counter()
    conflicts: Counter[str] = Counter()
    n_input = 0
    for row in rows:
        n_input += 1
        result = standardize(row.smiles, config)  # type: ignore[arg-type]  # None -> "empty"
        if not result.ok:
            dropped[result.reason] += 1
            continue
        existing = kept.get(result.smiles)
        if existing is not None:
            dropped[DUPLICATE] += 1
            merged, disagreeing = _merge_labels(existing.labels, row.labels, merge)
            conflicts.update(disagreeing)
            kept[result.smiles] = replace(existing, labels=merged)
            continue
        kept[result.smiles] = MoleculeRecord(
            smiles=result.smiles,
            source=source,
            source_id=row.source_id,
            name=row.name,
            labels=dict(row.labels),
        )
    report = PreprocessReport(source, n_input, len(kept), dict(dropped), dict(conflicts))
    return list(kept.values()), report
