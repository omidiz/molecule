"""Batch-precompute one backend's features into a ``FeatureCache`` (the Kaggle GPU job).

Resumable by construction: work already in the cache is skipped, results are flushed after every
batch, so a preempted session loses at most one batch and the next run continues where it stopped.
"""

import re
import time
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

from molcompat.backends.base import BackendError, FeatureBackend, validate_features
from molcompat.backends.cache import FeatureCache, Record
from molcompat.backends.keys import molecule_key
from molcompat.molecule import Molecule
from molcompat.target import Target

_QUOTED = re.compile(r"'[^']*'")


@dataclass
class PrecomputeReport:
    """What a precompute run did. ``n_requested == n_cached + n_known_failed + n_computed +
    n_failed`` (invalid molecules are counted separately, before any work item exists)."""

    backend: str
    provider_id: str
    scope: str
    n_requested: int = 0  # unique work items (molecule / target / pair, per scope)
    n_cached: int = 0  # already in the cache: skipped
    n_known_failed: int = 0  # cached failures left alone (use retry_failed to try again)
    n_computed: int = 0  # new successful records
    n_failed: int = 0  # new failure records
    n_invalid_molecules: int = 0  # molecules the standardizer rejects: no key, no work item
    failures: dict[str, int] = field(default_factory=dict)  # normalized reason -> count
    examples: list[dict[str, str]] = field(default_factory=list)  # first few failing items
    seconds: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _reason(message: str) -> str:
    """Group failure messages: drop the quoted molecule label so counts aggregate."""
    return _QUOTED.sub("'...'", message)


def count_pending(
    backend: FeatureBackend,
    cache: FeatureCache,
    molecules: Sequence[Molecule] = (),
    targets: Sequence[Target] = (),
    *,
    retry_failed: bool = False,
) -> int:
    """How many work items ``precompute`` would compute right now (nothing is computed).

    The same items and the same skipping as ``precompute``: unique molecules / targets / pairs
    that the cache holds neither as a record nor, unless ``retry_failed``, as a known failure.
    Use it to decide whether a backend needs its weights at all.
    """
    info = cache.register(backend)
    keys: dict[str, None] = {}
    if backend.needs_molecule:
        for molecule in molecules:
            try:
                keys.setdefault(molecule_key(molecule))
            except BackendError:
                continue  # an invalid molecule is never a work item
    target_keys = {t.key: None for t in targets} if backend.needs_target else {}
    pending = 0
    for mol_key in keys or [""]:
        for tgt_key in target_keys or [""]:
            existing = cache.get(info, mol_key, tgt_key)
            if existing is None or (not existing.ok and retry_failed):
                pending += 1
    return pending


def pending_molecules(
    backend: FeatureBackend,
    cache: FeatureCache,
    molecules: Sequence[Molecule],
    targets: Sequence[Target] = (),
    *,
    retry_failed: bool = False,
) -> list[Molecule]:
    """The molecules ``precompute`` would still work on, in input order, one per canonical parent.

    A molecule is pending when at least one of its work items (per target for a pair backend) is
    neither cached nor, unless ``retry_failed``, a known failure: the skipping of ``count_pending``
    and ``precompute``. Used to pick a seed that does real work, and to split what is left evenly.
    Empty for a backend that does not work per molecule.
    """
    if not backend.needs_molecule:
        return []
    info = cache.register(backend)
    unique: dict[str, Molecule] = {}
    for molecule in molecules:
        try:
            unique.setdefault(molecule_key(molecule), molecule)
        except BackendError:
            continue  # an invalid molecule is never a work item
    target_keys = list({t.key: None for t in targets}) if backend.needs_target else [""]
    pending = []
    for key, molecule in unique.items():
        for target_key in target_keys:
            existing = cache.get(info, key, target_key)
            if existing is None or (not existing.ok and retry_failed):
                pending.append(molecule)
                break
    return pending


def precompute(
    backend: FeatureBackend,
    cache: FeatureCache,
    molecules: Sequence[Molecule] = (),
    targets: Sequence[Target] = (),
    *,
    batch_size: int = 64,
    retry_failed: bool = False,
    progress: Callable[[int, int], None] | None = None,
    max_examples: int = 10,
) -> PrecomputeReport:
    """Compute and cache ``backend``'s features for every needed molecule / target / pair.

    Work items follow the backend's scope: one per unique molecule (``"molecule"``), per target
    (``"target"``) or per molecule x target pair (``"pair"``). Duplicates (same canonical SMILES or
    target key) are computed once. Per-input failures (``BackendError``) are cached as failures;
    anything else raised by the backend aborts the run after flushing finished batches.
    """
    if batch_size < 1:
        raise ValueError("batch_size must be >= 1")
    if backend.needs_molecule and not molecules:
        raise ValueError(f"backend {backend.name!r} needs molecules")
    if backend.needs_target and not targets:
        raise ValueError(f"backend {backend.name!r} needs targets (see --targets)")

    started = time.monotonic()
    info = cache.register(backend)
    report = PrecomputeReport(backend.name, info.provider_id, backend.scope)
    failures: Counter[str] = Counter()

    def note_failure(message: str, example: dict[str, str]) -> None:
        failures[_reason(message)] += 1
        if len(report.examples) < max_examples:
            report.examples.append({**example, "reason": message})

    # unique molecules / targets, in input order
    unique_molecules: dict[str, Molecule] = {}
    if backend.needs_molecule:
        for molecule in molecules:
            try:
                key = molecule_key(molecule)
            except BackendError as exc:
                report.n_invalid_molecules += 1
                note_failure(str(exc), {"smiles": molecule.smiles})
                continue
            unique_molecules.setdefault(key, molecule)
    unique_targets: dict[str, Target] = {}
    if backend.needs_target:
        for target in targets:
            unique_targets.setdefault(target.key, target)

    mol_part: list[tuple[str, Molecule | None]] = list(unique_molecules.items()) or [("", None)]
    tgt_part: list[tuple[str, Target | None]] = list(unique_targets.items()) or [("", None)]

    todo: list[tuple[tuple[str, str], tuple[Molecule | None, Target | None]]] = []
    for mol_key, molecule in mol_part:
        for tgt_key, target in tgt_part:
            report.n_requested += 1
            existing = cache.get(info, mol_key, tgt_key)
            if existing is not None and existing.ok:
                report.n_cached += 1
            elif existing is not None and not retry_failed:
                report.n_known_failed += 1
            else:
                todo.append(((mol_key, tgt_key), (molecule, target)))

    done = 0
    try:
        for start in range(0, len(todo), batch_size):
            batch = todo[start : start + batch_size]
            outcomes = backend.compute_many([item for _, item in batch])
            if len(outcomes) != len(batch):
                raise RuntimeError(
                    f"{backend.name}.compute_many returned {len(outcomes)} outcomes "
                    f"for {len(batch)} items"
                )
            for ((mol_key, tgt_key), (_, target)), outcome in zip(batch, outcomes, strict=True):
                if isinstance(outcome, BackendError):
                    cache.put(info, mol_key, tgt_key, Record(error=str(outcome)))
                    report.n_failed += 1
                    note_failure(
                        str(outcome),
                        {
                            "molecule": mol_key or "-",
                            "target": target.name if target else "-",
                        },
                    )
                else:
                    features = validate_features(backend.name, backend.feature_names, outcome)
                    cache.put(info, mol_key, tgt_key, Record(features=features))
                    report.n_computed += 1
            cache.flush()
            done += len(batch)
            if progress is not None:
                progress(done, len(todo))
    finally:
        cache.flush()  # keep whatever finished, even if a later batch crashed

    report.failures = dict(failures)
    report.seconds = round(time.monotonic() - started, 3)
    return report
