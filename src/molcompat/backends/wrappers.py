"""Backends that sit in front of the cache: ``CacheBackend`` (offline) and ``CachingBackend``."""

from collections.abc import Mapping, Sequence
from typing import Any

from molcompat.backends.base import (
    Availability,
    BackendError,
    CacheMiss,
    FeatureBackend,
    Item,
    Outcome,
    validate_features,
)
from molcompat.backends.cache import FeatureCache, ProviderInfo, Record
from molcompat.backends.keys import item_key
from molcompat.molecule import Molecule
from molcompat.target import Target


class CacheBackend(FeatureBackend):
    """Serves precomputed features of a provider straight from a ``FeatureCache``.

    No model, GPU or heavy dependency is needed (RDKit only, to compute the molecule key), which
    is what makes formula training and CI fast anywhere. A missing entry raises ``CacheMiss``;
    a cached per-input failure raises ``BackendError``.

    Identity (name, layer, scope, feature names) comes from the cache manifest. If the cache holds
    several configurations of ``name`` (e.g. two MACE models) pass ``fingerprint``.
    """

    def __init__(self, cache: FeatureCache, name: str, fingerprint: str | None = None):
        self._cache = cache
        self._info: ProviderInfo = cache.resolve(name, fingerprint)
        self.name = self._info.name
        self.layer = self._info.layer
        self.scope = self._info.scope  # type: ignore[assignment]

    @property
    def feature_names(self) -> tuple[str, ...]:
        return self._info.feature_names

    @property
    def config(self) -> dict[str, Any]:
        return dict(self._info.config)

    @property
    def fingerprint(self) -> str:
        return self._info.fingerprint

    @property
    def versions(self) -> dict[str, str]:
        return dict(self._info.versions)

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        molecule_part, target_part = item_key(self, molecule, target)
        record = self._cache.get(self._info, molecule_part, target_part)
        if record is None:
            raise CacheMiss(
                f"{self._info.provider_id}: nothing cached for "
                f"molecule={molecule_part or '-'!r}, target={target_part or '-'!r}; run "
                f"`molcompat features precompute --backend {self.name} ...` (on Kaggle for GPU "
                f"backends) and add the output to the cache"
            )
        if record.error is not None:
            raise BackendError(f"{self._info.provider_id}: cached failure: {record.error}")
        assert record.features is not None
        return record.features


class CachingBackend(FeatureBackend):
    """Wraps a compute backend with a read-through / write-through ``FeatureCache``.

    A hit is returned without calling ``inner``. Misses are computed in ONE ``inner.compute_many``
    call (so a GPU batch stays a batch), validated, and stored. Only ``BackendError`` outcomes
    (deterministic, per-input) are stored as failures; any other exception propagates uncached.
    With ``write=False`` it reads the cache but never stores.
    """

    def __init__(self, inner: FeatureBackend, cache: FeatureCache, *, write: bool = True):
        self.inner = inner
        self._cache = cache
        self._write = write
        self._info = cache.register(inner)
        self.name = inner.name
        self.layer = inner.layer
        self.scope = inner.scope

    @property
    def feature_names(self) -> tuple[str, ...]:
        return self.inner.feature_names

    @property
    def config(self) -> dict[str, Any]:
        return self.inner.config

    @property
    def fingerprint(self) -> str:
        return self.inner.fingerprint

    @property
    def versions(self) -> dict[str, str]:
        return self.inner.versions

    @classmethod
    def availability(cls) -> Availability:
        return Availability(True)

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        (outcome,) = self.compute_many([(molecule, target)])
        if isinstance(outcome, BackendError):
            raise outcome
        return outcome

    def compute_many(self, items: Sequence[Item]) -> list[Outcome]:
        outcomes: list[Outcome | None] = [None] * len(items)
        misses: dict[tuple[str, str], list[int]] = {}
        for i, (molecule, target) in enumerate(items):
            try:
                key = item_key(self, molecule, target)
            except BackendError as exc:  # cannot even be keyed (e.g. invalid SMILES): not cached
                outcomes[i] = exc
                continue
            record = self._cache.get(self._info, *key)
            if record is None:
                misses.setdefault(key, []).append(i)
            else:
                outcomes[i] = _from_record(self._info, record)

        if misses:
            first = [indices[0] for indices in misses.values()]
            computed = self.inner.compute_many([items[i] for i in first])
            if len(computed) != len(first):
                raise RuntimeError(
                    f"{self.name}.compute_many returned {len(computed)} outcomes for "
                    f"{len(first)} items"
                )
            for (key, indices), outcome in zip(misses.items(), computed, strict=True):
                if isinstance(outcome, BackendError):
                    result: Outcome = outcome
                    record = Record(error=str(outcome))
                else:
                    result = validate_features(self.name, self.feature_names, outcome)
                    record = Record(features=result)
                if self._write:
                    self._cache.put(self._info, key[0], key[1], record)
                for i in indices:
                    outcomes[i] = result

        assert all(o is not None for o in outcomes)
        return outcomes  # type: ignore[return-value]


def _from_record(info: ProviderInfo, record: Record) -> Outcome:
    if record.error is not None:
        return BackendError(f"{info.provider_id}: cached failure: {record.error}")
    assert record.features is not None
    return validate_features(info.name, info.feature_names, record.features)
