"""The backend (provider) contract shared by the Physics and Biology layers.

A *backend* turns ``(molecule, target)`` into a dict of named float features. Layers compose
backends; caches store their output; the precompute CLI drives them in batches on a GPU.

Design rules:

* ``feature_names`` is declared up front and every result is validated against it, so a layer
  (and a feature table built from it) has identical columns for every molecule.
* Feature names start with ``"<backend name>_"``: the provenance travels with the name.
* ``config`` holds everything that changes the *numbers* (model, seed, conformer settings...) and
  nothing that does not (device, batch size). Its hash is the ``fingerprint`` that keys the cache,
  so features computed with different settings can never be mixed up.
* Deterministic problems with an input (cannot embed, unsupported element) raise
  ``BackendError``; those are cached as failures. Anything else (out of memory, a crashed
  subprocess, a missing library) is NOT a property of the input and is never cached.
"""

import hashlib
import json
import math
from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

from molcompat.molecule import Molecule
from molcompat.target import Target

#: What a backend's output depends on: the molecule alone, the target alone, or the pair.
Scope = Literal["molecule", "target", "pair"]

#: One unit of work. The part a backend's scope does not use may be ``None``.
Item = tuple[Molecule | None, Target | None]


class BackendError(ValueError):
    """The backend cannot produce features for this input (a property of the input itself)."""


class CacheMiss(BackendError):
    """A cache-only backend was asked for an entry the cache does not hold."""


class BackendUnavailable(RuntimeError):
    """A dependency, weight file or executable the backend needs is not available here."""


class ContractViolation(RuntimeError):
    """A backend (or a cache) returned features that break the declared contract.

    This is a bug, not a property of the input: it aborts instead of being cached as a failure.
    """


Outcome = Mapping[str, float] | BackendError


@dataclass(frozen=True)
class Availability:
    """Whether a backend can run in this environment (checked without loading any model)."""

    ok: bool
    detail: str = ""


@dataclass(frozen=True)
class Preparation:
    """What ``FeatureBackend.prepare`` found or did.

    ``ready`` means the weights are in place, so workers started afterwards will not download
    them (and so cannot race each other on the same file); ``detail`` says what is there.
    """

    ready: bool
    detail: str = ""


def validate_features(
    provider: str, expected: Sequence[str], features: Mapping[str, float]
) -> dict[str, float]:
    """Return ``features`` as a plain float dict after checking names and finiteness.

    Raises ``ContractViolation`` on a missing/extra name or a non-finite value: that is a bug in
    the backend (or a corrupt cache), and it must never reach the layer's feature table.
    """
    missing = sorted(set(expected) - set(features))
    extra = sorted(set(features) - set(expected))
    if missing or extra:
        raise ContractViolation(
            f"{provider}: features mismatch (missing {missing}, unexpected {extra})"
        )
    out: dict[str, float] = {}
    for name in expected:
        try:
            value = float(features[name])
        except (TypeError, ValueError) as exc:
            raise ContractViolation(f"{provider}: feature {name!r} is not numeric") from exc
        if not math.isfinite(value):
            raise ContractViolation(f"{provider}: feature {name!r} is not finite ({value!r})")
        out[name] = value
    return out


class FeatureBackend(ABC):
    """Computes named float features for a ``(molecule, target)`` item.

    Subclasses set ``name`` (unique, ``[a-z0-9_]``), ``layer`` (``"physics"``/``"biology"``) and
    ``scope``, declare ``feature_names`` and implement ``compute``. Override ``compute_many`` when
    batching helps (GPU models, subprocess start-up) and ``config`` for anything that changes the
    numbers.
    """

    name: str
    layer: str
    scope: Scope

    @property
    @abstractmethod
    def feature_names(self) -> tuple[str, ...]:
        """Every feature this backend returns, each prefixed ``"<name>_"``."""

    @property
    def config(self) -> dict[str, Any]:
        """JSON-able settings that change the computed values (not device / batch size)."""
        return {}

    @property
    def fingerprint(self) -> str:
        """Short stable hash of ``name`` + ``config``; part of every cache key."""
        payload = json.dumps(
            {"name": self.name, "config": self.config}, sort_keys=True, default=str
        )
        return hashlib.sha256(payload.encode()).hexdigest()[:12]

    @property
    def provider_id(self) -> str:
        return f"{self.name}@{self.fingerprint}"

    @property
    def needs_molecule(self) -> bool:
        return self.scope in ("molecule", "pair")

    @property
    def needs_target(self) -> bool:
        return self.scope in ("target", "pair")

    @property
    def versions(self) -> dict[str, str]:
        """Library versions worth recording next to cached features (informational)."""
        return {}

    @classmethod
    def availability(cls) -> Availability:
        """Cheap check that the optional dependencies are importable (no model is loaded)."""
        return Availability(True)

    @classmethod
    def availability_for(cls, options: Mapping[str, Any]) -> Availability:
        """``availability`` for the backend as a spec configures it (``options`` are the parsed
        ``key=value`` pairs). A backend that can be pointed at its own executable or weights
        overrides this; by default the options make no difference."""
        return cls.availability()

    def prepare(self) -> Preparation:
        """Fetch whatever this backend downloads (model weights), in THIS process.

        Call it once, before several workers start, so they find the files instead of all
        downloading the same one at once. It must not put a model on a GPU. Raises
        ``BackendUnavailable`` when the weights cannot be had; returns ``ready=False`` when the
        backend cannot tell (or cannot pre-download) and a parallel start is not known to be safe.
        """
        return Preparation(True, "nothing to download")

    def needs_seed(self) -> bool:
        """Whether ONE item should run alone before parallel workers start.

        True for a backend whose first item fetches state that every worker needs and that the
        workers would otherwise each fetch or race on: weights that ``prepare`` cannot download,
        a per-target MSA. The plan then runs a one-item seed phase on one GPU, and only afterwards
        starts a worker per GPU, all reading what the seed left behind. Must be cheap and free of
        side effects (a dry run asks it too).
        """
        return False

    def require_item(self, molecule: Molecule | None, target: Target | None) -> None:
        """Raise ``BackendError`` if the scope needs a part that was not given."""
        if self.needs_molecule and molecule is None:
            raise BackendError(f"{self.name}: a molecule is required")
        if self.needs_target and target is None:
            raise BackendError(f"{self.name}: a Target is required (scope={self.scope!r})")

    @abstractmethod
    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        """Features for one item; raise ``BackendError`` if the input cannot be handled."""

    def compute_many(self, items: Sequence[Item]) -> list[Outcome]:
        """One outcome per item, in order: a feature mapping or the ``BackendError`` it hit.

        The default loops over ``compute``; override to batch.
        """
        outcomes: list[Outcome] = []
        for molecule, target in items:
            try:
                outcomes.append(self.compute(molecule, target))
            except BackendError as exc:
                outcomes.append(exc)
        return outcomes

    def check_names(self) -> None:
        """Validate the declared feature names (called by layers when they adopt the backend)."""
        names = self.feature_names
        if not names or len(set(names)) != len(names):
            raise ValueError(f"{self.name}: feature_names must be non-empty and unique")
        prefix = f"{self.name}_"
        bad = [n for n in names if not n.startswith(prefix)]
        if bad:
            raise ValueError(f"{self.name}: feature names must start with {prefix!r}: {bad}")
