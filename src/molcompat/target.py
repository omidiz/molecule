"""Biological context a candidate molecule is scored against."""

import hashlib
import json
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

TargetKind = Literal["protein", "tissue"]

#: Tag marking a target that sits behind the blood-brain barrier (enables CNS-specific scoring).
CNS_TAG = "cns"

#: One-letter codes accepted in ``Target.sequence``: the 20 standard amino acids plus the
#: ambiguity/rare codes ESM-2 also tokenizes (X unknown, B, Z, U selenocysteine, O pyrrolysine).
SEQUENCE_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWYXBZUO")


@dataclass(frozen=True)
class Target:
    """A protein or tissue context.

    Attributes:
        name: human-readable name, e.g. ``"DRD2"`` or ``"brain"``.
        kind: ``"protein"`` or ``"tissue"``.
        identifier: optional database id (UniProt accession, Ensembl id, ...).
        tags: free-form labels layers may key on, e.g. ``{"cns"}`` (see ``CNS_TAG``).
        sequence: optional amino-acid sequence (proteins only); needed by sequence-based
            backends such as ESM-2 and Boltz-2. Whitespace is stripped and letters upper-cased.
        pocket_residues: optional binding-site residues as 1-based positions in ``sequence``
            (e.g. from a structure or UniProt annotation). Sorted and de-duplicated.
        metadata: anything else a layer might need (expression, ...). Not part of
            equality/hash and never used for cache keys.
    """

    name: str
    kind: TargetKind = "protein"
    identifier: str | None = None
    tags: frozenset[str] = frozenset()
    sequence: str | None = None
    pocket_residues: tuple[int, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict, compare=False, hash=False)

    def __post_init__(self) -> None:
        if not self.name or not self.name.strip():
            raise ValueError("target name must be a non-empty string")
        if self.kind not in ("protein", "tissue"):
            raise ValueError(f"target kind must be 'protein' or 'tissue', got {self.kind!r}")
        tags: Iterable[str] = self.tags
        if isinstance(tags, str):
            raise TypeError("tags must be an iterable of strings, not a single string")
        object.__setattr__(self, "tags", frozenset(tags))

        sequence = self.sequence
        if sequence is not None:
            if not isinstance(sequence, str):
                raise TypeError("sequence must be a string")
            sequence = "".join(sequence.split()).upper()
            if not sequence:
                raise ValueError("sequence must not be empty (use None for 'unknown')")
            if self.kind != "protein":
                raise ValueError("only protein targets can have a sequence")
            bad = sorted(set(sequence) - SEQUENCE_ALPHABET)
            if bad:
                raise ValueError(f"sequence has non amino-acid characters: {bad}")
            object.__setattr__(self, "sequence", sequence)

        pocket = self.pocket_residues
        if isinstance(pocket, str):
            raise TypeError("pocket_residues must be an iterable of ints, not a string")
        residues = tuple(sorted({int(r) for r in pocket}))
        if residues:
            if sequence is None:
                raise ValueError("pocket_residues require a sequence")
            if residues[0] < 1 or residues[-1] > len(sequence):
                raise ValueError(
                    f"pocket_residues are 1-based positions within the sequence "
                    f"(1..{len(sequence)}), got {residues[0]}..{residues[-1]}"
                )
        object.__setattr__(self, "pocket_residues", residues)

    @property
    def is_cns(self) -> bool:
        return CNS_TAG in self.tags

    @property
    def key(self) -> str:
        """Stable id for caches: ``"<kind>:<identifier or name>"`` plus a digest of the sequence
        and pocket when present, so a different construct never reuses stale cached features.
        Tags and metadata do not enter the key."""
        base = f"{self.kind}:{self.identifier or self.name}"
        if self.sequence is None:
            return base
        payload = f"{self.sequence}|{','.join(map(str, self.pocket_residues))}"
        return f"{base}#{hashlib.sha1(payload.encode()).hexdigest()[:10]}"

    def to_dict(self) -> dict[str, Any]:
        """The JSON-style mapping `from_dict` reads back (and `load_targets` files hold)."""
        out: dict[str, Any] = {"name": self.name, "kind": self.kind, "tags": sorted(self.tags)}
        if self.identifier is not None:
            out["identifier"] = self.identifier
        if self.sequence is not None:
            out["sequence"] = self.sequence
        if self.pocket_residues:
            out["pocket_residues"] = list(self.pocket_residues)
        if self.metadata:
            out["metadata"] = dict(self.metadata)
        return out

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "Target":
        """Build from a JSON-style mapping; unknown keys are an error (typo protection)."""
        allowed = {"name", "kind", "identifier", "tags", "sequence", "pocket_residues", "metadata"}
        unknown = sorted(set(data) - allowed)
        if unknown:
            raise ValueError(f"unknown target fields {unknown}; allowed: {sorted(allowed)}")
        if "name" not in data:
            raise ValueError("target needs a 'name'")
        fields = dict(data)
        fields["tags"] = frozenset(fields.get("tags", ()))
        fields["pocket_residues"] = tuple(fields.get("pocket_residues", ()))
        return cls(**fields)


def save_targets(targets: Iterable[Target], path: str | Path) -> Path:
    """Write ``targets`` as the JSON list `load_targets` reads (e.g. for ``features precompute
    --targets``)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps([t.to_dict() for t in targets], indent=2) + "\n")
    return path


def load_targets(path: str | Path) -> list[Target]:
    """Read targets from a JSON file: a list of objects (see ``Target.from_dict``).

    Target keys must be unique so a cache can tell targets apart.
    """
    path = Path(path)
    raw = json.loads(path.read_text())
    if not isinstance(raw, list) or not raw:
        raise ValueError(f"{path}: expected a non-empty JSON list of target objects")
    targets = [Target.from_dict(item) for item in raw]
    keys = [t.key for t in targets]
    duplicates = sorted({k for k in keys if keys.count(k) > 1})
    if duplicates:
        raise ValueError(f"{path}: duplicate targets {duplicates}")
    return targets
