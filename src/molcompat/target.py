"""Biological context a candidate molecule is scored against."""

from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any, Literal

TargetKind = Literal["protein", "tissue"]

#: Tag marking a target that sits behind the blood-brain barrier (enables CNS-specific scoring).
CNS_TAG = "cns"


@dataclass(frozen=True)
class Target:
    """A protein or tissue context.

    Attributes:
        name: human-readable name, e.g. ``"DRD2"`` or ``"brain"``.
        kind: ``"protein"`` or ``"tissue"``.
        identifier: optional database id (UniProt accession, Ensembl id, ...).
        tags: free-form labels layers may key on, e.g. ``{"cns"}`` (see ``CNS_TAG``).
        metadata: anything else a layer might need (sequence, expression, ...). Not part of
            equality/hash.
    """

    name: str
    kind: TargetKind = "protein"
    identifier: str | None = None
    tags: frozenset[str] = frozenset()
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

    @property
    def is_cns(self) -> bool:
        return CNS_TAG in self.tags
