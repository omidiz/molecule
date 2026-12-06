"""Minimal molecule container. Deliberately free of RDKit so the core stays light."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Molecule:
    """A molecule identified by its SMILES string."""

    smiles: str
    name: str | None = None

    def __post_init__(self) -> None:
        if not self.smiles or not self.smiles.strip():
            raise ValueError("smiles must be a non-empty string")
