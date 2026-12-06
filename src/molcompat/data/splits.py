"""Bemis-Murcko scaffold splitting: no scaffold is shared between train, valid and test."""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from molcompat.chem.scaffold import murcko_scaffold


@dataclass(frozen=True)
class Split:
    """Sorted index arrays into the split dataset."""

    train: np.ndarray
    valid: np.ndarray
    test: np.ndarray

    def parts(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        return self.train, self.valid, self.test

    def assignment(self, n: int) -> list[str]:
        """Per-item ``"train"/"valid"/"test"`` labels, e.g. for a CSV column."""
        labels = [""] * n
        for name in ("train", "valid", "test"):
            for i in getattr(self, name):
                labels[i] = name
        return labels


def scaffolds_of(smiles: Sequence[str], *, chirality: bool = False) -> list[str]:
    """Murcko scaffold SMILES of each molecule (``""`` for acyclic ones)."""
    return [murcko_scaffold(s, chirality=chirality) for s in smiles]


def scaffold_split(
    smiles: Sequence[str],
    *,
    fractions: tuple[float, float, float] = (0.8, 0.1, 0.1),
    seed: int = 0,
    balanced: bool = True,
) -> Split:
    """Split molecules so that every scaffold lands in exactly one of train/valid/test.

    Molecules are grouped by Murcko scaffold; whole groups are assigned, filling train first,
    then valid, then test (so test absorbs the remainder and may deviate from its target
    fraction when scaffold groups are large).

    * ``balanced=True`` (default, as in chemprop): groups larger than half the valid or test
      target go first, the rest follow, each block shuffled with ``seed``. Different seeds give
      different but individually reproducible splits.
    * ``balanced=False`` (as in DeepChem): groups ordered by size, largest first; deterministic
      and ``seed`` is ignored, so rare scaffolds end up in valid/test.

    The result does not depend on the order of ``smiles`` beyond the returned indices.
    """
    if len(fractions) != 3 or min(fractions) < 0 or abs(sum(fractions) - 1.0) > 1e-6:
        raise ValueError(f"fractions must be three non-negative numbers summing to 1: {fractions}")
    n = len(smiles)
    groups: dict[str, list[int]] = {}
    for index, scaffold in enumerate(scaffolds_of(smiles)):
        groups.setdefault(scaffold, []).append(index)
    ordered = [groups[key] for key in sorted(groups)]  # canonical order, independent of input

    train_size, valid_size = fractions[0] * n, fractions[1] * n
    test_size = fractions[2] * n
    if balanced:
        rng = np.random.default_rng(seed)
        big = [g for g in ordered if len(g) > valid_size / 2 or len(g) > test_size / 2]
        small = [g for g in ordered if not (len(g) > valid_size / 2 or len(g) > test_size / 2)]
        ordered = [big[i] for i in rng.permutation(len(big))]
        ordered += [small[i] for i in rng.permutation(len(small))]
    else:
        ordered.sort(key=lambda g: (-len(g), g[0]))

    train: list[int] = []
    valid: list[int] = []
    test: list[int] = []
    for group in ordered:
        if len(train) + len(group) <= train_size:
            train += group
        elif len(valid) + len(group) <= valid_size:
            valid += group
        else:
            test += group
    return Split(*(np.asarray(sorted(part), dtype=np.int64) for part in (train, valid, test)))
