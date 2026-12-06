from pathlib import Path

import numpy as np
import pytest

from molcompat.chem.scaffold import murcko_scaffold
from molcompat.data import (
    Split,
    load_approved_drugs,
    load_clintox,
    load_metabolites,
    scaffold_split,
    scaffolds_of,
)

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module")
def smiles():
    data = DATA
    pooled = (
        load_clintox(data / "clintox_tiny.csv.gz").smiles
        + load_approved_drugs(data / "approved_tiny.json").smiles
        + load_metabolites(data / "metabolites_tiny.tsv").smiles
    )
    return sorted(set(pooled))  # ~55 distinct real molecules


def by_item(smiles, split: Split) -> dict[str, str]:
    """Map each molecule to the name of the split it landed in."""
    names = ("train", "valid", "test")
    return {smiles[i]: name for name, part in zip(names, split.parts(), strict=True) for i in part}


def groups(smiles, split: Split):
    scaffolds = scaffolds_of(smiles)
    return [{scaffolds[i] for i in part} for part in (split.train, split.valid, split.test)]


@pytest.mark.parametrize("balanced", [True, False])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_no_scaffold_leaks_and_every_item_assigned_once(smiles, balanced, seed):
    split = scaffold_split(smiles, seed=seed, balanced=balanced)
    train, valid, test = groups(smiles, split)
    assert not (train & valid) and not (train & test) and not (valid & test)
    everything = np.concatenate([split.train, split.valid, split.test])
    assert sorted(everything) == list(range(len(smiles)))
    # train/valid only accept groups that fit, so they never exceed their target
    assert len(split.train) <= 0.8 * len(smiles) and len(split.valid) <= 0.1 * len(smiles)
    assert len(split.train) > 0.5 * len(smiles)
    for part in (split.train, split.valid, split.test):
        assert np.all(np.diff(part) > 0)  # sorted, unique


def test_same_seed_reproduces_and_seeds_differ(smiles):
    a, b = scaffold_split(smiles, seed=3), scaffold_split(smiles, seed=3)
    assert all(np.array_equal(x, y) for x, y in zip(a.parts(), b.parts(), strict=True))
    tests = {tuple(scaffold_split(smiles, seed=s).test) for s in range(6)}
    assert len(tests) > 1, "different seeds should give different splits"


def test_split_does_not_depend_on_input_order(smiles):
    expected = by_item(smiles, scaffold_split(smiles, seed=4))
    order = np.random.default_rng(0).permutation(len(smiles))
    shuffled = [smiles[i] for i in order]
    assert by_item(shuffled, scaffold_split(shuffled, seed=4)) == expected


def test_unbalanced_is_deterministic_and_ignores_seed(smiles):
    a = scaffold_split(smiles, seed=0, balanced=False)
    b = scaffold_split(smiles, seed=99, balanced=False)
    assert all(np.array_equal(x, y) for x, y in zip(a.parts(), b.parts(), strict=True))


def test_same_scaffold_means_same_split_including_acyclic():
    smiles = [
        "CCO",
        "CCCN",
        "CCCCC",
        "c1ccccc1C",
        "c1ccccc1CC",
        "c1ccccc1O",
        "C1CCCCC1C",
        "C1CCCCC1N",
    ]
    assert scaffolds_of(smiles)[:3] == ["", "", ""]
    split = scaffold_split(smiles, fractions=(0.5, 0.25, 0.25), seed=1)
    where = {i: k for k, part in enumerate((split.train, split.valid, split.test)) for i in part}
    for same in ([0, 1, 2], [3, 4, 5], [6, 7]):
        assert len({where[i] for i in same}) == 1


def test_assignment_labels(smiles):
    split = scaffold_split(smiles)
    labels = split.assignment(len(smiles))
    assert set(labels) <= {"train", "valid", "test"} and "" not in labels
    assert labels.count("train") == len(split.train)


def test_edge_cases_and_validation():
    empty = scaffold_split([])
    assert all(len(part) == 0 for part in (empty.train, empty.valid, empty.test))
    for bad in [(0.5, 0.5), (0.6, 0.6, 0.6), (-0.1, 0.6, 0.5), (1.0, 0.1, 0.0)]:
        with pytest.raises(ValueError, match="fractions"):
            scaffold_split(["CCO"], fractions=bad)
    with pytest.raises(ValueError):
        scaffold_split(["not_a_smiles"])


def test_scaffold_helper_is_consistent():
    assert scaffolds_of(["CC(=O)Oc1ccccc1C(=O)O"]) == [murcko_scaffold("CC(=O)Oc1ccccc1C(=O)O")]
