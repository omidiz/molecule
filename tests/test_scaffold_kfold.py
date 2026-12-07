import numpy as np
import pytest

from molcompat.data import scaffold_kfold, scaffolds_of


def groups_of_sizes(*sizes: int) -> list[str]:
    return [f"s{i}" for i, size in enumerate(sizes) for _ in range(size)]


def test_folds_partition_the_molecules_and_never_share_a_scaffold():
    groups = groups_of_sizes(*([5] * 6 + [2] * 20 + [1] * 30))
    folds = scaffold_kfold(groups, 5, seed=1)
    assert len(folds) == 5
    everyone = np.concatenate(folds)
    assert sorted(everyone.tolist()) == list(range(len(groups)))  # each molecule exactly once
    scaffolds_per_fold = [{groups[i] for i in fold} for fold in folds]
    for a in range(5):
        for b in range(a + 1, 5):
            assert not scaffolds_per_fold[a] & scaffolds_per_fold[b]  # the leakage guarantee
    assert all(list(fold) == sorted(fold) for fold in folds)


def test_real_murcko_scaffolds_do_not_leak():
    smiles = ["c1ccccc1C", "c1ccccc1CC", "c1ccccc1O", "C1CCCCC1N", "C1CCCCC1O", "CCO", "CCN",
              "c1ccncc1", "c1ccncc1C", "C1CCNCC1", "C1CCNCC1C", "CC(C)C"]  # fmt: skip
    groups = scaffolds_of(smiles)
    folds = scaffold_kfold(groups, 3, seed=0)
    for fold in folds:
        train = np.setdiff1d(np.arange(len(smiles)), fold)
        assert not {groups[i] for i in fold} & {groups[i] for i in train}


def test_is_deterministic_and_the_seed_changes_the_partition():
    groups = groups_of_sizes(*([1] * 60))  # all ties: only the seed orders them
    a = scaffold_kfold(groups, 4, seed=3)
    b = scaffold_kfold(groups, 4, seed=3)
    c = scaffold_kfold(groups, 4, seed=4)
    assert all(np.array_equal(x, y) for x, y in zip(a, b, strict=True))
    assert any(not np.array_equal(x, y) for x, y in zip(a, c, strict=True))


def test_a_scaffold_lands_in_the_same_fold_whatever_the_input_order():
    groups = groups_of_sizes(7, 7, 5, 4, 3, 3, 2, 2, 1, 1, 1, 1)
    permutation = np.random.default_rng(0).permutation(len(groups))
    shuffled = [groups[i] for i in permutation]
    fold_of = {}
    for number, fold in enumerate(scaffold_kfold(groups, 3, seed=2)):
        fold_of.update({groups[i]: number for i in fold})
    fold_of_shuffled = {}
    for number, fold in enumerate(scaffold_kfold(shuffled, 3, seed=2)):
        fold_of_shuffled.update({shuffled[i]: number for i in fold})
    assert fold_of == fold_of_shuffled


def test_sizes_are_balanced_even_with_one_huge_group():
    groups = groups_of_sizes(*([40] + [3] * 40 + [1] * 40))  # 200 molecules
    sizes = sorted(len(f) for f in scaffold_kfold(groups, 5))
    assert sizes[-1] == 40 + 0 or sizes[-1] <= 45  # the big group fills one fold, no more
    assert sizes[0] >= 35  # the others share the rest evenly


def test_rare_class_is_spread_over_the_folds():
    n = 200
    groups = [f"g{i}" for i in range(n)]  # all singletons: pure balancing
    labels = np.ones(n)
    labels[:20] = 0  # 10% rare, listed first
    folds = scaffold_kfold(groups, 5, seed=0, labels=labels)
    rare_per_fold = [int((labels[f] == 0).sum()) for f in folds]
    assert rare_per_fold == [4, 4, 4, 4, 4]
    unaware = scaffold_kfold(groups, 5, seed=0)  # without labels nothing guarantees this
    assert sorted(len(f) for f in unaware) == [40] * 5


def test_the_rarer_class_is_found_whichever_way_the_labels_point():
    n = 100
    groups = [f"g{i}" for i in range(n)]
    labels = np.zeros(n)
    labels[:10] = 1  # now the positives are the rare ones
    folds = scaffold_kfold(groups, 5, labels=labels)
    assert [int(labels[f].sum()) for f in folds] == [2] * 5


def test_nan_labels_are_ignored_for_balancing():
    groups = [f"g{i}" for i in range(50)]
    labels = np.ones(50)
    labels[:10] = 0
    labels[40:] = np.nan
    folds = scaffold_kfold(groups, 5, labels=labels)
    assert [int((labels[f] == 0).sum()) for f in folds] == [2] * 5


@pytest.mark.parametrize(
    "groups, k, labels",
    [
        (["a", "b", "c"], 1, None),  # too few folds
        (["a", "a", "b"], 3, None),  # fewer groups than folds
        (["a", "b", "c", "d"], 2, [0, 1, 1]),  # labels of the wrong length
    ],
)
def test_bad_arguments_are_rejected(groups, k, labels):
    with pytest.raises(ValueError):
        scaffold_kfold(groups, k, labels=labels)
