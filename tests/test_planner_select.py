import numpy as np
import pytest

from molcompat.optimization import non_dominated_sort
from molcompat.planner import Selection, select_subset


def pool(n=200, seed=0):
    rng = np.random.default_rng(seed)
    return rng.random((n, 2))


def test_top_rows_come_from_the_cheap_pareto_fronts_and_controls_from_the_rest():
    cheap = pool()
    sel = select_subset(cheap, 40, control_fraction=0.25, rng=np.random.default_rng(1))
    assert len(sel.top) == 30 and len(sel.controls) == 10 and len(sel.rows) == 40
    assert not set(sel.top) & set(sel.controls)
    # every top row sits on an earlier-or-equal front than every row that was left out
    fronts = non_dominated_sort(cheap)
    rank = np.empty(len(cheap), int)
    for i, f in enumerate(fronts):
        rank[f] = i
    left_out = np.setdiff1d(np.arange(len(cheap)), sel.rows)
    assert rank[sel.top].max() <= rank[left_out].min() + 1  # whole fronts first (+ the cut one)
    assert rank[sel.top].max() < rank.max()
    assert np.array_equal(sel.rows, np.sort(sel.rows))
    assert np.array_equal(sel.controls, np.sort(sel.controls))


def test_the_selection_is_seeded_and_label_blind():
    cheap = pool(seed=3)
    a = select_subset(cheap, 30, rng=np.random.default_rng(7))
    b = select_subset(cheap, 30, rng=np.random.default_rng(7))
    c = select_subset(cheap, 30, rng=np.random.default_rng(8))
    assert np.array_equal(a.top, b.top) and np.array_equal(a.controls, b.controls)
    assert np.array_equal(a.top, c.top)  # the top is deterministic; only the controls are random
    assert not np.array_equal(a.controls, c.controls)


def test_the_last_front_keeps_its_least_crowded_members():
    rng = np.random.default_rng(0)
    packed = np.sort(rng.random(90) * 0.1)  # a tight cluster near one end of the front
    sparse = np.linspace(0.2, 1.0, 10)  # isolated points along the rest of it
    t = np.concatenate([packed, sparse])
    cheap = np.column_stack([t, 1 - t])  # one front: every row is non-dominated
    sel = select_subset(cheap, 12, control_fraction=0.0, rng=np.random.default_rng(0))
    chosen = cheap[sel.top, 0]
    assert chosen.max() == 1.0  # the far extreme is kept (infinite crowding distance)
    assert (chosen >= 0.2).sum() >= 9  # the isolated rows win over the packed cluster


def test_screened_out_and_non_finite_rows_are_never_selected():
    cheap = pool(60)
    cheap[5] = np.nan
    eligible = np.ones(60, bool)
    eligible[10:20] = False
    sel = select_subset(cheap, 30, eligible=eligible, rng=np.random.default_rng(0))
    assert not ({5, *range(10, 20)} & set(sel.rows))
    assert sel.n_selectable == 49 and sel.n_pool == 60


def test_a_small_pool_returns_everything_selectable_and_roles_label_the_rows():
    cheap = pool(12)
    sel = select_subset(cheap, 50, control_fraction=0.25, rng=np.random.default_rng(0))
    assert len(sel.rows) == 12 and len(sel.controls) == 3 and len(sel.top) == 9
    roles = sel.roles()
    assert sorted(roles) == ["control"] * 3 + ["top"] * 9
    assert isinstance(sel, Selection) and sel.to_dict()["n_controls"] == 3


def test_zero_control_fraction_gives_only_top_and_a_tiny_total_still_has_a_control():
    cheap = pool(50)
    only_top = select_subset(cheap, 10, control_fraction=0.0, rng=np.random.default_rng(0))
    assert len(only_top.controls) == 0 and len(only_top.top) == 10
    tiny = select_subset(cheap, 2, control_fraction=0.1, rng=np.random.default_rng(0))
    assert len(tiny.top) == 1 and len(tiny.controls) == 1


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"n_total": 1}, "n_total"),
        ({"n_total": 10, "control_fraction": 1.0}, "control_fraction"),
        ({"n_total": 10, "control_fraction": -0.1}, "control_fraction"),
    ],
)
def test_bad_arguments_are_refused(kwargs, message):
    with pytest.raises(ValueError, match=message):
        select_subset(pool(30), rng=np.random.default_rng(0), **kwargs)


def test_nothing_selectable_is_an_error_and_cheap_must_be_two_dimensional():
    with pytest.raises(ValueError, match="no selectable row"):
        select_subset(np.full((5, 2), np.nan), 3, rng=np.random.default_rng(0))
    with pytest.raises(ValueError, match="2-D"):
        select_subset(np.arange(5.0), 3, rng=np.random.default_rng(0))
