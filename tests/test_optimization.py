import itertools

import numpy as np
import pytest

from molcompat import optimization as O
from molcompat.optimization import (
    crowding_distance,
    hypervolume,
    hypervolume_contributions,
    hypervolume_improvement,
    most_balanced,
    non_dominated_sort,
    nsga2_select,
    pareto_ranking,
)
from molcompat.pareto import non_dominated_mask


def peel(points, maximize=True):
    """Oracle: repeatedly take the non-dominated rows (the slow, obviously correct definition)."""
    remaining = np.arange(len(points))
    fronts = []
    while len(remaining):
        mask = non_dominated_mask(np.asarray(points)[remaining], maximize)
        fronts.append(remaining[mask])
        remaining = remaining[~mask]
    return fronts


def union_hypervolume(points, ref):
    """Oracle: inclusion-exclusion over subsets (exact, exponential; maximizing)."""
    points = [p for p in np.asarray(points, float) if (p > ref).all()]
    total = 0.0
    for size in range(1, len(points) + 1):
        for subset in itertools.combinations(points, size):
            corner = np.min(subset, axis=0)
            total += (-1) ** (size + 1) * np.prod(np.clip(corner - ref, 0, None))
    return total


# --- non-dominated sorting ---------------------------------------------------------------------


def test_fronts_of_a_known_example():
    points = [[3, 3], [1, 4], [4, 1], [2, 2], [1, 1], [0, 0], [2, 2]]
    fronts = non_dominated_sort(points)
    assert [f.tolist() for f in fronts] == [[0, 1, 2], [3, 6], [4], [5]]  # equal points share


@pytest.mark.parametrize("n_objectives", [1, 2, 3, 4])
def test_sort_matches_repeated_peeling(n_objectives):
    rng = np.random.default_rng(n_objectives)
    points = rng.integers(0, 6, size=(60, n_objectives)).astype(float)  # coarse: many ties
    got = non_dominated_sort(points)
    want = peel(points)
    assert [f.tolist() for f in got] == [f.tolist() for f in want]
    assert sorted(np.concatenate(got).tolist()) == list(range(len(points)))  # a partition


def test_every_point_is_dominated_by_the_previous_front_and_never_inside_its_own():
    rng = np.random.default_rng(1)
    points = rng.random((80, 3))
    fronts = non_dominated_sort(points)
    for earlier, later in zip(fronts, fronts[1:], strict=False):
        for i in later:
            dominators = (points[earlier] >= points[i]).all(axis=1) & (
                points[earlier] > points[i]
            ).any(axis=1)
            assert dominators.any()
    for front in fronts:
        assert non_dominated_mask(points[front]).all()


def test_minimized_columns_are_flipped():
    points = np.array([[1.0, 5.0], [2.0, 5.0], [1.0, 1.0]])
    assert non_dominated_sort(points, maximize=[True, False])[0].tolist() == [1, 2]
    assert non_dominated_sort(points, maximize=False)[0].tolist() == [2]


def test_blocked_comparison_gives_the_same_fronts(monkeypatch):
    rng = np.random.default_rng(2)
    points = rng.random((50, 3))
    want = [f.tolist() for f in non_dominated_sort(points)]
    monkeypatch.setattr(O, "_BLOCK_ELEMENTS", 7)  # one row per block
    assert [f.tolist() for f in non_dominated_sort(points)] == want


def test_stop_after_ranks_only_as_many_fronts_as_needed():
    rng = np.random.default_rng(3)
    points = rng.random((100, 2))
    full = non_dominated_sort(points)
    part = non_dominated_sort(points, stop_after=len(full[0]) + 1)
    assert len(part) == 2 and [f.tolist() for f in part] == [f.tolist() for f in full[:2]]
    assert len(non_dominated_sort(points, stop_after=1)) == 1
    with pytest.raises(ValueError, match="stop_after"):
        non_dominated_sort(points, stop_after=0)


def test_degenerate_inputs():
    assert non_dominated_sort(np.zeros((0, 3))) == []
    assert non_dominated_sort([[1.0, 2.0]])[0].tolist() == [0]
    with pytest.raises(ValueError, match="finite"):
        non_dominated_sort([[1.0, np.nan]])
    with pytest.raises(ValueError, match="2-D"):
        non_dominated_sort([1.0, 2.0])
    with pytest.raises(ValueError, match="maximize needs"):
        non_dominated_sort([[1.0, 2.0]], maximize=[True])


# --- crowding and selection --------------------------------------------------------------------


def test_crowding_distance_of_a_known_front():
    front = [[0.0, 1.0], [0.25, 0.5], [0.5, 0.4], [1.0, 0.0]]
    d = crowding_distance(front)
    assert np.isinf(d[[0, 3]]).all()
    # neighbours of row 1 are rows 0 and 2: (0.5 - 0)/1 + (1.0 - 0.4)/1 ; of row 2: rows 1 and 3
    assert d[1] == pytest.approx(0.5 + 0.6) and d[2] == pytest.approx(0.75 + 0.5)


def test_crowding_ignores_a_tied_objective_and_handles_tiny_sets():
    d = crowding_distance([[0.0, 7.0], [0.5, 7.0], [1.0, 7.0]])
    assert np.isinf(d[0]) and np.isinf(d[2]) and d[1] == pytest.approx(1.0)
    assert np.isinf(crowding_distance([[1.0, 1.0], [2.0, 0.0]])).all()
    assert np.isinf(crowding_distance([[1.0, 1.0]])).all()
    same = crowding_distance([[1.0, 1.0]] * 4)
    assert (same[1:-1] == 0).all()  # no spread at all: nothing to prefer


def test_ranking_exposes_ranks_crowding_and_the_front():
    points = [[3, 3], [1, 4], [4, 1], [2, 2], [1, 1]]
    ranking = pareto_ranking(points)
    assert ranking.ranks.tolist() == [0, 0, 0, 1, 2] and ranking.front.tolist() == [0, 1, 2]
    assert np.isinf(ranking.crowding[[1, 2]]).all() and np.isfinite(ranking.crowding[0])
    assert ranking.n_ranked == 5
    # least crowded first within a front: the extremes (inf) before the interior point
    assert ranking.order().tolist() == [1, 2, 0, 3, 4]
    assert ranking.select(2).tolist() == [1, 2] and ranking.select(99).tolist() == [1, 2, 0, 3, 4]
    with pytest.raises(ValueError, match="k must"):
        ranking.select(0)


def test_nsga2_fills_whole_fronts_then_the_least_crowded_of_the_last():
    # front 0: five points on a line; front 1: a single point
    points = [[0, 4], [1, 3], [2, 2], [3, 1], [4, 0], [1, 1]]
    assert sorted(nsga2_select(points, 5).tolist()) == [0, 1, 2, 3, 4]
    chosen = nsga2_select(points, 3)
    assert chosen[:2].tolist() == [0, 4]  # the extremes are infinitely uncrowded
    assert len(chosen) == 3 and chosen[2] in (1, 2, 3)  # equally spread: lower index wins
    assert chosen[2] == 1
    assert nsga2_select(points, 6).tolist()[-1] == 5  # the dominated point comes last
    assert len(nsga2_select(points, 50)) == 6


def test_unreached_rows_are_marked_by_an_early_stop():
    points = np.random.default_rng(4).random((30, 2))
    ranking = pareto_ranking(points, stop_after=1)
    assert (ranking.ranks[ranking.front] == 0).all()
    unreached = ranking.ranks < 0
    assert unreached.any() and np.isnan(ranking.crowding[unreached]).all()
    assert set(ranking.order().tolist()) == set(ranking.front.tolist())


def test_most_balanced_picks_the_front_point_nearest_the_ideal():
    points = [[1.0, 0.0], [0.0, 1.0], [0.8, 0.8], [0.3, 0.3]]
    assert most_balanced(points).tolist() == [2]
    assert most_balanced(points, k=3).tolist()[0] == 2 and len(most_balanced(points, k=9)) == 3
    assert most_balanced(np.zeros((0, 3))).size == 0
    assert most_balanced([[2.0, 1.0], [1.0, 2.0]], maximize=False).tolist() == [0]  # tie -> index


# --- hypervolume -------------------------------------------------------------------------------


def test_known_hypervolumes():
    assert hypervolume([[1.0, 1.0, 1.0]]) == pytest.approx(1.0)  # the unit cube
    assert hypervolume([[0.5, 0.5, 0.5]]) == pytest.approx(0.125)
    assert hypervolume([[0.5, 1.0], [1.0, 0.5]]) == pytest.approx(0.75)  # 0.5 + 0.5 - 0.25
    assert hypervolume([[3.0]], reference=1.0) == pytest.approx(2.0)
    assert hypervolume(np.zeros((0, 3))) == 0.0
    assert hypervolume([[0.2, 0.9, 0.9], [0.9, 0.2, 0.9], [0.9, 0.9, 0.2]]) == pytest.approx(
        union_hypervolume([[0.2, 0.9, 0.9], [0.9, 0.2, 0.9], [0.9, 0.9, 0.2]], np.zeros(3))
    )


@pytest.mark.parametrize("n_objectives", [1, 2, 3, 4])
def test_hypervolume_matches_inclusion_exclusion(n_objectives):
    rng = np.random.default_rng(10 + n_objectives)
    for _ in range(8):
        points = rng.random((int(rng.integers(1, 8)), n_objectives))
        ref = rng.random(n_objectives) * 0.3
        assert hypervolume(points, ref) == pytest.approx(union_hypervolume(points, ref))


def test_dominated_duplicate_and_out_of_reference_points_change_nothing():
    front = np.array([[0.9, 0.2, 0.5], [0.3, 0.8, 0.6], [0.5, 0.5, 0.9]])
    base = hypervolume(front)
    extra = np.vstack(
        [front, front[0], [0.1, 0.1, 0.1], [0.0, 0.9, 0.9], [-1.0, 5.0, 5.0], [0.9, 0.2, 0.0]]
    )
    assert hypervolume(extra) == pytest.approx(base)  # the last three do not beat the reference
    assert hypervolume(front[::-1]) == pytest.approx(base)  # order does not matter


def test_minimized_objectives_need_their_own_reference():
    points = np.array([[0.2, 0.8], [0.6, 0.4]])
    both_min = hypervolume(points, reference=1.0, maximize=False)
    assert both_min == pytest.approx(union_hypervolume(1.0 - points, np.zeros(2)))
    mixed = hypervolume(points, reference=[0.0, 1.0], maximize=[True, False])
    assert mixed == pytest.approx(union_hypervolume(np.c_[points[:, 0], 1 - points[:, 1]], 0))


def test_hypervolume_input_validation():
    with pytest.raises(ValueError, match="reference needs"):
        hypervolume([[1.0, 1.0]], reference=[0.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="reference must be finite"):
        hypervolume([[1.0, 1.0]], reference=np.nan)
    with pytest.raises(ValueError, match="finite"):
        hypervolume([[1.0, np.inf]])
    with pytest.raises(ValueError, match="maximize needs"):
        hypervolume([[1.0, 1.0]], maximize=[True, True, True])


def test_contributions_are_the_volume_lost_without_each_point():
    points = np.array([[0.9, 0.2, 0.5], [0.3, 0.8, 0.6], [0.5, 0.5, 0.9], [0.1, 0.1, 0.1]])
    contrib = hypervolume_contributions(points)
    total = hypervolume(points)
    for i in range(3):
        assert contrib[i] == pytest.approx(total - hypervolume(np.delete(points, i, axis=0)))
        assert contrib[i] > 0
    assert contrib[3] == 0.0  # dominated
    assert contrib.sum() <= total + 1e-12
    twin = hypervolume_contributions(np.vstack([points[0], points[0], points[1]]))
    assert twin[0] == twin[1] == 0.0 and twin[2] > 0  # a duplicate is covered by its twin
    assert not hypervolume_contributions([[-1.0, -1.0]]).any()


def test_improvement_of_a_candidate_is_the_volume_it_adds():
    front = np.array([[0.9, 0.2, 0.5], [0.3, 0.8, 0.6]])
    candidates = np.array(
        [[0.5, 0.5, 0.9], [0.8, 0.1, 0.4], front[0], [0.0, 0.9, 0.9], [0.7, 0.7, 0.7]]
    )
    gain = hypervolume_improvement(candidates, front)
    for i, c in enumerate(candidates):
        want = hypervolume(np.vstack([front, c])) - hypervolume(front)
        assert gain[i] == pytest.approx(want, abs=1e-12)
    assert gain[0] > 0 and gain[1] == 0 and gain[2] == 0 and gain[3] == 0 and gain[4] > 0
    empty = hypervolume_improvement(candidates[:1], np.zeros((0, 3)))
    assert empty[0] == pytest.approx(0.5 * 0.5 * 0.9)
    with pytest.raises(ValueError, match="same number of objectives"):
        hypervolume_improvement(candidates, [[1.0, 1.0]])
