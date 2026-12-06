import numpy as np
import pytest

from molcompat import non_dominated_mask


def test_maximize_default():
    points = [[1, 1], [2, 2], [3, 0], [0, 3], [1.5, 1.5]]
    # (1,1) and (1.5,1.5) are dominated by (2,2); the other three are mutually non-dominated.
    assert non_dominated_mask(points).tolist() == [False, True, True, True, False]


def test_minimize_all():
    points = [[1, 1], [2, 2], [0, 3]]
    assert non_dominated_mask(points, maximize=False).tolist() == [True, False, True]


def test_mixed_directions():
    # maximize col 0, minimize col 1
    points = [[1, 1], [2, 1], [2, 2], [0, 0]]
    assert non_dominated_mask(points, maximize=[True, False]).tolist() == [False, True, False, True]


def test_duplicates_are_all_kept():
    assert non_dominated_mask([[1, 1], [1, 1], [0, 0]]).tolist() == [True, True, False]


def test_single_point_and_empty():
    assert non_dominated_mask([[0.3, 0.7]]).tolist() == [True]
    assert non_dominated_mask(np.empty((0, 3))).shape == (0,)


def test_front_is_nonempty_and_mutually_non_dominated():
    rng = np.random.default_rng(0)
    points = rng.random((200, 3))
    mask = non_dominated_mask(points)
    assert mask.any()
    front = points[mask]
    # No front member dominates another, and every excluded point is dominated by a front member.
    assert non_dominated_mask(front).all()
    for p in points[~mask]:
        assert ((front >= p).all(axis=1) & (front > p).any(axis=1)).any()


@pytest.mark.parametrize(
    "objectives, maximize",
    [
        ([1, 2, 3], True),  # not 2-D
        (np.empty((3, 0)), True),  # no objectives
        ([[1.0, np.nan]], True),
        ([[1.0, np.inf]], True),
        ([[1.0, 2.0]], [True, True, True]),  # wrong number of flags
    ],
)
def test_invalid_input_rejected(objectives, maximize):
    with pytest.raises(ValueError):
        non_dominated_mask(objectives, maximize=maximize)
