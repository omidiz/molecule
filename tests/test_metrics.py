import math

import numpy as np
import pytest
from sklearn import metrics as skm

from molcompat.benchmark import metrics as m


def random_problem(n=300, seed=0, ties=False, base_rate=0.8):
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < base_rate).astype(float)
    score = rng.normal(size=n) + 0.8 * y
    if ties:
        score = np.round(score, 1)  # many exact ties
    return y, score


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("ties", [False, True])
def test_rank_metrics_match_scikit_learn(seed, ties):
    y, s = random_problem(seed=seed, ties=ties)
    assert m.roc_auc(y, s) == pytest.approx(skm.roc_auc_score(y, s), abs=1e-12)
    assert m.average_precision(y, s) == pytest.approx(skm.average_precision_score(y, s), abs=1e-12)
    assert m.average_precision(y, s, positive=0) == pytest.approx(
        skm.average_precision_score(1 - y, -s), abs=1e-12
    )


def test_probability_metrics_match_scikit_learn():
    y, s = random_problem(seed=7)
    p = 1 / (1 + np.exp(-s))
    assert m.brier_score(y, p) == pytest.approx(skm.brier_score_loss(y, p), abs=1e-12)
    assert m.log_loss(y, p) == pytest.approx(skm.log_loss(y, p), abs=1e-9)


def test_known_values_and_extremes():
    y = [0, 0, 1, 1]
    assert m.roc_auc(y, [0.1, 0.2, 0.8, 0.9]) == 1.0
    assert m.roc_auc(y, [0.9, 0.8, 0.2, 0.1]) == 0.0
    assert m.roc_auc(y, [0.5, 0.5, 0.5, 0.5]) == 0.5  # all tied: chance
    assert m.average_precision(y, [0.1, 0.2, 0.8, 0.9]) == 1.0
    assert m.brier_score([1, 0], [1.0, 0.0]) == 0.0
    assert m.brier_score([1, 0], [0.0, 1.0]) == 1.0


def test_undefined_metrics_are_nan_not_errors():
    assert math.isnan(m.roc_auc([1, 1, 1], [0.1, 0.2, 0.3]))
    assert math.isnan(m.roc_auc([0, 0], [0.1, 0.2]))
    assert math.isnan(m.average_precision([1, 1], [0.1, 0.2]))
    assert math.isnan(m.average_precision([1, 1], [0.1, 0.2], positive=0))


@pytest.mark.parametrize(
    "call",
    [
        lambda: m.roc_auc([0, 1, 2], [0.1, 0.2, 0.3]),  # not binary
        lambda: m.roc_auc([0, 1], [0.1, math.nan]),  # non-finite score
        lambda: m.roc_auc([0, 1], [0.1]),  # length mismatch
        lambda: m.brier_score([0, 1], [0.1, 1.2]),  # not a probability
        lambda: m.average_precision([0, 1], [0.1, 0.2], positive=2),
    ],
)
def test_invalid_input_is_rejected(call):
    with pytest.raises(ValueError):
        call()


def test_reliability_bins_are_equal_count_and_cover_everything():
    y, s = random_problem(n=250, seed=3)
    p = 1 / (1 + np.exp(-s))
    rows = m.reliability_table(y, p, n_bins=10)
    assert len(rows) == 10 and sum(r["n"] for r in rows) == 250
    assert max(r["n"] for r in rows) - min(r["n"] for r in rows) <= 1
    assert [r["mean_pred"] for r in rows] == sorted(r["mean_pred"] for r in rows)
    assert sum(r["frac_pos"] * r["n"] for r in rows) == pytest.approx(y.sum())
    assert len(m.reliability_table([0, 1], [0.2, 0.8], n_bins=10)) == 2  # fewer points than bins


def test_ece_is_zero_for_calibrated_and_large_for_overconfident():
    rng = np.random.default_rng(0)
    p = rng.random(20000)
    y = (rng.random(20000) < p).astype(float)  # perfectly calibrated by construction
    assert m.expected_calibration_error(y, p) < 0.02
    assert m.expected_calibration_error(y, np.where(p > 0.5, 0.99, 0.01)) > 0.2
    assert m.expected_calibration_error([1, 0, 1, 0], [1.0, 0.0, 1.0, 0.0]) == 0.0


def test_platt_scaling_recovers_a_known_logistic_and_is_monotone():
    rng = np.random.default_rng(1)
    s = rng.normal(size=20000)
    y = (rng.random(20000) < 1 / (1 + np.exp(-(2.0 * s - 0.5)))).astype(float)
    scaler = m.PlattScaler.fit(s, y)
    assert scaler.a == pytest.approx(2.0, abs=0.1) and scaler.b == pytest.approx(-0.5, abs=0.1)
    p = scaler.predict(np.array([-1.0, 0.0, 1.0]))
    assert np.all(np.diff(p) > 0) and np.all((p > 0) & (p < 1))


def test_platt_scaling_edge_cases():
    constant = m.PlattScaler.fit([0.3, 0.3, 0.3, 0.3], [1, 1, 1, 0])
    assert constant.predict([0.3])[0] == pytest.approx(0.75)  # the base rate
    with pytest.raises(ValueError, match="both classes"):
        m.PlattScaler.fit([0.1, 0.2], [1, 1])
    # separable data must not blow up (the ridge keeps the slope finite)
    separable = m.PlattScaler.fit([0.0, 0.1, 0.9, 1.0], [0, 0, 1, 1])
    assert math.isfinite(separable.a) and separable.a > 0


def test_cluster_bootstrap_resamples_whole_groups():
    groups = ["a"] * 3 + ["b"] * 3 + ["c"] * 3
    seen = []

    def statistic(indices):
        seen.append(sorted(set(groups[i] for i in indices)))
        counts = {g: sum(1 for i in indices if groups[i] == g) for g in "abc"}
        assert all(c % 3 == 0 for c in counts.values())  # a group enters whole, 3 per copy
        return float(len(indices))

    interval = m.cluster_bootstrap(statistic, groups, n_boot=50, seed=0)
    assert interval.n_valid == 50 and interval.low == interval.high == 9.0
    assert any(len(s) < 3 for s in seen)  # some resamples miss a group, as a bootstrap should


def test_cluster_bootstrap_interval_covers_the_estimate_and_is_reproducible():
    y, s = random_problem(n=400, seed=5)
    groups = [f"g{i // 2}" for i in range(400)]
    stat = lambda idx: m.roc_auc(y[idx], s[idx])  # noqa: E731
    a = m.cluster_bootstrap(stat, groups, n_boot=200, seed=1)
    b = m.cluster_bootstrap(stat, groups, n_boot=200, seed=1)
    assert a == b
    assert a.low < m.roc_auc(y, s) < a.high and a.high - a.low < 0.2


def test_cluster_bootstrap_skips_undefined_resamples_and_validates():
    interval = m.cluster_bootstrap(lambda idx: math.nan, ["a", "b"], n_boot=5)
    assert interval.n_valid == 0 and math.isnan(interval.low)
    with pytest.raises(ValueError):
        m.cluster_bootstrap(lambda idx: 0.0, ["a"], level=1.5)
