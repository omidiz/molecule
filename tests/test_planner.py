import json

import numpy as np
import pytest

from molcompat.planner import (
    BootstrapEnsemble,
    PlannerConfig,
    Preprocessor,
    RidgeLearner,
    TruthFront,
    cheap_baseline,
    compute_to_reach,
    curve_for_order,
    farthest_point_sample,
    make_surrogate,
    random_baseline,
    run_planner,
    select_batch,
)
from molcompat.planner.surrogate import learner_factory


def sigmoid(z):
    return 1.0 / (1.0 + np.exp(-z))


def pool(seed=0, n=600, nonlinear=False, noise=0.0):
    """Features F and the objectives (chemistry, physics, biology) as functions of them: chemistry
    is the cheap objective, the other two are what the oracle pays for."""
    rng = np.random.default_rng(seed)
    F = rng.normal(size=(n, 8))
    chem = sigmoid(F[:, 0] + 0.5 * F[:, 1])
    if nonlinear:
        phys = sigmoid(1.5 * np.sin(F[:, 2]) - 0.8 * F[:, 0] + 0.5 * F[:, 3] * F[:, 4])
        bio = sigmoid(F[:, 1] * F[:, 5] + 0.7 * F[:, 6] - 0.5 * np.abs(F[:, 7]))
    else:
        phys = sigmoid(F[:, 2] - 0.8 * F[:, 0] + 0.5 * F[:, 3])
        bio = sigmoid(F[:, 5] + 0.7 * F[:, 6] - 0.5 * F[:, 7])
    truth = np.column_stack([chem, phys, bio]) + noise * rng.normal(size=(n, 3))
    return F, np.clip(truth, 0, 1)


class Recorder:
    """An oracle that looks scores up in ``truth`` and remembers every call."""

    def __init__(self, truth, fail=()):
        self.truth, self.fail, self.calls = truth, set(fail), []

    def __call__(self, rows):
        self.calls.append(np.asarray(rows).copy())
        out = self.truth[rows, 1:].copy()
        for i, row in enumerate(rows):
            if int(row) in self.fail:
                out[i] = np.nan
        return out


SMALL = dict(n_init=20, batch_size=10, n_models=8)


# --- preprocessing and surrogate ---------------------------------------------------------------


def test_preprocessor_imputes_standardizes_and_drops_unusable_columns():
    X = np.array(
        [
            [1.0, 5.0, np.nan, 7.0],
            [3.0, 5.0, np.nan, np.nan],
            [2.0, 5.0, np.nan, 9.0],
            [np.nan, 5.0, np.nan, 8.0],
        ]
    )
    pre = Preprocessor().fit(X)
    out = pre.transform(X)
    assert pre.n_features_ == 2 and out.shape == (4, 2)  # the constant and the all-missing go
    assert not np.isnan(out).any() and np.allclose(out.mean(axis=0), 0, atol=1e-12)
    assert np.allclose(out.std(axis=0), 1.0)
    assert pre.transform([[2.0, 5.0, 0.0, 8.0]]).shape == (1, 2)
    with pytest.raises(ValueError, match="expected 4 feature columns"):
        pre.transform(np.zeros((2, 3)))
    with pytest.raises(ValueError, match="inf"):
        Preprocessor().fit([[1.0, np.inf]])
    with pytest.raises(ValueError, match="non-empty 2-D"):
        Preprocessor().fit(np.zeros((0, 3)))


def linear_data(n=60, noise=0.0, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.uniform(-1, 1, size=(n, 3))
    Y = np.column_stack([X @ [1.0, -2.0, 0.5], X @ [0.0, 1.0, 1.0] + 3]) + noise * rng.normal(
        size=(n, 2)
    )
    return X, Y


def test_ridge_ensemble_recovers_a_linear_map_for_several_objectives():
    X, Y = linear_data()
    model = make_surrogate("ridge", 12).fit(X, Y, np.random.default_rng(0))
    Xt, Yt = linear_data(40, seed=1)
    mean, std = model.predict(Xt)
    assert mean.shape == std.shape == (40, 2)
    assert np.sqrt(((mean - Yt) ** 2).mean()) < 0.05
    assert model.noise_.max() < 0.05  # noiseless: nothing left unexplained out of bag


def test_uncertainty_grows_away_from_the_data_and_with_noise():
    X, Y = linear_data(40, noise=0.0)
    model = make_surrogate("ridge", 40).fit(X, Y, np.random.default_rng(0))
    inside = model.predict([[0.0, 0.0, 0.0]])[1]
    far = model.predict([[30.0, -30.0, 30.0]])[1]
    assert (far > 5 * inside).all()  # the ensemble members disagree when extrapolating

    Xn, Yn = linear_data(200, noise=0.5)
    noisy = make_surrogate("ridge", 20).fit(Xn, Yn, np.random.default_rng(0))
    assert np.allclose(noisy.noise_, 0.5, atol=0.1)  # the out-of-bag floor finds the noise level
    assert (noisy.predict([[0.0, 0.0, 0.0]])[1] >= noisy.noise_).all()


def test_trees_follow_a_nonlinear_score_that_ridge_cannot():
    rng = np.random.default_rng(0)
    X = rng.uniform(-3, 3, size=(300, 2))

    def f(A):
        return np.sin(A[:, 0]) * np.cos(A[:, 1])

    Xt = rng.uniform(-3, 3, size=(200, 2))
    errors = {}
    for kind in ("ridge", "trees"):
        model = make_surrogate(kind, 20).fit(X, f(X), np.random.default_rng(1))
        mean, std = model.predict(Xt)
        errors[kind] = np.sqrt(((mean[:, 0] - f(Xt)) ** 2).mean())
        assert std.shape == (200, 1)
    assert errors["trees"] < 0.6 * errors["ridge"]


def test_surrogate_is_reproducible_given_the_generator():
    X, Y = linear_data(30, noise=0.1)
    a = make_surrogate("ridge", 6).fit(X, Y, np.random.default_rng(5)).predict(X[:5])
    b = make_surrogate("ridge", 6).fit(X, Y, np.random.default_rng(5)).predict(X[:5])
    c = make_surrogate("ridge", 6).fit(X, Y, np.random.default_rng(6)).predict(X[:5])
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    assert not np.array_equal(a[0], c[0])


def test_surrogate_input_checks():
    X, Y = linear_data(10)
    rng = np.random.default_rng(0)
    with pytest.raises(ValueError, match="n_models"):
        BootstrapEnsemble(learner_factory("ridge"), 1)
    with pytest.raises(ValueError, match="unknown surrogate 'forest'"):
        make_surrogate("forest")
    with pytest.raises(ValueError, match="at least 2 training rows"):
        make_surrogate().fit(X[:1], Y[:1], rng)
    with pytest.raises(ValueError, match="finite"):
        make_surrogate().fit(X, np.where(np.arange(10)[:, None] == 3, np.nan, Y), rng)
    with pytest.raises(ValueError, match="same number of rows"):
        make_surrogate().fit(X, Y[:5], rng)
    with pytest.raises(ValueError, match="alpha"):
        RidgeLearner(alpha=-1)
    one = make_surrogate().fit(X, Y[:, 0], rng)  # a 1-D target is one objective
    assert one.predict(X)[0].shape == (10, 1)


# --- initial design and acquisition ------------------------------------------------------------


def test_farthest_point_sampling_spreads_over_clusters_and_never_repeats():
    rng = np.random.default_rng(0)
    clusters = np.vstack([rng.normal(0, 0.01, size=(10, 2)), rng.normal(100, 0.01, size=(10, 2))])
    picked = farthest_point_sample(clusters, 2, np.random.default_rng(1))
    assert sorted(picked // 10) == [0, 1]  # one point in each cluster
    allrows = farthest_point_sample(clusters, 99, np.random.default_rng(1))
    assert sorted(allrows.tolist()) == list(range(20))
    same = farthest_point_sample(np.ones((5, 2)), 5, np.random.default_rng(1))
    assert sorted(same.tolist()) == [0, 1, 2, 3, 4]  # identical rows are still distinct picks
    assert farthest_point_sample(clusters, 0, np.random.default_rng(1)).size == 0
    again = farthest_point_sample(clusters, 5, np.random.default_rng(3))
    assert np.array_equal(again, farthest_point_sample(clusters, 5, np.random.default_rng(3)))


def pick(acquisition, k, mean, std, *, cheap=None, archive=None, **options):
    mean, std = np.asarray(mean, float), np.asarray(std, float)
    n = len(mean)
    return select_batch(
        acquisition,
        k,
        cheap=np.full((n, 1), 0.5) if cheap is None else np.asarray(cheap, float),
        mean=mean,
        std=std,
        archive=np.zeros((0, 3)) if archive is None else np.asarray(archive, float),
        scale=np.ones(mean.shape[1]),
        rng=np.random.default_rng(0),
        **options,
    )


def test_optimism_prefers_an_uncertain_candidate_only_when_beta_says_so():
    mean = [[0.9, 0.9], [0.2, 0.2], [0.2, 0.2]]
    std = [[0.0, 0.0], [0.0, 0.0], [0.5, 0.5]]
    both = pick("pareto", 2, mean, std, beta=1.0, explore_fraction=0.0)
    assert both.tolist() == [0, 2]  # 0.2 + 0.5 beats 0.2
    assert 2 not in pick("pareto", 2, mean, std, beta=0.0, explore_fraction=0.0)  # tie -> index


def test_a_candidate_an_evaluated_molecule_dominates_is_not_worth_paying_for():
    mean = [[0.6, 0.6], [0.3, 0.9], [0.99, 0.3]]
    archive = [[0.5, 0.95, 0.95]]  # cheap 0.5 (as the candidates), then two high expensive scores
    chosen = pick("pareto", 1, mean, np.zeros((3, 2)), archive=archive, explore_fraction=0.0)
    assert chosen.tolist() == [2]  # candidates 0 and 1 are dominated by the archive point
    first = pick("pareto", 3, mean, np.zeros((3, 2)), archive=archive, explore_fraction=0.0)
    assert first[0] == 2 and sorted(first.tolist()) == [0, 1, 2]


def test_exploration_share_goes_to_the_most_uncertain_remaining_candidates():
    mean = [[0.9, 0.9], [0.8, 0.8], [0.1, 0.1], [0.1, 0.1]]
    std = [[0.0, 0.0], [0.0, 0.0], [0.05, 0.05], [0.3, 0.3]]
    chosen = pick("pareto", 2, mean, std, beta=0.0, explore_fraction=0.5)
    assert chosen.tolist() == [0, 3]  # one exploit pick, one for the largest std
    chosen = pick("pareto", 4, mean, std, beta=0.0, explore_fraction=1.0)
    assert sorted(chosen.tolist()) == [0, 1, 2, 3]  # at least one pick is always an exploit pick


def test_uncertainty_and_random_acquisitions_and_edge_sizes():
    mean = np.zeros((6, 2))
    std = np.array([[0.1, 0.1], [0.5, 0.0], [0.2, 0.2], [0.4, 0.4], [0.0, 0.0], [0.3, 0.0]])
    assert pick("uncertainty", 3, mean, std).tolist() == [3, 1, 2]  # 0.8, 0.5, 0.4 summed
    rand = pick("random", 4, mean, std)
    assert len(set(rand.tolist())) == 4 and rand.tolist() == sorted(rand.tolist())
    assert len(pick("pareto", 99, mean, std)) == 6  # capped at the candidates
    assert pick("pareto", 0, mean, std).size == 0


def test_hypervolume_improvement_picks_the_candidate_that_adds_the_most_volume():
    archive = [[0.5, 0.5, 0.5]]
    cheap = [[0.5], [0.5], [0.5]]
    mean = [[0.55, 0.55], [0.95, 0.60], [0.50, 0.50]]  # 1: big gain; 0: small gain; 2: none
    zeros = np.zeros((3, 2))
    chosen = pick("hvi", 2, mean, zeros, cheap=cheap, archive=archive, explore_fraction=0.0)
    assert chosen.tolist() == [1, 0]
    with_pareto = pick("hvi", 3, mean, zeros, cheap=cheap, archive=archive, explore_fraction=0.0)
    assert with_pareto[:2].tolist() == [1, 0] and with_pareto[2] == 2  # the rest, by Pareto rank
    unknown = pick("hvi", 1, mean, zeros, cheap=cheap, explore_fraction=0.0)  # empty archive
    assert unknown.tolist() == [1]


# --- the loop ----------------------------------------------------------------------------------


def test_a_replay_spends_exactly_the_budget_and_never_asks_twice():
    F, truth = pool()
    oracle = Recorder(truth)
    cfg = PlannerConfig(budget=80, **SMALL)
    result = run_planner(F, truth[:, :1], oracle, cfg, truth=truth)
    asked = np.concatenate(oracle.calls)
    assert len(asked) == len(set(asked.tolist())) == 80 == len(result.asked)
    assert np.array_equal(asked, result.asked)
    assert [len(c) for c in oracle.calls] == [20, *[10] * 6]
    h = result.history
    assert [r.round for r in h] == list(range(7)) and h[-1].n_asked == 80
    assert h[-1].compute_fraction == pytest.approx(80 / 600) and h[
        -1
    ].compute_saved == pytest.approx(520 / 600)
    assert all(a.pareto_recall <= b.pareto_recall for a, b in zip(h, h[1:], strict=False))
    assert all(a.hypervolume <= b.hypervolume + 1e-12 for a, b in zip(h, h[1:], strict=False))
    assert all(0 <= r.pareto_precision <= 1 and 0 < r.hypervolume_ratio <= 1 for r in h)
    assert result.names == ("cheap_0", "expensive_0", "expensive_1")
    scored = result.asked
    assert (
        np.isfinite(result.objectives[scored]).all()
        and np.isnan(np.delete(result.objectives, scored, 0)[:, 1:]).all()
    )
    assert set(result.front.tolist()) <= set(scored.tolist())
    assert result.predicted_mean.shape == (600, 2) and result.predicted_std.shape == (600, 2)


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_the_planner_finds_far_more_of_the_front_than_random_or_screening(seed):
    F, truth = pool(seed)
    budget = 90
    cfg = PlannerConfig(budget=budget, seed=seed, **SMALL)
    result = run_planner(F, truth[:, :1], Recorder(truth), cfg, truth=truth)
    reference = TruthFront.of(truth)
    all_rows = np.arange(len(F))
    random = random_baseline(all_rows, reference, [budget], seeds=range(20))[0]
    screening = cheap_baseline(truth[:, :1], all_rows, reference, [budget])[0]
    final = result.history[-1]
    assert final.pareto_recall >= random["pareto_recall"] + 0.4
    assert final.pareto_recall >= screening["pareto_recall"] + 0.2
    assert final.hypervolume_ratio > 0.97


def test_the_surrogate_is_checked_against_each_new_batch():
    F, truth = pool()  # linear and noiseless: the ridge surrogate should be nearly right
    result = run_planner(F, truth[:, :1], Recorder(truth), PlannerConfig(budget=100, **SMALL))
    assert result.history[0].surrogate_rmse is None
    later = result.history[3:]
    assert all(len(r.surrogate_rmse) == 2 and max(r.surrogate_rmse) < 0.1 for r in later)
    assert all(min(r.surrogate_coverage) >= 0.8 for r in later)


def test_screened_out_and_unscorable_rows_are_never_asked():
    F, truth = pool()
    eligible = np.ones(600, dtype=bool)
    eligible[::3] = False  # 200 rows fail the cheap screen
    cheap = truth[:, :1].copy()
    cheap[1] = np.nan  # no cheap score: not a candidate either
    oracle = Recorder(truth)
    result = run_planner(F, cheap, oracle, PlannerConfig(budget=60, **SMALL), eligible=eligible)
    asked = set(np.concatenate(oracle.calls).tolist())
    assert not asked & set(np.flatnonzero(~eligible).tolist()) and 1 not in asked
    assert result.n_candidates == 399 and result.to_dict()["n_screened_out"] == 201
    assert result.history[-1].compute_fraction == pytest.approx(60 / 399)


def test_a_budget_larger_than_the_pool_evaluates_everything():
    F, truth = pool(n=40)
    result = run_planner(
        F, truth[:, :1], Recorder(truth), PlannerConfig(budget=500, **SMALL), truth=truth
    )
    assert len(result.asked) == 40 and result.history[-1].compute_saved == 0.0
    assert result.history[-1].pareto_recall == 1.0 and result.history[
        -1
    ].hypervolume_ratio == pytest.approx(1.0)


def test_rows_the_oracle_cannot_score_cost_compute_but_are_not_retried_or_used():
    F, truth = pool()
    failing = set(range(0, 600, 7))
    truth_known = truth.copy()
    truth_known[list(failing)] = np.nan  # replay truth: those rows could not be scored
    oracle = Recorder(truth, fail=failing)
    result = run_planner(
        F, truth[:, :1], oracle, PlannerConfig(budget=120, **SMALL), truth=truth_known
    )
    asked = np.concatenate(oracle.calls)
    assert len(asked) == len(set(asked.tolist())) == 120  # a failure is not asked again
    assert set(result.failed.tolist()) == failing & set(asked.tolist()) and len(result.failed) > 5
    last = result.history[-1]
    assert last.n_failed == len(result.failed) and last.n_scored == 120 - len(result.failed)
    assert not set(result.front.tolist()) & failing
    assert last.pareto_recall > 0.3  # still learns from the rows that did score


def test_a_pool_where_nothing_scores_still_finishes_without_a_front():
    F, truth = pool(n=60)
    result = run_planner(
        F,
        truth[:, :1],
        lambda rows: np.full((len(rows), 2), np.nan),
        PlannerConfig(budget=40, **SMALL),
    )
    assert len(result.asked) == 40 and len(result.failed) == 40 and len(result.front) == 0
    assert result.history[-1].front_size == 0 and result.history[-1].hypervolume == 0.0
    assert result.predicted_mean is None


def test_runs_are_reproducible_and_depend_on_the_seed():
    F, truth = pool()

    def run(seed):
        config = PlannerConfig(budget=60, seed=seed, **SMALL)
        return run_planner(F, truth[:, :1], Recorder(truth), config).asked

    assert np.array_equal(run(3), run(3)) and not np.array_equal(run(3), run(4))


@pytest.mark.parametrize("acquisition", ["hvi", "uncertainty", "random", "pareto"])
@pytest.mark.parametrize("surrogate", ["ridge", "trees"])
def test_every_acquisition_and_surrogate_runs(acquisition, surrogate):
    F, truth = pool(n=150, nonlinear=True)
    cfg = PlannerConfig(
        budget=45, acquisition=acquisition, surrogate=surrogate, hvi_candidates=20, **SMALL
    )
    result = run_planner(F, truth[:, :1], Recorder(truth), cfg, truth=truth)
    assert len(result.asked) == 45 and result.history[-1].pareto_recall > 0


def test_a_surrogate_instance_is_refit_every_round():
    fits = []

    class Counting(RidgeLearner):
        def fit(self, X, Y):
            fits.append(len(X))
            return super().fit(X, Y)

    F, truth = pool(n=100)
    surrogate = BootstrapEnsemble(lambda seed: Counting(), n_models=2)
    run_planner(
        F, truth[:, :1], Recorder(truth), PlannerConfig(budget=40, **SMALL), surrogate=surrogate
    )
    # 2 rounds after the initial batch + the final model for the predictions; 2 members each
    assert len(fits) == 2 * 3 and fits[0] <= 20 and fits[-1] <= 40


def test_a_live_run_without_the_truth_reports_no_recall_and_names_objectives():
    F, truth = pool(n=100)
    cheap = truth[:, :2]  # two cheap objectives, one expensive
    result = run_planner(
        F,
        cheap,
        lambda rows: truth[rows, 2:],
        PlannerConfig(budget=30, **SMALL),
        objective_names=["chemistry", "size", "biology"],
    )
    assert result.names == ("chemistry", "size", "biology") and result.n_cheap == 2
    assert all(r.pareto_recall is None and r.hypervolume_ratio is None for r in result.history)
    assert result.objectives.shape == (100, 3)
    summary = json.loads(json.dumps(result.to_dict()))
    assert summary["objectives"] == ["chemistry", "size", "biology"] and summary["n_asked"] == 30
    assert summary["config"]["acquisition"] == "pareto"
    assert len(summary["history"]) == 2  # the initial 20, then one batch of 10


def test_run_planner_rejects_inconsistent_inputs():
    F, truth = pool(n=50)
    cfg = PlannerConfig(budget=10, **SMALL)
    oracle = Recorder(truth)
    with pytest.raises(ValueError, match="one row per row of cheap"):
        run_planner(F, truth[:10, :1], oracle, cfg)
    with pytest.raises(ValueError, match="eligible needs 50 flags"):
        run_planner(F, truth[:, :1], oracle, cfg, eligible=np.ones(7, bool))
    with pytest.raises(ValueError, match="no candidate"):
        run_planner(F, truth[:, :1], oracle, cfg, eligible=np.zeros(50, bool))
    with pytest.raises(ValueError, match="truth needs one row"):
        run_planner(F, truth[:, :1], oracle, cfg, truth=truth[:10])
    with pytest.raises(ValueError, match="oracle returned shape"):
        run_planner(F, truth[:, :1], lambda rows: truth[:3, 1:], cfg)
    with pytest.raises(ValueError, match="objective names"):
        run_planner(F, truth[:, :1], oracle, cfg, objective_names=["a", "b"])
    counts = iter([2, 1, 2, 2, 2])
    longer = PlannerConfig(budget=40, **SMALL)  # needs a second oracle call to notice
    with pytest.raises(ValueError, match="changed its number of objectives"):
        run_planner(F, truth[:, :1], lambda rows: truth[rows, : 1 + next(counts)][:, 1:], longer)


def test_config_validation():
    for bad in (
        dict(budget=0),
        dict(budget=5, n_init=0),
        dict(budget=5, batch_size=0),
        dict(budget=5, acquisition="ucb"),
        dict(budget=5, explore_fraction=1.5),
        dict(budget=5, beta=-1.0),
        dict(budget=5, beta=float("nan")),
        dict(budget=5, n_models=1),
        dict(budget=5, surrogate="forest"),
        dict(budget=5, hvi_candidates=0),
    ):
        with pytest.raises(ValueError):
            PlannerConfig(**bad)


# --- metrics and baselines ---------------------------------------------------------------------


def test_truth_front_metrics_on_a_known_pool():
    truth = np.array([[1.0, 0.1], [0.1, 1.0], [0.6, 0.6], [0.5, 0.5], [0.2, 0.2], [np.nan, 1.0]])
    reference = TruthFront.of(truth)
    assert reference.front.tolist() == [0, 1, 2]  # the NaN row is not part of the truth
    assert reference.hypervolume == pytest.approx(0.1 + 0.6 * 0.5 + 0.1 * 0.4)  # staircase area
    nothing = reference.metrics([])
    assert nothing["pareto_recall"] == 0.0 and nothing["front_size"] == 0
    only_bad = reference.metrics([3, 4, 5])  # a dominated pair and an unscorable row
    assert only_bad["pareto_recall"] == 0.0 and only_bad["pareto_precision"] == 0.0
    assert only_bad["front_size"] == 1  # row 3 dominates row 4
    part = reference.metrics([0, 2, 3, 5])
    assert part["pareto_recall"] == pytest.approx(2 / 3) and part["pareto_precision"] == 1.0
    assert part["hypervolume_ratio"] == pytest.approx((0.1 + 0.6 * 0.5) / 0.44)
    everything = reference.metrics(np.arange(6))
    assert everything["pareto_recall"] == everything["pareto_precision"] == 1.0
    assert everything["hypervolume_ratio"] == pytest.approx(1.0)
    with pytest.raises(ValueError, match="2-D"):
        TruthFront.of([1.0, 2.0])
    with pytest.raises(ValueError, match="no row with all objectives finite"):
        TruthFront.of([[np.nan, 1.0]])


def test_baseline_curves_are_monotone_and_reach_full_recall_at_the_full_pool():
    F, truth = pool(n=200)
    reference = TruthFront.of(truth)
    rows = np.arange(200)
    budgets = [10, 50, 100, 200]
    rand = random_baseline(rows, reference, budgets, seeds=range(10))
    recalls = [p["pareto_recall"] for p in rand]
    assert recalls == sorted(recalls) and recalls[-1] == 1.0 and rand[-1]["pareto_recall_sd"] == 0.0
    assert rand[0]["pareto_recall_sd"] > 0 and [p["n_evaluated"] for p in rand] == budgets
    assert recalls[1] == pytest.approx(50 / 200, abs=0.12)  # random sampling finds ~ its share
    cheap = cheap_baseline(truth[:, :1], rows, reference, budgets)
    assert (
        cheap[-1]["pareto_recall"] == 1.0 and cheap[0]["pareto_recall"] <= cheap[1]["pareto_recall"]
    )
    order = np.argsort(-truth[:, 0])
    assert curve_for_order(order, reference, [10])[0] == cheap[0] | {"n_evaluated": 10}


def test_compute_needed_to_reach_a_recall():
    curve = [
        {"n_evaluated": 100, "pareto_recall": 0.9},
        {"n_evaluated": 20, "pareto_recall": 0.2},
        {"n_evaluated": 50, "pareto_recall": 0.6},
    ]
    assert compute_to_reach(curve, 0.5) == 50 and compute_to_reach(curve, 0.9) == 100
    assert compute_to_reach(curve, 0.95) is None and compute_to_reach(curve, 0.0) == 20
