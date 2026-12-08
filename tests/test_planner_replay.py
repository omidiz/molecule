import csv
import json
import xml.dom.minidom

import numpy as np
import pytest

from molcompat.planner import (
    ReplayConfig,
    constant_objectives,
    format_replay_report,
    planner_objectives,
    run_replay,
    write_replay,
)
from molcompat.planner.replay import curve_rows
from test_planner import pool

NAMES = ["chemistry", "physics", "biology"]
FAST = ReplayConfig(
    acquisitions=("pareto", "random"),
    seeds=(0, 1),
    fractions=(0.1, 0.25),
    surrogate="ridge",
    n_init=20,
    batch_size=10,
    n_models=8,
    baseline_seeds=6,
    recall_targets=(0.5, 0.9),
)


@pytest.fixture(scope="module")
def replay():
    features, truth = pool(1, n=400)
    return run_replay(features, NAMES, truth, 1, config=FAST), features, truth


# --- objectives from a formula's layer scores ---------------------------------------------------


def test_objectives_put_the_cheap_layer_first_and_order_the_rest():
    scores = {
        "biology": np.array([0.1, 0.2]),
        "physics": np.array([0.3, 0.4]),
        "chemistry": np.array([0.5, np.nan]),
        "extra": np.array([0.9, 0.9]),
    }
    names, n_cheap, matrix = planner_objectives(scores)
    assert names == ["chemistry", "physics", "biology", "extra"] and n_cheap == 1
    assert matrix.shape == (2, 4) and matrix[0].tolist() == [0.5, 0.3, 0.1, 0.9]
    assert np.isnan(matrix[1, 0])
    names, n_cheap, _ = planner_objectives({"physics": [1.0], "chemistry": [1.0]})
    assert names == ["chemistry", "physics"]
    with pytest.raises(ValueError, match="no \\['chemistry'\\] layer"):
        planner_objectives({"physics": [1.0]})
    with pytest.raises(ValueError, match="at least one non-cheap layer"):
        planner_objectives({"chemistry": [1.0]})


def test_constant_objectives_are_named():
    matrix = np.column_stack([[0.1, 0.2, 0.3], [0.5, 0.5, np.nan], [np.nan, np.nan, np.nan]])
    assert constant_objectives(["a", "b", "c"], matrix) == ["b"]  # all-missing is not "constant"


# --- the replay --------------------------------------------------------------------------------


def test_the_replay_describes_the_pool_and_the_true_front(replay):
    result, _, truth = replay
    assert result["objectives"] == NAMES and result["n_rows"] == 400 == result["n_candidates"]
    assert result["n_screened_out"] == 0 and result["screened_out_front_members"] == 0
    assert 5 < result["true_front_size"] < 100 and 0 < result["true_hypervolume"] < 1
    assert result["constant_objectives"] == []
    assert result["budget"] == 100 and result["schedule"][0] == 20 and result["schedule"][-1] == 100
    assert result["fraction_targets"] == {"0.1": 40, "0.25": 100}
    assert set(result["curves"]) == {
        "planner:pareto",
        "planner:random",
        "baseline:random",
        "baseline:cheap_only",
    }
    assert {r["acquisition"] for r in result["runs"]} == {"pareto", "random"}
    assert len(result["runs"]) == 4  # 2 acquisitions x 2 seeds


def test_every_method_is_measured_at_the_same_budgets(replay):
    result, _, _ = replay
    grids = {m: [p["n_evaluated"] for p in c] for m, c in result["curves"].items()}
    assert all(g == result["schedule"] for g in grids.values())
    for method, entry in result["methods"].items():
        assert set(entry["at_fraction"]) == {"0.1", "0.25"}
        # the first budget on the schedule that has spent at least 10% / 25% of the pool
        assert [entry["at_fraction"][f]["n_evaluated"] for f in ("0.1", "0.25")] == [40, 100]
        recalls = [p["pareto_recall_mean"] for p in result["curves"][method]]
        assert recalls == sorted(recalls) or method == "baseline:random"  # means of monotone runs
        assert all(0 <= r <= 1 for r in recalls)


def test_the_planner_saves_compute_over_random_and_screening(replay):
    result, _, _ = replay
    final = {m: e["at_fraction"]["0.25"] for m, e in result["methods"].items()}
    planner, random, screening = (
        final["planner:pareto"],
        final["baseline:random"],
        final["baseline:cheap_only"],
    )
    assert planner["pareto_recall_mean"] >= random["pareto_recall_mean"] + 0.3
    assert planner["pareto_recall_mean"] >= screening["pareto_recall_mean"] + 0.15
    assert planner["hypervolume_ratio_mean"] > random["hypervolume_ratio_mean"]
    reach = result["methods"]["planner:pareto"]["compute_to_reach"]["0.5"]
    assert reach["n_evaluated"] in result["schedule"] and reach["n_evaluated"] < 100
    assert reach["compute_saved"] == pytest.approx(1 - reach["n_evaluated"] / 400)
    never = result["methods"]["baseline:random"]["compute_to_reach"]["0.9"]
    assert never == {"n_evaluated": None, "compute_saved": None}  # random needs far more than 25%


def test_surrogate_checks_are_reported_for_planner_methods_only(replay):
    result, _, _ = replay
    pareto = result["methods"]["planner:pareto"]["surrogate"]
    assert len(pareto["rmse_mean"]) == len(pareto["coverage_2sd_mean"]) == 2
    assert max(pareto["rmse_mean"]) < 0.1 and min(pareto["coverage_2sd_mean"]) > 0.8
    assert "surrogate" not in result["methods"]["baseline:random"]
    assert result["methods"]["planner:pareto"]["n_failed_mean"] == 0


def test_a_cheap_screen_is_charged_to_the_recall():
    features, truth = pool(2, n=300)
    cheap_pass = truth[:, 0] > 0.3
    result = run_replay(features, NAMES, truth, 1, eligible=cheap_pass, config=FAST)
    assert result["n_candidates"] == int(cheap_pass.sum())
    assert result["n_screened_out"] == int((~cheap_pass).sum())
    assert result["screened_out_front_members"] > 0
    assert result["true_front_size"] > result["screened_out_front_members"]
    best = max(e["at_fraction"]["0.25"]["pareto_recall_mean"] for e in result["methods"].values())
    ceiling = 1 - result["screened_out_front_members"] / result["true_front_size"]
    assert best <= ceiling + 1e-12  # nobody can recall what the screen removed


def test_unscorable_rows_and_constant_objectives_are_reported():
    features, truth = pool(3, n=300)
    truth = truth.copy()
    truth[::10, 1] = np.nan  # physics could not be computed for these
    truth[:, 2] = 0.5  # biology carries no signal
    result = run_replay(features, NAMES, truth, 1, config=FAST)
    assert result["constant_objectives"] == ["biology"]
    assert result["methods"]["planner:pareto"]["n_failed_mean"] > 0
    report = format_replay_report("demo", result)
    assert "biology is constant over the pool" in report and "ESM-2" in report


def test_parallel_workers_give_exactly_the_serial_results():
    features, truth = pool(4, n=250)
    config = ReplayConfig(
        acquisitions=("pareto", "uncertainty"),
        seeds=(0, 1),
        fractions=(0.2,),
        surrogate="ridge",
        n_init=15,
        batch_size=10,
        n_models=4,
        baseline_seeds=3,
        recall_targets=(0.5,),
    )
    serial = run_replay(features, NAMES, truth, 1, config=config, n_jobs=1)
    parallel = run_replay(features, NAMES, truth, 1, config=config, n_jobs=2)
    assert json.dumps(serial, sort_keys=True) == json.dumps(parallel, sort_keys=True)


def test_replay_config_and_pool_validation():
    for bad in (dict(fractions=()), dict(fractions=(0.0,)), dict(fractions=(1.5,))):
        with pytest.raises(ValueError, match="fractions"):
            ReplayConfig(**bad)
    with pytest.raises(ValueError, match="at least one"):
        ReplayConfig(seeds=())
    features, truth = pool(5, n=60)
    with pytest.raises(ValueError, match="no candidate"):
        run_replay(features, NAMES, truth, 1, eligible=np.zeros(60, bool), config=FAST)


# --- what is written ---------------------------------------------------------------------------


def test_the_outputs_are_complete_valid_and_lightweight(replay, tmp_path):
    result, _, _ = replay
    front = [{"smiles": "CCO", "chemistry": 0.5, "physics": 0.4, "biology": 0.3}]
    paths = write_replay(tmp_path / "out", "demo", result, description="A demo pool.", front=front)
    names = sorted(p.name for p in paths)
    assert names == [
        "pareto_front.csv",
        "planner.json",
        "planner_curve.svg",
        "planner_curves.csv",
        "planner_report.md",
    ]
    assert all(p.stat().st_size < 100_000 for p in paths)
    assert json.loads((tmp_path / "out" / "planner.json").read_text()) == json.loads(
        json.dumps(result)
    )
    rows = list(csv.DictReader((tmp_path / "out" / "planner_curves.csv").open()))
    assert len(rows) == len(curve_rows(result)) == 4 * len(result["schedule"])
    assert {r["method"] for r in rows} == set(result["curves"])
    assert float(rows[0]["compute_fraction"]) == pytest.approx(int(rows[0]["n_evaluated"]) / 400)
    svg = xml.dom.minidom.parse(str(tmp_path / "out" / "planner_curve.svg"))
    assert len(svg.getElementsByTagName("polyline")) == 4
    text = (tmp_path / "out" / "planner_curve.svg").read_text()
    assert "planner:pareto" in text and "baseline:random" in text and "Pareto recall" in text
    assert (tmp_path / "out" / "pareto_front.csv").read_text().startswith("smiles,")
    no_front = write_replay(tmp_path / "again", "demo", result)
    assert "pareto_front.csv" not in {p.name for p in no_front}


def test_the_report_states_what_it_is_and_is_not(replay):
    result, _, _ = replay
    report = format_replay_report("demo", result, "A demo pool.")
    for text in (
        "# Planner replay: demo",
        "A demo pool.",
        "## Pareto recall",
        "## Hypervolume ratio",
        "## Compute saved at a given Pareto recall",
        "## Surrogate check",
        "This is a REPLAY",
        "in-sample",
        "10% of the pool (40 evaluated)",
        "not reached",
        "| baseline:random |",
    ):
        assert text in report, text
    assert "is constant over the pool" not in report
