"""``scripts/run_fingerprint_baselines.py``: plan, alignment gate, outputs. Synthetic tracked runs
(``make_tracked``); the real Step 4 / Step 5 predictions are never read here."""

import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import pytest

pytest.importorskip("rdkit")
pytest.importorskip("sklearn")

ROOT = Path(__file__).resolve().parents[1]


def load_script():
    spec = importlib.util.spec_from_file_location(
        "run_fingerprint_baselines", ROOT / "scripts" / "run_fingerprint_baselines.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["run_fingerprint_baselines"] = module
    spec.loader.exec_module(module)
    return module


script = load_script()


def hashes(root: Path) -> dict[str, str]:
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


@pytest.fixture
def results(tmp_path, make_tracked):
    root = tmp_path / "results"
    make_tracked(root, "step4_v3_benchmark", "clintox-tox")
    make_tracked(root, "step5_planner", "neuro-drd2")
    return root


def run(results, *extra, out=None):
    argv = ["--results", str(results), "--out", str(out or results / "fingerprint_baselines")]
    return script.main([*argv, "--jobs", "1", *extra])


def test_the_dry_run_prints_the_plan_and_the_alignment_and_writes_nothing(results, capsys):
    before = hashes(results)
    assert run(results, "--dry-run") == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["methods"] == ["ecfp4-logreg", "tanimoto-nn"] and plan["smoke"] is False
    assert [t["task"] for t in plan["tasks"]] == ["clintox-tox", "neuro-drd2"]
    first = plan["tasks"][0]
    assert first["source"] == "step4_v3_benchmark/clintox-tox" and first["n_molecules"] == 192
    assert (first["n_splits"], first["seed"], first["n_boot"]) == (5, 0, 40)
    assert first["tracked_methods"] == ["formula", "logreg", "qed"]
    assert first["alignment"]["fold_sizes"] == [36, 36, 36, 48, 36]
    assert hashes(results) == before


def test_a_full_run_writes_each_task_a_summary_and_the_environment(results, capsys):
    tracked_before = hashes(results)
    assert run(results) == 0
    out = results / "fingerprint_baselines"
    for task in ("clintox-tox", "neuro-drd2"):
        data = json.loads((out / task / "benchmark.json").read_text())
        assert data["reference"] == "formula"
        assert {"formula", "logreg", "ecfp4-logreg", "tanimoto-nn"} == set(data["methods"])
        assert (out / task / "run.json").is_file() and (out / task / "report.md").is_file()
    assert "## neuro-drd2" in (out / "summary.md").read_text()
    environment = json.loads((out / "environment.json").read_text())
    assert environment["sources"] == {
        "clintox-tox": "step4_v3_benchmark",
        "neuro-drd2": "step5_planner",
    }
    assert environment["smoke"] is False and "total" in environment["timings_seconds"]
    after = hashes(results)
    assert {k: v for k, v in after.items() if not k.startswith("fingerprint_baselines/")} == (
        tracked_before
    )  # the tracked Step 4 / Step 5 outputs are exactly as they were
    assert "[done]  clintox-tox" in capsys.readouterr().out


def test_tasks_and_methods_can_be_picked(results):
    assert run(results, "--tasks", "neuro-drd2", "--methods", "tanimoto-nn") == 0
    out = results / "fingerprint_baselines"
    assert [p.name for p in out.iterdir() if p.is_dir()] == ["neuro-drd2"]
    data = json.loads((out / "neuro-drd2" / "benchmark.json").read_text())
    assert set(data["methods"]) == {"formula", "logreg", "tanimoto-nn"}


def test_a_failed_alignment_stops_everything_before_anything_is_written(results, capsys):
    path = results / "step5_planner" / "neuro-drd2" / "benchmark.json"
    data = json.loads(path.read_text())
    data["seed"] = 9  # not the seed the folds were built with
    path.write_text(json.dumps(data))
    assert run(results) == 1
    captured = capsys.readouterr()
    assert "FAILED" in captured.out and "nothing was run" in captured.err
    assert not (results / "fingerprint_baselines").exists()
    assert run(results, "--dry-run") == 1  # the dry run reports it too


def test_unknown_tasks_and_missing_predictions_are_refused(results, tmp_path, capsys):
    assert run(results, "--tasks", "neuro-drd2", "not-a-task") == 2
    assert "not-a-task" in capsys.readouterr().err
    assert run(tmp_path / "empty") == 2
    assert "no tracked oof_predictions.csv" in capsys.readouterr().err
    assert not (results / "fingerprint_baselines").exists()


@pytest.mark.parametrize("target", ["step4_v3_benchmark", "step5_planner/neuro-drd2", "."])
def test_it_will_not_write_into_the_tracked_outputs(results, target, capsys):
    before = hashes(results)
    assert run(results, out=results / target) == 2
    assert "refusing to write" in capsys.readouterr().err
    assert hashes(results) == before


def test_a_smoke_run_is_tiny_and_goes_to_its_own_directory(results, tmp_path):
    out = tmp_path / "smoke"
    assert run(results, "--smoke", out=out) == 0
    data = json.loads((out / "clintox-tox" / "benchmark.json").read_text())
    assert data["n_samples"] == 80 and "SMOKE RUN" in data["notes"]
    assert json.loads((out / "environment.json").read_text())["smoke"] is True


def test_the_default_locations_are_the_tracked_results_and_a_smoke_directory():
    assert script.DEFAULT_OUT == ROOT / "results" / "fingerprint_baselines"
    assert script.SMOKE_OUT == ROOT / "results" / "_smoke" / "baselines"
    args = script.build_parser().parse_args([])
    assert args.methods == "ecfp4-logreg,tanimoto-nn"
    assert args.sources == ["step4_v3_benchmark", "step5_planner"]
