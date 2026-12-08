"""The Step 5 Kaggle entry point (`scripts/run_step5_kaggle.py`), exercised on the tiny
fixtures: argument handling, the dry-run plan, and a smoke run end to end (Physics =
rdkit_strain, no GPU). Nothing here downloads anything or needs a GPU; the real-data and GPU
paths run on Kaggle."""

import importlib.util
import json
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

pytest.importorskip("rdkit")
pytest.importorskip("scipy")

ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


run5 = load_script("run_step5_kaggle")

POOL = 20  # molecules per task in the smoke run: keeps the conformer generation short


def base_argv(fixtures_dir, out, cache, *extra, targets=("drd2",)):
    return [
        "--targets",
        *targets,
        "--activities-path",
        f"drd2={fixtures_dir / 'neuro_drd2_activities_tiny.json'}",
        "--uniprot-path",
        f"drd2={fixtures_dir / 'uniprot_P14416_tiny.json'}",
        "--gpus",
        "0",
        "--jobs",
        "2",
        "--out",
        str(out),
        "--cache-root",
        str(cache),
        "--no-metabolites",
        "--no-biology",  # ESM-2 needs torch and weights: not here
        *extra,
    ]


def smoke_argv(fixtures_dir, out, cache, *extra):
    return base_argv(
        fixtures_dir,
        out,
        cache,
        "--smoke",
        "--max-molecules",
        str(POOL),
        "--methods",
        "qed,formula",
        "--n-boot",
        "5",
        "--folds",
        "3",
        "--min-coverage",
        "0.5",
        "--seeds",
        "0",
        "--acquisitions",
        "pareto",
        "random",
        *extra,
    )


# --- argument handling -------------------------------------------------------------------------


def test_key_path_pairs_are_parsed_and_checked():
    pairs = run5.parse_pairs(["drd2=/a/b.json", "5ht2a=c=d.json"], "--activities-path")
    assert pairs == {"drd2": "/a/b.json", "5ht2a": "c=d.json"}  # only the first = splits
    for bad in ("drd2", "drd2=", "=x.json", "adrb2=x.json"):
        with pytest.raises(SystemExit):
            run5.parse_pairs([bad], "--activities-path")


def test_defaults_target_both_receptors_and_every_resource():
    args = run5.build_parser().parse_args([])
    assert args.targets == ["drd2", "5ht2a"] and args.jobs is None and args.gpus is None
    assert args.metabolites == "auto" and args.no_warm is False and args.screen == "veto"
    assert args.attached_cache == [] and args.out.endswith("results/step5_planner")


def test_a_smoke_run_shrinks_the_planner_configuration():
    parser = run5.build_parser()
    full = run5.replay_config(parser.parse_args([]))
    smoke = run5.replay_config(parser.parse_args(["--smoke"]))
    assert smoke.n_init <= 12 < full.n_init and smoke.baseline_seeds < full.baseline_seeds
    assert len(smoke.seeds) <= 2 and smoke.surrogate == "ridge" and full.surrogate == "trees"
    assert smoke.acquisitions == full.acquisitions == ("pareto", "hvi", "uncertainty", "random")


def test_the_objectives_come_from_the_formula_so_it_must_be_a_method(tmp_path, fixtures_dir):
    argv = base_argv(fixtures_dir, tmp_path / "o", tmp_path / "c", "--methods", "qed,logreg")
    with pytest.raises(SystemExit, match="formula"):
        run5.main(argv)
    assert not (tmp_path / "o").exists()


def test_biology_specs_follow_the_flags():
    parse = run5.build_parser().parse_args
    assert run5.biology_specs(parse([])) == ["esm2"]
    assert run5.biology_specs(parse(["--no-biology"])) == []
    assert run5.biology_specs(parse(["--boltz2"])) == ["esm2", "boltz2"]
    assert run5.biology_specs(parse(["--biology", "boltz2", "--boltz2"])) == ["boltz2"]


# --- dry run -----------------------------------------------------------------------------------


def test_dry_run_prints_the_plan_and_runs_nothing(tmp_path, capsys, fixtures_dir):
    out, cache = tmp_path / "out", tmp_path / "cache"
    assert run5.main(base_argv(fixtures_dir, out, cache, "--dry-run")) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["tasks"] == ["neuro-drd2"] and plan["gpus"] == 0 and plan["cpu_workers"] == 2
    assert plan["union_molecules"] == plan["pool"]["neuro-drd2"] > POOL
    assert len(plan["plans"]["physics"]["phases"][0]) == 2  # one worker per core
    assert plan["cache_use"]["physics"]["rdkit_strain"]["pending"] == plan["union_molecules"]
    assert plan["planner"]["acquisitions"] == ["pareto", "hvi", "uncertainty", "random"]
    assert not out.exists() and not cache.exists()  # a dry run writes nothing


def test_max_molecules_bounds_the_pool_with_a_seeded_sample(tmp_path, capsys, fixtures_dir):
    out, cache = tmp_path / "out", tmp_path / "cache"
    argv = base_argv(fixtures_dir, out, cache, "--dry-run", "--max-molecules", "30")
    assert run5.main(argv) == 0
    first = json.loads(capsys.readouterr().out)
    assert first["pool"]["neuro-drd2"] == 30
    assert run5.main(argv) == 0
    assert json.loads(capsys.readouterr().out)["pool"] == first["pool"]


@dataclass
class Availability:
    ok: bool = True
    detail: str = "ok"


@dataclass
class Listing:
    name: str
    layer: str
    scope: str
    availability: Availability


def five_ht2a_snapshot(fixtures_dir, path):
    """The DRD2 fixture re-labelled as a 5-HT2A snapshot (the molecules do not matter here)."""
    data = json.loads((fixtures_dir / "neuro_drd2_activities_tiny.json").read_text())
    data["target"] = {
        "chembl_id": "CHEMBL224",
        "name": "Serotonin 2a (5-HT2a) receptor",
        "organism": "Homo sapiens",
        "type": "SINGLE PROTEIN",
        "uniprot_accessions": ["P28223"],
    }
    path.write_text(json.dumps(data))
    return path


def test_each_target_gets_its_own_biology_plan_and_physics_is_shared(
    tmp_path, capsys, fixtures_dir, monkeypatch
):
    """Target backends write worker files named by shard number only, so two targets must not
    share a cache root; Physics is computed once for the union of the molecules."""
    from molcompat.backends import registry

    listing = [item for item in registry.list_backends() if item.name == "rdkit_strain"]
    listing.append(Listing("esm2", "biology", "target", Availability()))
    monkeypatch.setattr(registry, "list_backends", lambda: listing)

    snapshot = five_ht2a_snapshot(fixtures_dir, tmp_path / "5ht2a.json")
    out, cache = tmp_path / "out", tmp_path / "cache"
    argv = base_argv(
        fixtures_dir,
        out,
        cache,
        "--dry-run",
        "--no-warm",
        "--no-mace",
        "--gpus",
        "1",  # ESM-2 is a GPU backend: without one it is skipped
        "--activities-path",
        f"5ht2a={snapshot}",
        "--uniprot-path",
        f"5ht2a={fixtures_dir / 'uniprot_P28223_tiny.json'}",
        targets=("drd2", "5ht2a"),
    )
    argv.remove("--no-biology")
    assert run5.main(argv) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["tasks"] == ["neuro-drd2", "neuro-5ht2a"]
    physics = plan["plans"]["physics"]
    assert physics["physics"] == ["rdkit_strain"] and physics["biology"] == []
    roots = {}
    for task in plan["tasks"]:
        bio = plan["plans"][task]
        assert bio["biology"] == ["esm2"] and bio["physics"] == []
        (worker,) = bio["phases"][0]  # a target-scope backend runs once
        cmd = worker["cmd"]
        roots[task] = cmd[cmd.index("--cache-dir") + 1]
        targets_file = Path(cmd[cmd.index("--targets") + 1])
        assert targets_file.name == f"{task}.json"
    assert len(set(roots.values())) == 2
    assert all("/biology/" in root for root in roots.values())
    assert not out.exists() and not cache.exists()


# --- a smoke run end to end --------------------------------------------------------------------


@pytest.fixture(scope="module")
def smoke_run(tmp_path_factory):
    root = tmp_path_factory.mktemp("step5")
    out, cache = root / "out", root / "cache"
    argv = smoke_argv(Path(__file__).parent / "data", out, cache)
    assert run5.main(argv) == 0
    return {"root": root, "out": out, "cache": cache, "argv": argv}


def test_smoke_run_writes_the_benchmark_and_the_planner_replay(smoke_run):
    task = smoke_run["out"] / "neuro-drd2"
    assert {p.name for p in task.iterdir()} == {
        "benchmark.json",
        "formula.json",
        "oof_predictions.csv",
        "pareto_front.csv",
        "planner.json",
        "planner_curve.svg",
        "planner_curves.csv",
        "planner_report.md",
        "report.md",
        "run.json",
        "summary.csv",
    }
    bench = json.loads((task / "benchmark.json").read_text())
    assert bench["n_samples"] == POOL
    assert (
        bench["notes"]["target"]["name"] == "DRD2"
        and bench["notes"]["target"]["n_pocket_residues"] == 4
    )
    assert bench["notes"]["label_source"]["chembl_db_version"].startswith("ChEMBL")
    columns = json.loads((task / "run.json").read_text())["options"]["columns"]
    assert any(c.startswith("physics.") for c in columns)  # rdkit_strain features were used

    replay = json.loads((task / "planner.json").read_text())
    assert replay["objectives"] == ["chemistry", "physics"] and replay["n_cheap_objectives"] == 1
    assert set(replay["methods"]) == {
        "planner:pareto",
        "planner:random",
        "baseline:random",
        "baseline:cheap_only",
    }
    assert replay["true_front_size"] >= 1 and replay["screen"] == "veto"
    assert [r["seed"] for r in replay["runs"]] == [0, 0]
    front = (task / "pareto_front.csv").read_text().splitlines()
    assert front[0].split(",") == [
        "smiles",
        "label",
        "chemistry",
        "physics",
        "found_by_planner_pareto_seed0",
    ]
    assert len(front) - 1 == replay["true_front_size"]


def test_smoke_run_summary_and_environment_record_what_ran(smoke_run):
    out = smoke_run["out"]
    summary = (out / "summary.md").read_text()
    assert "## neuro-drd2" in summary and "| formula |" in summary and "| qed |" in summary
    assert "Planner replay (" in summary and "| planner:pareto |" in summary
    env = json.loads((out / "environment.json").read_text())
    assert env["gpus"] == 0 and env["cpu_workers"] == 2 and env["planner_skipped"] == {}
    assert {"precompute_physics_0", "train_neuro-drd2", "planner_neuro-drd2", "total"} <= set(
        env["timings_seconds"]
    )
    assert env["cache_use"]["physics"]["rdkit_strain"]["items"] == POOL
    assert env["skipped"] == {"physics": {}}  # biology was switched off: no plan, nothing skipped
    assert "GITHUB_TOKEN" not in json.dumps(env)
    assert sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) < 400_000  # compact


def test_a_rerun_reuses_the_cache_and_gives_identical_numbers(smoke_run, capsys):
    out, cache = smoke_run["out"], smoke_run["cache"]
    first = (out / "neuro-drd2" / "benchmark.json").read_bytes()
    reports = sorted((cache / "rdkit_strain" / "reports").glob("*.json"))
    assert len(reports) == 2
    capsys.readouterr()
    assert run5.main(smoke_run["argv"]) == 0
    for report in reports:
        backend = json.loads(report.read_text())["backends"][0]
        assert backend["n_computed"] == 0 and backend["n_failed"] == 0
    assert (out / "neuro-drd2" / "benchmark.json").read_bytes() == first


def test_an_attached_cache_is_reported_as_reused_and_never_recomputed(
    smoke_run, tmp_path, capsys, fixtures_dir
):
    """The first run's cache, attached read-only (as the Step 4 cache would be), covers a fresh
    run: the dry run reports nothing pending and the real run computes nothing."""
    attached = str(smoke_run["cache"])
    cache, out = tmp_path / "cache", tmp_path / "out"
    capsys.readouterr()
    dry = smoke_argv(fixtures_dir, out, cache, "--dry-run", "--attached-cache", attached)
    assert run5.main(dry) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["cache_use"]["physics"]["rdkit_strain"] == {"items": POOL, "pending": 0}
    assert plan["attached_shards"] and all(attached in shard for shard in plan["attached_shards"])
    assert not cache.exists()

    assert run5.main(smoke_argv(fixtures_dir, out, cache, "--attached-cache", attached)) == 0
    for report in sorted((cache / "rdkit_strain" / "reports").glob("*.json")):
        backend = json.loads(report.read_text())["backends"][0]
        assert backend["n_computed"] == 0 and backend["n_failed"] == 0
    assert (out / "neuro-drd2" / "benchmark.json").read_bytes() == (
        smoke_run["out"] / "neuro-drd2" / "benchmark.json"
    ).read_bytes()


def test_without_an_expensive_layer_the_planner_is_skipped_and_says_why(
    tmp_path, capsys, fixtures_dir
):
    """If no Physics / Biology feature can be had, the benchmark still runs and the planner step
    is skipped with its reason recorded."""
    out = tmp_path / "out"
    argv = smoke_argv(fixtures_dir, out, tmp_path / "cache", "--physics", "no_such_backend")
    assert run5.main(argv) == 0
    task = out / "neuro-drd2"
    assert (task / "benchmark.json").exists() and not (task / "planner.json").exists()
    env = json.loads((out / "environment.json").read_text())
    assert "neuro-drd2" in env["planner_skipped"]
    assert "no_such_backend" in env["skipped"]["physics"]


# --- results/step5_planner is tracked, heavy things are not --------------------------------------


def ignored(path):
    done = subprocess.run(["git", "check-ignore", "-q", path], cwd=ROOT, capture_output=True)
    return done.returncode == 0


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize(
    "path",
    [
        "results/step5_planner/summary.md",
        "results/step5_planner/environment.json",
        "results/step5_planner/neuro-drd2/benchmark.json",
        "results/step5_planner/neuro-drd2/formula.json",
        "results/step5_planner/neuro-drd2/planner.json",
        "results/step5_planner/neuro-drd2/planner_curves.csv",
        "results/step5_planner/neuro-drd2/pareto_front.csv",
        "results/step5_planner/neuro-drd2/planner_curve.svg",
        "results/step5_planner/neuro-drd2/planner_report.md",
    ],
)
def test_step5_results_are_tracked(path):
    assert not ignored(path), path


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize(
    "path",
    [
        "results/step5_planner/cache/esm2/shards/shard_000/records.parquet",
        "results/step5_planner/neuro-drd2/activities.parquet",
        "results/step5_planner/weights/model.pt",
        "results/step5_planner/token.json",
    ],
)
def test_step5_heavy_files_stay_ignored(path):
    assert ignored(path), path
