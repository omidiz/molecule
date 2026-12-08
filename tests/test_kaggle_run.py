import importlib.util
import json
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


run4 = load_script("run_step4_kaggle")


@dataclass
class Availability:
    ok: bool = True
    detail: str = "ok"


@dataclass
class Listing:
    layer: str
    scope: str
    availability: Availability


def listing(**overrides):
    base = {
        "rdkit_strain": Listing("physics", "molecule", Availability()),
        "mace": Listing("physics", "molecule", Availability()),
        "esm2": Listing("biology", "target", Availability()),
        "boltz2": Listing("biology", "pair", Availability()),
    }
    base.update(overrides)
    return base


SMILES = [f"C{'C' * i}O" for i in range(10)]


def plan(tmp_path, specs, *, n_cpu=4, n_gpu=2, smiles=SMILES, **kwargs):
    return run4.plan_precompute(
        smiles,
        specs,
        n_cpu=n_cpu,
        n_gpu=n_gpu,
        cache_root=tmp_path / "cache",
        listing=kwargs.pop("listing", listing()),
        **kwargs,
    )


def option(cmd, flag):
    return [cmd[i + 1] for i, part in enumerate(cmd) if part == flag]


def shard_smiles(worker):
    path = option(worker.cmd, "--molecules")[0]
    return Path(path).read_text().split()[1:]


# --- hardware --------------------------------------------------------------------------------


def test_shards_are_round_robin_deterministic_and_complete():
    parts = run4.shard(list("abcdefg"), 3)
    assert parts == [["a", "d", "g"], ["b", "e"], ["c", "f"]]
    assert run4.shard(list("abc"), 5) == [["a"], ["b"], ["c"], [], []]
    with pytest.raises(ValueError):
        run4.shard([1], 0)


@pytest.mark.parametrize(
    "visible, expected", [("0,1", 2), ("1", 1), ("", 0), ("-1", 0), (" 0 , 1 ,2", 3)]
)
def test_visible_devices_variable_decides_the_gpu_count(visible, expected):
    assert run4.detect_gpus({"CUDA_VISIBLE_DEVICES": visible}) == expected


# --- the plan --------------------------------------------------------------------------------


def test_cpu_backends_get_one_worker_per_core_and_gpu_backends_one_per_gpu(tmp_path):
    p = plan(tmp_path, ["rdkit_strain", "mace:model=medium"])
    cpu_phase, gpu_phase = p.phases
    assert [w.label for w in cpu_phase] == [f"rdkit_strain/cpu{j}" for j in range(4)]
    assert [w.label for w in gpu_phase] == ["mace/gpu0", "mace/gpu1"]
    assert [w.env["CUDA_VISIBLE_DEVICES"] for w in gpu_phase] == ["0", "1"]
    assert all("CUDA_VISIBLE_DEVICES" not in w.env for w in cpu_phase)
    assert all(w.env["OMP_NUM_THREADS"] == "1" for w in cpu_phase)  # parallel across processes
    assert gpu_phase[0].env["OMP_NUM_THREADS"] == "2"  # 4 cores shared by 2 GPU workers
    assert p.physics == ["rdkit_strain", "mace:model=medium"] and p.skipped == {}


def test_each_backend_covers_every_molecule_exactly_once(tmp_path):
    p = plan(tmp_path, ["rdkit_strain", "mace"])
    for phase in p.phases:
        covered = [s for w in phase for s in shard_smiles(w)]
        assert sorted(covered) == sorted(SMILES)
    dirs = [option(w.cmd, "--cache-dir")[0] for phase in p.phases for w in phase]
    assert len(set(dirs)) == len(dirs)  # no two workers ever share a cache writer


def test_commands_call_the_precompute_cli_with_the_spec_and_a_report(tmp_path):
    p = plan(tmp_path, ["mace:model=small"], batch_size=32)
    cmd = p.phases[0][0].cmd
    assert cmd[1:6] == ["-m", "molcompat", "features", "precompute", "--backend"]
    assert option(cmd, "--backend") == ["mace:model=small"]
    assert option(cmd, "--batch-size") == ["32"]
    assert option(cmd, "--report")[0].endswith("reports/shard_000.json")
    assert p.phases[0][0].log.endswith("logs/shard_000.log")


def test_without_a_gpu_gpu_backends_are_skipped_and_the_reason_is_recorded(tmp_path):
    p = plan(tmp_path, ["rdkit_strain", "mace"], n_gpu=0)
    assert p.skipped == {"mace": "needs a GPU and none is visible"}
    assert p.physics == ["rdkit_strain"] and len(p.phases) == 1


def test_unavailable_and_unknown_backends_are_skipped_with_their_reason(tmp_path):
    broken = Listing("physics", "molecule", Availability(False, "mace-torch is not installed"))
    p = plan(tmp_path, ["rdkit_strain", "mace", "nope"], listing=listing(mace=broken))
    assert p.skipped == {
        "mace": "not usable here: mace-torch is not installed",
        "nope": "unknown backend 'nope'",
    }
    assert p.physics == ["rdkit_strain"]


def test_target_and_pair_backends_need_targets_and_target_scope_runs_once(tmp_path):
    p = plan(tmp_path, ["esm2", "boltz2"])
    assert p.skipped == {"esm2": "needs --targets-file", "boltz2": "needs --targets-file"}
    p = plan(tmp_path, ["esm2", "boltz2"], targets_file="targets.json")
    workers = {w.label: w for w in p.phases[0]}
    assert set(workers) == {"esm2/gpu0", "boltz2/gpu0", "boltz2/gpu1"}
    esm = workers["esm2/gpu0"].cmd  # target features do not depend on the molecules
    assert "--molecules" not in esm and option(esm, "--targets") == ["targets.json"]
    boltz = [w for label, w in workers.items() if label.startswith("boltz2")]
    assert sorted(s for w in boltz for s in shard_smiles(w)) == sorted(SMILES)
    assert p.biology == ["esm2", "boltz2"]


def test_more_cores_than_molecules_does_not_start_idle_workers(tmp_path):
    p = plan(tmp_path, ["rdkit_strain"], n_cpu=16, smiles=SMILES[:3])
    assert len(p.phases[0]) == 3 and all(shard_smiles(w) for w in p.phases[0])


def test_a_rerun_skips_what_other_shards_already_hold(tmp_path):
    first = plan(tmp_path, ["rdkit_strain"], n_cpu=2)
    assert all(option(w.cmd, "--read-dir") == [] for w in first.phases[0])
    for w in first.phases[0]:
        Path(option(w.cmd, "--cache-dir")[0]).mkdir(parents=True)  # the first run created them
    again = plan(tmp_path, ["rdkit_strain"], n_cpu=3)  # a differently shaped machine
    for w in again.phases[0]:
        own = option(w.cmd, "--cache-dir")[0]
        assert own not in option(w.cmd, "--read-dir") and len(option(w.cmd, "--read-dir")) >= 1
    assert {str(d) for d in (tmp_path / "cache" / "rdkit_strain" / "shards").iterdir()} <= set(
        again.shard_dirs
    )  # the benchmark will read every shard directory, old and new


def test_dry_plan_writes_nothing(tmp_path):
    plan(tmp_path, ["rdkit_strain"], write=False)
    assert not (tmp_path / "cache").exists()


def test_a_failing_worker_stops_the_run_with_the_end_of_its_log(tmp_path):
    ok = run4.Worker("ok", [sys.executable, "-c", "print('fine')"], {}, str(tmp_path / "ok.log"))
    code = "import sys; print('line one'); print('boom here', file=sys.stderr); sys.exit(3)"
    bad = run4.Worker("bad", [sys.executable, "-c", code], {}, str(tmp_path / "bad.log"))
    with pytest.raises(RuntimeError, match=r"(?s)bad exited 3.*boom here"):
        run4.run_phase([ok, bad])
    assert "fine" in (tmp_path / "ok.log").read_text()  # the others still finished


def test_workers_get_only_their_own_environment_overrides(tmp_path):
    code = "import os; print(os.environ['CUDA_VISIBLE_DEVICES'], os.environ['MARK'])"
    w = run4.Worker(
        "w",
        [sys.executable, "-c", code],
        {"CUDA_VISIBLE_DEVICES": "1", "MARK": "x"},
        str(tmp_path / "w.log"),
    )
    run4.run_phase([w])
    assert (tmp_path / "w.log").read_text().strip() == "1 x"


# --- the whole script, on tiny fixtures ---------------------------------------------------------

pytest.importorskip("rdkit")
pytest.importorskip("scipy")


def test_dry_run_prints_the_plan_and_runs_nothing(tmp_path, capsys, fixtures_dir):
    out = tmp_path / "out"
    code = run4.main(
        [
            "--dry-run",
            "--tasks",
            "clintox-tox",
            "--clintox-path",
            str(fixtures_dir / "clintox_tiny.csv.gz"),
            "--gpus",
            "0",
            "--jobs",
            "2",
            "--out",
            str(out),
            "--cache-root",
            str(tmp_path / "cache"),
        ]
    )
    assert code == 0
    plan_json = json.loads(capsys.readouterr().out)
    assert plan_json["gpus"] == 0 and plan_json["cpu_workers"] == 2
    assert plan_json["n_molecules"] == 23 and len(plan_json["plan"]["phases"][0]) == 2
    assert not out.exists() and not (tmp_path / "cache").exists()


def test_smoke_run_end_to_end_writes_compact_results_and_reuses_the_cache(
    tmp_path, capsys, fixtures_dir
):
    out, cache = tmp_path / "out", tmp_path / "cache"
    argv = [
        "--smoke",
        "--tasks",
        "clintox-tox",
        "--clintox-path",
        str(fixtures_dir / "clintox_tiny.csv.gz"),
        "--gpus",
        "0",
        "--jobs",
        "2",
        "--out",
        str(out),
        "--cache-root",
        str(cache),
        "--methods",
        "qed,formula",
        "--n-boot",
        "5",
        "--folds",
        "3",
        "--min-coverage",
        "0.5",
        "--metabolites",
        str(fixtures_dir / "metabolites_tiny.tsv"),
    ]
    assert run4.main(argv) == 0
    task = out / "clintox-tox"
    assert {p.name for p in task.iterdir()} == {
        "benchmark.json",
        "formula.json",
        "oof_predictions.csv",
        "report.md",
        "run.json",
        "summary.csv",
    }
    columns = json.loads((task / "run.json").read_text())["options"]["columns"]
    assert any(c.startswith("physics.") for c in columns)  # rdkit_strain features were used
    assert "chemistry.metabolite_max_sim" in columns  # Human-GEM similarity is on by default
    notes = json.loads((task / "benchmark.json").read_text())["notes"]
    assert notes["metabolite_reference"]["exclude_identical"] is True
    env = json.loads((out / "environment.json").read_text())
    assert env["gpus"] == 0 and env["cpu_workers"] == 2 and "total" in env["timings_seconds"]
    assert env["skipped"] == {} and "GITHUB_TOKEN" not in json.dumps(env)
    summary = (out / "summary.md").read_text()
    assert "## clintox-tox" in summary and "| formula |" in summary and "| qed |" in summary
    assert sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) < 400_000  # compact

    first = (task / "benchmark.json").read_bytes()
    reports = sorted((cache / "rdkit_strain" / "reports").glob("*.json"))
    assert len(reports) == 2
    capsys.readouterr()
    assert run4.main(argv) == 0  # a resume: nothing is recomputed, the numbers are identical
    for report in reports:
        backend = json.loads(report.read_text())["backends"][0]
        assert backend["n_computed"] == 0 and backend["n_failed"] == 0
        # a cached per-molecule failure (MMFF has no parameters for boronic acids) counts as known
        assert backend["n_requested"] == backend["n_cached"] + backend["n_known_failed"]
    assert (task / "benchmark.json").read_bytes() == first


# --- results/ is tracked, heavy things are not -------------------------------------------------


def ignored(path):
    done = subprocess.run(
        ["git", "check-ignore", "-q", path],
        cwd=ROOT,
        capture_output=True,
    )
    return done.returncode == 0


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize(
    "path",
    [
        "results/step4_benchmark/summary.md",
        "results/step4_benchmark/clintox-tox/benchmark.json",
        "results/step4_benchmark/clintox-tox/formula.json",
        "results/step4_benchmark/clintox-tox/summary.csv",
        "results/step4_benchmark/plots/reliability.png",
        "results/step4_benchmark/plots/reliability.svg",
        "results/exp2/notes.txt",
    ],
)
def test_lightweight_results_are_tracked(path):
    assert not ignored(path), path


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize(
    "path",
    [
        "results/step4_benchmark/features/shard.parquet",
        "results/step4_benchmark/weights/model.pt",
        "results/step4_benchmark/mace.model",
        "results/step4_benchmark/embeddings.npy",
        "results/step4_benchmark/cache.pkl",
        "results/step4_benchmark/data.zip",
        "results/step4_benchmark/kaggle.json",
        "results/step4_benchmark/my_token.json",
        "results/step4_benchmark/.env",
        "data/raw/clintox.csv.gz",
        "outputs/anything.json",
        "weights/x.safetensors",
    ],
)
def test_heavy_and_secret_files_stay_ignored(path):
    assert ignored(path), path


def test_metabolite_features_are_on_by_default_and_can_be_switched_off():
    args = run4.build_parser().parse_args([])
    assert args.metabolites == "auto" and args.no_metabolites is False
    assert run4.build_parser().parse_args(["--no-metabolites"]).no_metabolites is True
    assert run4.build_parser().parse_args(["--metabolites", "m.tsv"]).metabolites == "m.tsv"


def smoke_argv(fixtures_dir, out, cache, *extra):
    return [
        "--smoke",
        "--tasks",
        "clintox-tox",
        "--clintox-path",
        str(fixtures_dir / "clintox_tiny.csv.gz"),
        "--gpus",
        "0",
        "--jobs",
        "2",
        "--out",
        str(out),
        "--cache-root",
        str(cache),
        "--methods",
        "qed,formula",
        "--n-boot",
        "5",
        "--folds",
        "3",
        "--min-coverage",
        "0.5",
        "--no-metabolites",
        *extra,
    ]


def test_an_attached_cache_is_read_so_nothing_is_recomputed(tmp_path, capsys, fixtures_dir):
    """A cache from an earlier run, attached read-only (as a Kaggle Dataset would be), serves a
    fresh run in a new cache directory: the workers compute nothing and the numbers agree."""
    first_out, first_cache = tmp_path / "out1", tmp_path / "cache1"
    assert run4.main(smoke_argv(fixtures_dir, first_out, first_cache)) == 0
    capsys.readouterr()

    out, cache = tmp_path / "out2", tmp_path / "cache2"
    argv = smoke_argv(fixtures_dir, out, cache, "--attached-cache", str(first_cache))
    assert run4.main(argv) == 0
    reports = sorted((cache / "rdkit_strain" / "reports").glob("*.json"))
    assert len(reports) == 2
    for report in reports:
        backend = json.loads(report.read_text())["backends"][0]
        assert backend["n_computed"] == 0 and backend["n_failed"] == 0
    assert (out / "clintox-tox" / "benchmark.json").read_bytes() == (
        first_out / "clintox-tox" / "benchmark.json"
    ).read_bytes()


def test_dry_run_lists_the_attached_shards_and_the_warm_up(tmp_path, capsys, fixtures_dir):
    shard = tmp_path / "ds" / "cache" / "mace" / "shards" / "shard_000"
    shard.mkdir(parents=True)
    (shard / "records.jsonl").write_text("{}\n")
    argv = smoke_argv(fixtures_dir, tmp_path / "out", tmp_path / "cache", "--dry-run")
    argv += ["--attached-cache", str(tmp_path / "ds")]
    assert run4.main(argv) == 0
    plan_json = json.loads(capsys.readouterr().out)
    assert plan_json["plan"]["attached"] == [str(shard)] and plan_json["warm"] == {}
    assert not (tmp_path / "cache").exists()


def test_warm_up_can_be_switched_off():
    parser = run4.build_parser()
    assert parser.parse_args([]).no_warm is False and parser.parse_args([]).attached_cache == []
    args = parser.parse_args(["--no-warm", "--attached-cache", "a", "--attached-cache", "b"])
    assert args.no_warm and args.attached_cache == ["a", "b"]
