"""``scripts/kaggle_run.py``: setup checks, one stage, compact export, push. Runners are fakes (the
real ones have their own tests); the git remote is a local bare repository."""

import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from molcompat import artifacts as A
from molcompat.backends import FeatureCache
from molcompat.backends.cache import Record

ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


kr = load_script("kaggle_run")


def sh(cwd, *args):
    done = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, check=True)
    return done.stdout.strip()


@pytest.fixture
def repos(tmp_path, monkeypatch):
    """A bare remote, a working clone on ``work`` (with the project's .gitignore), a working
    cache directory and a git identity."""
    for key, value in {
        "GIT_AUTHOR_NAME": "Test User",
        "GIT_AUTHOR_EMAIL": "test@example.com",
        "GIT_COMMITTER_NAME": "Test User",
        "GIT_COMMITTER_EMAIL": "test@example.com",
    }.items():
        monkeypatch.setenv(key, value)
    monkeypatch.delenv("GITHUB_TOKEN", raising=False)
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "no-data"))
    remote = tmp_path / "remote.git"
    sh(tmp_path, "init", "--bare", "-q", str(remote))
    work = tmp_path / "work"
    sh(tmp_path, "clone", "-q", str(remote), str(work))
    sh(work, "checkout", "-q", "-b", "work")
    (work / ".gitignore").write_text((ROOT / ".gitignore").read_text())
    (work / "src.py").write_text("x = 1\n")
    sh(work, "add", "-A")
    sh(work, "commit", "-q", "-m", "init")
    sh(work, "push", "-q", "origin", "work")
    return remote, work


def remote_files(remote):
    return set(sh(remote, "ls-tree", "-r", "--name-only", "work").splitlines())


def no_checks(stages, **kwargs):
    return []


class FakeRunner:
    """Stands in for a stage runner: records its argv, writes a result and a cached feature."""

    def __init__(self, work, tmp_path, make_backend, *, code=0, raises=None, smiles="CCO"):
        self.work, self.tmp, self.make_backend = work, tmp_path, make_backend
        self.code, self.raises, self.smiles = code, raises, smiles
        self.calls: list[list[str]] = []

    def __call__(self, argv):
        self.calls.append(list(argv))
        if "--dry-run" in argv:
            return 0
        out = Path(argv[argv.index("--out") + 1]) if "--out" in argv else self.work / "results/e"
        out.mkdir(parents=True, exist_ok=True)
        (out / "benchmark.json").write_text('{"ok": true}\n')
        root = self.tmp / "cache" / "step4" / "mace" / "shards" / "shard_000"
        with FeatureCache(root) as cache:
            info = cache.register(self.make_backend("mace", layer="physics"))
            cache.put(info, self.smiles, "", Record(features={f: 1.0 for f in info.feature_names}))
        if self.raises is not None:
            raise self.raises
        return self.code


def run(work, runner, *extra, stage="step4", checks=no_checks, **kwargs):
    argv = ["--stage", stage, "--repo", str(work), "--artifacts", str(work / "artifacts"), *extra]
    return kr.main(argv, runners={stage: runner}, checks=checks, **kwargs)


# --- the happy path -----------------------------------------------------------------------------


def test_a_stage_runs_exports_the_compact_cache_and_pushes_results_and_artifacts(
    repos, tmp_path, make_backend, capsys
):
    remote, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    assert run(work, runner) == kr.EXIT_OK
    on_remote = remote_files(remote)
    assert "results/e/benchmark.json" in on_remote
    shards = [f for f in on_remote if f.startswith("artifacts/cache/mace/shards/shard_step4/")]
    assert any(f.endswith(".jsonl") for f in shards) and any(
        f.endswith("manifest.json") for f in shards
    )
    (record,) = [f for f in on_remote if f.startswith("results/kaggle_runs/")]
    assert record.endswith("_step4.json")
    assert json.loads(sh(remote, "show", f"work:{record}"))["stage"] == "step4"
    assert "src.py" in on_remote
    out = capsys.readouterr().out
    assert "step4: ok" in out and "pushed" in out


def test_the_runner_gets_the_shared_flags_then_the_stage_arguments(repos, tmp_path, make_backend):
    _, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    run(
        work,
        runner,
        "--no-push",
        "--jobs",
        "3",
        "--gpus",
        "0",
        "--no-repo-cache",
        "--step4-args",
        "--folds 3 --methods 'qed,formula'",
    )
    (argv,) = runner.calls
    assert argv[:4] == ["--jobs", "3", "--gpus", "0"]
    assert "--no-repo-cache" in argv and argv[argv.index("--artifacts") + 1] == str(
        work / "artifacts"
    )
    assert argv[-4:] == ["--folds", "3", "--methods", "qed,formula"]


def test_step6_gets_its_own_arguments_through_the_one_entry_point(repos, tmp_path, make_backend):
    """The Step 6 knobs (subsample, isolated Boltz-2 venv, MSA, kernels) need no other script."""
    _, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    run(
        work,
        runner,
        "--no-push",
        "--step6-args",
        "--max-molecules 1000 --auto-venv --boltz-msa-server --boltz-kernels auto",
        stage="step6",
    )
    (argv,) = runner.calls
    assert argv[-6:] == [
        "--max-molecules",
        "1000",
        "--auto-venv",
        "--boltz-msa-server",
        "--boltz-kernels",
        "auto",
    ]


def test_all_runs_the_stages_in_order_and_pushes_after_each(repos, tmp_path, make_backend):
    remote, work = repos
    order = []

    def make(stage):
        inner = FakeRunner(
            work, tmp_path, make_backend, smiles={"step4": "CCO", "step5": "CCN"}.get(stage, "CCC")
        )

        def call(argv):
            order.append(stage)
            return inner(argv)

        return call

    runners = {s: make(s) for s in kr.STAGES}
    argv = ["--stage", "all", "--repo", str(work), "--artifacts", str(work / "artifacts")]
    assert kr.main(argv, runners=runners, checks=no_checks) == kr.EXIT_OK
    assert order == ["step4", "step5", "step6"]
    commits = sh(remote, "log", "--format=%s", "work").splitlines()
    assert len(commits) == 4  # init + one push per stage
    on_remote = remote_files(remote)
    assert {f for f in on_remote if "shard_step" in f and f.endswith(".jsonl")}


# --- failures never lose finished work ----------------------------------------------------------


@pytest.mark.parametrize(
    "kwargs, code",
    [
        ({"code": 1}, kr.EXIT_STAGE),
        ({"raises": RuntimeError("OOM in worker 2")}, kr.EXIT_STAGE),
        ({"raises": SystemExit(2)}, kr.EXIT_STAGE),
    ],
)
def test_a_failed_stage_still_exports_and_pushes_what_it_computed(
    repos, tmp_path, make_backend, capsys, kwargs, code
):
    remote, work = repos
    assert run(work, FakeRunner(work, tmp_path, make_backend, **kwargs)) == code
    on_remote = remote_files(remote)
    assert any(f.startswith("artifacts/cache/mace/") and f.endswith(".jsonl") for f in on_remote)
    assert "step4: FAILED" in capsys.readouterr().out


def test_all_stops_at_the_first_failed_stage_unless_told_to_keep_going(
    repos, tmp_path, make_backend
):
    _, work = repos
    seen = []

    def failing(argv):
        seen.append("step4")
        return 1

    def later(stage):
        def call(argv):
            seen.append(stage)
            return 0

        return call

    runners = {"step4": failing, "step5": later("step5"), "step6": later("step6")}
    base = [
        "--stage",
        "all",
        "--repo",
        str(work),
        "--artifacts",
        str(work / "artifacts"),
        "--no-push",
    ]
    assert kr.main(base, runners=runners, checks=no_checks) == kr.EXIT_STAGE
    assert seen == ["step4"]
    seen.clear()
    assert kr.main([*base, "--keep-going"], runners=runners, checks=no_checks) == kr.EXIT_STAGE
    assert seen == ["step4", "step5", "step6"]


def test_a_push_failure_is_reported_with_its_own_exit_status(
    repos, tmp_path, make_backend, monkeypatch, capsys
):
    _, work = repos
    push = kr.load_sibling("kaggle_push_results")

    def boom(*args, **kwargs):
        raise push.PushError(
            "refusing to commit:\n  results/e/x.bin: not a lightweight results format"
        )

    monkeypatch.setattr(push, "push_results", boom)
    runner = FakeRunner(work, tmp_path, make_backend)
    assert run(work, runner) == kr.EXIT_PUSH
    out = capsys.readouterr().out
    assert "[FAIL] push:" in out and "push FAILED" in out
    assert (work / "results/e/benchmark.json").exists()  # the results are still on disk


# --- dry runs, smoke runs and switches ----------------------------------------------------------


def test_a_dry_run_passes_the_flag_on_and_exports_and_pushes_nothing(repos, tmp_path, make_backend):
    remote, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    assert run(work, runner, "--dry-run") == kr.EXIT_OK
    assert "--dry-run" in runner.calls[0]
    assert not (work / "artifacts").exists() and not (work / "results").exists()
    assert remote_files(remote) == {".gitignore", "src.py"}


def test_a_smoke_run_writes_outside_the_results_and_pushes_and_exports_nothing(
    repos, tmp_path, make_backend, capsys
):
    remote, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    assert run(work, runner, "--smoke") == kr.EXIT_OK
    argv = runner.calls[0]
    assert "--smoke" in argv and argv[argv.index("--out") + 1].endswith("results/_smoke/step4")
    assert "nothing is exported or pushed" in capsys.readouterr().out
    assert remote_files(remote) == {".gitignore", "src.py"}
    assert not (work / "artifacts").exists()


def test_an_explicit_out_overrides_the_smoke_directory(repos, tmp_path, make_backend):
    _, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    out = tmp_path / "mine"
    run(work, runner, "--smoke", "--step4-args", f"--out {out}")
    assert runner.calls[0].count("--out") == 1 and str(out) in runner.calls[0]


def test_no_push_and_no_export_switches(repos, tmp_path, make_backend):
    remote, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    assert run(work, runner, "--no-push") == kr.EXIT_OK
    assert remote_files(remote) == {".gitignore", "src.py"}
    assert list((work / "artifacts").rglob("*.jsonl"))  # exported, just not pushed
    shutil.rmtree(work / "artifacts")
    assert run(work, FakeRunner(work, tmp_path, make_backend), "--no-push", "--no-export") == 0
    assert not (work / "artifacts").exists()


def test_the_two_author_options_go_together(repos, tmp_path, make_backend):
    _, work = repos
    with pytest.raises(SystemExit, match="go together"):
        run(work, FakeRunner(work, tmp_path, make_backend), "--author-name", "A")


# --- setup checks -------------------------------------------------------------------------------


def checks_for(stages, *, push, token=None, missing=(), n_gpu=0, free=50.0, repo=ROOT):
    return kr.run_checks(
        stages,
        push=push,
        repo=repo,
        environ={},
        find_spec=lambda name: None if name in missing else object(),
        free_gb=lambda path: free,
        gpus=lambda: n_gpu,
        token=lambda env: token,
    )


def by_name(checks):
    return {c.name: c for c in checks}


def test_a_missing_token_fails_the_setup_before_anything_runs(
    repos, tmp_path, make_backend, capsys
):
    _, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    code = run(work, runner, checks=lambda stages, **kw: checks_for(stages, push=True, repo=work))
    assert code == kr.EXIT_SETUP and runner.calls == []
    out = capsys.readouterr().out
    assert "[FAIL] GITHUB_TOKEN" in out and "nothing was run" in out


def test_the_token_is_only_required_when_pushing():
    assert "GITHUB_TOKEN" not in by_name(checks_for(["step4"], push=False))
    named = by_name(checks_for(["step4"], push=True, token="ghp_x"))
    assert named["GITHUB_TOKEN"].ok and "ghp_x" not in named["GITHUB_TOKEN"].detail


def test_the_remote_must_be_https_and_the_branch_attached(repos):
    _, work = repos
    named = by_name(checks_for(["step4"], push=True, token="t", repo=work))
    assert not named["git remote"].ok and named["git branch"].ok  # a local path, not https
    sh(work, "remote", "set-url", "origin", "https://github.com/owner/repo.git")
    assert by_name(checks_for(["step4"], push=True, token="t", repo=work))["git remote"].ok
    sh(work, "checkout", "-q", "--detach")
    assert not by_name(checks_for(["step4"], push=True, token="t", repo=work))["git branch"].ok


def test_missing_dependencies_are_named_with_the_fix():
    named = by_name(checks_for(["step4", "step5"], push=False, missing={"rdkit", "scipy"}))
    dep = named["dependencies"]
    assert not dep.ok and dep.fatal and "rdkit" in dep.detail and "scipy" in dep.detail
    assert "--install" in dep.detail
    assert by_name(checks_for(["step4"], push=False))["dependencies"].ok


def test_gpus_and_disk_are_warnings_not_failures():
    named = by_name(checks_for(["step4"], push=False, n_gpu=0, free=0.5))
    assert named["gpus"].ok and "skipped" in named["gpus"].detail
    assert not named["disk"].ok and not named["disk"].fatal
    assert "[warn]" in named["disk"].line() and "[ok  ]" in named["gpus"].line()
    assert "FAIL" in kr.Check("x", False, "bad").line()


def test_a_crashing_gpu_probe_does_not_stop_the_run():
    def probe():
        raise OSError("nvidia-smi vanished")

    checks = kr.run_checks(
        ["step4"],
        push=False,
        find_spec=lambda name: object(),
        free_gb=lambda path: 50.0,
        gpus=probe,
    )
    assert by_name(checks)["gpus"].ok and "detection failed" in by_name(checks)["gpus"].detail


def test_install_runs_pip_for_the_extras_and_reports_failures():
    calls = []

    def fake_run(cmd, **kwargs):
        calls.append((cmd, kwargs))
        return subprocess.CompletedProcess(cmd, 0, "", "")

    kr.install_extras(ROOT, run=fake_run)
    cmd, kwargs = calls[0]
    assert cmd[:4] == [sys.executable, "-m", "pip", "install"] and cmd[-1] == kr.INSTALL_EXTRAS
    assert kwargs["cwd"] == ROOT

    def failing(cmd, **kwargs):
        return subprocess.CompletedProcess(cmd, 1, "", "ERROR: no matching distribution\n")

    with pytest.raises(RuntimeError, match="no matching distribution"):
        kr.install_extras(ROOT, run=failing)


def test_the_cache_exported_by_a_stage_is_what_the_next_run_reads(repos, tmp_path, make_backend):
    _, work = repos
    run(work, FakeRunner(work, tmp_path, make_backend), "--no-push")
    shards = A.tracked_cache_dirs(work / "artifacts")
    assert [p.parent.parent.name for p in shards] == ["mace"]
    assert shards[0].name == "shard_step4"


# --- the publication tables ride along with every stage ------------------------------------------


def tiny_benchmark(work):
    """A benchmark in the layout `molcompat train` writes (what the paper builder reads)."""
    est = {k: 0.5 for k in ("roc_auc", "pr_auc", "pr_auc_neg", "brier", "log_loss", "ece")}
    ci = {k: [0.4, 0.6] for k in est}
    directory = work / "results" / "step4_benchmark" / "clintox-tox"
    directory.mkdir(parents=True)
    (directory / "benchmark.json").write_text(
        json.dumps(
            {
                "methods": {"formula": {"estimate": est, "estimate_ci": ci}},
                "reference": "formula",
                "n_samples": 10,
                "task": "clintox-tox",
            }
        )
    )


def test_a_stage_rebuilds_the_paper_tables_from_the_results_and_pushes_them(
    repos, tmp_path, make_backend, capsys
):
    pytest.importorskip("matplotlib")
    remote, work = repos
    tiny_benchmark(work)
    assert run(work, FakeRunner(work, tmp_path, make_backend)) == kr.EXIT_OK
    on_remote = remote_files(remote)
    assert {
        "results/paper/master_benchmark.md",
        "results/paper/master_benchmark.tex",
        "results/paper/index.md",
    } <= on_remote
    assert "paper artifacts:" in capsys.readouterr().out


@pytest.mark.parametrize("extra", [["--no-paper"], ["--smoke"]])
def test_no_paper_and_smoke_runs_leave_results_paper_alone(repos, tmp_path, make_backend, extra):
    _, work = repos
    tiny_benchmark(work)
    assert run(work, FakeRunner(work, tmp_path, make_backend), "--no-push", *extra) == kr.EXIT_OK
    assert not (work / "results" / "paper").exists()


def test_a_run_without_any_benchmark_result_builds_no_paper_files(repos, tmp_path, make_backend):
    _, work = repos
    assert run(work, FakeRunner(work, tmp_path, make_backend), "--no-push") == kr.EXIT_OK
    assert not (work / "results" / "paper").exists()  # the fake runner wrote no benchmark.json
    assert kr.build_paper_artifacts(work) == {"skipped": "no benchmark results yet"}


# --- the CPU-only fingerprint baselines stage ---------------------------------------------------


def test_baselines_is_a_stage_of_its_own_and_not_part_of_all():
    assert "baselines" in kr.EXTRA_STAGES and "baselines" not in kr.STAGES
    assert kr.RUNNER_MODULES["baselines"] == "run_fingerprint_baselines"
    assert callable(kr.default_runner("baselines"))  # the real runner script is importable


def test_the_baselines_stage_gets_the_shared_flags_then_its_own_arguments(
    repos, tmp_path, make_backend
):
    _, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    run(
        work,
        runner,
        "--no-push",
        "--jobs",
        "3",
        "--baselines-args",
        "--tasks neuro-drd2 --methods tanimoto-nn",
        stage="baselines",
    )
    (argv,) = runner.calls
    assert argv[:2] == ["--jobs", "3"]
    assert argv[-4:] == ["--tasks", "neuro-drd2", "--methods", "tanimoto-nn"]


def test_the_baselines_results_are_pushed_like_any_other_stage(repos, tmp_path, make_backend):
    remote, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    code = run(
        work,
        runner,
        "--baselines-args",
        f"--out {work / 'results' / 'fingerprint_baselines'}",
        stage="baselines",
    )
    assert code == kr.EXIT_OK
    assert "results/fingerprint_baselines/benchmark.json" in remote_files(remote)
    (record,) = [f for f in remote_files(remote) if f.startswith("results/kaggle_runs/")]
    assert record.endswith("_baselines.json")


def test_a_baselines_smoke_run_writes_outside_the_results(repos, tmp_path, make_backend):
    remote, work = repos
    runner = FakeRunner(work, tmp_path, make_backend)
    assert run(work, runner, "--smoke", stage="baselines") == kr.EXIT_OK
    argv = runner.calls[0]
    assert "--smoke" in argv and argv[argv.index("--out") + 1].endswith("results/_smoke/baselines")
    assert remote_files(remote) == {".gitignore", "src.py"}


def test_the_baselines_stage_needs_rdkit_and_scikit_learn_but_no_gpu_or_scipy():
    assert not by_name(checks_for(["baselines"], push=False, missing={"rdkit"}))["dependencies"].ok
    assert not by_name(checks_for(["baselines"], push=False, missing={"sklearn"}))[
        "dependencies"
    ].ok
    assert by_name(checks_for(["baselines"], push=False, missing={"scipy", "torch"}))[
        "dependencies"
    ].ok
