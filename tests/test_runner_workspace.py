"""What the Kaggle runners do before they load or compute: live logs, tracked snapshots staged
into the cache directory, the tracked feature cache read. (Fixture runs only.)"""

import importlib.util
import io
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

from molcompat import artifacts as A

ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_live_logs_make_output_unbuffered_for_this_process_and_its_children(monkeypatch):
    stream = io.TextIOWrapper(io.BytesIO(), line_buffering=False)
    monkeypatch.setattr(sys, "stdout", stream)
    monkeypatch.delenv("PYTHONUNBUFFERED", raising=False)
    A.live_logs()
    assert stream.line_buffering is True
    assert os.environ["PYTHONUNBUFFERED"] == "1"
    monkeypatch.delenv("PYTHONUNBUFFERED")  # monkeypatch cannot see the variable set above


def test_live_logs_tolerate_a_stream_that_cannot_be_reconfigured(monkeypatch):
    monkeypatch.setattr(sys, "stdout", io.StringIO())  # no ``reconfigure``
    A.live_logs()
    monkeypatch.delenv("PYTHONUNBUFFERED")


def test_the_artifacts_directory_can_be_overridden_by_the_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLCOMPAT_ARTIFACTS_DIR", str(tmp_path / "elsewhere"))
    assert A.default_artifacts_dir() == tmp_path / "elsewhere"
    monkeypatch.delenv("MOLCOMPAT_ARTIFACTS_DIR")
    assert A.default_artifacts_dir() == ROOT / "artifacts"


def test_the_tests_see_an_empty_tracked_cache_whatever_the_checkout_holds():
    assert A.tracked_cache_dirs(A.default_artifacts_dir()) == []
    assert not any(A.default_artifacts_dir().iterdir())


# --- both runners share the options and the set-up -----------------------------------------------


@pytest.mark.parametrize("name", ["run_step4_kaggle", "run_step5_kaggle"])
def test_runners_take_the_workspace_options(name, tmp_path):
    parser = load_script(name).build_parser()
    args = parser.parse_args([])
    assert args.no_repo_cache is False and Path(args.artifacts) == A.default_artifacts_dir()
    args = parser.parse_args(["--artifacts", str(tmp_path), "--no-repo-cache"])
    assert args.no_repo_cache and args.artifacts == str(tmp_path)


def pin_clintox_fixture(monkeypatch, fixtures_dir):
    """The real ClinTox file is pinned by SHA-256; the tiny fixture stands in for it under the
    same name, and a download (which would fail loudly) is never attempted."""
    from molcompat.data import datasets
    from molcompat.data.fetch import RemoteFile, sha256_of

    pinned = RemoteFile(
        "clintox.csv.gz",
        "http://127.0.0.1:9/never-downloaded.csv.gz",
        sha256_of(fixtures_dir / "clintox_tiny.csv.gz"),
    )
    monkeypatch.setattr(datasets, "CLINTOX", pinned)


def tracked_checkout(tmp_path, fixtures_dir):
    """An ``artifacts/`` holding the tiny ClinTox file as a tracked snapshot."""
    art = tmp_path / "artifacts"
    (art / "snapshots").mkdir(parents=True)
    shutil.copy(fixtures_dir / "clintox_tiny.csv.gz", art / "snapshots" / "clintox.csv.gz")
    return art


def test_step4_finds_the_tracked_snapshot_instead_of_downloading(
    tmp_path, monkeypatch, capsys, fixtures_dir
):
    pytest.importorskip("rdkit")
    run4 = load_script("run_step4_kaggle")
    art = tracked_checkout(tmp_path, fixtures_dir)
    cache = tmp_path / "cache"
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(cache))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "no-data"))

    pin_clintox_fixture(monkeypatch, fixtures_dir)
    argv = ["--dry-run", "--tasks", "clintox-tox", "--gpus", "0", "--jobs", "2"]
    argv += ["--artifacts", str(art), "--cache-root", str(tmp_path / "root")]
    assert run4.main(argv) == 0
    captured = capsys.readouterr()
    plan = json.loads(captured.out)  # stdout stays pure JSON
    assert plan["n_molecules"] == 23
    assert plan["workspace"]["staged_snapshots"] == [str(cache / "clintox.csv.gz")]
    assert "staged 1 dataset snapshot" in captured.err
    assert (cache / "clintox.csv.gz").read_bytes() == (
        art / "snapshots" / "clintox.csv.gz"
    ).read_bytes()


def test_no_repo_cache_leaves_the_tracked_files_alone(tmp_path, monkeypatch, capsys, fixtures_dir):
    run4 = load_script("run_step4_kaggle")
    art = tracked_checkout(tmp_path, fixtures_dir)
    cache = tmp_path / "cache"
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(cache))
    args = run4.build_parser().parse_args(["--artifacts", str(art), "--no-repo-cache"])
    workspace = A.setup_runner(args)
    assert workspace.staged == [] and workspace.cache_shards == [] and workspace.attached == []
    assert not cache.exists()


def test_the_tracked_feature_cache_is_handed_to_the_planner(
    tmp_path, monkeypatch, capsys, fixtures_dir, make_backend
):
    pytest.importorskip("rdkit")
    run4 = load_script("run_step4_kaggle")
    art = tracked_checkout(tmp_path, fixtures_dir)
    # an earlier Kaggle step exported this shard; the runner must read it, not recompute
    from molcompat.backends import FeatureCache
    from molcompat.backends.cache import Record

    with FeatureCache(tmp_path / "work" / "mace") as cache:
        info = cache.register(make_backend("mace", layer="physics"))
        cache.put(info, "CCO", "", Record(features={f: 1.0 for f in info.feature_names}))
    A.export_cache([tmp_path / "work"], art, step="step4", emit=lambda m: None)
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "cache"))
    pin_clintox_fixture(monkeypatch, fixtures_dir)
    argv = ["--dry-run", "--tasks", "clintox-tox", "--gpus", "0", "--jobs", "2", "--no-warm"]
    argv += ["--artifacts", str(art), "--cache-root", str(tmp_path / "root")]
    assert run4.main(argv) == 0
    plan = json.loads(capsys.readouterr().out)
    (shard,) = A.tracked_cache_dirs(art)
    assert plan["workspace"]["tracked_cache_shards"] == [str(shard)]
    assert plan["plan"]["attached"] == [str(shard)]


def test_step5_reports_the_workspace_and_finds_the_tracked_snapshot(
    tmp_path, monkeypatch, capsys, fixtures_dir
):
    pytest.importorskip("rdkit")
    run5 = load_script("run_step5_kaggle")
    art = tmp_path / "artifacts"
    (art / "snapshots").mkdir(parents=True)
    shutil.copy(
        fixtures_dir / "neuro_drd2_activities_tiny.json",
        art / "snapshots" / "chembl_chembl217_activities.json",
    )
    shutil.copy(
        fixtures_dir / "uniprot_P14416_tiny.json", art / "snapshots" / "uniprot_P14416.json"
    )
    cache = tmp_path / "cache"
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(cache))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "no-data"))
    argv = ["--dry-run", "--targets", "drd2", "--gpus", "0", "--jobs", "2", "--no-warm"]
    argv += ["--no-metabolites", "--no-biology", "--max-molecules", "20"]
    argv += ["--artifacts", str(art), "--cache-root", str(tmp_path / "root")]
    assert run5.main(argv) == 0
    plan = json.loads(capsys.readouterr().out)
    staged = sorted(Path(p).name for p in plan["workspace"]["staged_snapshots"])
    assert staged == ["chembl_chembl217_activities.json", "uniprot_P14416.json"]
