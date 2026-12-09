"""Caches attached to a Kaggle notebook (Datasets AND other notebooks' outputs) are discovered, and
one run migrates them into the tracked ``artifacts/`` so they never have to be attached again.

The layout is the one a Kaggle dry run showed: another notebook's ``/kaggle/working`` is mounted at
``/kaggle/input/notebooks/<user>/<slug>/`` (``cache/step4``, ``cache/step5`` and the dataset
snapshots directly under ``cache/``); a Dataset sits at ``/kaggle/input/datasets/<user>/<slug>/``.
Every file here is a made-up fixture, never a real result."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

from molcompat import artifacts as A
from molcompat.backends import FeatureCache
from molcompat.backends.cache import Record
from molcompat.data.fetch import locate, search_dirs
from molcompat.parallel import discover_attached_shards
from molcompat.runtime import ATTACHED_ENV, attached_roots

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ("notebooks", "omidiz", "notebook24722c6ce9")
SNAPSHOTS = (
    "clintox.csv.gz",
    "human_gem_v2.1.1_metabolites.tsv",
    "chembl_approved_small_molecules.json",
    "chembl_chembl217_activities.json",
    "chembl_chembl224_activities.json",
    "uniprot_P14416.json",
    "uniprot_P28223.json",
)


@pytest.fixture
def kaggle(tmp_path, monkeypatch):
    """An empty ``/kaggle/input`` (as ``tmp_path/input``) and a working cache."""
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "input"))
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "working" / "cache"))
    monkeypatch.delenv(ATTACHED_ENV, raising=False)
    (tmp_path / "input").mkdir()
    return tmp_path / "input"


def fill(root, name, rows, make_backend, layer="physics"):
    backend = make_backend(name, layer=layer)
    with FeatureCache(root) as cache:
        info = cache.register(backend)
        for smiles, value in rows.items():
            cache.put(info, smiles, "", Record(features={f: value for f in info.feature_names}))
    return info


def notebook_output(kaggle, make_backend, *, snapshots=SNAPSHOTS):
    """Another notebook's output as Kaggle mounts it: step4 / step5 caches + snapshots in cache/."""
    cache = kaggle.joinpath(*NOTEBOOK, "cache")
    fill(cache / "step4" / "mace" / "shards" / "shard_000", "mace", {"CCO": 1.0}, make_backend)
    fill(
        cache / "step5" / "rdkit_strain" / "shards" / "shard_000",
        "rdkit_strain",
        {"CCN": 2.0, "CCC": 3.0},
        make_backend,
    )
    fill(
        cache / "step5" / "biology" / "neuro-drd2" / "esm2" / "shards" / "shard_000",
        "esm2",
        {"CCO": 4.0},
        make_backend,
        layer="biology",
    )
    for name in snapshots:
        (cache / name).write_bytes(f"fixture {name}".encode())
    return kaggle.joinpath(*NOTEBOOK)


# --- discovery ---------------------------------------------------------------------------------


def test_attached_roots_cover_datasets_notebooks_the_old_layout_and_the_environment(
    kaggle, tmp_path, monkeypatch
):
    dataset = kaggle / "datasets" / "someone" / "step4-cache"
    notebook = kaggle.joinpath(*NOTEBOOK)
    old = kaggle / "old-style-slug"
    for path in (dataset, notebook, old, kaggle / "notebooks" / "omidiz" / "second"):
        path.mkdir(parents=True)
    (kaggle / "stray-file.txt").write_text("x")
    (kaggle / "datasets" / "loose-file.json").write_text("{}")
    extra = tmp_path / "extra"
    extra.mkdir()
    monkeypatch.setenv(ATTACHED_ENV, str(extra))
    found = attached_roots()
    assert found[0] == extra  # the environment first
    assert set(found) == {
        extra,
        dataset,
        notebook,
        old,
        kaggle / "notebooks" / "omidiz" / "second",
    }
    assert len(found) == len(set(found))
    # the layout folders themselves are not attachments
    assert kaggle / "datasets" not in found and kaggle / "notebooks" not in found


def test_no_input_directory_means_nothing_is_attached(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "missing"))
    monkeypatch.delenv(ATTACHED_ENV, raising=False)
    assert attached_roots() == []


def test_feature_shards_of_an_attached_notebook_output_are_found_at_every_depth(
    kaggle, make_backend
):
    notebook = notebook_output(kaggle, make_backend)
    found = {p.relative_to(notebook).as_posix() for p in discover_attached_shards()}
    assert found == {
        "cache/step4/mace/shards/shard_000",
        "cache/step5/rdkit_strain/shards/shard_000",
        "cache/step5/biology/neuro-drd2/esm2/shards/shard_000",
    }


def test_a_dataset_and_a_notebook_output_are_both_scanned(kaggle, make_backend):
    notebook_output(kaggle, make_backend)
    dataset = kaggle / "datasets" / "someone" / "cache-ds" / "cache" / "mace" / "shards" / "shard_1"
    fill(dataset, "mace", {"CCO": 1.0}, make_backend)
    kinds = {p.relative_to(kaggle).parts[0] for p in discover_attached_shards()}
    assert kinds == {"notebooks", "datasets"}


def test_snapshots_directly_under_an_attached_notebooks_cache_are_located(kaggle, make_backend):
    notebook = notebook_output(kaggle, make_backend)
    for name in SNAPSHOTS:
        assert locate(name) == notebook / "cache" / name
    assert notebook / "cache" in search_dirs()


def test_a_notebook_output_without_a_cache_folder_and_a_dataset_root_work_too(kaggle):
    flat = kaggle.joinpath(*NOTEBOOK)
    flat.mkdir(parents=True)
    (flat / "uniprot_P14416.json").write_text("{}")  # snapshot in the mount root
    dataset = kaggle / "datasets" / "someone" / "snaps"
    (dataset / "snapshots").mkdir(parents=True)
    (dataset / "snapshots" / "clintox.csv.gz").write_bytes(b"x")  # in snapshots/
    assert locate("uniprot_P14416.json") == flat / "uniprot_P14416.json"
    assert locate("clintox.csv.gz") == dataset / "snapshots" / "clintox.csv.gz"


def test_the_default_feature_cache_reads_an_attached_notebooks_shards(kaggle, make_backend):
    notebook_output(kaggle, make_backend)
    providers = {p.name for p in FeatureCache.default().providers()}
    assert providers == {"mace", "rdkit_strain", "esm2"}


# --- snapshot families -------------------------------------------------------------------------


def test_every_name_the_loaders_look_for_belongs_to_a_snapshot_family(tmp_path):
    """Guards drift: a loader file name that no family matches would never be migrated."""
    for name in A.known_snapshot_names():
        (tmp_path / name).write_text("x")
    assert set(A.find_snapshots([tmp_path])) == set(A.known_snapshot_names())


def test_only_data_files_of_a_family_are_considered_and_the_first_directory_wins(tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    (first / "uniprot_P14416.json").write_text("first")
    (second / "uniprot_P14416.json").write_text("second")
    (second / "chembl_chembl999_activities.json.gz").write_bytes(b"x")  # a new target
    for noise in (
        "uniprot_P14416.json.part",  # a partial download
        ".uniprot_P00000.json",  # a dotfile
        "model.safetensors",  # not a snapshot family
        "mace-off.model",
        "notes.txt",
        "clintox.pkl",  # a family, but not a data format
    ):
        (second / noise).write_bytes(b"x")
    found = A.find_snapshots([first, second, tmp_path / "missing"])
    assert set(found) == {"uniprot_P14416.json", "chembl_chembl999_activities.json.gz"}
    assert found["uniprot_P14416.json"] == first / "uniprot_P14416.json"
    assert A.find_snapshots([second], names=["notes.txt", "nope.json"]) == {
        "notes.txt": second / "notes.txt"
    }  # explicit names are exact lookups


def test_an_attached_notebooks_snapshots_are_migrated_into_artifacts(
    kaggle, tmp_path, make_backend
):
    notebook = notebook_output(kaggle, make_backend)
    art = tmp_path / "artifacts"
    sources = [d for d in search_dirs() if d != A.tracked_snapshot_dir(art)]
    report = A.export_snapshots(sources, art, emit=lambda m: None)
    assert sorted(p.name for p in report.copied) == sorted(SNAPSHOTS)
    for name in SNAPSHOTS:
        assert (art / "snapshots" / name).read_bytes() == (notebook / "cache" / name).read_bytes()
    again = A.export_snapshots(sources, art, emit=lambda m: None)
    assert again.copied == [] and sorted(again.unchanged) == sorted(SNAPSHOTS)


def test_the_size_guard_skips_a_big_snapshot_and_a_dry_run_copies_nothing(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    (src / "chembl_chembl217_activities.json").write_bytes(b"x" * 5000)
    (src / "uniprot_P14416.json").write_bytes(b"x" * 10)
    art = tmp_path / "artifacts"
    messages: list[str] = []
    dry = A.export_snapshots([src], art, max_file_bytes=2000, dry_run=True, emit=messages.append)
    assert [p.name for p in dry.copied] == ["uniprot_P14416.json"]
    assert set(dry.skipped) == {"chembl_chembl217_activities.json"}
    assert not art.exists()
    real = A.export_snapshots([src], art, max_file_bytes=2000, emit=messages.append)
    assert [p.name for p in real.copied] == ["uniprot_P14416.json"]
    assert sorted(p.name for p in (art / "snapshots").iterdir()) == ["uniprot_P14416.json"]
    assert any("skipped" in m for m in messages)


def test_a_changed_snapshot_is_kept_next_to_the_tracked_one(tmp_path):
    art, src = tmp_path / "artifacts", tmp_path / "src"
    (art / "snapshots").mkdir(parents=True)
    src.mkdir()
    (art / "snapshots" / "uniprot_P14416.json").write_text("tracked")
    (src / "uniprot_P14416.json").write_text("newer")
    report = A.export_snapshots([src], art, emit=lambda m: None)
    (variant,) = report.copied
    assert variant.name.startswith("uniprot_P14416.") and variant.name.endswith(".json")
    assert (art / "snapshots" / "uniprot_P14416.json").read_text() == "tracked"
    assert variant.read_text() == "newer"


# --- feature shards ----------------------------------------------------------------------------


def test_attached_cache_dirs_leave_out_the_tracked_cache_and_the_working_cache(
    kaggle, tmp_path, make_backend
):
    notebook_output(kaggle, make_backend)
    art = tmp_path / "artifacts"
    fill(art / "cache" / "mace" / "shards" / "shard_step4", "mace", {"C": 1.0}, make_backend)
    inside = kaggle / "old-slug" / "mace" / "shards" / "shard_000"
    fill(inside, "mace", {"CC": 1.0}, make_backend)
    found = A.attached_cache_dirs(art, exclude=[kaggle / "old-slug"])
    assert len(found) == 3 and all(kaggle.joinpath(*NOTEBOOK) in p.parents for p in found)
    # without the exclusion the old-style dataset is an attachment like any other
    assert len(A.attached_cache_dirs(art)) == 4


def test_a_dry_run_export_counts_the_rows_and_writes_nothing(tmp_path, make_backend):
    fill(
        tmp_path / "work" / "mace" / "shards" / "shard_0",
        "mace",
        {"CCO": 1.0, "CCN": 2.0},
        make_backend,
    )
    art = tmp_path / "artifacts"
    sources = A.working_cache_dirs(tmp_path / "work")
    dry = A.export_cache(sources, art, step="x", dry_run=True, emit=lambda m: None)
    assert dry.n_new == 2 and dry.written == [] and not art.exists()
    real = A.export_cache(sources, art, step="x", emit=lambda m: None)
    assert real.n_new == 2 and len(real.written) == 1


# --- through kaggle_run.py ---------------------------------------------------------------------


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
def repo(tmp_path, monkeypatch, kaggle):
    for key, value in {
        "GIT_AUTHOR_NAME": "Test User",
        "GIT_AUTHOR_EMAIL": "test@example.com",
        "GIT_COMMITTER_NAME": "Test User",
        "GIT_COMMITTER_EMAIL": "test@example.com",
    }.items():
        monkeypatch.setenv(key, value)
    monkeypatch.delenv("GITHUB_TOKEN", raising=False)
    remote = tmp_path / "remote.git"
    sh(tmp_path, "init", "--bare", "-q", str(remote))
    work = tmp_path / "work"
    sh(tmp_path, "clone", "-q", str(remote), str(work))
    sh(work, "checkout", "-q", "-b", "work")
    (work / ".gitignore").write_text((ROOT / ".gitignore").read_text())
    sh(work, "add", "-A")
    sh(work, "commit", "-q", "-m", "init")
    sh(work, "push", "-q", "origin", "work")
    return remote, work


def remote_files(remote):
    return set(sh(remote, "ls-tree", "-r", "--name-only", "work").splitlines())


def migrate(work, *extra, stage="migrate", runners=None):
    argv = ["--stage", stage, "--repo", str(work), "--artifacts", str(work / "artifacts"), *extra]
    return kr.main(argv, runners=runners or {}, checks=lambda stages, **kw: [])


def test_one_migrate_run_moves_the_attached_caches_and_snapshots_into_git(
    repo, kaggle, make_backend, capsys
):
    remote, work = repo
    notebook_output(kaggle, make_backend)
    assert migrate(work) == kr.EXIT_OK
    files = remote_files(remote)
    for backend in ("mace", "rdkit_strain", "esm2"):
        shard = f"artifacts/cache/{backend}/shards/shard_attached/"
        assert any(f.startswith(shard) and f.endswith(".jsonl") for f in files), backend
        assert any(f.startswith(shard) and f.endswith("manifest.json") for f in files), backend
    for name in SNAPSHOTS:
        assert f"artifacts/snapshots/{name}" in files
    record = next(f for f in files if f.startswith("results/kaggle_runs/"))
    export = json.loads(sh(remote, "show", f"work:{record}"))["export"]
    assert export["attached_feature_rows"] == 4  # CCO, CCN, CCC + the biology row
    assert len(export["attached_shards"]) == 3
    assert "migrate: ok" in capsys.readouterr().out

    # the tracked cache now serves what the attachment did: detach it and everything is still found
    from molcompat.artifacts import tracked_cache_dirs

    assert {p.parent.parent.name for p in tracked_cache_dirs(work / "artifacts")} == {
        "mace",
        "rdkit_strain",
        "esm2",
    }


def test_migrating_again_finds_nothing_new(repo, kaggle, make_backend, capsys):
    remote, work = repo
    notebook_output(kaggle, make_backend)
    migrate(work)
    first = remote_files(remote)
    capsys.readouterr()
    assert migrate(work) == kr.EXIT_OK
    assert remote_files(remote) - first <= {  # only the new run record
        f for f in remote_files(remote) if f.startswith("results/kaggle_runs/")
    }
    assert "nothing to export" in capsys.readouterr().out


def test_a_stage_run_also_migrates_what_is_attached_unless_told_not_to(
    repo, kaggle, make_backend, tmp_path
):
    remote, work = repo
    notebook_output(kaggle, make_backend)

    def runner(argv):
        return 0

    migrate(work, "--no-export-attached", "--no-push", stage="step4", runners={"step4": runner})
    assert not list((work / "artifacts").glob("cache/*/shards/shard_attached"))
    assert (work / "artifacts" / "snapshots" / "clintox.csv.gz").exists()  # snapshots still move
    migrate(work, "--no-push", stage="step4", runners={"step4": runner})
    assert len(list((work / "artifacts").glob("cache/*/shards/shard_attached"))) == 3
    assert remote_files(remote) == {".gitignore"}  # --no-push


def test_the_migrate_stage_runs_no_benchmark_and_builds_no_paper(repo, kaggle, make_backend):
    _, work = repo
    notebook_output(kaggle, make_backend)
    benchmark = work / "results" / "step4_benchmark" / "clintox-tox" / "benchmark.json"
    benchmark.parent.mkdir(parents=True)
    benchmark.write_text("{}")  # a result that would make a stage rebuild results/paper
    assert migrate(work, "--no-push") == kr.EXIT_OK  # the default runner of this stage does nothing
    assert not (work / "results" / "paper").exists()
    assert list((work / "artifacts").glob("cache/*/shards/shard_attached"))


def test_a_dry_run_previews_the_migration_and_writes_nothing(repo, kaggle, make_backend, capsys):
    remote, work = repo
    notebook_output(kaggle, make_backend)
    assert migrate(work, "--dry-run") == kr.EXIT_OK
    out = capsys.readouterr().out
    assert "cache migration (dry run)" in out
    assert "3 shard dir(s), 4 row(s) not tracked yet" in out
    assert "clintox.csv.gz" in out and "uniprot_P14416.json" in out
    assert not (work / "artifacts").exists() and not (work / "results").exists()
    assert remote_files(remote) == {".gitignore"}


def test_the_size_guard_applies_to_migrated_snapshots(repo, kaggle, make_backend):
    remote, work = repo
    notebook = notebook_output(kaggle, make_backend)
    (notebook / "cache" / "chembl_chembl217_activities.json").write_bytes(b"x" * 5000)
    assert migrate(work, "--max-file-mb", "0.002", "--no-push") == kr.EXIT_OK
    snapshots = {p.name for p in (work / "artifacts" / "snapshots").iterdir()}
    assert (
        "chembl_chembl217_activities.json" not in snapshots and "uniprot_P14416.json" in snapshots
    )
