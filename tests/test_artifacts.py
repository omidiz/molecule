"""The tracked compact cache (`molcompat.artifacts`): exports are deltas, immutable per step,
compact, size-guarded, and read back exactly like an attached Kaggle Dataset."""

import json
from pathlib import Path

import pytest

from molcompat import artifacts as A
from molcompat.backends import FeatureCache
from molcompat.backends.cache import Record
from molcompat.parallel import discover_attached_shards


def fill(root, name, rows, make_backend, *, errors=(), layer="physics"):
    """A working cache at ``root`` with a provider ``name`` holding ``rows`` (smiles -> value)."""
    backend = make_backend(name, layer=layer)
    with FeatureCache(root) as cache:
        info = cache.register(backend)
        for smiles, value in rows.items():
            features = {f: value + i for i, f in enumerate(info.feature_names)}
            cache.put(info, smiles, "", Record(features=features))
        for smiles in errors:
            cache.put(info, smiles, "", Record(error="MMFF94 has no parameters for this mol"))
    return info


def tracked(artifacts, name):
    """What a reader sees in the tracked cache of ``name``: ``{smiles: Record}``."""
    cache = FeatureCache(Path(artifacts) / "scratch", read_roots=A.tracked_cache_dirs(artifacts))
    info = next(p for p in cache.providers() if p.name == name)
    return {key[0]: record for key, record in cache.items(info)}


def test_an_export_writes_the_rows_in_the_layout_the_runners_discover(tmp_path, make_backend):
    fill(tmp_path / "work" / "mace", "mace", {"CCO": 1.0, "CCN": 2.0}, make_backend)
    art = tmp_path / "artifacts"
    report = A.export_cache([tmp_path / "work"], art, step="step4", emit=lambda m: None)
    assert report.n_new == 2 and len(report.written) == 1
    (part,) = report.written
    assert part.parent.name.startswith("mace@")  # the provider directory
    assert part.parent.parent.name == "shard_step4"
    assert part.parent.parent.parent.name == "shards"
    assert part.parent.parent.parent.parent.name == "mace"
    assert (part.parent / "manifest.json").exists() and part.suffix == ".jsonl"
    assert {s: r.features["mace_x"] for s, r in tracked(art, "mace").items()} == {
        "CCO": 1.0,
        "CCN": 2.0,
    }
    # the tracked cache is found by the same discovery as an attached Kaggle Dataset
    assert discover_attached_shards([art / "cache"]) == A.tracked_cache_dirs(art)


def test_working_cache_dirs_finds_shards_at_any_depth_and_honours_exclude(tmp_path):
    for rel in (
        "step4/rdkit_strain/shards/shard_000",
        "step5/biology/neuro-drd2/esm2/shards/shard_001",
        "artifacts/cache/mace/shards/shard_step4",
    ):
        (tmp_path / rel).mkdir(parents=True)
    (tmp_path / "step4" / "shards_not").mkdir()  # not a shard directory
    (tmp_path / "step4" / "rdkit_strain" / "shards" / "shard_file").write_text("x")  # a file
    found = A.working_cache_dirs(tmp_path, exclude=[tmp_path / "artifacts"])
    assert [p.relative_to(tmp_path).as_posix() for p in found] == [
        "step4/rdkit_strain/shards/shard_000",
        "step5/biology/neuro-drd2/esm2/shards/shard_001",
    ]
    assert len(A.working_cache_dirs(tmp_path)) == 3
    assert A.working_cache_dirs(tmp_path / "missing") == []


def test_re_exporting_is_a_no_op_and_a_later_step_adds_only_the_new_rows(tmp_path, make_backend):
    work = tmp_path / "work"
    fill(work, "mace", {"CCO": 1.0}, make_backend)
    art = tmp_path / "artifacts"
    A.export_cache([work], art, step="step4", emit=lambda m: None)
    before = sorted(p for p in art.rglob("*") if p.is_file())
    again = A.export_cache([work], art, step="step4", emit=lambda m: None)
    assert again.written == [] and again.n_new == 0
    assert sorted(p for p in art.rglob("*") if p.is_file()) == before

    fill(work, "mace", {"CCO": 1.0, "CCCC": 4.0}, make_backend)  # one more molecule
    later = A.export_cache([work], art, step="step5", emit=lambda m: None)
    assert later.n_new == 1 and later.providers[next(iter(later.providers))]["tracked"] == 1
    (part,) = later.written
    assert part.parent.parent.name == "shard_step5"
    assert [json.loads(line)["molecule"] for line in part.read_text().splitlines()] == ["CCCC"]
    for path in before:  # earlier files are immutable: untouched
        assert path.exists()
    assert set(tracked(art, "mace")) == {"CCO", "CCCC"}


def test_existing_files_are_never_rewritten(tmp_path, make_backend):
    work = tmp_path / "work"
    fill(work, "mace", {"CCO": 1.0}, make_backend)
    art = tmp_path / "artifacts"
    first = A.export_cache([work], art, step="s1", emit=lambda m: None).written[0]
    snapshot = first.read_bytes(), first.stat().st_mtime_ns
    fill(work, "mace", {"CCO": 1.0, "CCN": 2.0}, make_backend)
    A.export_cache([work], art, step="s1", emit=lambda m: None)  # same step label again
    assert (first.read_bytes(), first.stat().st_mtime_ns) == snapshot
    assert set(tracked(art, "mace")) == {"CCO", "CCN"}


def test_a_cached_failure_never_replaces_tracked_features_but_features_replace_a_failure(
    tmp_path, make_backend
):
    work, art = tmp_path / "work", tmp_path / "artifacts"
    fill(work / "a", "mace", {"CCO": 1.0}, make_backend, errors=("C1CC1B(O)O",))
    A.export_cache([work], art, step="s1", emit=lambda m: None)
    held = tracked(art, "mace")
    assert held["CCO"].ok and not held["C1CC1B(O)O"].ok  # a known failure is tracked too

    other = tmp_path / "other"  # a later run: the failure was fixed, and CCO now "fails"
    fill(other, "mace", {"C1CC1B(O)O": 9.0}, make_backend, errors=("CCO",))
    A.export_cache([other], art, step="s2", emit=lambda m: None)
    now = tracked(art, "mace")
    assert now["CCO"].ok  # features are never overwritten by an error
    assert now["C1CC1B(O)O"].ok and now["C1CC1B(O)O"].features["mace_x"] == 9.0


def test_only_the_compact_backends_are_exported(tmp_path, make_backend):
    work = tmp_path / "work"
    fill(work / "a", "mace", {"CCO": 1.0}, make_backend)
    other = fill(work / "b", "scratch_model", {"CCO": 1.0}, make_backend)
    report = A.export_cache([work], tmp_path / "artifacts", step="s1", emit=lambda m: None)
    assert report.skipped == {other.provider_id: "backend 'scratch_model' is not exported"}
    assert not (tmp_path / "artifacts" / "cache" / "scratch_model").exists()
    everything = A.export_cache(
        [work], tmp_path / "all", step="s1", backends=None, emit=lambda m: None
    )
    assert everything.skipped == {} and everything.n_new == 2


def test_rows_are_split_so_no_file_exceeds_the_size_limit(tmp_path, make_backend):
    work = tmp_path / "work"
    fill(work, "mace", {f"C{'C' * i}O": float(i) for i in range(400)}, make_backend)
    art = tmp_path / "artifacts"
    report = A.export_cache([work], art, step="s1", max_file_bytes=8 * 1024, emit=lambda m: None)
    assert len(report.written) > 2
    assert all(p.stat().st_size <= 8 * 1024 for p in report.written)
    assert len(tracked(art, "mace")) == 400  # nothing lost by the split


def test_long_error_messages_are_truncated(tmp_path, make_backend):
    work = tmp_path / "work"
    backend = make_backend("mace")
    with FeatureCache(work) as cache:
        info = cache.register(backend)
        cache.put(info, "CCO", "", Record(error="x" * 5000))
    art = tmp_path / "artifacts"
    A.export_cache([work], art, step="s1", emit=lambda m: None)
    assert len(tracked(art, "mace")["CCO"].error) == A.MAX_ERROR_CHARS


def test_a_bad_step_label_is_refused(tmp_path):
    for bad in ("", "../x", "a b", "a/b", ".hidden"):
        with pytest.raises(ValueError, match="step label"):
            A.export_cache([tmp_path], tmp_path / "a", step=bad)


# --- dataset snapshots ------------------------------------------------------------------------


def test_snapshots_are_copied_by_their_loader_names_only(tmp_path):
    names = A.known_snapshot_names()
    assert {"clintox.csv.gz", "chembl_approved_small_molecules.json"} <= set(names)
    assert "chembl_chembl217_activities.json" in names and "uniprot_P14416.json" in names
    assert "chembl_chembl224_activities.json" in names and "uniprot_P28223.json" in names
    src = tmp_path / "work"
    src.mkdir()
    (src / "clintox.csv.gz").write_bytes(b"data")
    (src / "model.pt").write_bytes(b"weights")  # not a known snapshot
    (src / "boltz_msa.a3m").write_bytes(b"msa")
    report = A.export_snapshots([src], tmp_path / "art", emit=lambda m: None)
    assert [p.name for p in report.copied] == ["clintox.csv.gz"]
    assert sorted(p.name for p in (tmp_path / "art" / "snapshots").iterdir()) == ["clintox.csv.gz"]


def test_a_changed_snapshot_is_kept_beside_the_tracked_one(tmp_path):
    src, art = tmp_path / "work", tmp_path / "art"
    src.mkdir()
    (src / "clintox.csv.gz").write_bytes(b"v1")
    A.export_snapshots([src], art, emit=lambda m: None)
    (src / "clintox.csv.gz").write_bytes(b"v2")
    notes: list[str] = []
    report = A.export_snapshots([src], art, emit=notes.append)
    kept = sorted(p.name for p in (art / "snapshots").iterdir())
    assert kept[0] == "clintox.csv.gz" and len(kept) == 2 and kept[1].startswith("clintox.")
    assert (art / "snapshots" / "clintox.csv.gz").read_bytes() == b"v1"  # never overwritten
    assert len(report.copied) == 1 and notes and "differs" in notes[0]
    again = A.export_snapshots([src], art, emit=lambda m: None)
    assert again.copied == [] and len(list((art / "snapshots").iterdir())) == 2  # idempotent
    (src / "clintox.csv.gz").write_bytes(b"v1")
    same = A.export_snapshots([src], art, emit=lambda m: None)
    assert same.unchanged == ["clintox.csv.gz"]


def test_an_oversized_snapshot_is_skipped_with_a_warning(tmp_path):
    src = tmp_path / "work"
    src.mkdir()
    (src / "clintox.csv.gz").write_bytes(b"x" * 5000)
    notes: list[str] = []
    report = A.export_snapshots([src], tmp_path / "art", max_file_bytes=1000, emit=notes.append)
    assert "clintox.csv.gz" in report.skipped and report.copied == []
    assert notes and "warning" in notes[0] and "skipped" in notes[0]
    assert not (tmp_path / "art" / "snapshots" / "clintox.csv.gz").exists()


def test_staging_copies_missing_snapshots_into_the_cache_dir_and_never_overwrites(tmp_path):
    tracked_dir = tmp_path / "art" / "snapshots"
    tracked_dir.mkdir(parents=True)
    (tracked_dir / "clintox.csv.gz").write_bytes(b"tracked")
    (tracked_dir / "chembl_approved_small_molecules.json").write_bytes(b"{}")
    dest = tmp_path / "cache"
    dest.mkdir()
    (dest / "chembl_approved_small_molecules.json").write_bytes(b"already here")
    staged = A.stage_snapshots([tracked_dir], dest)
    assert [p.name for p in staged] == ["clintox.csv.gz"]
    assert (dest / "chembl_approved_small_molecules.json").read_bytes() == b"already here"
    assert not list(dest.glob("*.part"))


def test_prepare_workspace_stages_for_the_loaders_and_lists_the_tracked_cache(
    tmp_path, make_backend, monkeypatch
):
    art = tmp_path / "art"
    (art / "snapshots").mkdir(parents=True)
    (art / "snapshots" / "clintox.csv.gz").write_bytes(b"tracked")
    fill(tmp_path / "work", "mace", {"CCO": 1.0}, make_backend)
    A.export_cache([tmp_path / "work"], art, step="s1", emit=lambda m: None)
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "nothing"))
    notes: list[str] = []
    ws = A.prepare_workspace(art, emit=notes.append)
    assert (tmp_path / "cache" / "clintox.csv.gz").read_bytes() == b"tracked"
    assert [p.name for p in ws.staged] == ["clintox.csv.gz"]
    assert ws.cache_shards == A.tracked_cache_dirs(art) and ws.attached == [art / "cache"]
    assert any("staged" in n for n in notes) and any("tracked feature cache" in n for n in notes)
    # a loader now finds the snapshot where it looks first
    from molcompat.data.fetch import locate

    assert locate("clintox.csv.gz") == tmp_path / "cache" / "clintox.csv.gz"
    off = A.prepare_workspace(art, dest=tmp_path / "other", stage=False, emit=lambda m: None)
    assert off.staged == [] and not (tmp_path / "other").exists()


def test_an_empty_checkout_has_nothing_to_stage_or_read(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "nothing"))
    ws = A.prepare_workspace(tmp_path / "no_artifacts", emit=lambda m: None)
    assert ws.staged == [] and ws.cache_shards == [] and ws.attached == []


# --- the newer Kaggle input layout ----------------------------------------------------------


def test_datasets_under_kaggle_input_datasets_owner_slug_are_found(tmp_path, monkeypatch):
    shard = tmp_path / "input" / "datasets" / "someone" / "step4-cache" / "cache"
    shard = shard / "mace" / "shards" / "shard_000"
    shard.mkdir(parents=True)
    (shard / "marker").write_text("x")
    (tmp_path / "input" / "datasets" / "someone" / "step4-cache" / "clintox.csv.gz").write_bytes(
        b"raw"
    )
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "input"))
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "cache"))
    assert discover_attached_shards() == [shard]
    from molcompat.data.fetch import locate

    assert locate("clintox.csv.gz") is not None  # raw files in such a dataset are located too


# --- what git tracks under artifacts/ ------------------------------------------------------------

import subprocess  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def ignored(path):
    done = subprocess.run(["git", "check-ignore", "-q", path], cwd=ROOT, capture_output=True)
    return done.returncode == 0


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize(
    "path",
    [
        "artifacts/README.md",
        "artifacts/cache/mace/shards/shard_step4/mace@abc123/manifest.json",
        "artifacts/cache/esm2/shards/shard_step5/esm2@abc123/part-00000000000000000001-ab12cd34.jsonl",
        "artifacts/snapshots/clintox.csv.gz",
        "artifacts/snapshots/chembl_chembl217_activities.json",
        "artifacts/snapshots/human_gem_v2.1.1_metabolites.tsv",
        "results/paper/table_master.tex",
        "results/paper/fig_planner.pdf",
        "results/paper/fig_planner.svg",
    ],
)
def test_compact_artifacts_are_tracked(path):
    assert not ignored(path), path


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs the git checkout")
@pytest.mark.parametrize(
    "path",
    [
        "artifacts/cache/mace/shards/shard_step4/mace@abc123/part-1.parquet",
        "artifacts/cache/boltz2/work/msa/target.a3m",
        "artifacts/cache/boltz2/work/model_0.cif",
        "artifacts/cache/boltz2/work/confidence.npz",
        "artifacts/weights/mace-off23.model",
        "artifacts/weights/model.safetensors",
        "artifacts/logs/run.log",
        "artifacts/snapshots/kaggle.json",
        "artifacts/snapshots/github_token.json",
        "artifacts/snapshots/.env",
    ],
)
def test_weights_logs_raw_outputs_and_secrets_stay_out_of_git(path):
    assert ignored(path), path


# --- the tests never see the repository's tracked cache ----------------------------------------


@pytest.fixture(scope="module")
def artifacts_dir_seen_by_a_module_fixture():
    """What a module-scoped fixture (the Step 5 / Step 6 smoke runs) resolves, BEFORE any
    function-scoped fixture has run."""
    return A.default_artifacts_dir()


def test_module_scoped_fixtures_see_an_empty_tracked_cache(artifacts_dir_seen_by_a_module_fixture):
    """Regression: the isolation used to be function-scoped, so a module-scoped fixture read the
    repository's real ``artifacts/cache`` (which holds Kaggle rows for the fixture molecules) and
    the first run of the Step 5 smoke fixture found part of its pool cached while a later,
    isolated rerun did not."""
    seen = artifacts_dir_seen_by_a_module_fixture
    assert seen != Path(A.__file__).resolve().parents[2] / "artifacts"
    assert not seen.exists() or not any(seen.iterdir())
