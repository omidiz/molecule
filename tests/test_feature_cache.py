import json

import pytest

from molcompat.backends import ContractViolation, FeatureCache, Record
from molcompat.backends.cache import MANIFEST_NAME

FORMATS = ["jsonl", "parquet"]


def feats(a: float, b: float = 0.0, name: str = "fake") -> dict[str, float]:
    return {f"{name}_x": a, f"{name}_y": b}


@pytest.fixture
def backend(make_backend):
    return make_backend(config={"v": 1})


@pytest.mark.parametrize("fmt", FORMATS)
def test_roundtrip_survives_a_new_cache_object(tmp_path, backend, fmt):
    cache = FeatureCache(tmp_path, fmt=fmt)
    info = cache.register(backend)
    cache.put(info, "CCO", "", Record(features=feats(1.25, -3.5)))
    cache.put(info, "CCN", "", Record(error="cannot use 'CCN': nope"))
    cache.flush()

    fresh = FeatureCache(tmp_path)  # a different session, reading the files back
    got = fresh.resolve("fake")
    assert got.provider_id == info.provider_id and got.feature_names == info.feature_names
    assert fresh.get(got, "CCO", "").features == feats(1.25, -3.5)  # floats survive exactly
    assert fresh.get(got, "CCN", "").error == "cannot use 'CCN': nope"
    assert fresh.get(got, "CCC", "") is None
    assert fresh.count(got) == {"ok": 1, "failed": 1}


@pytest.mark.parametrize("fmt", FORMATS)
def test_float_precision_is_exact(tmp_path, backend, fmt):
    cache = FeatureCache(tmp_path, fmt=fmt)
    info = cache.register(backend)
    value = 0.1 + 0.2  # 0.30000000000000004
    cache.put(info, "m", "", Record(features=feats(value, 1e-300)))
    cache.flush()
    record = FeatureCache(tmp_path).get(info, "m", "")
    assert record.features == feats(value, 1e-300)


def test_unflushed_writes_are_visible_here_but_not_durable(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    cache.put(info, "CCO", "", Record(features=feats(1.0)))
    assert cache.get(info, "CCO", "").ok  # read-your-writes
    assert FeatureCache(tmp_path).get(info, "CCO", "") is None  # nothing on disk yet
    cache.flush()
    assert FeatureCache(tmp_path).get(info, "CCO", "").ok


def test_flush_every_writes_automatically_and_context_manager_flushes(tmp_path, backend):
    cache = FeatureCache(tmp_path, flush_every=3)
    info = cache.register(backend)
    for i in range(3):
        cache.put(info, f"m{i}", "", Record(features=feats(i)))
    shards = list((tmp_path / info.provider_id).glob("part-*"))
    assert len(shards) == 1  # the third record triggered a flush

    with FeatureCache(tmp_path) as other:
        other.put(info, "late", "", Record(features=feats(9)))
    assert FeatureCache(tmp_path).get(info, "late", "").ok


def test_flush_with_nothing_pending_writes_nothing(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    cache.register(backend)
    assert cache.flush() == []


def test_later_shards_win_and_success_supersedes_failure(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    cache.put(info, "m", "", Record(error="first try failed"))
    cache.flush()
    cache.put(info, "m", "", Record(features=feats(7)))
    cache.flush()
    assert FeatureCache(tmp_path).get(info, "m", "").features == feats(7)

    # and the other way round: a newer shard can replace a value too
    cache.put(info, "m", "", Record(features=feats(8)))
    cache.flush()
    assert FeatureCache(tmp_path).get(info, "m", "").features == feats(8)


def test_shard_names_sort_chronologically_within_a_process(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    for i in range(20):  # rapid flushes must never reorder
        cache.put(info, "m", "", Record(features=feats(i)))
        cache.flush()
    names = sorted(p.name for p in (tmp_path / info.provider_id).glob("part-*"))
    assert len(names) == 20 and names == sorted(set(names))
    assert FeatureCache(tmp_path).get(info, "m", "").features == feats(19)


def test_read_roots_are_merged_and_never_written(tmp_path, backend):
    attached = tmp_path / "kaggle_input" / "my-dataset" / "features"
    old = FeatureCache(attached)
    info = old.register(backend)
    old.put(info, "from_dataset", "", Record(features=feats(1)))
    old.flush()
    before = sorted(p.name for p in attached.rglob("*"))

    work = FeatureCache(tmp_path / "working", read_roots=[tmp_path / "kaggle_input"])
    assert work.get(work.resolve("fake"), "from_dataset", "").ok  # found two folders deep
    work.put(info, "new", "", Record(features=feats(2)))
    work.flush()

    assert sorted(p.name for p in attached.rglob("*")) == before  # read-only root untouched
    both = FeatureCache(tmp_path / "working", read_roots=[tmp_path / "kaggle_input"])
    resolved = both.resolve("fake")
    assert both.get(resolved, "from_dataset", "").ok and both.get(resolved, "new", "").ok


def test_same_folder_under_two_roots_is_read_once(tmp_path, backend):
    cache = FeatureCache(tmp_path / "data" / "raw" / "features")
    info = cache.register(backend)
    cache.put(info, "m", "", Record(features=feats(1)))
    cache.flush()
    overlapping = FeatureCache(
        tmp_path / "data" / "raw" / "features", read_roots=[tmp_path / "data"]
    )
    overlapping.providers()
    assert len(overlapping._dirs[info.provider_id]) == 1


def test_resolve_errors_are_actionable(tmp_path, make_backend):
    cache = FeatureCache(tmp_path)
    with pytest.raises(KeyError, match="no cached provider 'fake'"):
        cache.resolve("fake")
    a, b = make_backend(config={"model": "small"}), make_backend(config={"model": "large"})
    cache.register(a)
    cache.register(b)
    with pytest.raises(ValueError, match="pass a fingerprint"):
        cache.resolve("fake")
    assert cache.resolve("fake", a.fingerprint[:6]).fingerprint == a.fingerprint  # prefix is enough
    with pytest.raises(KeyError, match="fingerprint 'zzz'"):
        cache.resolve("fake", "zzz")


def test_register_is_idempotent_and_detects_a_changed_backend(tmp_path, make_backend):
    cache = FeatureCache(tmp_path)
    backend = make_backend()
    first = cache.register(backend)
    assert cache.register(backend) == first
    changed = make_backend(features=("fake_x", "fake_z"))  # same name + config, different columns
    with pytest.raises(ValueError, match="feature names differ"):
        cache.register(changed)


def test_register_rejects_bad_feature_names(tmp_path, make_backend):
    with pytest.raises(ValueError, match="must start with"):
        FeatureCache(tmp_path).register(make_backend(features=("wrong_x",)))


def test_put_rejects_features_that_do_not_match_the_manifest(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    with pytest.raises(ContractViolation):
        cache.put(info, "m", "", Record(features={"fake_x": 1.0}))
    assert cache.get(info, "m", "") is None  # and nothing was stored


def test_record_needs_exactly_one_of_features_or_error():
    with pytest.raises(ValueError):
        Record()
    with pytest.raises(ValueError):
        Record(features={"a": 1.0}, error="x")


def test_corrupt_shard_names_the_file(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    cache.put(info, "m", "", Record(features=feats(1)))
    (shard,) = cache.flush()
    shard.write_text(
        '{"molecule": "m", "target": "", "features": {"fake_x": 1.0}}\n'
    )  # missing key
    with pytest.raises(ValueError, match=str(shard.name)):
        FeatureCache(tmp_path).get(info, "m", "")
    shard.write_text("this is not json\n")
    with pytest.raises(ValueError, match=str(shard.name)):
        FeatureCache(tmp_path).get(info, "m", "")


def test_stray_files_and_foreign_manifests_are_ignored(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    cache.put(info, "m", "", Record(features=feats(1)))
    cache.flush()
    provider_dir = tmp_path / info.provider_id
    (provider_dir / "part-00000000000000000000-deadbeef.jsonl.tmp").write_text("garbage")
    (provider_dir / "notes.txt").write_text("hello")
    other = tmp_path / "somebody_else"
    other.mkdir()
    (other / MANIFEST_NAME).write_text(json.dumps({"hello": "world"}))  # not our marker
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / MANIFEST_NAME).write_text("{ broken")
    fresh = FeatureCache(tmp_path)
    assert [p.provider_id for p in fresh.providers()] == [info.provider_id]
    assert fresh.get(info, "m", "").ok


def test_unsupported_cache_version_is_refused(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    manifest = tmp_path / info.provider_id / MANIFEST_NAME
    data = json.loads(manifest.read_text())
    data["schema"] = 999
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="not supported"):
        FeatureCache(tmp_path).providers()


def test_conflicting_copies_of_a_provider_are_refused(tmp_path, backend):
    a = FeatureCache(tmp_path / "a")
    info = a.register(backend)
    b = FeatureCache(tmp_path / "b")
    b.register(backend)
    manifest = tmp_path / "b" / info.provider_id / MANIFEST_NAME
    data = json.loads(manifest.read_text())
    data["feature_names"] = ["fake_x", "fake_other"]
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="different feature"):
        FeatureCache(tmp_path / "a", read_roots=[tmp_path / "b"]).providers()


def test_mixed_formats_in_one_provider_directory(tmp_path, backend):
    jsonl = FeatureCache(tmp_path, fmt="jsonl")
    info = jsonl.register(backend)
    jsonl.put(info, "a", "", Record(features=feats(1)))
    jsonl.flush()
    parquet = FeatureCache(tmp_path, fmt="parquet")
    parquet.put(parquet.resolve("fake"), "b", "", Record(features=feats(2)))
    parquet.flush()
    both = FeatureCache(tmp_path)
    assert both.get(info, "a", "").ok and both.get(info, "b", "").ok
    suffixes = {p.suffix for p in (tmp_path / info.provider_id).glob("part-*")}
    assert suffixes == {".jsonl", ".parquet"}


def test_invalid_options(tmp_path):
    with pytest.raises(ValueError, match="fmt"):
        FeatureCache(tmp_path, fmt="csv")
    with pytest.raises(ValueError, match="flush_every"):
        FeatureCache(tmp_path, flush_every=0)


def test_parquet_needs_pyarrow_with_a_hint(tmp_path, monkeypatch):
    import builtins

    real_import = builtins.__import__

    def no_pyarrow(name, *args, **kwargs):
        if name.startswith("pyarrow"):
            raise ImportError("no pyarrow")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_pyarrow)
    with pytest.raises(ImportError, match="pip install pyarrow"):
        FeatureCache(tmp_path, fmt="parquet")


def test_default_cache_location(monkeypatch, tmp_path):
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(tmp_path / "c"))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(tmp_path / "d"))
    cache = FeatureCache.default(extra_read_roots=[tmp_path / "extra"])
    assert cache.root == tmp_path / "c" / "features"
    assert cache.read_roots == (tmp_path / "d", tmp_path / "extra")


def test_scope_keys_are_independent(tmp_path, backend):
    cache = FeatureCache(tmp_path)
    info = cache.register(backend)
    cache.put(info, "m", "", Record(features=feats(1)))
    cache.put(info, "m", "t", Record(features=feats(2)))
    cache.put(info, "", "t", Record(features=feats(3)))
    cache.flush()
    fresh = FeatureCache(tmp_path)
    assert [fresh.get(info, *k).features["fake_x"] for k in (("m", ""), ("m", "t"), ("", "t"))] == [
        1,
        2,
        3,
    ]
    assert len(fresh) == 3
    assert [k for k, _ in fresh.items(info)] == [("", "t"), ("m", ""), ("m", "t")]
