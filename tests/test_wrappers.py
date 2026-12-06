import pytest

from molcompat import Molecule, Target
from molcompat.backends import (
    BackendError,
    CacheBackend,
    CacheMiss,
    CachingBackend,
    ContractViolation,
    FeatureCache,
)

ETHANOL, PROPANE_ISH = Molecule("CCO", name="ethanol"), Molecule("CCCO", name="propanol")


@pytest.fixture
def cache(tmp_path):
    return FeatureCache(tmp_path / "cache")


def test_caching_backend_computes_once_then_serves_from_cache(cache, make_backend):
    inner = make_backend()
    backend = CachingBackend(inner, cache)
    first = backend.compute(ETHANOL, None)
    again = backend.compute(Molecule("OCC"), None)  # same molecule, different SMILES spelling
    assert first == again and inner.single_calls == 1
    backend.compute(PROPANE_ISH, None)
    assert inner.single_calls == 2


def test_caching_backend_is_transparent(cache, make_backend):
    inner = make_backend(config={"a": 1})
    backend = CachingBackend(inner, cache)
    assert (backend.name, backend.layer, backend.scope) == ("fake", "physics", "molecule")
    assert backend.feature_names == inner.feature_names
    assert backend.fingerprint == inner.fingerprint and backend.config == inner.config


def test_compute_many_sends_only_unique_misses_in_one_batch(cache, make_backend):
    inner = make_backend()
    backend = CachingBackend(inner, cache)
    backend.compute(ETHANOL, None)  # prime one entry
    inner.batches.clear()
    items = [
        (ETHANOL, None),
        (PROPANE_ISH, None),
        (Molecule("OCCC"), None),
        (Molecule("CCCCC"), None),
    ]
    out = backend.compute_many(items)
    assert inner.batches == [2]  # propanol (two spellings) + pentane; ethanol was a hit
    assert out[1] == out[2]  # the duplicate shares one computation
    assert len({tuple(o.items()) for o in out}) == 3


def test_a_fully_cached_batch_never_touches_the_backend(cache, make_backend):
    inner = make_backend()
    backend = CachingBackend(inner, cache)
    backend.compute_many([(ETHANOL, None), (PROPANE_ISH, None)])
    inner.batches.clear()
    backend.compute_many([(PROPANE_ISH, None), (ETHANOL, None)])
    assert inner.batches == []


def test_backend_errors_are_cached_but_not_recomputed(cache, make_backend, fail_on):
    inner = make_backend(fn=fail_on("CCO"))
    backend = CachingBackend(inner, cache)
    with pytest.raises(BackendError, match="nope"):
        backend.compute(ETHANOL, None)
    calls = inner.single_calls
    with pytest.raises(BackendError, match="cached failure"):
        backend.compute(ETHANOL, None)
    assert inner.single_calls == calls


def test_unkeyable_input_is_an_error_and_is_not_cached(cache, make_backend):
    inner = make_backend()
    backend = CachingBackend(inner, cache)
    (outcome,) = backend.compute_many([(Molecule("not_a_smiles"), None)])
    assert isinstance(outcome, BackendError) and "invalid_smiles" in str(outcome)
    assert inner.batches == [] and len(cache) == 0


def test_crashes_propagate_and_nothing_is_cached(cache, make_backend):
    def crash(molecule, target):
        raise MemoryError("out of memory")

    backend = CachingBackend(make_backend(fn=crash), cache)
    with pytest.raises(MemoryError):
        backend.compute(ETHANOL, None)
    assert len(cache) == 0


def test_contract_violations_abort_and_are_not_stored(cache, make_backend):
    backend = CachingBackend(make_backend(fn=lambda m, t: {"fake_x": 1.0}), cache)  # missing fake_y
    with pytest.raises(ContractViolation):
        backend.compute(ETHANOL, None)
    assert len(cache) == 0


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), "not a number", None])
def test_non_finite_or_non_numeric_features_are_never_stored(cache, make_backend, bad):
    """The cache only checks feature *names*; a poisoned value would otherwise be stored and then
    fail on every later read."""
    backend = CachingBackend(make_backend(fn=lambda m, t: {"fake_x": bad, "fake_y": 1.0}), cache)
    with pytest.raises(ContractViolation):
        backend.compute(ETHANOL, None)
    cache.flush()
    assert len(cache) == 0 and len(FeatureCache(cache.root)) == 0  # nothing in memory or on disk


def test_write_false_reads_but_never_stores(cache, make_backend):
    inner = make_backend()
    CachingBackend(inner, cache).compute(ETHANOL, None)
    cache.flush()
    read_only = CachingBackend(inner, cache, write=False)
    inner.single_calls = 0
    read_only.compute(ETHANOL, None)  # hit
    assert inner.single_calls == 0
    read_only.compute(PROPANE_ISH, None)  # miss: computed, returned, but not stored
    assert inner.single_calls == 1 and len(cache) == 1


def test_target_scope_ignores_the_molecule_in_the_key(cache, make_backend, protein):
    inner = make_backend(scope="target", layer="biology")
    backend = CachingBackend(inner, cache)
    backend.compute(ETHANOL, protein)
    backend.compute(PROPANE_ISH, protein)
    backend.compute(None, protein)
    assert inner.single_calls == 1  # one target, one computation
    backend.compute(ETHANOL, Target("OTHER", sequence="MKT"))
    assert inner.single_calls == 2


def test_pair_scope_keys_on_both(cache, make_backend, protein):
    inner = make_backend(scope="pair", layer="biology")
    backend = CachingBackend(inner, cache)
    other = Target("OTHER", sequence="MKT")
    for m, t in [(ETHANOL, protein), (ETHANOL, other), (PROPANE_ISH, protein), (ETHANOL, protein)]:
        backend.compute(m, t)
    assert inner.single_calls == 3


def test_missing_scope_parts_are_errors(cache, make_backend, protein):
    pair = CachingBackend(make_backend(scope="pair", layer="biology"), cache)
    with pytest.raises(BackendError, match="Target is required"):
        pair.compute(ETHANOL, None)
    with pytest.raises(BackendError, match="molecule is required"):
        pair.compute(None, protein)


def test_cache_backend_serves_precomputed_features_without_the_backend(cache, make_backend):
    CachingBackend(make_backend(), cache).compute(ETHANOL, None)
    cache.flush()

    offline = CacheBackend(FeatureCache(cache.root), "fake")
    assert (offline.name, offline.layer, offline.scope) == ("fake", "physics", "molecule")
    assert offline.feature_names == ("fake_x", "fake_y")
    assert offline.compute(Molecule("OCC"), None) == CachingBackend(make_backend(), cache).compute(
        ETHANOL, None
    )


def test_cache_backend_miss_says_how_to_fill_it(cache, make_backend):
    CachingBackend(make_backend(), cache).compute(ETHANOL, None)
    offline = CacheBackend(cache, "fake")
    with pytest.raises(CacheMiss, match="features precompute --backend fake"):
        offline.compute(PROPANE_ISH, None)
    assert issubclass(CacheMiss, BackendError)  # a layer treats it as "cannot score this"


def test_cache_backend_reports_cached_failures(cache, make_backend, fail_on):
    backend = CachingBackend(make_backend(fn=fail_on("CCO")), cache)
    (outcome,) = backend.compute_many([(ETHANOL, None)])
    assert isinstance(outcome, BackendError)
    with pytest.raises(BackendError, match="cached failure: .*nope"):
        CacheBackend(cache, "fake").compute(ETHANOL, None)


def test_cache_backend_needs_a_fingerprint_when_configs_differ(cache, make_backend):
    a, b = make_backend(config={"m": "small"}), make_backend(config={"m": "large"})
    CachingBackend(a, cache).compute(ETHANOL, None)
    CachingBackend(b, cache).compute(ETHANOL, None)
    with pytest.raises(ValueError, match="pass a fingerprint"):
        CacheBackend(cache, "fake")
    chosen = CacheBackend(cache, "fake", a.fingerprint)
    assert chosen.fingerprint == a.fingerprint and chosen.config == {"m": "small"}


def test_cache_backend_for_target_scope(cache, make_backend, protein):
    CachingBackend(make_backend(scope="target", layer="biology"), cache).compute(None, protein)
    offline = CacheBackend(cache, "fake")
    assert offline.compute(ETHANOL, protein) == offline.compute(
        None, protein
    )  # molecule is irrelevant
    with pytest.raises(BackendError, match="Target is required"):
        offline.compute(ETHANOL, None)
