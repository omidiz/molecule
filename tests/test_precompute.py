import pytest

from molcompat import Molecule, Target
from molcompat.backends import ContractViolation, FeatureCache, Record
from molcompat.backends.precompute import count_pending, pending_molecules, precompute

MOLS = [Molecule(s) for s in ["CCO", "CCCO", "CCCCO", "CCCCCO"]]


@pytest.fixture
def cache(tmp_path):
    return FeatureCache(tmp_path / "cache")


def reload(cache):
    return FeatureCache(cache.root)


def test_computes_everything_once_and_reports_it(cache, make_backend):
    backend = make_backend()
    report = precompute(backend, cache, MOLS)
    assert (report.n_requested, report.n_computed, report.n_cached, report.n_failed) == (4, 4, 0, 0)
    assert report.provider_id == backend.provider_id and report.scope == "molecule"
    assert len(reload(cache)) == 4  # flushed to disk
    assert report.to_dict()["n_computed"] == 4


def test_second_run_is_a_no_op(cache, make_backend):
    precompute(make_backend(), cache, MOLS)
    backend = make_backend()
    report = precompute(backend, reload(cache), MOLS)
    assert (report.n_requested, report.n_cached, report.n_computed) == (4, 4, 0)
    assert backend.batches == []  # nothing was sent to the backend at all


def test_extends_an_existing_cache_with_only_the_new_molecules(cache, make_backend):
    precompute(make_backend(), cache, MOLS[:2])
    backend = make_backend()
    report = precompute(backend, reload(cache), MOLS)
    assert (report.n_cached, report.n_computed) == (2, 2) and backend.batches == [2]


def test_duplicates_are_computed_once(cache, make_backend):
    backend = make_backend()
    salts = [
        Molecule("CCO"),
        Molecule("OCC"),
        Molecule("CCO.[Na+].[Cl-]"),
        Molecule("CC[O-].[Na+]"),
    ]
    report = precompute(backend, cache, salts)
    assert report.n_requested == 1 and report.n_computed == 1 and backend.batches == [1]


def test_batch_sizes(cache, make_backend):
    backend = make_backend()
    seen = []
    precompute(
        backend,
        cache,
        MOLS + [Molecule("CCCCCCO")],
        batch_size=2,
        progress=lambda d, t: seen.append((d, t)),
    )
    assert backend.batches == [2, 2, 1] and seen == [(2, 5), (4, 5), (5, 5)]
    with pytest.raises(ValueError, match="batch_size"):
        precompute(backend, cache, MOLS, batch_size=0)


def test_invalid_molecules_are_counted_not_computed(cache, make_backend):
    mols = [*MOLS[:2], Molecule("not_a_smiles"), Molecule("[Na+].[Cl-]")]
    report = precompute(make_backend(), cache, mols)
    assert report.n_invalid_molecules == 2 and report.n_requested == 2 and report.n_computed == 2
    assert report.failures == {
        "cannot use '...': invalid_smiles": 1,
        "cannot use '...': no_carbon": 1,
    }
    assert {e["smiles"] for e in report.examples} == {"not_a_smiles", "[Na+].[Cl-]"}


def test_backend_failures_are_cached_and_not_retried_by_default(cache, make_backend, fail_on):
    mols = [Molecule("CCO"), Molecule("CCCO"), Molecule("CCCCO")]
    backend = make_backend(fn=fail_on("CCCO"))
    report = precompute(backend, cache, mols)
    assert (report.n_computed, report.n_failed) == (2, 1)
    assert report.failures == {"cannot use '...': nope": 1}
    assert report.examples[0]["molecule"] == "CCCO" and "nope" in report.examples[0]["reason"]
    assert (
        report.n_requested
        == report.n_computed + report.n_failed + report.n_cached + report.n_known_failed
    )

    again = make_backend(fn=fail_on("CCCO"))
    second = precompute(again, reload(cache), mols)
    assert (second.n_cached, second.n_known_failed, second.n_failed) == (2, 1, 0)
    assert again.batches == []


def test_retry_failed_recomputes_and_the_success_wins(cache, make_backend, fail_on):
    mols = [Molecule("CCO"), Molecule("CCCO")]
    precompute(make_backend(fn=fail_on("CCCO")), cache, mols)
    healed = make_backend()  # the input problem has been fixed
    report = precompute(healed, reload(cache), mols, retry_failed=True)
    assert (report.n_computed, report.n_cached, report.n_known_failed) == (
        1,
        1,
        0,
    ) and healed.batches == [1]
    fresh = reload(cache)
    assert fresh.count(fresh.providers()[0]) == {"ok": 2, "failed": 0}


def test_preempted_run_keeps_finished_batches_and_resumes(cache, make_backend):
    calls = {"n": 0}

    def flaky(molecule, target):
        calls["n"] += 1
        if calls["n"] == 5:  # dies in the third batch (of size 2)
            raise MemoryError("session preempted")
        return {"fake_x": float(calls["n"]), "fake_y": 0.0}

    mols = MOLS + [Molecule("CCCCCCO"), Molecule("CCCCCCCO")]
    with pytest.raises(MemoryError):
        precompute(make_backend(fn=flaky), cache, mols, batch_size=2)

    survivors = reload(cache)
    info = survivors.providers()[0]
    assert survivors.count(info) == {"ok": 4, "failed": 0}  # the two finished batches are durable

    resume_backend = make_backend()
    report = precompute(resume_backend, survivors, mols, batch_size=2)
    assert (report.n_cached, report.n_computed) == (4, 2)
    assert resume_backend.batches == [2]  # only the unfinished work was redone
    assert len(reload(cache)) == 6


def test_contract_violation_aborts_but_earlier_batches_survive(cache, make_backend):
    def bad_on_third(molecule, target):
        if molecule.smiles == "CCCCO":
            return {"fake_x": 1.0}  # missing fake_y
        return {"fake_x": 1.0, "fake_y": 2.0}

    with pytest.raises(ContractViolation):
        precompute(make_backend(fn=bad_on_third), cache, MOLS, batch_size=2)
    assert len(reload(cache)) == 2  # batch 1 landed; the bad batch stored nothing


def test_each_batch_is_on_disk_before_the_next_one_starts(cache, make_backend):
    """A hard kill (Kaggle preemption) runs no ``finally``: only per-batch flushes survive it."""
    on_disk_after_each_batch = []

    def progress(done, total):
        on_disk_after_each_batch.append(len(reload(cache)))  # a fresh reader sees disk only

    precompute(make_backend(), cache, MOLS, batch_size=2, progress=progress)
    assert on_disk_after_each_batch == [2, 4]


def test_records_finished_inside_a_crashing_batch_are_kept(cache, make_backend):
    def bad_on_fourth(molecule, target):
        if molecule.smiles == "CCCCCO":  # second item of the second batch
            return {"fake_x": 1.0}  # missing fake_y
        return {"fake_x": 1.0, "fake_y": 2.0}

    with pytest.raises(ContractViolation):
        precompute(make_backend(fn=bad_on_fourth), cache, MOLS, batch_size=2)
    assert len(reload(cache)) == 3  # batch 1, plus the valid first item of the crashing batch


def test_target_scope_needs_targets_and_computes_once_per_target(cache, make_backend, protein):
    backend = make_backend("esm2", layer="biology", scope="target")
    with pytest.raises(ValueError, match="needs targets"):
        precompute(backend, cache, MOLS)
    other = Target("OTHER", sequence="MKT")
    report = precompute(backend, cache, MOLS, [protein, other, protein])  # molecules are irrelevant
    assert report.n_requested == 2 and backend.batches == [2]
    fresh = reload(cache)
    info = fresh.providers()[0]
    assert sorted(k for k, _ in fresh.items(info)) == sorted(("", t.key) for t in (protein, other))


def test_pair_scope_is_the_cartesian_product(cache, make_backend, protein):
    backend = make_backend("boltz2", layer="biology", scope="pair")
    other = Target("OTHER", sequence="MKT")
    with pytest.raises(ValueError, match="needs molecules"):
        precompute(backend, cache, [], [protein])
    with pytest.raises(ValueError, match="needs targets"):
        precompute(backend, cache, MOLS, [])
    report = precompute(backend, cache, MOLS[:3], [protein, other])
    assert report.n_requested == 6 and report.n_computed == 6
    again = precompute(
        make_backend("boltz2", layer="biology", scope="pair"),
        reload(cache),
        MOLS[:3],
        [protein, other, Target("T3", sequence="MKTA")],
    )
    assert (again.n_requested, again.n_cached, again.n_computed) == (9, 6, 3)


def test_molecule_scope_ignores_targets(cache, make_backend, protein):
    report = precompute(make_backend(), cache, MOLS, [protein])
    assert report.n_requested == 4


def test_example_list_is_capped(cache, make_backend):
    bad = [Molecule(f"bad{i}") for i in range(30)]
    report = precompute(make_backend(), cache, [*MOLS, *bad], max_examples=3)
    assert report.n_invalid_molecules == 30 and len(report.examples) == 3
    assert sum(report.failures.values()) == 30


def test_parquet_cache_works_end_to_end(tmp_path, make_backend):
    cache = FeatureCache(tmp_path / "pq", fmt="parquet")
    precompute(make_backend(), cache, MOLS)
    assert list((tmp_path / "pq").rglob("*.parquet")) and len(FeatureCache(tmp_path / "pq")) == 4


def test_results_equal_direct_computation(cache, make_backend):
    precompute(make_backend(), cache, MOLS)
    fresh = reload(cache)
    info = fresh.providers()[0]
    expected = make_backend()
    for molecule in MOLS:
        from molcompat.backends.keys import molecule_key

        assert fresh.get(info, molecule_key(molecule), "").features == expected.compute(
            molecule, None
        )


def test_a_backend_that_returns_the_wrong_number_of_outcomes_is_a_bug(cache, make_backend):
    backend = make_backend()
    backend.compute_many = lambda items: []  # type: ignore[method-assign]
    with pytest.raises(RuntimeError, match="returned 0 outcomes for 4 items"):
        precompute(backend, cache, MOLS)


# --- pending_molecules: the molecules a run would still work on ---------------------------------


def smiles_of(molecules):
    return [m.smiles for m in molecules]


def test_pending_molecules_follow_count_pending_and_keep_the_input_order(cache, make_backend):
    backend = make_backend()
    info = cache.register(backend)
    cache.put(info, "CCO", "", Record(features={"fake_x": 1.0, "fake_y": 2.0}))
    cache.put(info, "CCCO", "", Record(error="deterministic failure"))
    junk = Molecule("not a smiles (((")
    molecules = [*MOLS, Molecule("OCC"), junk]  # ethanol twice (same parent), one invalid
    assert smiles_of(pending_molecules(backend, cache, molecules)) == ["CCCCO", "CCCCCO"]
    assert len(pending_molecules(backend, cache, molecules)) == count_pending(
        backend, cache, molecules
    )
    retry = pending_molecules(backend, cache, molecules, retry_failed=True)
    assert smiles_of(retry) == ["CCCO", "CCCCO", "CCCCCO"]  # the known failure is tried again
    assert len(retry) == count_pending(backend, cache, molecules, retry_failed=True)


def test_a_pair_molecule_is_pending_while_any_of_its_targets_is_missing(cache, make_backend):
    backend = make_backend("boltz2", layer="biology", scope="pair")
    a, b = Target("A", sequence="MKT"), Target("B", sequence="MKTAYI")
    info = cache.register(backend)
    features = {name: 1.0 for name in backend.feature_names}
    cache.put(info, "CCO", a.key, Record(features=features))  # ethanol: A done, B missing
    for target in (a, b):
        cache.put(info, "CCCO", target.key, Record(features=features))  # propanol: both done
    assert smiles_of(pending_molecules(backend, cache, MOLS[:3], [a, b])) == ["CCO", "CCCCO"]
    assert smiles_of(pending_molecules(backend, cache, MOLS[:3], [a])) == ["CCCCO"]


def test_a_backend_that_does_not_work_per_molecule_has_no_pending_molecules(cache, make_backend):
    backend = make_backend("esm2", layer="biology", scope="target")
    assert pending_molecules(backend, cache, MOLS, [Target("A", sequence="MKT")]) == []
