"""Planning and warming for parallel precompute (the machinery behind the Kaggle scripts)."""

from dataclasses import dataclass
from pathlib import Path

import pytest

from molcompat import Molecule, parallel
from molcompat.backends import FeatureCache, Preparation, Record
from molcompat.backends.base import BackendUnavailable
from molcompat.backends.precompute import count_pending
from molcompat.parallel import (
    ATTACHED_ENV,
    cache_report,
    discover_attached_shards,
    plan_precompute,
    plan_with_warmup,
    warm_backends,
)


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


SMILES = ["CCO", "CCN", "CCC", "CCCl", "CCBr", "CCF"]


@pytest.fixture
def no_input_dir(tmp_path, monkeypatch):
    """Point the input directory at an empty folder, so the machine's own is never scanned."""
    empty = tmp_path / "input"
    empty.mkdir()
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(empty))
    monkeypatch.delenv(ATTACHED_ENV, raising=False)
    return empty


def make_shard(root: Path, *parts: str, empty=False) -> Path:
    shard = root.joinpath(*parts, "shards", "shard_000")
    shard.mkdir(parents=True)
    if not empty:
        (shard / "records.jsonl").write_text("{}\n")
    return shard


# --- attached caches ---------------------------------------------------------------------------


def test_a_cache_attached_as_a_kaggle_dataset_is_found_wherever_it_sits(no_input_dir):
    deep = make_shard(no_input_dir, "molcompat-step4-cache", "cache", "step4", "mace")
    flat = make_shard(no_input_dir, "other-dataset", "rdkit_strain")
    assert discover_attached_shards() == sorted([deep, flat])


def test_empty_shards_missing_dirs_and_non_shards_are_ignored(no_input_dir, tmp_path):
    make_shard(no_input_dir, "ds", "mace", empty=True)
    (no_input_dir / "ds" / "mace" / "shards" / "notashard").mkdir()
    (no_input_dir / "a-file.txt").write_text("x")
    assert discover_attached_shards() == []
    assert discover_attached_shards([tmp_path / "does-not-exist"]) == []


def test_extra_roots_and_the_environment_variable_are_searched_too(
    no_input_dir, tmp_path, monkeypatch
):
    mine = make_shard(tmp_path / "mine", "mace")
    theirs = make_shard(tmp_path / "theirs", "rdkit_strain")
    monkeypatch.setenv(ATTACHED_ENV, str(tmp_path / "theirs"))
    assert discover_attached_shards([tmp_path / "mine"]) == sorted([mine, theirs])
    assert discover_attached_shards([tmp_path / "mine", tmp_path / "mine"]) == sorted(
        [mine, theirs]
    )  # no duplicates


def test_workers_read_attached_shards_of_their_own_backend_only(tmp_path):
    mace = make_shard(tmp_path / "ds", "mace")
    rdkit = make_shard(tmp_path / "ds", "rdkit_strain")
    plan = plan_precompute(
        SMILES,
        ["rdkit_strain", "mace"],
        n_cpu=2,
        n_gpu=2,
        cache_root=tmp_path / "cache",
        listing=listing(),
        attached=[mace, rdkit],
    )
    for phase in plan.phases:
        for worker in phase:
            reads = [worker.cmd[i + 1] for i, c in enumerate(worker.cmd) if c == "--read-dir"]
            own = "mace" if worker.label.startswith("mace") else "rdkit_strain"
            borrowed = [r for r in reads if r.startswith(str(tmp_path / "ds"))]
            assert borrowed == [str(mace if own == "mace" else rdkit)]
    assert set(plan.attached) == {str(mace), str(rdkit)}
    assert {str(mace), str(rdkit)} <= set(plan.shard_dirs)  # the benchmark reads them as well


# --- serial planning for weights that cannot be pre-fetched -------------------------------------


def test_a_serial_gpu_backend_gets_one_worker_on_all_molecules(tmp_path):
    plan = plan_precompute(
        SMILES,
        ["mace"],
        n_cpu=4,
        n_gpu=2,
        cache_root=tmp_path / "cache",
        listing=listing(),
        serial={"mace"},
    )
    (workers,) = plan.phases
    assert len(workers) == 1 and plan.serial == ["mace"]
    assert workers[0].env["CUDA_VISIBLE_DEVICES"] == "0"
    molecules = Path(workers[0].cmd[workers[0].cmd.index("--molecules") + 1])
    assert molecules.read_text().split()[1:] == SMILES  # every molecule, on the one worker


def test_serial_does_not_slow_the_cpu_backends(tmp_path):
    plan = plan_precompute(
        SMILES,
        ["rdkit_strain", "mace"],
        n_cpu=3,
        n_gpu=2,
        cache_root=tmp_path / "cache",
        listing=listing(),
        serial={"rdkit_strain", "mace"},
    )
    cpu, gpu = plan.phases
    assert len(cpu) == 3 and len(gpu) == 1 and plan.serial == ["mace"]


# --- count_pending -----------------------------------------------------------------------------


def test_count_pending_matches_what_precompute_would_compute(make_backend, tmp_path):
    backend = make_backend()
    cache = FeatureCache(tmp_path / "c")
    molecules = [Molecule(s) for s in [*SMILES, "CCO", "not a smiles ((("]]
    assert count_pending(backend, cache, molecules) == len(SMILES)  # duplicates and junk skipped
    info = cache.register(backend)
    cache.put(info, "CCO", "", Record(features={"fake_x": 1.0, "fake_y": 2.0}))
    cache.put(info, "CCN", "", Record(error="deterministic failure"))
    assert count_pending(backend, cache, molecules) == len(SMILES) - 2
    assert count_pending(backend, cache, molecules, retry_failed=True) == len(SMILES) - 1


# --- warm_backends -----------------------------------------------------------------------------


def creator(make_backend, log, **outcomes):
    """Build ``make_backend`` fakes whose ``prepare`` is scripted per backend name."""

    def create(spec):
        name = spec.split(":")[0]
        backend = make_backend(name=name)
        outcome = outcomes.get(name, Preparation(True, "ok"))

        def prepare():
            log.append(name)
            if isinstance(outcome, Exception):
                raise outcome
            return outcome

        backend.prepare = prepare
        return backend

    return create


def test_weights_are_fetched_once_for_each_gpu_backend_with_work_left(make_backend):
    log: list[str] = []
    results = warm_backends(
        ["rdkit_strain", "mace:model=medium"],
        listing=listing(),
        n_gpu=2,
        smiles=SMILES,
        create=creator(make_backend, log, mace=Preparation(True, "downloaded")),
    )
    assert log == ["mace"]  # the CPU backend needs no weights
    assert set(results) == {"mace:model=medium"}
    result = results["mace:model=medium"]
    assert (result.status, result.detail, result.pending) == ("ready", "downloaded", len(SMILES))


def test_nothing_is_downloaded_when_everything_is_already_cached(tmp_path, make_backend):
    cache = FeatureCache(tmp_path / "shard")
    info = cache.register(make_backend(name="mace"))
    for smiles in SMILES:
        cache.put(info, smiles, "", Record(features={"mace_x": 1.0, "mace_y": 2.0}))
    cache.flush()
    log: list[str] = []
    results = warm_backends(
        ["mace"],
        listing=listing(),
        n_gpu=2,
        smiles=SMILES,
        read_roots=[tmp_path / "shard"],
        create=creator(make_backend, log),
    )
    assert results["mace"].status == "cached" and log == []


def test_a_dry_run_reports_what_it_would_fetch_and_fetches_nothing(make_backend):
    log: list[str] = []
    results = warm_backends(
        ["mace"],
        listing=listing(),
        n_gpu=2,
        smiles=SMILES,
        prepare=False,
        create=creator(make_backend, log),
    )
    assert log == [] and results["mace"].status == "pending" and results["mace"].pending == 6


def test_unavailable_backends_and_missing_gpus_are_left_for_the_plan_to_report(
    make_backend,
):
    log: list[str] = []
    blocked = listing(mace=Listing("physics", "molecule", Availability(False, "no mace")))
    assert (
        warm_backends(
            ["mace"], listing=blocked, n_gpu=2, smiles=SMILES, create=creator(make_backend, log)
        )
        == {}
    )
    assert (
        warm_backends(
            ["mace"], listing=listing(), n_gpu=0, smiles=SMILES, create=creator(make_backend, log)
        )
        == {}
    )
    assert log == []


def test_a_failed_download_is_reported_not_raised(make_backend):
    log: list[str] = []
    results = warm_backends(
        ["mace"],
        listing=listing(),
        n_gpu=2,
        smiles=SMILES,
        create=creator(make_backend, log, mace=BackendUnavailable("no weights; pass model_path=")),
    )
    assert results["mace"].status == "failed" and "model_path=" in results["mace"].detail


# --- plan_with_warmup --------------------------------------------------------------------------


def run(make_backend, tmp_path, specs=("rdkit_strain", "mace"), *, dry_run=False, **outcomes):
    log: list[str] = []
    import molcompat.backends.registry as registry

    original = registry.create_backend
    registry.create_backend = creator(make_backend, log, **outcomes)
    try:
        plan, warmed = plan_with_warmup(
            SMILES,
            list(specs),
            n_cpu=2,
            n_gpu=2,
            cache_root=tmp_path / "cache",
            listing=listing(),
            dry_run=dry_run,
        )
    finally:
        registry.create_backend = original
    return plan, warmed, log


def test_warm_weights_let_every_gpu_run_a_shard(make_backend, tmp_path, no_input_dir):
    plan, warmed, log = run(make_backend, tmp_path, mace=Preparation(True, "downloaded"))
    assert log == ["mace"] and warmed["mace"].status == "ready"
    assert [len(phase) for phase in plan.phases] == [2, 2] and plan.serial == []


def test_weights_that_cannot_be_fetched_run_one_worker_instead_of_racing(
    make_backend, tmp_path, no_input_dir
):
    plan, warmed, _ = run(
        make_backend, tmp_path, mace=Preparation(False, "downloaded by the first batch")
    )
    assert warmed["mace"].status == "unready" and plan.serial == ["mace"]
    assert [len(phase) for phase in plan.phases] == [2, 1]


def test_a_backend_whose_weights_are_unavailable_is_skipped_with_the_reason(
    make_backend, tmp_path, no_input_dir
):
    plan, warmed, _ = run(
        make_backend, tmp_path, mace=BackendUnavailable("offline and no model_path")
    )
    assert "weights unavailable: offline and no model_path" in plan.skipped["mace"]
    assert plan.physics == ["rdkit_strain"] and [len(p) for p in plan.phases] == [2]


def test_a_dry_run_plans_without_fetching_or_writing(make_backend, tmp_path, no_input_dir):
    plan, warmed, log = run(make_backend, tmp_path, dry_run=True, mace=Preparation(True, "x"))
    assert log == [] and warmed["mace"].status == "pending"
    assert not (tmp_path / "cache").exists()


# --- cache_report ------------------------------------------------------------------------------


def test_the_cache_report_counts_what_attached_shards_already_hold(make_backend, tmp_path):
    shard = tmp_path / "attached" / "mace" / "shards" / "shard_000"
    cache = FeatureCache(shard)
    info = cache.register(make_backend(name="mace"))
    for smiles in SMILES[:4]:
        cache.put(info, smiles, "", Record(features={"mace_x": 1.0, "mace_y": 2.0}))
    cache.flush()
    built = []

    def create(spec):
        built.append(spec)
        return make_backend(name=spec.split(":")[0])

    kwargs = dict(listing=listing(), n_gpu=2, smiles=[*SMILES, "CCO"], create=create)
    report = cache_report(["mace", "boltz2"], read_roots=[shard], **kwargs)
    assert report == {"mace": {"items": 6, "pending": 2}}  # boltz2 needs a targets file: left out
    assert cache_report(["mace"], **kwargs) == {"mace": {"items": 6, "pending": 6}}  # nothing read
    assert built == ["mace", "mace"]
    no_gpu = cache_report(["mace"], **{**kwargs, "n_gpu": 0})
    assert no_gpu == {}  # cannot run here: the plan reports that, not the cache report


# --- a spec can point at its own executable ----------------------------------------------------


def test_a_spec_command_makes_an_off_path_backend_usable(tmp_path, monkeypatch):
    """Boltz-2 lives in its own venv, so ``boltz`` is not on PATH; the spec's ``command=``
    decides, and a spec without it (or with a bad one) is still reported as unusable."""
    from molcompat.backends.biology import boltz2

    monkeypatch.setattr(boltz2.shutil, "which", lambda name: None)
    exe = tmp_path / "boltz_venv" / "bin" / "boltz"
    exe.parent.mkdir(parents=True)
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    off_path = listing(boltz2=Listing("biology", "pair", Availability(False, "not on PATH")))
    reason = parallel.unusable_reason
    assert "not usable here: not on PATH" in reason("boltz2", off_path, 1, "t.json")
    assert reason(f"boltz2:command={exe}", off_path, 1, "t.json") is None
    assert "needs a GPU" in reason(f"boltz2:command={exe}", off_path, 0, "t.json")
    bad = reason(f"boltz2:command={tmp_path}/nope/boltz", off_path, 1, "t.json")
    assert bad is not None and "cannot find an executable" in bad
    # backends without a configurable executable keep the listing's verdict
    mace_off = listing(mace=Listing("physics", "molecule", Availability(False, "no mace")))
    assert "no mace" in reason("mace:model=medium", mace_off, 1, None)


def test_a_plan_can_drop_the_workers_of_backends_with_nothing_left_to_compute(tmp_path):
    plan = plan_precompute(
        ["CCO", "CCN", "CCC", "CCCC"],
        ["rdkit_strain", "mace"],
        n_cpu=2,
        n_gpu=2,
        cache_root=tmp_path,
        listing=listing(),
        write=False,
    )
    labels = [w.label for phase in plan.phases for w in phase]
    assert labels == ["rdkit_strain/cpu0", "rdkit_strain/cpu1", "mace/gpu0", "mace/gpu1"]
    only_mace = plan.without_backends({"rdkit_strain"})
    assert [w.label for phase in only_mace.phases for w in phase] == ["mace/gpu0", "mace/gpu1"]
    assert only_mace.physics == plan.physics and only_mace.shard_dirs == plan.shard_dirs
    assert plan.without_backends({"rdkit_strain", "mace"}).phases == []  # no empty phases kept
    assert plan.without_backends(()).phases == plan.phases and len(plan.phases) == 2
    assert len([w for phase in plan.phases for w in phase]) == 4  # the original is untouched
