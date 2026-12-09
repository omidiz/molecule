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


# --- seeded planning: one molecule alone, then every GPU ----------------------------------------


def molecules_of(worker):
    path = Path(worker.cmd[worker.cmd.index("--molecules") + 1])
    return path.read_text().split()[1:]


def option(worker, flag):
    return [worker.cmd[i + 1] for i, c in enumerate(worker.cmd) if c == flag]


def seeded_plan(tmp_path, **kwargs):
    base = dict(
        n_cpu=4,
        n_gpu=2,
        cache_root=tmp_path / "cache",
        listing=listing(),
        targets_file="targets.json",
        seeded={"boltz2"},
    )
    return plan_precompute(SMILES, ["boltz2"], **{**base, **kwargs})


def test_a_seeded_backend_runs_its_first_molecule_alone_then_shards_the_rest_over_all_gpus(
    tmp_path,
):
    plan = seeded_plan(tmp_path)
    seed_phase, gpu_phase = plan.phases
    (seed,) = seed_phase
    assert plan.seeded == ["boltz2"] and plan.serial == []
    assert seed.label == "boltz2/seed" and seed.env["CUDA_VISIBLE_DEVICES"] == "0"
    assert molecules_of(seed) == SMILES[:1]
    assert [w.label for w in gpu_phase] == ["boltz2/gpu0", "boltz2/gpu1"]
    assert [w.env["CUDA_VISIBLE_DEVICES"] for w in gpu_phase] == ["0", "1"]
    shards = [molecules_of(w) for w in gpu_phase]
    assert shards == [["CCN", "CCCl", "CCF"], ["CCC", "CCBr"]]  # even, round robin
    assert sorted([*SMILES[:1], *shards[0], *shards[1]]) == sorted(SMILES)  # nothing lost or twice


def test_the_seed_and_gpu_workers_write_separate_files_but_share_gpu0s_shard_dir(tmp_path):
    plan = seeded_plan(tmp_path)
    (seed,), (gpu0, gpu1) = plan.phases
    own = [option(w, "--cache-dir")[0] for w in (seed, gpu0, gpu1)]
    assert own[0] == own[1] and own[0].endswith("shard_000") and own[2].endswith("shard_001")
    assert len({w.log for w in (seed, gpu0, gpu1)}) == 3  # no log is overwritten by the next phase
    assert len({option(w, "--report")[0] for w in (seed, gpu0, gpu1)}) == 3
    for worker in (seed, gpu0, gpu1):
        assert option(worker, "--targets") == ["targets.json"] and option(worker, "--batch-size")
        assert option(worker, "--cache-dir")[0] not in option(worker, "--read-dir")


def test_workers_read_the_shards_that_exist_so_a_rerun_skips_what_is_done(tmp_path):
    shards = tmp_path / "cache" / "boltz2" / "shards"
    done, other = shards / "shard_000", shards / "shard_001"
    done.mkdir(parents=True)
    other.mkdir()
    plan = seeded_plan(tmp_path)
    (seed,), (gpu0, gpu1) = plan.phases
    assert option(seed, "--read-dir") == [str(other)]  # its own shard_000 is the cache dir
    assert option(gpu1, "--read-dir") == [str(done)]


def test_pending_molecules_replace_the_list_so_the_seed_is_real_work(tmp_path):
    plan = seeded_plan(tmp_path, pending={"boltz2": ["CCC", "CCF", "CCN"]})
    (seed,), (gpu0, gpu1) = plan.phases
    assert molecules_of(seed) == ["CCC"]  # not SMILES[0]: that one may be cached already
    assert [molecules_of(w) for w in (gpu0, gpu1)] == [["CCF"], ["CCN"]]


@pytest.mark.parametrize(
    ("kwargs", "why"),
    [
        ({"n_gpu": 1}, "one GPU is one worker anyway"),
        ({"pending": {"boltz2": ["CCO"]}}, "one molecule left: the seed is the whole job"),
        ({"pending": {"boltz2": []}}, "nothing left"),
        ({"seeded": set()}, "not asked for"),
    ],
)
def test_no_seed_phase_when_it_would_gain_nothing(tmp_path, kwargs, why):
    plan = seeded_plan(tmp_path, **kwargs)
    assert plan.seeded == [], why
    assert all(not w.label.endswith("/seed") for phase in plan.phases for w in phase)


def test_cpu_and_target_scope_backends_are_never_seeded(tmp_path):
    plan = plan_precompute(
        SMILES,
        ["rdkit_strain", "esm2", "boltz2"],
        n_cpu=2,
        n_gpu=2,
        cache_root=tmp_path / "cache",
        listing=listing(),
        targets_file="targets.json",
        seeded={"rdkit_strain", "esm2", "boltz2"},
    )
    assert plan.seeded == ["boltz2"]
    cpu, seed, gpu = plan.phases
    assert [w.label for w in cpu] == ["rdkit_strain/cpu0", "rdkit_strain/cpu1"]
    assert [w.label for w in seed] == ["boltz2/seed"]
    assert sorted(w.label for w in gpu) == ["boltz2/gpu0", "boltz2/gpu1", "esm2/gpu0"]


def test_a_dry_run_seed_plan_writes_nothing_and_idle_backends_lose_the_seed_too(tmp_path):
    plan = seeded_plan(tmp_path, write=False)
    assert not (tmp_path / "cache").exists()
    assert [[w.label for w in phase] for phase in plan.without_backends({"boltz2"}).phases] == []
    assert plan.shard_dirs == sorted({option(w, "--cache-dir")[0] for p in plan.phases for w in p})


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


def creator(make_backend, log, seeds=(), **outcomes):
    """Build ``make_backend`` fakes whose ``prepare`` is scripted per backend name (and whose
    ``needs_seed`` is True for the names in ``seeds``)."""

    def create(spec):
        name = spec.split(":")[0]
        backend = make_backend(name=name)
        backend.needs_seed = lambda: name in seeds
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


def run(
    make_backend, tmp_path, specs=("rdkit_strain", "mace"), *, dry_run=False, seeds=(), **outcomes
):
    log: list[str] = []
    import molcompat.backends.registry as registry

    original = registry.create_backend
    registry.create_backend = creator(make_backend, log, seeds=seeds, **outcomes)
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


def labels(plan):
    return [[w.label for w in phase] for phase in plan.phases]


def test_weights_that_cannot_be_fetched_run_a_seed_first_then_every_gpu_a_shard(
    make_backend, tmp_path, no_input_dir
):
    """Was: one worker for good ("instead of racing"), which left the second GPU idle for the
    whole Boltz-2 run. The race on the weights only exists while they are being downloaded, and a
    one-molecule seed run does that alone first, so afterwards both GPUs can work."""
    plan, warmed, _ = run(
        make_backend, tmp_path, mace=Preparation(False, "downloaded by the first batch")
    )
    assert warmed["mace"].status == "unready" and warmed["mace"].seed
    assert plan.serial == [] and plan.seeded == ["mace"]
    assert labels(plan) == [
        ["rdkit_strain/cpu0", "rdkit_strain/cpu1"],
        ["mace/seed"],  # alone, before any GPU worker starts
        ["mace/gpu0", "mace/gpu1"],
    ]


def test_a_backend_that_fetches_shared_state_in_its_first_item_is_seeded_even_with_weights(
    make_backend, tmp_path, no_input_dir
):
    """Boltz-2 with ``use_msa_server``: the weights may be supplied, yet the first item still
    fetches the target's MSA, which two parallel workers would each fetch."""
    plan, warmed, log = run(
        make_backend, tmp_path, ("mace",), seeds=("mace",), mace=Preparation(True, "weights in x")
    )
    assert warmed["mace"].status == "ready" and warmed["mace"].seed
    assert plan.seeded == ["mace"] and labels(plan) == [
        ["mace/seed"],
        ["mace/gpu0", "mace/gpu1"],
    ]


def test_a_dry_run_shows_the_seed_without_preparing_anything(make_backend, tmp_path, no_input_dir):
    """``prepare`` may download, so a dry run never calls it; ``needs_seed`` is side-effect free,
    so the dry-run plan is the plan the real run will execute."""
    plan, warmed, log = run(
        make_backend, tmp_path, ("mace",), dry_run=True, seeds=("mace",), mace=Preparation(True, "")
    )
    assert log == [] and warmed["mace"].status == "pending" and warmed["mace"].seed
    assert labels(plan) == [["mace/seed"], ["mace/gpu0", "mace/gpu1"]]
    assert not (tmp_path / "cache").exists()


def test_the_seed_is_the_first_molecule_the_caches_lack(make_backend, tmp_path, no_input_dir):
    """A cached first molecule would make the seed a no-op that downloads nothing and collects no
    MSA, and the workers would race after all: the seed is the first PENDING molecule, and the
    shards split what is left."""
    shard = tmp_path / "cache" / "mace" / "shards" / "shard_007"
    cache = FeatureCache(shard)
    info = cache.register(make_backend(name="mace"))
    for smiles in SMILES[:2]:
        cache.put(info, smiles, "", Record(features={"mace_x": 1.0, "mace_y": 2.0}))
    cache.flush()
    plan, _, _ = run(make_backend, tmp_path, ("mace",), seeds=("mace",))
    (seed,), (gpu0, gpu1) = plan.phases
    assert molecules_of(seed) == [SMILES[2]]
    assert [molecules_of(w) for w in (gpu0, gpu1)] == [[SMILES[3], SMILES[5]], [SMILES[4]]]


def test_a_backend_with_everything_cached_is_neither_warmed_nor_seeded(
    make_backend, tmp_path, no_input_dir
):
    shard = tmp_path / "cache" / "mace" / "shards" / "shard_000"
    cache = FeatureCache(shard)
    info = cache.register(make_backend(name="mace"))
    for smiles in SMILES:
        cache.put(info, smiles, "", Record(features={"mace_x": 1.0, "mace_y": 2.0}))
    cache.flush()
    plan, warmed, log = run(make_backend, tmp_path, ("mace",), seeds=("mace",))
    assert warmed["mace"].status == "cached" and not warmed["mace"].seed and log == []
    assert plan.seeded == []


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
