"""The Step 6 Kaggle entry point (`scripts/run_step6_boltz2_kaggle.py`) on the tiny fixtures.

Boltz-2 itself is never run here: a FAKE ``boltz`` executable (a small Python script that writes
the two JSON files per pair that the real CLI writes) stands in for the isolated virtualenv's
``boltz``, so the subprocess path, the isolation arguments, the compact feature cache and the
3-objective replay are exercised end to end. The numbers it returns are a hash of the SMILES:
fixture plumbing, never results. The real Boltz-2 / GPU path runs on Kaggle."""

import importlib.util
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest

from molcompat.backends.base import Availability

pytest.importorskip("rdkit")
pytest.importorskip("scipy")

ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


run6 = load_script("run_step6_boltz2_kaggle")

FAKE_BOLTZ = '''#!{python}
"""A stand-in for `boltz predict` (tests only): values are a hash of the ligand SMILES."""
import hashlib, json, os, re, sys
from pathlib import Path

args = sys.argv[1:]
assert args[0] == "predict", args
inputs, out = Path(args[1]), Path(args[args.index("--out_dir") + 1])
log = os.environ.get("FAKE_BOLTZ_LOG")
for yaml in sorted(inputs.glob("*.yaml")):
    smiles = json.loads(re.search(r"smiles: (\\".*\\")", yaml.read_text()).group(1))
    h = int(hashlib.sha1(smiles.encode()).hexdigest()[:8], 16) / 0xFFFFFFFF
    folder = out / "boltz_results_inputs" / "predictions" / yaml.stem
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"affinity_{{yaml.stem}}.json").write_text(
        json.dumps({{"affinity_pred_value": 4 * h - 2, "affinity_probability_binary": h}})
    )
    (folder / f"confidence_{{yaml.stem}}_model_0.json").write_text(
        json.dumps({{"confidence_score": 0.5 + h / 2, "iptm": h, "ligand_iptm": h,
                     "complex_iplddt": 0.9 - h / 3}})
    )
    if log:
        with open(log, "a") as handle:
            handle.write(smiles + "\\n")
'''

POOL = 60  # molecules in the smoke pool (the DRD2 fixture has more; the script samples)
SUBSET = 14  # smoke subset: --n-molecules is capped at 24, and the fixture pool is small


@pytest.fixture(scope="module")
def fake_boltz(tmp_path_factory):
    path = tmp_path_factory.mktemp("boltz_bin") / "boltz"
    path.write_text(FAKE_BOLTZ.format(python=sys.executable))
    path.chmod(0o755)
    return path


@pytest.fixture(scope="module")
def formula_file(tmp_path_factory):
    """A hand-made formula over the three layers: what a Step 5 ``formula.json`` looks like."""
    from molcompat.formula.desirability import Sigmoid
    from molcompat.formula.model import formula_from_terms

    formula = formula_from_terms(
        {
            "chemistry": [("qed", Sigmoid(0.5, 6.0)), ("mw", Sigmoid(450.0, -0.01))],
            "physics": [("rdkit_strain_median_kcal", Sigmoid(8.0, -0.3))],
            "biology": [("boltz2_affinity_pred_value", Sigmoid(0.0, -2.0))],
        }
    )
    path = tmp_path_factory.mktemp("formula") / "formula.json"
    formula.save(path)
    return path


def base_argv(fixtures_dir, out, cache, formula, boltz, *extra):
    return [
        "--targets",
        "drd2",
        "--activities-path",
        f"drd2={fixtures_dir / 'neuro_drd2_activities_tiny.json'}",
        "--uniprot-path",
        f"drd2={fixtures_dir / 'uniprot_P14416_tiny.json'}",
        "--formula",
        str(formula),
        "--boltz-cmd",
        str(boltz),
        "--boltz-accelerator",
        "cpu",
        "--gpus",
        "1",  # Boltz-2 is a GPU backend for the planner: with none it is skipped
        "--jobs",
        "2",
        "--no-mace",
        "--no-warm",
        "--no-metabolites",
        "--no-repo-cache",
        "--out",
        str(out),
        "--cache-root",
        str(cache),
        *extra,
    ]


def smoke_argv(fixtures_dir, out, cache, formula, boltz, *extra):
    return base_argv(
        fixtures_dir,
        out,
        cache,
        formula,
        boltz,
        "--smoke",
        "--n-molecules",
        str(SUBSET),
        "--methods",
        "qed,formula",
        "--n-boot",
        "5",
        "--folds",
        "3",
        "--min-coverage",
        "0.5",
        "--seeds",
        "0",
        "--acquisitions",
        "pareto",
        "random",
        "--baseline-seeds",
        "3",
        *extra,
    )


# --- argument handling -------------------------------------------------------------------------


def test_defaults_are_a_bounded_subset_of_both_receptors():
    args = run6.build_parser().parse_args([])
    assert args.targets == ["drd2", "5ht2a"] and 100 <= args.n_molecules <= 150
    assert args.control_fraction == 0.25 and args.formula == "auto"
    assert args.boltz_cmd is None and args.boltz_venv is None and args.auto_venv is False
    assert args.out.endswith("results/step6_boltz2") and args.diffusion_samples == 1


@pytest.mark.parametrize(
    ("argv", "message"),
    [
        (["--n-molecules", "3"], "at least 4"),
        (["--control-fraction", "1.0"], "control-fraction"),
        (["--control-fraction", "-0.1"], "control-fraction"),
        (["--diffusion-samples", "0"], "diffusion-samples"),
        (["--methods", "qed,logreg"], "formula"),
    ],
)
def test_bad_arguments_stop_before_anything_runs(argv, message, tmp_path):
    with pytest.raises(SystemExit, match=message):
        run6.main(["--no-repo-cache", "--out", str(tmp_path / "o"), *argv])
    assert not (tmp_path / "o").exists()


def test_the_boltz_spec_carries_the_isolated_command_and_refuses_commas():
    parse = run6.build_parser().parse_args
    spec = run6.boltz_spec("/tmp/boltz_venv/bin/boltz", parse(["--boltz-cache", "/kaggle/w"]))
    assert spec == (
        "boltz2:command=/tmp/boltz_venv/bin/boltz,accelerator=gpu,diffusion_samples=1,"
        "seed=0,weights_cache=/kaggle/w"
    )
    with pytest.raises(SystemExit, match="comma"):
        run6.boltz_spec("/a,b/boltz", parse([]))


def test_boltz_msa_and_kernel_options_reach_the_backend_spec():
    from molcompat.backends.registry import parse_spec

    parse = run6.build_parser().parse_args
    spec = run6.boltz_spec(
        "/v/boltz",
        parse(
            [
                "--boltz-msa-server",
                "--boltz-msa-dir",
                "/kaggle/working/msa",
                "--boltz-kernels",
                "off",
            ]
        ),
    )
    name, options = parse_spec(spec)
    assert name == "boltz2"
    assert options["use_msa_server"] is True and options["msa_dir"] == "/kaggle/working/msa"
    assert options["no_kernels"] is True  # --boltz-kernels off = always --no_kernels
    on = parse_spec(run6.boltz_spec("/v/boltz", parse(["--boltz-kernels", "on"])))[1]
    assert on["no_kernels"] is False  # never pass it
    auto = parse_spec(run6.boltz_spec("/v/boltz", parse([])))[1]
    assert "no_kernels" not in auto and "use_msa_server" not in auto and "msa_dir" not in auto


def test_the_default_is_single_sequence_mode_and_nothing_leaves():
    parse = run6.build_parser().parse_args
    assert run6.boltz_msa_mode(parse([])) == "empty"
    assert run6.boltz_msa_mode(parse(["--boltz-msa-dir", "/m"])) == "files"
    assert run6.boltz_msa_mode(parse(["--boltz-msa-dir", "/m", "--boltz-msa-server"])) == "server"


def test_boltz_resolution_prefers_the_explicit_command_and_a_dry_run_never_builds_a_venv(
    tmp_path,
):
    parse = run6.build_parser().parse_args
    assert run6.resolve_boltz(parse(["--dry-run", "--boltz-cmd", "/x/boltz"])) == ("/x/boltz", None)
    command, problem = run6.resolve_boltz(parse(["--dry-run", "--boltz-venv", str(tmp_path / "v")]))
    assert problem is None and command.startswith(str(tmp_path / "v"))
    assert not (tmp_path / "v").exists()  # named, not created


def test_a_missing_formula_is_a_clear_error_that_names_step_5(tmp_path):
    args = run6.build_parser().parse_args(["--formula", str(tmp_path / "nope.json")])
    with pytest.raises(SystemExit, match="run Step 5 first"):
        run6.locate_formula(args, "neuro-drd2")
    auto = run6.build_parser().parse_args([])
    assert run6.formula_path(auto, "neuro-5ht2a") == (
        run6.STEP5_RESULTS / "neuro-5ht2a" / "formula.json"
    )


# --- helpers on small tables -------------------------------------------------------------------


def boltz_table(n=40, seed=0):
    from molcompat.benchmark.table import FeatureTable

    rng = np.random.default_rng(seed)
    y = (np.arange(n) % 2).astype(float)
    names = ("chemistry.qed", "biology.boltz2_affinity_pred_value", "biology.boltz2_iptm")
    X = np.column_stack(
        [
            rng.random(n),
            np.where(y == 1, -1.0, 1.0) + rng.normal(0, 0.1, n),  # lower affinity for label 1
            rng.random(n),
        ]
    )
    X[3, 1] = np.nan
    return FeatureTable(
        names,
        X,
        y,
        tuple(f"s{i}" for i in range(n)),
        np.zeros(n),
        tuple(f"C{'C' * (i % 5)}O{i}" for i in range(n)),
    )


def test_boltz_signal_reports_the_direction_on_all_rows_and_on_the_controls_alone():
    table = boltz_table()
    roles = np.array(["top"] * 20 + ["control"] * 20, dtype=object)
    rows = {r["feature"]: r for r in run6.boltz_signal(table, roles)}
    assert set(rows) == {"biology.boltz2_affinity_pred_value", "biology.boltz2_iptm"}
    affinity = rows["biology.boltz2_affinity_pred_value"]
    assert affinity["roc_auc_all"] < 0.05  # lower affinity value = compatible: far below 0.5
    assert affinity["n_all"] == 39 and affinity["n_controls"] == 20  # NaN row 3 is a top row
    assert affinity["roc_auc_controls"] < 0.1
    assert 0.2 < rows["biology.boltz2_iptm"]["roc_auc_all"] < 0.8  # noise


def test_boltz_signal_is_none_when_a_group_has_one_class_only():
    table = boltz_table()
    roles = np.array(["top"] * 20 + ["control"] * 20, dtype=object)
    table.y[20:] = 1.0  # the controls are all compatible: no AUC there
    (affinity, _) = run6.boltz_signal(table, roles)
    assert affinity["roc_auc_controls"] is None and affinity["roc_auc_all"] is not None


def test_the_boltz_feature_csv_is_compact_and_leaves_missing_values_empty(tmp_path):
    table = boltz_table(n=10)
    roles = np.array(["top"] * 5 + ["control"] * 5, dtype=object)
    path = run6.write_boltz_features(tmp_path / "f.csv", table, roles)
    lines = path.read_text().splitlines()
    assert lines[0] == "smiles,role,label,biology.boltz2_affinity_pred_value,biology.boltz2_iptm"
    assert len(lines) == 11 and lines[4].split(",")[3] == ""  # row 3 was NaN
    no_boltz = boltz_table(n=10)
    no_boltz = type(no_boltz)(
        no_boltz.names[:1], no_boltz.X[:, :1], no_boltz.y, no_boltz.groups, no_boltz.n_vetoes
    )
    assert run6.write_boltz_features(tmp_path / "g.csv", no_boltz, roles) is None
    assert not (tmp_path / "g.csv").exists()


def cheap_tables(n=12):
    from molcompat.benchmark.table import FeatureTable
    from molcompat.formula.desirability import Sigmoid
    from molcompat.formula.model import formula_from_terms

    formula = formula_from_terms(
        {
            "chemistry": [("qed", Sigmoid(0.5, 6.0))],
            "physics": [("rdkit_strain_median_kcal", Sigmoid(8.0, -0.3))],
        }
    )
    rng = np.random.default_rng(0)
    kwargs = dict(
        groups=tuple(f"s{i}" for i in range(n)),
        n_vetoes=np.zeros(n),
        smiles=tuple(f"C{i}" for i in range(n)),
    )
    names = ("chemistry.qed", "physics.rdkit_strain_median_kcal")
    y = (np.arange(n) % 2).astype(float)
    qed, strain = rng.random(n), rng.gamma(3, 3, n)

    def table(share):
        """Physics present for the first ``share`` of the rows only."""
        col = strain.copy()
        col[int(round(share * n)) :] = np.nan
        return FeatureTable(names, np.column_stack([qed, col]), y, **kwargs)

    return formula, table


def test_the_cheap_matrix_ranks_by_physics_only_when_the_caches_cover_the_pool():
    formula, table = cheap_tables()
    n = 12
    names, matrix = run6.cheap_matrix(formula, table(1.0))
    assert names == ["chemistry", "physics"] and matrix.shape == (n, 2)
    names, matrix = run6.cheap_matrix(formula, table(11 / 12))  # 92% >= the 90% default
    assert names == ["chemistry", "physics"] and np.isnan(matrix[-1, 1])
    # physics is only ever READ for the pool: a layer cached for a part of it (here 5 rows of
    # 12) would make the ranking depend on what happened to be cached, so it is left out. The
    # earlier expectation (physics whenever ANY row has it) is why a handful of cached rows
    # could silently restrict the selectable pool to those rows.
    names, matrix = run6.cheap_matrix(formula, table(5 / 12))
    assert names == ["chemistry"] and matrix.shape == (n, 1) and np.isfinite(matrix).all()
    assert run6.physics_coverage(formula, table(5 / 12)) == pytest.approx(5 / 12)
    names, _ = run6.cheap_matrix(formula, table(0.0))
    assert names == ["chemistry"]
    names, _ = run6.cheap_matrix(formula, table(5 / 12), min_physics_coverage=0.4)
    assert names == ["chemistry", "physics"]  # the threshold is the caller's
    from molcompat.formula.desirability import Sigmoid
    from molcompat.formula.model import formula_from_terms

    chem_only = formula_from_terms({"physics": [("rdkit_strain_median_kcal", Sigmoid(8.0, -0.3))]})
    with pytest.raises(SystemExit, match="no chemistry layer"):
        run6.cheap_matrix(chem_only, table(1.0))
    assert (
        run6.physics_coverage(
            formula_from_terms({"chemistry": [("qed", Sigmoid(0.5, 6.0))]}), table(1.0)
        )
        is None
    )


def test_the_selection_file_lists_the_subset_with_roles_and_cheap_ranks(tmp_path):
    from molcompat.planner import select_subset

    table = boltz_table(n=30)
    cheap = np.random.default_rng(2).random((30, 2))
    selection = select_subset(cheap, 10, control_fraction=0.3, rng=np.random.default_rng(0))
    path = run6.write_selection(
        tmp_path / "s.csv", table, selection, ["chemistry", "physics"], cheap
    )
    lines = path.read_text().splitlines()
    assert lines[0] == "smiles,role,cheap_rank,chemistry,physics,label"
    rows = [line.split(",") for line in lines[1:]]
    assert len(rows) == 10 and sum(r[1] == "top" for r in rows) == 7
    assert sorted(int(r[2]) for r in rows if r[1] == "top") == list(range(7))
    assert all(r[2] == "" for r in rows if r[1] == "control")


# --- dry run -----------------------------------------------------------------------------------


def test_dry_run_prints_the_plan_and_runs_nothing(
    tmp_path, capsys, fixtures_dir, fake_boltz, formula_file
):
    out, cache = tmp_path / "out", tmp_path / "cache"
    argv = base_argv(fixtures_dir, out, cache, formula_file, fake_boltz, "--dry-run")
    assert run6.main(argv) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["tasks"] == ["neuro-drd2"] and plan["gpus"] == 1 and plan["cpu_workers"] == 2
    assert plan["n_molecules_per_target"] == 120 and plan["control_fraction"] == 0.25
    assert plan["formula"]["neuro-drd2"] == {"path": str(formula_file), "exists": True}
    boltz = plan["boltz"]
    assert boltz["command"] == str(fake_boltz) and boltz["problem"] is None
    assert boltz["unusable"] is None and boltz["isolated_venv"] is False
    assert boltz["spec"].startswith(f"boltz2:command={fake_boltz},accelerator=cpu")
    # the pool is ranked without computing anything for it; Physics is planned for the subset
    # only (an earlier version scheduled the whole pool here, which cost hours on a real pool)
    assert plan["ranking"]["computes_for_the_pool"] == "nothing"
    ranking = plan["ranking"]["tasks"]["neuro-drd2"]
    assert ranking["objectives"] == ["chemistry"]  # nothing cached: ranked by Chemistry alone
    assert plan["expensive_plan"]["physics"]["physics"] == ["rdkit_strain"]
    # 120 exceeds the pool, so the subset is every selectable molecule (vetoed ones are screened)
    assert plan["expensive_plan"]["molecules"] == ranking["selection"]["n_selectable"]
    assert plan["expensive_plan"]["molecules"] <= plan["pool"]["neuro-drd2"]
    assert not out.exists() and not cache.exists()  # a dry run writes nothing


def test_dry_run_reports_a_missing_formula_and_a_missing_boltz_without_failing(
    tmp_path, capsys, fixtures_dir
):
    argv = base_argv(
        fixtures_dir, tmp_path / "o", tmp_path / "c", tmp_path / "none.json", tmp_path / "no-boltz"
    )
    assert run6.main([*argv, "--dry-run"]) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["formula"]["neuro-drd2"]["exists"] is False
    assert "cannot find an executable" in plan["boltz"]["unusable"]


@dataclass
class Listing:
    name: str
    layer: str
    scope: str
    availability: Availability


@pytest.fixture
def fake_mace(monkeypatch):
    """MACE that "can run" here: listed as available, and building it needs no mace-torch. Only
    the planning and the cache are exercised; no energy is ever computed."""
    from molcompat.backends import registry
    from molcompat.backends.physics import mace as mace_module

    listing = [item for item in registry.list_backends() if item.name != "mace"]
    listing.append(Listing("mace", "physics", "molecule", Availability(True, "fake")))
    monkeypatch.setattr(registry, "list_backends", lambda: listing)
    monkeypatch.setattr(mace_module, "_require_mace", lambda: None)


def with_mace(argv):
    """``base_argv`` without the switches that keep MACE and the weight check out."""
    return [a for a in argv if a not in ("--no-mace", "--no-warm")]


def drd2_pool(fixtures_dir, **kwargs):
    from molcompat.benchmark.pipeline import TaskOptions

    return TaskOptions(
        task="neuro-drd2",
        path=fixtures_dir / "neuro_drd2_activities_tiny.json",
        target_path=fixtures_dir / "uniprot_P14416_tiny.json",
        **kwargs,
    ).load()


def cached_like_step_5(root, smiles):
    """A cache attached as a Dataset / notebook output: MACE and rdkit_strain rows for ``smiles``
    (what Step 5 computed for its pool). Values are made up."""
    from molcompat.backends import FeatureCache, registry
    from molcompat.backends.cache import Record
    from molcompat.backends.keys import molecule_key
    from molcompat.molecule import Molecule

    for spec in ("rdkit_strain", "mace:model=medium"):
        backend = registry.create_backend(spec)
        with FeatureCache(root / backend.name / "shards" / "shard_step5") as cache:
            info = cache.register(backend)
            for i, s in enumerate(smiles):
                features = {f: 1.0 + (i % 7) for f in info.feature_names}
                cache.put(info, molecule_key(Molecule(s)), "", Record(features=features))
    return root


def test_max_molecules_is_the_same_seeded_sample_as_step_5(
    tmp_path, capsys, fixtures_dir, fake_boltz, formula_file
):
    base = base_argv(fixtures_dir, tmp_path / "o", tmp_path / "c", formula_file, fake_boltz)
    assert run6.main([*base, "--dry-run", "--max-molecules", "40", "--n-molecules", "10"]) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["max_molecules"] == 40 and plan["pool"] == {"neuro-drd2": 40}
    step5_pool = drd2_pool(
        fixtures_dir, sample=40, sample_seed=0
    )  # what `run_step5 --max-molecules`
    assert len(step5_pool.molecules) == 40
    sel = plan["ranking"]["tasks"]["neuro-drd2"]["selection"]
    assert sel["n_pool"] == 40 and sel["n_top"] + sel["n_controls"] == 10
    assert plan["expensive_plan"]["molecules"] == 10


def test_max_molecules_may_not_be_smaller_than_the_subset(tmp_path):
    with pytest.raises(SystemExit, match="must be at least --n-molecules"):
        run6.main(
            ["--no-repo-cache", "--out", str(tmp_path / "o"), "--max-molecules", "50"]
        )  # the default subset is 120
    with pytest.raises(SystemExit, match="cheap-physics-coverage"):
        run6.main(["--no-repo-cache", "--cheap-physics-coverage", "1.5"])


def test_mace_is_planned_for_the_subset_never_for_the_whole_pool(
    tmp_path, capsys, fixtures_dir, fake_boltz, formula_file, fake_mace
):
    """Regression: a dry run used to plan `mace:model=medium` for every molecule of the pool
    (11,210 pending on the real pools) before the subset was even chosen."""
    argv = with_mace(
        base_argv(fixtures_dir, tmp_path / "o", tmp_path / "c", formula_file, fake_boltz)
    )
    assert run6.main([*argv, "--dry-run", "--n-molecules", "10"]) == 0
    plan = json.loads(capsys.readouterr().out)
    pool = plan["pool"]["neuro-drd2"]
    assert pool > 10
    expensive = plan["expensive_plan"]
    assert expensive["physics"]["physics"] == ["rdkit_strain", "mace:model=medium"]
    assert expensive["molecules"] == 10
    assert expensive["pending"] == {
        "rdkit_strain": {"items": 10, "pending": 10},
        "mace:model=medium": {"items": 10, "pending": 10},
    }
    assert expensive["warm"]["mace:model=medium"]["pending"] == 10  # not `pool`
    # the work is still planned (nothing was cached): both backends have workers, on the subset
    workers = [w for phase in expensive["physics"]["phases"] for w in phase]
    assert {w["label"].split("/")[0] for w in workers} == {"rdkit_strain", "mace"}
    assert all("--molecules" in w["cmd"] for w in workers)
    assert plan["ranking"]["computes_for_the_pool"] == "nothing"


def test_a_pool_whose_physics_step_5_cached_has_nothing_pending(
    tmp_path, capsys, fixtures_dir, fake_boltz, formula_file, fake_mace
):
    """`--max-molecules` = Step 5's pool: its MACE / rdkit_strain rows cover every molecule, the
    subset reuses them (0 pending) and the cached Physics even joins the cheap ranking."""
    pool = drd2_pool(fixtures_dir, sample=40, sample_seed=0)
    attached = cached_like_step_5(tmp_path / "step5-output", [m.smiles for m in pool.molecules])
    argv = with_mace(
        base_argv(fixtures_dir, tmp_path / "o", tmp_path / "c", formula_file, fake_boltz)
    )
    code = run6.main(
        [*argv, "--dry-run", "--max-molecules", "40", "--n-molecules", "10"]
        + ["--attached-cache", str(attached)]
    )
    assert code == 0
    plan = json.loads(capsys.readouterr().out)
    expensive = plan["expensive_plan"]
    assert expensive["pending"] == {
        "rdkit_strain": {"items": 10, "pending": 0},
        "mace:model=medium": {"items": 10, "pending": 0},
    }
    assert expensive["warm"]["mace:model=medium"]["status"] == "cached"  # no weights are fetched
    ranking = plan["ranking"]["tasks"]["neuro-drd2"]
    assert ranking["objectives"] == ["chemistry", "physics"] and ranking["physics_coverage"] == 1.0
    assert plan["ranking"]["physics_read_from_cache"] == ["rdkit_strain", "mace:model=medium"]
    # nothing is pending: no worker is started just to find that out (and none may carry the pool)
    assert expensive["physics"]["phases"] == []
    assert expensive["physics"]["physics"] == ["rdkit_strain", "mace:model=medium"]  # still read


def test_a_dry_run_gives_a_bound_instead_of_ranking_a_pool_that_is_too_big(
    tmp_path, capsys, fixtures_dir, fake_boltz, formula_file, monkeypatch
):
    monkeypatch.setattr(run6, "DRY_RUN_RANK_LIMIT", 10)
    argv = base_argv(fixtures_dir, tmp_path / "o", tmp_path / "c", formula_file, fake_boltz)
    assert run6.main([*argv, "--dry-run", "--n-molecules", "10"]) == 0
    plan = json.loads(capsys.readouterr().out)
    note = plan["ranking"]["tasks"]
    assert isinstance(note, str) and "not computed in a dry run" in note
    assert "bounded by 10 molecules (10 per target)" in note
    assert plan["expensive_plan"] is None
    assert plan["ranking"]["computes_for_the_pool"] == "nothing"


def test_a_real_run_without_a_formula_stops_with_the_step_5_hint(
    tmp_path, fixtures_dir, fake_boltz
):
    argv = smoke_argv(
        fixtures_dir, tmp_path / "o", tmp_path / "c", tmp_path / "none.json", fake_boltz
    )
    with pytest.raises(SystemExit, match="run Step 5 first"):
        run6.main(argv)


# --- a smoke run end to end --------------------------------------------------------------------


@pytest.fixture(scope="module")
def smoke_run(tmp_path_factory, fake_boltz, formula_file):
    root = tmp_path_factory.mktemp("step6")
    out, cache, log = root / "out", root / "cache", root / "boltz_calls.txt"
    argv = smoke_argv(Path(__file__).parent / "data", out, cache, formula_file, fake_boltz)
    import os

    os.environ["FAKE_BOLTZ_LOG"] = str(log)
    try:
        assert run6.main(argv) == 0
    finally:
        del os.environ["FAKE_BOLTZ_LOG"]
    return {"root": root, "out": out, "cache": cache, "log": log, "argv": argv}


def read_csv(path):
    lines = Path(path).read_text().splitlines()
    header = lines[0].split(",")
    return [dict(zip(header, line.split(","), strict=True)) for line in lines[1:]]


def test_boltz_runs_only_on_the_subset_and_the_selection_is_label_blind(smoke_run):
    task = smoke_run["out"] / "neuro-drd2"
    selection = read_csv(task / "selection.csv")
    assert len(selection) == SUBSET
    roles = [r["role"] for r in selection]
    assert roles.count("control") == round(SUBSET * 0.25) or roles.count("control") >= 1
    assert roles.count("top") + roles.count("control") == SUBSET
    called = smoke_run["log"].read_text().split()
    assert sorted(set(called)) == sorted(r["smiles"] for r in selection) or set(called) <= {
        r["smiles"] for r in selection
    }
    assert 0 < len(set(called)) <= SUBSET < POOL  # the expensive tier saw the subset only


def test_only_the_subset_ever_reaches_the_physics_backends(smoke_run):
    """Regression: `rdkit_strain` / MACE used to be computed for the whole pool first."""
    from molcompat.backends import FeatureCache

    shards = sorted((smoke_run["cache"] / "rdkit_strain" / "shards").glob("shard_*"))
    assert shards
    cache = FeatureCache(smoke_run["root"] / "provider-scratch", read_roots=shards)
    (info,) = cache.providers()
    rows = list(cache.items(info))
    assert 0 < len(rows) <= SUBSET < POOL
    assert len(read_csv(smoke_run["out"] / "neuro-drd2" / "selection.csv")) == SUBSET


def test_the_biology_layer_now_varies_per_molecule_and_the_replay_has_three_objectives(smoke_run):
    task = smoke_run["out"] / "neuro-drd2"
    features = read_csv(task / "boltz2_features.csv")
    values = {
        float(r["biology.boltz2_affinity_pred_value"])
        for r in features
        if r["biology.boltz2_affinity_pred_value"]
    }
    assert len(values) > 3  # not constant: ESM-2 alone is constant for one target
    assert all(-2.0 <= v <= 2.0 for v in values)  # the fake's range: the values are not rescaled
    signal = read_csv(task / "boltz2_signal.csv")
    assert {r["feature"] for r in signal} >= {"biology.boltz2_affinity_pred_value"}
    replay = json.loads((task / "planner.json").read_text())
    assert replay["objectives"] == ["chemistry", "physics", "biology"]
    assert replay["constant_objectives"] == [] and replay["n_cheap_objectives"] == 1
    assert replay["true_front_size"] >= 1
    front = read_csv(task / "pareto_front.csv")
    assert list(front[0])[:2] == ["smiles", "label"] and "role" in front[0]
    assert {r["role"] for r in front} <= {"top", "control"}
    everything = read_csv(task / "objectives.csv")  # every subset molecule, for the front plots
    assert len(everything) == SUBSET and sum(r["on_front"] == "1" for r in everything) >= 1
    assert {"chemistry", "physics", "biology", "cns_mpo4", "role"} <= set(everything[0])
    assert {r["smiles"] for r in everything if r["on_front"] == "1"} == {r["smiles"] for r in front}


def test_the_subset_benchmark_and_formula_are_written_and_flag_the_biased_sample(smoke_run):
    out = smoke_run["out"]
    task = out / "neuro-drd2"
    assert {p.name for p in task.iterdir()} >= {
        "benchmark.json",
        "formula.json",
        "report.md",
        "run.json",
        "summary.csv",
        "selection.csv",
        "boltz2_features.csv",
        "boltz2_signal.csv",
        "planner.json",
        "planner_curve.svg",
        "planner_curves.csv",
        "planner_report.md",
        "pareto_front.csv",
        "objectives.csv",
    }
    bench = json.loads((task / "benchmark.json").read_text())
    assert bench["n_samples"] == SUBSET
    columns = json.loads((task / "run.json").read_text())["options"]["columns"]
    assert any(c.startswith("biology.boltz2_") for c in columns)
    summary = (out / "summary.md").read_text()
    assert "BIASED sample" in summary and "in-sample" in summary and "## neuro-drd2" in summary
    assert "| biology.boltz2_affinity_pred_value |" in summary and "| planner:pareto |" in summary


def test_the_environment_record_names_the_isolated_command_and_no_secret(smoke_run, fake_boltz):
    env = json.loads((smoke_run["out"] / "environment.json").read_text())
    assert env["boltz"]["command"] == str(fake_boltz) and env["boltz"]["unusable"] is None
    assert env["boltz"]["isolated_venv"] is False
    assert (
        env["tasks"]["neuro-drd2"]["selection"]["n_top"]
        + env["tasks"]["neuro-drd2"]["selection"]["n_controls"]
        == SUBSET
    )
    assert any(k.startswith("boltz_neuro-drd2") for k in env["timings_seconds"])
    assert "GITHUB_TOKEN" not in json.dumps(env)
    out = smoke_run["out"]
    assert sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) < 400_000  # compact


def test_boltz_features_land_in_the_cache_and_export_as_compact_scalars(smoke_run, tmp_path):
    from molcompat.artifacts import export_cache, working_cache_dirs

    shards = sorted((smoke_run["cache"] / "biology" / "neuro-drd2").rglob("part-*.jsonl"))
    assert shards, "the Boltz-2 features were not cached"
    # what `kaggle_run.py` exports into the tracked repository cache: only the scalar features
    # (no MSAs, structures or worker logs, which stay next to the shards and are never exported)
    sources = working_cache_dirs(smoke_run["cache"] / "biology")  # the shard directories
    assert sources
    report = export_cache(sources, tmp_path, step="s6")
    exported = [p for p in tmp_path.rglob("*") if p.is_file()]
    assert report.n_new > 0 and {p.suffix for p in exported} <= {".jsonl", ".json"}
    assert all("boltz2" in p.parts for p in exported)
    rows = [json.loads(line) for p in exported if p.suffix == ".jsonl" for line in p.open()]
    assert rows and all(
        isinstance(v, float) for r in rows for v in r["features"].values() if v is not None
    )
    assert sum(p.stat().st_size for p in exported) < 100_000


def test_a_rerun_reuses_the_cache_and_does_not_call_boltz_again(
    smoke_run, fake_boltz, monkeypatch, capsys
):
    first = (smoke_run["out"] / "neuro-drd2" / "benchmark.json").read_bytes()
    monkeypatch.setenv("FAKE_BOLTZ_LOG", str(smoke_run["root"] / "second_calls.txt"))
    capsys.readouterr()
    assert run6.main(smoke_run["argv"]) == 0
    second = smoke_run["root"] / "second_calls.txt"
    assert not second.exists() or second.read_text() == ""  # every pair came from the cache
    assert (smoke_run["out"] / "neuro-drd2" / "benchmark.json").read_bytes() == first


def test_without_a_usable_boltz_the_run_fails_loudly_after_writing_the_cheap_tier(
    tmp_path, fixtures_dir, formula_file, capsys
):
    """No Boltz-2 means no per-molecule Biology: the task is not benchmarked on constant Biology
    (that would be Step 5 again) and the exit status says the step did not do its job."""
    out = tmp_path / "out"
    argv = smoke_argv(fixtures_dir, out, tmp_path / "c", formula_file, tmp_path / "no-boltz")
    assert run6.main(argv) == 1
    assert "cannot find an executable" in capsys.readouterr().out
    task = out / "neuro-drd2"
    assert (task / "selection.csv").is_file()  # the label-blind selection is still recorded
    assert not (task / "benchmark.json").exists() and not (task / "planner.json").exists()
    summary = (out / "summary.md").read_text()
    assert "Skipped" in summary and "no Biology backend could run" in summary
