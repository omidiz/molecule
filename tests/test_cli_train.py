import json
import subprocess
import sys

import pytest

from molcompat.benchmark.tasks import TASKS
from molcompat.cli import TASK_NAMES, main
from molcompat.formula import CompatibilityFormula

pytest.importorskip("rdkit")
pytest.importorskip("scipy")

FAST_GRID = ["--l2-grid", "0.1,0.01", "--weight-penalties", "1.0", "--directions", "strict"]
FAST = [
    "--folds",
    "3",
    "--n-boot",
    "20",
    "--methods",
    "prevalence,qed,cns_mpo4,formula",
    *FAST_GRID,
]


@pytest.fixture
def clintox(fixtures_dir):
    return ["--task", "clintox-tox", "--path", str(fixtures_dir / "clintox_tiny.csv.gz")]


def run(capsys, *argv):
    code = main(list(argv))
    out = capsys.readouterr()
    return code, out.out, out.err


def test_task_names_match_the_registry():
    assert set(TASK_NAMES) == set(TASKS)


def test_help_works_without_rdkit():
    code = (
        "import sys; sys.modules['rdkit'] = None\n"
        "from molcompat.cli import main\n"
        "try:\n    main(['train', '--help'])\nexcept SystemExit as e:\n    print('exit', e.code)\n"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert out.returncode == 0 and "exit 0" in out.stdout and "--task" in out.stdout


def test_train_writes_the_benchmark_the_formula_and_the_recipe(clintox, tmp_path, capsys):
    out = tmp_path / "exp"
    code, stdout, _ = run(capsys, "train", *clintox, *FAST, "--out", str(out))
    assert code == 0
    assert sorted(p.name for p in out.iterdir()) == [
        "benchmark.json",
        "formula.json",
        "oof_predictions.csv",
        "report.md",
        "run.json",
        "summary.csv",
    ]
    report = (out / "report.md").read_text()
    assert stdout == report + "\n"  # what is printed is what is saved
    assert "## Final formula" in report and "## Cross-validated metrics" in report
    benchmark = json.loads((out / "benchmark.json").read_text())
    assert benchmark["task"] == "clintox-tox" and set(benchmark["methods"]) == {
        "prevalence",
        "qed",
        "cns_mpo4",
        "formula",
    }
    formula = CompatibilityFormula.load(out / "formula.json")
    trained = formula.meta["trained_on"]
    assert trained["task"] == "clintox-tox" and trained["n"] == benchmark["n_samples"]
    run_json = json.loads((out / "run.json").read_text())
    assert run_json["options"]["seed"] == 0 and run_json["options"]["columns"]
    assert run_json["options"]["task"]["task"] == "clintox-tox"


def test_train_is_reproducible(clintox, tmp_path, capsys):
    for name in ("a", "b"):
        assert run(capsys, "train", *clintox, *FAST, "--out", str(tmp_path / name))[0] == 0
    for name in ("benchmark.json", "formula.json", "oof_predictions.csv", "report.md"):
        assert (tmp_path / "a" / name).read_bytes() == (tmp_path / "b" / name).read_bytes(), name


def test_a_different_seed_changes_the_folds(clintox, tmp_path, capsys):
    run(capsys, "train", *clintox, *FAST, "--seed", "0", "--out", str(tmp_path / "a"))
    run(capsys, "train", *clintox, *FAST, "--seed", "5", "--out", str(tmp_path / "b"))
    a = json.loads((tmp_path / "a" / "benchmark.json").read_text())
    b = json.loads((tmp_path / "b" / "benchmark.json").read_text())
    assert a["seed"] == 0 and b["seed"] == 5 and a["methods"] != b["methods"]


def test_train_on_your_own_csv(tmp_path, fixtures_dir, capsys):
    csv_path = tmp_path / "mine.csv"
    rows = [
        ("CCO", 1),
        ("CCCO", 1),
        ("CCCCO", 1),
        ("c1ccccc1", 0),
        ("c1ccccc1O", 0),
        ("c1ccccc1N", 0),
        ("CC(=O)O", 1),
        ("CCN", 1),
        ("c1ccncc1", 0),
        ("C1CCCCC1", 1),
        ("c1ccc2ccccc2c1", 0),
        ("CCCC(=O)O", 1),
        ("c1ccc(C)cc1", 0),
        ("CCCCN", 1),
        ("c1ccc(O)c(O)c1", 0),
        ("OCCO", 1),
        ("c1ccsc1", 0),
        ("C1CCNCC1", 1),
    ]
    csv_path.write_text("smiles,ok\n" + "".join(f"{s},{v}\n" for s, v in rows))
    out = tmp_path / "csv_exp"
    args = ["--csv", str(csv_path), "--label", "ok", "--folds", "3", "--n-boot", "10"]
    assert run(capsys, "train", *args, "--methods", "qed,formula", "--out", str(out))[0] == 0
    assert json.loads((out / "benchmark.json").read_text())["task"] == "csv:mine"


def test_evaluate_flags_a_formula_scored_on_its_own_training_molecules(clintox, tmp_path, capsys):
    out = tmp_path / "exp"
    run(capsys, "train", *clintox, *FAST, "--out", str(out))
    capsys.readouterr()
    ev = tmp_path / "ev"
    code, stdout, _ = run(
        capsys,
        "evaluate",
        *clintox,
        "--formula",
        str(out / "formula.json"),
        "--n-boot",
        "10",
        "--out",
        str(ev),
    )
    assert code == 0 and "IN-SAMPLE" in stdout
    evaluation = json.loads((ev / "evaluation.json").read_text())
    assert evaluation["in_sample"] is True and evaluation["n_in_training_set"] == 23
    assert set(evaluation["metrics"]) == {"formula", "qed", "cns_mpo4"}
    assert "molecule_hashes" not in evaluation["trained_on"]  # the report stays small
    assert stdout == (ev / "evaluation.md").read_text() + "\n"  # print() adds the newline


def test_evaluate_a_formula_without_training_provenance_is_not_flagged(clintox, tmp_path, capsys):
    out = tmp_path / "exp"
    run(capsys, "train", *clintox, *FAST, "--out", str(out))
    formula = CompatibilityFormula.load(out / "formula.json")
    from dataclasses import replace

    bare = replace(formula, meta={})
    path = bare.save(tmp_path / "bare.json")
    ev = tmp_path / "ev"
    run(capsys, "evaluate", *clintox, "--formula", str(path), "--n-boot", "5", "--out", str(ev))
    assert json.loads((ev / "evaluation.json").read_text())["in_sample"] is False


def test_physics_features_come_from_the_cache_and_the_cache_only_run_matches(
    clintox, tmp_path, capsys
):
    cache = tmp_path / "cache"
    common = [*clintox, *FAST, "--limit", "14", "--min-coverage", "0.5"]
    first = tmp_path / "first"
    args = ["--physics", "rdkit_strain", "--cache-dir", str(cache), "--out"]
    assert run(capsys, "train", *common, *args, str(first))[0] == 0
    columns = json.loads((first / "run.json").read_text())["options"]["columns"]
    assert any(c.startswith("physics.") for c in columns) and "chemistry.qed" in columns
    second = tmp_path / "second"
    assert run(capsys, "train", *common, *args, str(second), "--cache-only")[0] == 0
    for name in ("benchmark.json", "oof_predictions.csv"):  # nothing recomputed, same numbers
        assert (first / name).read_bytes() == (second / name).read_bytes(), name


def test_cache_only_with_an_empty_cache_fails_on_coverage_not_silently(clintox, tmp_path, capsys):
    code, _, err = run(
        capsys,
        "train",
        *clintox,
        *FAST,
        "--physics",
        "rdkit_strain",
        "--cache-dir",
        str(tmp_path / "empty"),
        "--cache-only",
        "--out",
        str(tmp_path / "o"),
    )
    assert code == 1 and err.startswith("error:")


@pytest.mark.parametrize(
    "argv, message",
    [
        (["train"], "give a built-in --task or your own --csv"),
        (["train", "--task", "clintox-tox", "--csv", "x.csv", "--out", "o"], "exactly one"),
        (["train", "--csv", "x.csv", "--out", "o"], "label column"),
        (["train", "--task", "clintox-tox", "--methods", "magic", "--out", "o"], "unknown method"),
        (["evaluate", "--task", "clintox-tox", "--formula", "nope.json"], "nope.json"),
    ],
)
def test_bad_requests_exit_with_a_readable_error(argv, message, capsys, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    code, _, err = run(capsys, *argv)
    assert code == 1 and err.startswith("error:") and message in err


def test_the_formula_grid_flags_reach_the_inner_cv_and_the_report(clintox, tmp_path, capsys):
    out = tmp_path / "grid"
    args = ["--folds", "3", "--n-boot", "10", "--methods", "formula"]
    code, stdout, _ = run(
        capsys,
        "train",
        *clintox,
        *args,
        "--l2-grid",
        "0.01,0.3",  # given in any order: the grid is always searched strongest first
        "--weight-penalties",
        "0.1",
        "--directions",
        "both",
        "--out",
        str(out),
    )
    assert code == 0
    folds = json.loads((out / "benchmark.json").read_text())["methods"]["formula"]["fold_info"]
    for info in folds:
        assert info["l2"] in (0.3, 0.01) and info["weight_penalty"] == 0.1
        assert {label.split(",")[0] for label in info["inner_log_loss"] or ["l2=0.3"]} <= {
            "l2=0.3",
            "l2=0.01",
        }
    formula = CompatibilityFormula.load(out / "formula.json")
    assert formula.baseline_log_odds is None  # the identity link (Step 4 v1) is the default
    assert "effect" in stdout and "Probability of compatible = total (identity link" in stdout


def test_the_default_link_is_the_identity_one_and_flags_switch_it(clintox, tmp_path, capsys):
    default = tmp_path / "default"
    assert run(capsys, "train", *clintox, *FAST, "--out", str(default))[0] == 0
    # Step 4 v1 model: P = total, no baseline odds (the removed ``--identity-link`` is the default)
    assert CompatibilityFormula.load(default / "formula.json").baseline_log_odds is None
    baseline = tmp_path / "baseline"
    args = ["train", *clintox, *FAST, "--baseline-link", "--out", str(baseline)]
    assert run(capsys, *args)[0] == 0
    fitted = CompatibilityFormula.load(baseline / "formula.json")
    assert fitted.baseline_log_odds is not None and fitted.link_slope == 1.0
    assert "baseline odds" in (baseline / "report.md").read_text()


def test_selection_and_calibration_flags_reach_the_fold_reports(clintox, tmp_path, capsys):
    out = tmp_path / "sel"
    args = ["train", *clintox, *FAST, "--selection", "auc", "--out", str(out)]
    assert run(capsys, *args)[0] == 0
    folds = json.loads((out / "benchmark.json").read_text())["methods"]["formula"]["fold_info"]
    # on a 23-molecule fixture some inner folds hold one class only: those fall back to log loss
    assert {info["selection"] for info in folds} <= {"auc", "log_loss"}
    assert any(info["selection"] == "auc" for info in folds)
    assert all(info["calibration"] is None for info in folds)  # calibration is opt-in

    cal = tmp_path / "cal"
    args = ["train", *clintox, *FAST, "--calibrate", "--out", str(cal)]
    assert run(capsys, *args)[0] == 0
    folds = json.loads((cal / "benchmark.json").read_text())["methods"]["formula"]["fold_info"]
    assert any(info["calibration"] is not None for info in folds)


def test_a_bad_grid_is_an_error_not_a_crash(clintox, tmp_path, capsys):
    code, _, err = run(
        capsys, "train", *clintox, *FAST, "--l2-grid", "0.1,abc", "--out", str(tmp_path)
    )
    assert code != 0 and "comma list of numbers" in err


def test_metabolite_features_join_the_table_and_identical_entries_are_excluded(
    clintox, fixtures_dir, tmp_path, capsys
):
    out = tmp_path / "met"
    metabolites = str(fixtures_dir / "metabolites_tiny.tsv")
    args = [*clintox, *FAST, "--metabolites", metabolites, "--out", str(out)]
    assert run(capsys, "train", *args)[0] == 0
    columns = json.loads((out / "run.json").read_text())["options"]["columns"]
    assert "chemistry.metabolite_max_sim" in columns
    notes = json.loads((out / "benchmark.json").read_text())["notes"]["metabolite_reference"]
    assert notes["exclude_identical"] is True and notes["n_reference"] > 0
    assert notes["source"] == metabolites
    formula = CompatibilityFormula.load(out / "formula.json")
    assert formula.meta["trained_on"]["n"] > 0
    without = tmp_path / "plain"
    assert run(capsys, "train", *clintox, *FAST, "--out", str(without))[0] == 0
    plain = json.loads((without / "run.json").read_text())["options"]["columns"]
    assert "chemistry.metabolite_max_sim" not in plain
    assert (
        "metabolite_reference" not in json.loads((without / "benchmark.json").read_text())["notes"]
    )
