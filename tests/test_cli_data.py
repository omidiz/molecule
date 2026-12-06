import csv
import json

from molcompat.cli import main


def test_data_prepare_writes_csv_and_report(fixtures_dir, tmp_path, capsys):
    out = tmp_path / "processed"
    code = main(["data", "prepare", "clintox", "--path", str(fixtures_dir / "clintox_tiny.csv.gz"),
                 "--out", str(out), "--seed", "3"])  # fmt: skip
    assert code == 0
    report = json.loads((out / "clintox.report.json").read_text())
    assert json.loads(capsys.readouterr().out) == report
    assert report["n_input"] == 29 and report["n_kept"] == 23
    assert report["split"]["seed"] == 3 and report["split"]["balanced"] is True
    assert sum(report["split"]["sizes"].values()) == 23
    assert report["provenance"]["raw_file"] == "clintox_tiny.csv.gz"

    rows = list(csv.DictReader((out / "clintox.csv").open()))
    assert len(rows) == 23
    assert {"smiles", "fda_approved", "ct_tox", "scaffold", "split"} <= set(rows[0])
    assert {r["split"] for r in rows} <= {"train", "valid", "test"}
    by_scaffold: dict[str, set[str]] = {}
    for r in rows:
        by_scaffold.setdefault(r["scaffold"], set()).add(r["split"])
    assert all(len(splits) == 1 for splits in by_scaffold.values())  # no scaffold leakage


def test_data_prepare_is_reproducible(fixtures_dir, tmp_path):
    args = ["data", "prepare", "approved_drugs", "--path", str(fixtures_dir / "approved_tiny.json")]
    assert main([*args, "--out", str(tmp_path / "a")]) == 0
    assert main([*args, "--out", str(tmp_path / "b")]) == 0
    assert (tmp_path / "a" / "approved_drugs.csv").read_bytes() == (
        tmp_path / "b" / "approved_drugs.csv"
    ).read_bytes()


def test_data_prepare_reports_errors_without_traceback(tmp_path, capsys):
    code = main(["data", "prepare", "metabolites", "--path", str(tmp_path / "missing.tsv"),
                 "--out", str(tmp_path)])  # fmt: skip
    assert code == 1
    assert "error:" in capsys.readouterr().err
