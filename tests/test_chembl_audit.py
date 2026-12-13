"""Offline integration checks for the stage 002 CPU audit."""

import csv
import hashlib
import io
import json
import shutil
import sqlite3
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts/v2"


@pytest.fixture
def runner(tmp_path):
    base = tmp_path / "scripts/v2"
    base.mkdir(parents=True)
    for script in SCRIPTS.glob("*.py"):
        shutil.copy(script, base)

    def run(*args, ok=True):
        result = subprocess.run(
            [
                sys.executable,
                str(base / "audit_chembl.py"),
                "--work-dir",
                str(tmp_path / "work"),
                *args,
            ],
            text=True,
            capture_output=True,
            timeout=90,
            cwd=tmp_path,
        )
        assert (result.returncode == 0) == ok, result.stdout + result.stderr
        return result.stdout + result.stderr

    return run


def rows(folder, stem):
    with (folder / (stem + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_plan_no_io_and_smoke_safety(runner, tmp_path):
    info = runner("--download", "--dry-run")
    assert "CPU workers 4" in info and "GPU off" in info and "chembl_37_sqlite" in info
    runner("--smoke", "--push", ok=False)
    runner("--run-id", "../escape", "--smoke", ok=False)
    assert not (tmp_path / "work").exists()
    assert not (tmp_path / "results").exists()


def test_four_process_audit_matches_serial(runner, tmp_path):
    runner("--smoke", "--run-id", "four")
    runner("--smoke", "--jobs", "1", "--run-id", "serial")
    out = tmp_path / "results/_smoke/002/four"
    run = json.loads((out / "run.json").read_text())
    assert run["status"] == "complete" and run["jobs"] == 4 and run["synthetic"]
    assert run["scanned_rows"] == 12
    assert len(run["outputs"]) == 7
    for name, digest in run["outputs"].items():
        assert (out / name).read_bytes() == (out.parent / "serial" / name).read_bytes()
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    coverage = {r["measure"]: int(r["count"]) for r in rows(out, "coverage")}
    assert coverage["linked_rows"] == 9 and coverage["screened_rows"] == 6
    assert coverage["B_repeat_groups"] == coverage["B_different_values"] == 1
    assert coverage["linked_multi_target_forms"] == 1
    assert coverage["raw_functional_forms"] == 6
    assert coverage["screened_same_target_forms"] == 1
    assert coverage["screened_different_targets_only"] == 1
    overlap = {(r["scope"], r["unit"], r["denominator_group"]): r for r in rows(out, "overlap")}
    assert overlap["linked", "form", "union"]["both"] == "3"
    assert overlap["linked", "form_target", "union"]["both"] == "2"
    assert overlap["screened", "form", "union"]["both"] == "2"
    assert overlap["direct", "form", "union"]["both"] == "1"
    assert float(overlap["linked", "form_target", "binding"]["both_fraction"]) == 2 / 3
    assert sum(int(x["rows"]) for x in rows(out, "endpoint_inventory")) == 11
    flags = {(x["class"], x["category"]): x["rows"] for x in rows(out, "quality")}
    reasons = {(x["class"], x["category"]): x["rows"] for x in rows(out, "exclusions")}
    assert flags["F", "validity_concern"] == flags["F", "duplicate_flag"] == "1"
    assert flags["F", "interval"] == "1"
    assert reasons["F", "validity_concern"] == "0"
    assert reasons["F", "duplicate_flag"] == reasons["F", "not_equality"] == "1"
    assert reasons["B", "missing_form"] == reasons["F", "missing_target"] == "1"
    assert "already exists" in runner("--smoke", "--run-id", "four", ok=False)


@pytest.mark.filterwarnings("error:Binding .*:DeprecationWarning")
def test_two_shared_targets_still_count_one_form(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import audit_chembl as audit

    path = tmp_path / "input.db"
    audit.smoke_db(path)
    with sqlite3.connect(path) as db:
        db.execute("INSERT INTO assays VALUES (6,'B',2,33,8)")
        db.execute("UPDATE activities SET molregno=1 WHERE activity_id=7")
        db.execute("UPDATE activities SET molregno=1, assay_id=6 WHERE activity_id=2")
    db.close()
    shard = tmp_path / "facts.db"
    audit.sql.project(path, shard, (1, 12))
    counts, _, _ = audit.sql.regroup([shard], (1, 6))
    assert counts["screened", "form_target", "both"] == 2
    assert counts["screened", "same_target_forms"] == 1


def test_version_table_includes_packages_and_ontologies(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import audit_chembl as audit

    path = tmp_path / "input.db"
    audit.smoke_db(path)
    with sqlite3.connect(path) as db:
        db.execute("DELETE FROM version")
        db.executemany(
            "INSERT INTO version(name) VALUES (?)",
            [
                ("Package 37",),
                ("ChEMBL_37",),
                ("Ontology 12",),
                ("ChEMBL_37_dictionary",),
            ],
        )
    db.close()
    assert audit.sql.inspect_db(path) == ("ChEMBL_37", 1, 12)


@pytest.mark.parametrize(
    "names",
    [
        [],
        ["Package 37"],
        ["ChEMBL_36"],
        ["ChEMBL_370"],
        ["ChEMBL_37_dictionary"],
        ["ChEMBL_36", "ChEMBL_37"],
        ["ChEMBL_37", "chembl37"],
    ],
)
def test_missing_or_ambiguous_release_is_rejected(tmp_path, monkeypatch, names):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import audit_chembl as audit

    path = tmp_path / "input.db"
    audit.smoke_db(path)
    with sqlite3.connect(path) as db:
        db.execute("DELETE FROM version")
        db.executemany("INSERT INTO version(name) VALUES (?)", [(name,) for name in names])
    db.close()
    with pytest.raises(ValueError, match="37"):
        audit.sql.inspect_db(path)


def test_wrong_release_fails_closed(runner, tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import audit_chembl as audit

    path = tmp_path / "input.db"
    audit.smoke_db(path)
    with sqlite3.connect(path) as db:
        db.execute("UPDATE version SET name='ChEMBL_36'")
    db.close()
    with pytest.raises(ValueError, match="37"):
        audit.sql.inspect_db(path)
    runner("--db", str(path), "--run-id", "bad", ok=False)
    out = tmp_path / "results/v2/002/bad"
    assert json.loads((out / "run.json").read_text())["status"] == "failed"
    assert not (out / "summary.md").exists()


def test_verified_archive_and_empty_denominators(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import audit_chembl as audit

    monkeypatch.setattr(audit.source, "require_space", lambda *_: None)
    monkeypatch.setattr(audit, "RESULTS", tmp_path / "results")
    path = tmp_path / "fixture.db"
    audit.smoke_db(path)
    with sqlite3.connect(path) as db:
        db.execute("UPDATE assays SET assay_type='A'")
    db.close()
    archive = tmp_path / "tiny.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(path, arcname="nested/chembl_37.db")
    digest = audit.source.checksum(archive)
    with pytest.raises(ValueError, match="SHA-256"):
        audit.main(["--archive", str(archive), "--work-dir", str(tmp_path), "--sha256", "0" * 64])
    with pytest.raises(ValueError, match="release totals"):
        audit.main(["--db", str(path), "--work-dir", str(tmp_path), "--run-id", "partial"])
    monkeypatch.setattr(
        audit,
        "RELEASE",
        {"activity_rows": 12, "registered_forms": 6, "assays": 5, "target_records": 2},
    )
    assert (
        audit.main(
            [
                "--archive",
                str(archive),
                "--work-dir",
                str(tmp_path),
                "--sha256",
                digest,
                "--run-id",
                "empty",
            ]
        )
        == 0
    )
    out = tmp_path / "results/empty"
    assert all(r["both_fraction"] == "" for r in rows(out, "overlap"))
    assert not rows(out, "target_coverage")


def test_retry_reuses_verified_archive_without_network(tmp_path, monkeypatch, capsys):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import audit_chembl as audit

    def offline(*args, **kwargs):
        pytest.fail("A valid cached archive should not access the network")

    monkeypatch.setattr(audit.source, "urlopen", offline)
    monkeypatch.setattr(audit.source, "require_space", lambda *_: None)
    monkeypatch.setattr(audit, "RESULTS", tmp_path / "results")
    monkeypatch.setattr(
        audit,
        "RELEASE",
        {"activity_rows": 12, "registered_forms": 6, "assays": 5, "target_records": 2},
    )
    db = tmp_path / "test.db"
    audit.smoke_db(db)
    archive = tmp_path / audit.source.ARCHIVE
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(db, arcname="nested/chembl_37.db")
    monkeypatch.setattr(audit.source, "ARCHIVE_SHA256", audit.source.checksum(archive))
    args = ["--download", "--work-dir", str(tmp_path), "--run-id"]
    with monkeypatch.context() as old:

        def old_check(path):
            raise ValueError("Expected ChEMBL 37 in version.name")

        old.setattr(audit.sql, "inspect_db", old_check)
        with pytest.raises(ValueError, match="version.name"):
            audit.main([*args, "failed"])
    assert archive.exists() and not list(tmp_path.rglob("chembl_37.db"))
    assert audit.main([*args, "retry"]) == 0
    assert "Skipping download" in capsys.readouterr().out
    assert json.loads((audit.RESULTS / "failed/run.json").read_text())["status"] == "failed"
    report = json.loads((audit.RESULTS / "retry/run.json").read_text())
    assert report["status"] == "complete" and report["version"] == "ChEMBL_37"
    assert report["input"]["verified_digest"] and report["jobs"] == 4


def test_checksum_and_resume(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    import chembl_input as source

    digest = hashlib.sha256(b"abcdef").hexdigest()
    assert source.ARCHIVE_SHA256 == (
        "33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281"
    )

    class Response(io.BytesIO):
        status = 206
        headers = {"Content-Range": "bytes 3-5/6", "Content-Length": "3"}

    def fake_open(req, timeout):
        assert req.headers["Range"] == "bytes=3-"
        return Response(b"def")

    monkeypatch.setattr(source, "urlopen", fake_open)
    (tmp_path / (source.ARCHIVE + ".part")).write_bytes(b"abc")
    archive, actual = source.fetch(tmp_path, digest)
    assert archive.read_bytes() == b"abcdef" and actual == digest
    with pytest.raises(ValueError, match="SHA-256"):
        source.fetch(tmp_path, "0" * 64)


def test_context_views_and_provenance(runner, tmp_path):
    runner("--context", "--smoke", "--run-id", "chembl37-old", ok=False)
    runner("--smoke", "--run-id", "context37-wrong", ok=False)
    reports = []
    for jobs in ("1", "4"):
        name = f"context37-test{jobs}"
        runner("--context", "--smoke", "--jobs", jobs, "--run-id", name)
        folder = tmp_path / "results/_smoke/002" / name
        info = json.loads((folder / "run.json").read_text())
        assert info["status"] == "complete" and info["synthetic"]
        assert info["audit"] == "context37" and info["scanned_bf_rows"] == 17
        reports.append(info["outputs"])
    assert reports[0] == reports[1]
    assert len(reports[0]) == 7

    def select(file, **criteria):
        return [r for r in rows(folder, file) if criteria.items() <= r.items()]

    (b,) = select("metadata", view="direct", **{"class": "B"})
    assert (b["rows"], b["parameters"], b["properties"]) == ("6", "5", "3")
    assert (b["condition_values"], b["dependent_result"]) == ("2", "2")
    assert b["activity_doc_diff"] == b["activity_src_diff"] == "1"
    (unknown,) = select("metadata", view="before", target_type="")
    assert unknown["activity_doc_unknown"] == "1" and unknown["activity_doc_diff"] == "0"
    (blank,) = select("relations", standard="blank")
    assert blank["first_reason"] == "not_equality" and blank["has_text"] == "1"
    (f,) = select("sources", view="before", doc_type="A", **{"class": "F"})
    assert (f["documents"], f["top_doc_rows"]) == ("2", "6")
    (same,) = select("context", view="direct", standard_type="Ki", units="nM")
    assert same["multi_groups"] == same["partial_conditions"] == same["varying_signatures"] == "1"
    (one,) = select("assay_coverage", view="screened", target_chembl_id="TEST2")
    assert one["rows"] == "2" and one["forms"] == "1" and one["multi_groups"] == "0"
    assert not select("assay_coverage", view="direct", target_chembl_id="TEST2")
    (binding,) = select("assay_coverage", view="direct", **{"class": "B"})
    assert binding["multi_groups"] == binding["recurring_forms"] == "1"
    assert binding["recurring_quantities"] == "1" and binding["quantities"] == "4"
    (link,) = select("provenance", view="direct")
    assert link["shared"] == "3"
    assert link["single_doc"] == link["multiple_with_common"] == link["disjoint_docs"] == "1"
