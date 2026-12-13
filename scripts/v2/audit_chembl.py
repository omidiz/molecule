"""Audit ChEMBL 37 binding and functional coverage on Kaggle. No fitting or GPU work."""

import argparse
import csv
import json
import multiprocessing as mp
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import closing
from datetime import UTC, datetime
from pathlib import Path

import chembl_input as source
import chembl_sql as sql
import context_audit
from audit_progress import Progress

REPO = Path(__file__).resolve().parents[2]
RESULTS = REPO / "results/v2/002"
SCOPES = ("linked", "screened", "direct")
STATES = ("binding_only", "functional_only", "both")
# Full release totals from chembl_37_release_notes.txt. Detect partial attachments.
RELEASE = {
    "activity_rows": 24527044,
    "registered_forms": 2921148,
    "assays": 1970438,
    "target_records": 18552,
}


def smoke_db(path):
    """Fictional data, including cross-shard repeats, censoring and unlinked rows."""
    with closing(sqlite3.connect(path)) as db:
        db.executescript("""
        CREATE TABLE version(name);
        INSERT INTO version VALUES ('Test ontology 1'),('ChEMBL_37'),('Test package 2');
        CREATE TABLE molecule_dictionary(molregno INTEGER PRIMARY KEY);
        INSERT INTO molecule_dictionary VALUES (1),(2),(3),(4),(5),(6);
        CREATE TABLE compound_structures(molregno,canonical_smiles);
        INSERT INTO compound_structures VALUES (1,'C'),(2,'CC'),(3,'CCC');
        CREATE TABLE molecule_hierarchy(molregno,parent_molregno);
        INSERT INTO molecule_hierarchy VALUES (1,1),(2,1),(3,3);
        CREATE TABLE assays(assay_id INTEGER PRIMARY KEY,assay_type,tid,doc_id,confidence_score);
        INSERT INTO assays VALUES (1,'B',1,21,9),(2,'F',1,22,9),(3,'F',2,23,8),
          (4,'A',1,21,9),(5,'F',NULL,NULL,NULL);
        CREATE TABLE target_dictionary(tid INTEGER PRIMARY KEY,chembl_id,target_type);
        INSERT INTO target_dictionary VALUES (1,'TEST1','SINGLE PROTEIN'),(2,'TEST2','COMPLEX');
        CREATE TABLE activities(activity_id INTEGER PRIMARY KEY, molregno, assay_id,
          standard_type, standard_value REAL, standard_units, standard_relation,
          data_validity_comment, potential_duplicate, pchembl_value);
        INSERT INTO activities VALUES
          (1,1,1,'Ki',1,'nM','=',NULL,0,9),
          (2,2,1,'Kd',2,'nM','=',NULL,0,NULL),
          (3,3,1,'Ki',3,'nM','=',NULL,0,NULL),
          (4,4,4,'Other',4,'h','=',NULL,0,NULL),
          (5,3,2,'Effect',5,'%','>',NULL,0,NULL),
          (6,4,2,'Effect',6,'%','=','Outside typical range',1,NULL),
          (7,2,3,'Effect',7,'%','=',NULL,0,NULL),
          (8,1,1,'Ki',2,'nM','=',NULL,0,NULL),
          (9,NULL,1,'Ki',1,'nM','=',NULL,0,NULL),
          (10,5,5,'Effect',10,'%','=',NULL,0,NULL),
          (11,6,2,'Effect',NULL,NULL,'=',NULL,0,NULL),
          (12,1,2,'Effect',12,'%','=',NULL,0,NULL);
        ALTER TABLE activities ADD COLUMN standard_upper_value REAL;
        UPDATE activities SET standard_upper_value=7 WHERE activity_id=5;
        """)
        db.commit()


def write_table(out, name, columns, rows):
    with (out / (name + ".csv")).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def target_rows(path, targets):
    with closing(sqlite3.connect(sql.readonly(path), uri=True)) as db:
        for tid, name, kind in db.execute(
            "SELECT tid,chembl_id,target_type FROM target_dictionary ORDER BY tid"
        ):
            for scope in SCOPES:
                if targets[scope, tid, "rows"]:
                    yield (
                        scope,
                        name,
                        kind,
                        *(
                            targets[scope, tid, key]
                            for key in (*STATES, "rows", "multiple_documents")
                        ),
                    )


def report(out, path, counts, totals, targets, registry, synthetic):
    classes, losses, flags, endpoints = counts
    bf = classes["B"] + classes["F"]
    linked = bf - sum(losses[k, x] for k in "BF" for x in ("missing_form", "missing_target"))
    screened = sum(losses[k, "retained"] for k in "BF")
    if (
        sum(classes.values()) != registry["activity_rows"]
        or sum(endpoints.values()) != bf
        or totals["partition_rows"] != bf - sum(losses[k, "missing_form"] for k in "BF")
        or any(sum(v for (kind, _), v in losses.items() if kind == k) != classes[k] for k in "BF")
    ):
        raise ValueError("Activity or partition counts do not reconcile")
    for scope, expected in (("linked", linked), ("screened", screened)):
        if sum(v for (s, _, key), v in targets.items() if s == scope and key == "rows") != expected:
            raise ValueError("Linked activity counts do not reconcile")
    coverage = dict(registry)
    coverage.update({"activities_" + k: n for k, n in classes.items()})
    coverage.update(
        {"binding_and_functional_rows": bf, "linked_rows": linked, "screened_rows": screened}
    )
    for key in ("raw_binding_forms", "raw_functional_forms", "raw_both_forms"):
        coverage[key] = totals[key]
    for k in "BF":
        for key in ("repeat_groups", "additional_rows", "different_values"):
            coverage[k + "_" + key] = totals[k, key]
    overlap = []
    for scope in SCOPES:
        coverage[scope + "_multi_target_forms"] = totals[scope, "multi_target_forms"]
        shared = totals[scope, "same_target_forms"]
        coverage[scope + "_same_target_forms"] = shared
        coverage[scope + "_different_targets_only"] = totals[scope, "form", "both"] - shared
        if shared > min(totals[scope, "form", "both"], totals[scope, "form_target", "both"]):
            raise ValueError("Shared forms exceed total overlap")
        coverage[scope + "_targets"] = sum(
            1 for s, _, key in targets if s == scope and key == "rows"
        )
        for unit in ("form", "form_target"):
            b, f, both = (totals[scope, unit, key] for key in STATES)
            for population, den in (
                ("union", b + f + both),
                ("binding", b + both),
                ("functional", f + both),
            ):
                overlap.append(
                    (scope, unit, population, b, f, both, den, both / den if den else "")
                )
    write_table(out, "coverage", "measure count", sorted(coverage.items()))
    write_table(
        out,
        "overlap",
        "scope unit denominator_group binding_only functional_only both denominator both_fraction",
        overlap,
    )
    write_table(
        out,
        "target_coverage",
        "scope target_chembl_id target_type binding_only "
        "functional_only both activities pairs_multiple_docs",
        target_rows(path, targets),
    )
    for name, values, keys in (
        ("quality", flags, sql.FLAGS),
        ("exclusions", losses, (*sql.REASONS, "retained")),
    ):
        write_table(
            out,
            name,
            "class category rows denominator",
            ((k, key, values[k, key], classes[k]) for k in "BF" for key in keys),
        )
    write_table(
        out,
        "endpoint_inventory",
        "class standard_type units relation rows",
        ((*key, n) for key, n in sorted(endpoints.items())),
    )
    label = "Synthetic smoke test" if synthetic else "ChEMBL 37"
    summary = [
        f"# {label} | Binding and functional coverage",
        "",
        f"Of {registry['activity_rows']:,} activity rows, {bf:,} are B or F. "
        f"{linked:,} have form and target IDs and {screened:,} pass the numeric screen.",
        "",
        "| Scope | Unit | B only | F only | Both | Union |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for s, u, g, b, f, both, den, _ in overlap:
        if g == "union":
            summary.append(f"| {s} | {u} | {b:,} | {f:,} | {both:,} | {den:,} |")
    summary += ["", "Distinct forms with both classes on at least one common target", ""]
    for scope in SCOPES:
        summary.append(f"- {scope} · {totals[scope, 'same_target_forms']:,}")
    summary += [
        "",
        "Forms match by molregno. Form overlap allows different targets. "
        "Form-target overlap requires the same tid. The direct subset also requires "
        "single-protein assignments with confidence 9. See research/CHEMBL-AUDIT.md.",
        "",
        "These counts do not establish matched protocols, independent replicates, "
        "negative outcomes or performance on any of A1 through C3.",
        "",
        "Synthetic input only. No scientific results."
        if synthetic
        else "Source: [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI. "
        "Grouped and filtered counts under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).",
    ]
    (out / "summary.md").write_text("\n".join(summary) + "\n", encoding="utf-8")


def scan(path, folder, jobs, meta, progress):
    progress.begin("Inspect SQLite schema")
    version, low, high = sql.inspect_db(path)
    print(f"SQLite release verified: {version}", flush=True)
    meta.update(version=version, sqlite=sqlite3.sqlite_version, worker_cpu_seconds={})
    start = time.monotonic()

    def record(data):
        pid, seconds, peak = data
        cpus = meta["worker_cpu_seconds"]
        cpus[str(pid)] = cpus.get(str(pid), 0) + seconds
        if peak is not None:
            meta["max_single_worker_rss_kib"] = max(peak, meta.get("max_single_worker_rss_kib", 0))

    counts = [Counter() for _ in range(4)]
    totals, targets = Counter(), Counter()
    ranges = sql.ranges(low, high, 8)
    shards = [folder / f"shard-{i}.sqlite" for i in range(len(ranges))]
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("spawn")) as pool:
        progress.begin("Projection", len(shards), "shards")
        futures = [
            pool.submit(sql.project, path, shard, bounds)
            for shard, bounds in zip(shards, ranges, strict=True)
        ]
        reference = pool.submit(sql.inventory, path)
        keys = []
        for i, job in enumerate(as_completed(futures), 1):
            values, limits, resource = job.result()
            record(resource)
            for counter, partial in zip(counts, values, strict=True):
                counter.update(partial)
            if limits[0] is not None:
                keys.extend(limits)
            meta["scanned_rows"] = sum(counts[0].values())
            progress.update(i)
            print(f"Projected {i}/{len(shards)} · {meta['scanned_rows']:,} rows", flush=True)
        meta["partition_bytes"] = sum(p.stat().st_size for p in shards)
        partitions = sql.ranges(min(keys), max(keys), 128) if keys else []
        progress.begin("Grouping", len(partitions), "ranges")
        pending = [pool.submit(sql.regroup, shards, bounds) for bounds in partitions]
        for i, job in enumerate(as_completed(pending), 1):
            partial, by_target, resource = job.result()
            totals.update(partial)
            targets.update(by_target)
            record(resource)
            progress.update(i)
            if i % 8 == 0 or i == len(pending):
                print(f"Grouped {i}/{len(pending)} form ranges", flush=True)
        progress.begin("Finish inventory")
        registry, resource = reference.result()
        record(resource)
    meta["scan_seconds"] = time.monotonic() - start
    meta["average_worker_cores"] = sum(meta["worker_cpu_seconds"].values()) / meta["scan_seconds"]
    return counts, totals, targets, registry


def revision(*args):
    result = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)
    return result.stdout.strip() if result.returncode == 0 else None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--db", type=Path, help="Existing immutable ChEMBL 37 SQLite database")
    inputs.add_argument("--archive", type=Path, help="Existing ChEMBL 37 SQLite .tar.gz")
    inputs.add_argument("--download", action="store_true", help="Fetch and verify on Kaggle")
    inputs.add_argument("--smoke", action="store_true", help="Offline synthetic test, no push")
    parser.add_argument(
        "--dry-run", action="store_true", help="Plan only, no network or data reads"
    )
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=4)
    parser.add_argument(
        "--work-dir", type=Path, default=Path(tempfile.gettempdir()) / "molcompat-37"
    )
    parser.add_argument("--sha256", type=str.lower, help="Expected SHA-256 of the supplied input")
    parser.add_argument("--run-id")
    parser.add_argument("--context", action="store_true", help="Within-assay and source audit")
    parser.add_argument("--push", action="store_true", help="Push only this completed run")
    parser.add_argument("--author-name")
    parser.add_argument("--author-email")
    args = parser.parse_args(argv)
    prefix = "context37-" if args.context else "chembl37-"
    if args.run_id is None:
        args.run_id = prefix + datetime.now(UTC).strftime("%Y%m%dT%H%M%S%fZ")
    if args.context != args.run_id.startswith("context37-"):
        parser.error("Use context37- IDs exclusively with --context")
    if bool(args.author_name) != bool(args.author_email):
        parser.error("--author-name and --author-email go together")
    if args.download and args.sha256 and args.sha256 != source.ARCHIVE_SHA256:
        parser.error("Expected the pinned ChEMBL 37 SHA-256 for --download")
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,80}", args.run_id):
        parser.error("Use a short alphanumeric run ID with optional '-' or '_'")
    if args.sha256 and not re.fullmatch("[0-9a-f]{64}", args.sha256):
        parser.error("Invalid SHA-256")
    if args.smoke and (args.push or args.sha256):
        parser.error("Smoke tests cannot push or use external input")
    if not (args.dry_run or args.smoke or args.db or args.archive or args.download):
        parser.error("Choose --download, --archive, --db or --smoke")
    work = args.work_dir.resolve()
    if work.is_relative_to((REPO / "results").resolve()):
        parser.error("Scratch data must stay outside results/")
    out = (REPO / "results/_smoke/002" if args.smoke else RESULTS) / args.run_id
    visible = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    print(f"ChEMBL 37 | CPU workers {args.jobs} | visible CPUs {visible} | GPU off", flush=True)
    if visible and visible < args.jobs:
        print("Warning: worker count exceeds CPU affinity. Check the notebook allocation.")
    if args.dry_run:
        ancestor = next(p for p in (work, *work.parents) if p.is_dir())
        print(f"Scratch {work} | free {shutil.disk_usage(ancestor).free / 2**30:.1f} GiB")
        default = "fixture" if args.smoke else source.BASE + source.ARCHIVE
        print(f"Input: {args.db or args.archive or default}")
        print(f"Output {out} | push {args.push}")
        return 0
    if args.push and revision("branch", "--show-current") != "main":
        parser.error("--push requires the checked out main branch")
    if out.exists():
        parser.error("Run ID already exists. Keep earlier results and choose a new ID.")
    work.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    meta = {
        "run_id": args.run_id,
        "audit": "context37" if args.context else "chembl37",
        "synthetic": args.smoke,
        "started_utc": datetime.now(UTC).isoformat(),
        "code_commit": revision("rev-parse", "HEAD"),
        "branch": revision("branch", "--show-current"),
        "jobs": args.jobs,
        "visible_cpus": visible,
        "python": sys.version.split()[0],
        "status": "running",
        "scripts": {p.name: source.checksum(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
    }

    def save():
        temp = out / "run.tmp"
        temp.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        temp.replace(out / "run.json")

    save()
    try:
        # SQLite spill files live with the other scratch files in worker processes.
        with Progress() as progress, tempfile.TemporaryDirectory(dir=work) as tmp:
            folder = Path(tmp)
            if args.smoke:
                path = folder / "synthetic.db"
                smoke_db(path)
                if args.context:
                    context_audit.extend_fixture(path)
            else:
                path, meta["input"] = source.prepare(args, work, folder, progress)
            meta["input_seconds"] = time.monotonic() - started
            save()
            old = os.environ.get("SQLITE_TMPDIR")
            os.environ["SQLITE_TMPDIR"] = tmp
            try:
                run = context_audit.scan if args.context else scan
                result = run(path, folder, args.jobs, meta, progress)
            finally:
                if old is None:
                    os.environ.pop("SQLITE_TMPDIR", None)
                else:
                    os.environ["SQLITE_TMPDIR"] = old
            progress.begin("Reconcile totals and write reports")
            if not args.smoke:
                registry = result[-1]
                mismatch = {k: registry[k] for k, n in RELEASE.items() if registry[k] != n}
                if mismatch:
                    meta["release_count_mismatch"] = mismatch
                    raise ValueError(f"Check ChEMBL 37 release totals: {mismatch}")
            if args.context:
                context_audit.report(out, path, *result, args.smoke, write_table)
            else:
                report(out, path, *result, args.smoke)
        outputs = sorted([*out.glob("*.csv"), out / "summary.md"])
        if len(outputs) != 7 or any(p.stat().st_size > 25 * 1024**2 for p in outputs):
            raise ValueError("Unexpected report count or oversized report")
        meta["outputs"] = {p.name: source.checksum(p) for p in outputs}
        meta["status"] = "complete"
    except BaseException as exc:
        meta.update(status="failed", error_type=type(exc).__name__)
        raise
    finally:
        meta["elapsed_seconds"] = time.monotonic() - started
        save()
    print((out / "summary.md").read_text(encoding="utf-8"))
    print(f"Completed {out} | mean worker cores {meta['average_worker_cores']:.2f}", flush=True)
    if args.push:
        identity = (
            ["--author-name", args.author_name, "--author-email", args.author_email]
            if args.author_name
            else []
        )
        return subprocess.call(
            [
                sys.executable,
                str(REPO / "scripts/kaggle_push_results.py"),
                "--results",
                out.relative_to(REPO).as_posix(),
                "--no-artifacts",
                *identity,
                "--message",
                f"results: ChEMBL 37 coverage audit {args.run_id}",
            ],
            cwd=REPO,
        )
    return 0


if __name__ == "__main__":
    sys.stdout.reconfigure(errors="backslashreplace")
    raise SystemExit(main())
