"""Two parallel passes over ChEMBL 37. Only aggregate counts leave the scratch area."""

import os
import re
import sqlite3
import time
from collections import Counter
from contextlib import closing

REQUIRED = {
    "activities": "activity_id molregno assay_id standard_type standard_value standard_units "
    "standard_relation standard_upper_value data_validity_comment "
    "potential_duplicate pchembl_value",
    "assays": "assay_id assay_type tid doc_id confidence_score",
    "target_dictionary": "tid chembl_id target_type",
    "compound_structures": "molregno canonical_smiles",
    "molecule_dictionary": "molregno",
    "molecule_hierarchy": "molregno parent_molregno",
    "version": "name",
}


def readonly(path):
    return path.resolve().as_uri() + "?mode=ro&immutable=1"


def inspect_db(path):
    with closing(sqlite3.connect(readonly(path), uri=True)) as db:
        for table, names in REQUIRED.items():
            present = {row[1].lower() for row in db.execute(f"PRAGMA table_info({table})")}
            missing = set(names.split()) - present
            if missing:
                raise ValueError(f"{table} missing fields: {sorted(missing)}")
        # VERSION also lists associated packages and ontologies. Only full
        # database release names identify the SQLite dump being scanned.
        versions = [str(row[0]).strip() for row in db.execute("SELECT name FROM version")]
        releases = []
        for name in versions:
            match = re.fullmatch(r"chembl[_ -]?([0-9]+)", name, re.I)
            if match:
                releases.append(match)
        if len(releases) != 1 or releases[0][1] != "37":
            labels = [match[0] for match in releases] or versions
            raise ValueError(
                "Expected exactly one ChEMBL 37 release in version.name. "
                f"Found {len(releases)} database labels in {len(versions)} rows. "
                f"Sample: {[name[:50] for name in labels[:5]]!r}"
            )
        low = db.execute("SELECT min(rowid) FROM activities").fetchone()[0]
        high = db.execute("SELECT max(rowid) FROM activities").fetchone()[0]
        if low is None:
            raise ValueError("Empty activities table")
        return releases[0][0], low, high


def ranges(low, high, n):
    step = max(1, (high - low + n) // n)
    return [(x, min(high, x + step - 1)) for x in range(low, high + 1, step)]


def connect(path=":memory:"):
    db = sqlite3.connect(path, uri=True)
    db.executescript("""
        PRAGMA threads=0;
        PRAGMA temp_store=FILE;
        PRAGMA cache_size=-32768;
        PRAGMA trusted_schema=OFF;
    """)
    return db


def attach(db, name, path):
    db.execute(f"ATTACH DATABASE ? AS {name}", (readonly(path),))
    db.execute(f"PRAGMA {name}.cache_size=-16384")
    db.execute(f"PRAGMA {name}.mmap_size=536870912")


def usage(start):
    try:
        import resource

        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except ImportError:
        rss = None
    return os.getpid(), time.process_time() - start, rss


def inventory(source):
    start = time.process_time()
    queries = {
        "activity_rows": "SELECT count(*) FROM activities",
        "registered_forms": "SELECT count(*) FROM molecule_dictionary",
        "forms_with_smiles": "SELECT count(*) FROM compound_structures "
        "WHERE nullif(trim(canonical_smiles),'') IS NOT NULL",
        "distinct_parent_ids": "SELECT count(DISTINCT parent_molregno) FROM molecule_hierarchy",
        "mapped_forms": "SELECT count(*) FROM molecule_hierarchy WHERE parent_molregno IS NOT NULL",
        "target_records": "SELECT count(*) FROM target_dictionary",
        "assays": "SELECT count(*) FROM assays",
        "assay_documents": "SELECT count(DISTINCT doc_id) FROM assays",
    }
    with closing(sqlite3.connect(readonly(source), uri=True)) as db:
        counts = {k: db.execute(q).fetchone()[0] for k, q in queries.items()}
    return counts, usage(start)


# Flags are descriptive. The ordered exclusions define one sensitivity analysis.
EXCLUSIONS = {
    "missing_form": "m IS NULL",
    "missing_target": "tid IS NULL",
    "missing_document": "doc IS NULL",
    "duplicate_flag": "dup = 1",
    "validity_concern": "validity IS NOT NULL AND validity <> 'Manually validated'",
    "missing_endpoint": "endpoint IS NULL",
    "non_numeric": "typeof(value) NOT IN ('real','integer')",
    "missing_unit": "unit IS NULL",
    "not_equality": "coalesce(rel,'') <> '='",
    "interval": "upper_value IS NOT NULL",
}
FLAGS = {
    **EXCLUSIONS,
    "missing_pchembl": "p IS NULL",
    "confidence_unknown": "confidence IS NULL",
    "direct_single_protein": "confidence = 9 AND protein = 1",
}
REASONS = tuple(EXCLUSIONS)
CASE = (
    "CASE "
    + " ".join(f"WHEN {FLAGS[key]} THEN '{key}'" for key in REASONS)
    + " ELSE 'retained' END"
)


def project(source, shard, bounds):
    """Scan disjoint physical ranges once. Keep null keys in the loss accounting."""
    start = time.process_time()
    with closing(connect(shard)) as db:
        attach(db, "src", source)
        db.execute("PRAGMA src.cache_size=-131072")
        db.execute(
            f"""
            CREATE TABLE facts AS
            SELECT *, {CASE} AS reason FROM (
            SELECT a.molregno m, a.assay_id assay, coalesce(s.assay_type,'?') kind,
                t.tid, s.doc_id doc, s.confidence_score confidence,
                t.target_type = 'SINGLE PROTEIN' protein,
                nullif(trim(a.standard_type),'') endpoint,
                nullif(trim(a.standard_units),'') unit, a.standard_relation rel,
                a.standard_value value, a.standard_upper_value upper_value,
                a.pchembl_value p, a.potential_duplicate dup,
                nullif(trim(a.data_validity_comment),'') validity
            FROM src.activities a
            LEFT JOIN src.assays s ON s.assay_id=a.assay_id
            LEFT JOIN src.target_dictionary t ON t.tid=s.tid
            WHERE a.rowid BETWEEN ? AND ?)
        """,
            bounds,
        )
        classes = dict(db.execute("SELECT kind, count(*) FROM facts GROUP BY kind"))
        db.execute("DELETE FROM facts WHERE kind NOT IN ('B','F')")
        db.execute("CREATE INDEX by_form ON facts(m)")
        db.commit()
        errors = {
            (k, r): n
            for k, r, n in db.execute("SELECT kind,reason,count(*) FROM facts GROUP BY kind,reason")
        }
        sums = ",".join(f"sum(CASE WHEN {expr} THEN 1 ELSE 0 END)" for expr in FLAGS.values())
        quality = {}
        for k, *nums in db.execute(f"SELECT kind,{sums} FROM facts GROUP BY kind"):
            quality.update({(k, key): n for key, n in zip(FLAGS, nums, strict=True)})
        endpoints = {
            (k, e, u, r): n
            for k, e, u, r, n in db.execute("""
            SELECT kind,coalesce(endpoint,''),coalesce(unit,''),coalesce(rel,''),count(*)
            FROM facts GROUP BY 1,2,3,4
        """)
        }
        low, high = db.execute("SELECT min(m),max(m) FROM facts").fetchone()
    return (classes, errors, quality, endpoints), (low, high), usage(start)


def regroup(shards, bounds):
    """An entire form (including all its targets and repeats) belongs to one task."""
    start = time.process_time()
    totals, targets = Counter(), Counter()
    with closing(connect()) as db:
        parts = []
        for i, path in enumerate(shards):
            attach(db, f"s{i}", path)
            parts.append(f"SELECT * FROM s{i}.facts WHERE m BETWEEN :low AND :high")
        db.execute(
            "CREATE TEMP TABLE batch AS " + " UNION ALL ".join(parts),
            {"low": bounds[0], "high": bounds[1]},
        )
        totals["partition_rows"] = db.execute("SELECT count(*) FROM batch").fetchone()[0]
        # A form with a missing target still contributes to the raw class inventory.
        for b, f, n in db.execute("""
            SELECT b,f,count(*) FROM (
                SELECT m,max(kind='B') b,max(kind='F') f FROM batch GROUP BY m
            ) GROUP BY b,f
        """):
            totals["raw_binding_forms"] += b * n
            totals["raw_functional_forms"] += f * n
            totals["raw_both_forms"] += b * f * n
        # Count repeated records within the same assay, endpoint and units.
        groups = db.execute("""
            SELECT kind,count(*),sum(n-1),sum(lo<>hi) FROM (
                SELECT kind,count(*) n,min(value) lo,max(value) hi FROM batch
                WHERE reason='retained' GROUP BY kind,m,tid,assay,endpoint,unit
                HAVING count(*)>1
            ) GROUP BY kind
        """)
        for kind, n, extra, different in groups:
            totals[kind, "repeat_groups"] += n
            totals[kind, "additional_rows"] += extra
            totals[kind, "different_values"] += different
        for scope, condition in (
            ("linked", "tid IS NOT NULL"),
            ("screened", "reason='retained'"),
            ("direct", "reason='retained' AND confidence=9 AND protein=1"),
        ):
            db.execute(f"""
                CREATE TEMP TABLE pairs AS SELECT m,tid,
                    max(kind='B') b, max(kind='F') f, count(*) n,
                    count(DISTINCT doc) docs
                FROM batch WHERE {condition} GROUP BY m,tid
            """)
            for tid, b, f, n, rows, multi in db.execute("""
                SELECT tid,b,f,count(*),sum(n),sum(docs>1) FROM pairs GROUP BY tid,b,f
            """):
                state = "both" if b and f else ("binding_only" if b else "functional_only")
                targets[scope, tid, state] += n
                targets[scope, tid, "rows"] += rows
                targets[scope, tid, "multiple_documents"] += multi
                totals[scope, "form_target", state] += n
            for b, f, n, multi, shared in db.execute("""
                SELECT b,f,count(*),sum(t>1),sum(shared) FROM (
                    SELECT m,max(b) b,max(f) f,count(*) t,max(b AND f) shared
                    FROM pairs GROUP BY m
                ) GROUP BY b,f
            """):
                state = "both" if b and f else ("binding_only" if b else "functional_only")
                totals[scope, "form", state] += n
                totals[scope, "multi_target_forms"] += multi
                totals[scope, "same_target_forms"] += shared
            db.execute("DROP TABLE pairs")
    return totals, targets, usage(start)
