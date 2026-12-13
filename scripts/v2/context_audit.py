"""Orchestration and compact evidence tables for stage 002.5, option 2."""

import multiprocessing as mp
import sqlite3
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import closing

import chembl_sql as sql
import context_sql as ctx


def extend_fixture(path):
    with closing(sql.connect(path)) as db:
        db.executescript("""
            ALTER TABLE assays ADD COLUMN src_id;
            ALTER TABLE assays ADD COLUMN variant_id;
            ALTER TABLE assays ADD COLUMN assay_tax_id;
            ALTER TABLE assays ADD COLUMN cell_id;
            ALTER TABLE assays ADD COLUMN tissue_id;
            ALTER TABLE assays ADD COLUMN bao_format;
            ALTER TABLE assays ADD COLUMN assay_group;
            INSERT INTO assays(assay_id,assay_type,tid,doc_id,confidence_score)
                VALUES (6,'B',1,22,9),(7,'F',1,21,9);
            UPDATE assays SET src_id=1,variant_id=-1;
            ALTER TABLE activities ADD COLUMN relation;
            ALTER TABLE activities ADD COLUMN upper_value;
            ALTER TABLE activities ADD COLUMN text_value;
            ALTER TABLE activities ADD COLUMN standard_text_value;
            ALTER TABLE activities ADD COLUMN action_type;
            ALTER TABLE activities ADD COLUMN activity_comment;
            ALTER TABLE activities ADD COLUMN toid;
            ALTER TABLE activities ADD COLUMN doc_id;
            ALTER TABLE activities ADD COLUMN src_id;
            ALTER TABLE activities ADD COLUMN record_id;
            INSERT INTO activities(activity_id,molregno,assay_id,standard_type,standard_value,
                standard_units,standard_relation) VALUES
                (13,1,6,'Ki',1,'nM','='),(14,3,7,'Effect',2,'%','='),
                (15,2,2,'Effect',2,'%','='),(16,2,2,'Effect',3,'%',NULL),
                (17,2,1,'Ki',1,'uM','='),(18,2,3,'Effect',4,'%','=');
            UPDATE activities SET relation='=',record_id=1,src_id=1,
                doc_id=(SELECT doc_id FROM assays s WHERE s.assay_id=activities.assay_id);
            UPDATE activities SET doc_id=22,src_id=2 WHERE activity_id=1;
            UPDATE activities SET text_value='unknown' WHERE activity_id=16;
            CREATE TABLE compound_records(record_id INTEGER PRIMARY KEY,doc_id,src_id);
            INSERT INTO compound_records VALUES(1,21,1);
            CREATE TABLE docs(doc_id INTEGER PRIMARY KEY,doc_type,year,pubmed_id,doi,patent_id);
            INSERT INTO docs VALUES(21,'A',2020,1,NULL,NULL),(22,'A',2021,2,NULL,NULL);
            CREATE TABLE assay_parameters(assay_id);
            INSERT INTO assay_parameters VALUES(1),(1);
            CREATE TABLE activity_properties(activity_id,type,relation,value,units,
                text_value,result_flag);
            INSERT INTO activity_properties VALUES(1,'time','=',2,'h',NULL,0),
                (1,'time','=',2,'h',NULL,0),(1,'slope','=',1,NULL,NULL,1),
                (3,'time','=',3,'h',NULL,0),(8,'slope','=',9,NULL,NULL,1);
        """)


def merge(counter, key, values):
    if key in counter:
        values = tuple(a + b for a, b in zip(counter[key], values, strict=True))
    counter[key] = values


def scan(path, folder, jobs, meta, progress):
    progress.begin("Check ChEMBL 37 and prepare context indices")
    version, low, high = sql.inspect_db(path)
    meta.update(version=version, sqlite=sqlite3.sqlite_version, worker_cpu_seconds={})
    start = time.monotonic()

    def record(data):
        pid, seconds, peak = data
        cpu = meta["worker_cpu_seconds"]
        cpu[str(pid)] = cpu.get(str(pid), 0) + seconds
        if peak is not None:
            meta["max_single_worker_rss_kib"] = max(peak, meta.get("max_single_worker_rss_kib", 0))

    metadata, relations, docs, context = {}, {}, Counter(), {}
    coverage, shared, limits = [], [], []
    ranges = sql.ranges(low, high, 8)
    shards = [folder / f"part{i}.db" for i in range(len(ranges))]
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("spawn")) as pool:
        inventory = pool.submit(sql.inventory, path)
        indices = [
            pool.submit(ctx.index_context, path, folder / table, table)
            for table in ("activity_properties", "assay_parameters")
        ]
        for job in as_completed(indices):
            record(job.result())
        progress.begin("Link and reconcile B/F observations", len(shards), "shards")
        pending = [
            pool.submit(ctx.project, path, folder, shard, bounds)
            for shard, bounds in zip(shards, ranges, strict=True)
        ]
        meta["scanned_bf_rows"] = 0
        for i, job in enumerate(as_completed(pending), 1):
            n, fields, counts, documents, bounds, resource = job.result()
            record(resource)
            meta["scanned_bf_rows"] += n
            if bounds[0] is not None:
                limits.extend(bounds)
            for tier, kind, target, confidence, *values in fields:
                for view in ctx.VIEWS[: tier + 1]:
                    merge(metadata, (view, kind, target, confidence), values)
            for row in counts:
                merge(relations, row[:6], row[6:])
            for tier, kind, src, dtype, doc, n in documents:
                for view in ctx.VIEWS[: tier + 1]:
                    docs[view, kind, src, dtype, doc] += n
            progress.update(i)
        del pending
        parts = sql.ranges(min(limits), max(limits), 128) if limits else []
        progress.begin("Within-assay and document coverage", len(parts), "target ranges")
        pending = [pool.submit(ctx.regroup, shards, bounds) for bounds in parts]
        for i, job in enumerate(as_completed(pending), 1):
            results, resource = job.result()
            record(resource)
            for view, (targets, groups, links) in results.items():
                coverage.extend((view, *row) for row in targets)
                shared.extend((view, *row) for row in links)
                for row in groups:
                    merge(context, (view, *row[:3]), row[3:])
            progress.update(i)
        registry, resource = inventory.result()
        record(resource)
    meta["scan_seconds"] = time.monotonic() - start
    meta["average_worker_cores"] = sum(meta["worker_cpu_seconds"].values()) / meta["scan_seconds"]
    return metadata, relations, docs, context, coverage, shared, registry


def source_rows(docs):
    totals = defaultdict(lambda: [0, 0, 0, 0])
    for (view, kind, src, dtype, doc), n in docs.items():
        row = totals[view, kind, src, dtype]
        row[0] += n
        if doc is None:
            row[1] += n
        else:
            row[2] += 1
            row[3] = max(row[3], n)
    return totals


def check(metadata, relations, sources, context, coverage, shared, synthetic):
    rows, retained, groups, linked, origins = (Counter() for _ in range(5))
    for (view, kind, *_), values in metadata.items():
        rows[view, kind] += values[0]
    for (kind, _, _, _, _, reason), values in relations.items():
        retained["before", kind] += values[0]
        if reason == "retained":
            retained["screened", kind] += values[0]
    for (view, kind, *_), values in sources.items():
        origins[view, kind] += values[0]
    for (view, kind, *_), (n, _, multi, none, some, full, varied) in context.items():
        if multi != none + some + full or varied > some + full:
            raise ValueError("Invalid condition counts")
        groups[view, kind] += n
    for view, _, kind, n, *_ in coverage:
        linked[view, kind] += n
    if (
        origins != rows
        or groups != linked
        or any(n != rows[k] for k, n in linked.items())
        or any(n != retained[k] for k, n in rows.items() if k[0] != "direct")
        or any(n != linked[k] for k, n in rows.items() if k[0] != "before")
        or any(n != sum(parts) for _, _, n, *parts in shared)
    ):
        raise ValueError("Inconsistent report denominators")
    # Independent reference totals from the first return, or the tiny smoke fixture.
    actual = [
        rows["before", "B"],
        rows["before", "F"],
        rows["screened", "B"],
        rows["screened", "F"],
        rows["direct", "B"] + rows["direct", "F"],
    ]
    for scope in ("screened", "direct"):
        actual.extend(
            [
                len({r[1] for r in coverage if r[0] == scope}),
                sum(r[2] for r in shared if r[0] == scope),
            ]
        )
    expected = (
        [7, 10, 6, 5, 9, 2, 3, 1, 3]
        if synthetic
        else [6991509, 14548869, 3187917, 6760775, 3130330, 15089, 83299, 7961, 46845]
    )
    if not synthetic:
        for kind in "BF":
            direct = [r for r in coverage if r[0] == "direct" and r[2] == kind]
            actual.extend([sum(r[4] for r in direct), sum(r[4] >= 2 for r in direct)])
        actual.append(sum(v[0] for k, v in relations.items() if k[0] == "F" and k[4] == "blank"))
        expected.extend([1519203, 6115, 996268, 1200, 6266525])
    if actual != expected:
        raise ValueError(f"Check context reference counts {actual} against {expected}")


def report(
    out, path, metadata, relations, docs, context, coverage, shared, registry, synthetic, write
):
    sources = source_rows(docs)
    check(metadata, relations, sources, context, coverage, shared, synthetic)
    with closing(sql.connect(sql.readonly(path))) as db:
        targets = {
            tid: (name, category)
            for tid, name, category in db.execute(
                "SELECT tid,chembl_id,target_type FROM target_dictionary"
            )
        }
    for name, header, data in (
        ("metadata", "view class target_type confidence rows " + " ".join(ctx.FIELDS), metadata),
        (
            "relations",
            "class assay_src_id standard_type original standard first_reason rows "
            "original_upper standard_upper has_text numeric_standard raw_relation_diff",
            relations,
        ),
        (
            "sources",
            "view class assay_src_id doc_type rows missing_doc documents top_doc_rows",
            sources,
        ),
        (
            "context",
            "view class standard_type units rows groups multi_groups no_conditions "
            "partial_conditions full_conditions varying_signatures",
            context,
        ),
    ):
        write(out, name, header, ((*key, *values) for key, values in sorted(data.items())))
    write(
        out,
        "assay_coverage",
        "view target_chembl_id target_type class rows forms assays "
        "groups multi_assays multi_groups quantities recurring_quantities recurring_forms",
        ((view, *targets[tid], *row) for view, tid, *row in sorted(coverage)),
    )
    write(
        out,
        "provenance",
        "view target_chembl_id target_type shared single_doc multiple_with_common disjoint_docs",
        ((view, *targets[tid], *row) for view, tid, *row in sorted(shared)),
    )
    lines = [
        "# ChEMBL 37 | Within-assay coverage and provenance",
        "",
        "Synthetic fixture only."
        if synthetic
        else "Derived counts from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, "
        "[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).",
        "",
        "| View | Class | Targets with ≥2 forms | With ≥2 in one assay and quantity |",
        "|---|---|---:|---:|",
    ]
    for view in ("direct", "screened"):
        for kind in "BF":
            eligible = [r for r in coverage if r[0] == view and r[2] == kind and r[4] >= 2]
            count = sum(r[8] > 0 for r in eligible)
            lines.append(f"| {view} | {kind} | {len(eligible):,} | {count:,} |")
    lines.extend(
        [
            "",
            "The before view includes all B/F rows in relations, metadata and sources. "
            "Screened includes direct. Quantities use standardized type and unit. "
            "Document recurrence does not establish independent experiments. "
            "No form pairs were enumerated. See research/CONTEXT-AUDIT.md.",
        ]
    )
    (out / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
