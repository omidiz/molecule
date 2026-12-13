"""Scratch-only SQLite work for the second descriptive ChEMBL 37 audit."""

import time
from contextlib import closing

import chembl_sql as sql

VIEWS = ("before", "screened", "direct")


def index_context(source, path, table):
    """Collapse child rows before joining. Never group observations by a dependent result."""
    start = time.process_time()
    with closing(sql.connect(path)) as db:
        sql.attach(db, "src", source)
        if table == "assay_parameters":
            db.executescript("""
                CREATE TABLE params(assay INTEGER PRIMARY KEY);
                INSERT INTO params SELECT DISTINCT assay_id FROM src.assay_parameters
                WHERE assay_id IS NOT NULL;
            """)
        else:
            db.executescript("""
                CREATE TABLE props(id INTEGER PRIMARY KEY, signature TEXT, dependent INTEGER);
                INSERT INTO props
                SELECT activity_id, group_concat(token,'|'), max(dependent) FROM (
                    SELECT DISTINCT activity_id, result_flag=1 dependent,
                        CASE WHEN result_flag=0 AND
                            (value IS NOT NULL OR nullif(trim(text_value),'') IS NOT NULL)
                        THEN quote(type)||','||quote(relation)||','||quote(value)||','||
                            quote(units)||','||quote(text_value) END token
                    FROM src.activity_properties WHERE activity_id IS NOT NULL
                    ORDER BY activity_id, token
                ) GROUP BY activity_id;
            """)
    return sql.usage(start)


# Every indicator here counts activity rows, even for an assay-level field.
FIELDS = {
    "assay_doc_missing": "doc IS NULL",
    "activity_doc_unknown": "doc IS NULL OR adoc IS NULL",
    "activity_doc_diff": "adoc<>doc",
    "record_doc_unknown": "doc IS NULL OR rdoc IS NULL",
    "record_doc_diff": "rdoc<>doc",
    "activity_src_unknown": "src IS NULL OR asrc IS NULL",
    "activity_src_diff": "asrc<>src",
    "record_src_unknown": "src IS NULL OR rsrc IS NULL",
    "record_src_diff": "rsrc<>src",
    "doc_link": "linked IS NOT NULL",
    "doi": "has_doi",
    "pubmed": "pmid IS NOT NULL",
    "patent": "has_patent",
    "year": "yr IS NOT NULL",
    "assay_tax": "tax IS NOT NULL",
    "cell": "cell IS NOT NULL",
    "tissue": "tissue IS NOT NULL",
    "format": "has_format",
    "variant_unclassified": "variant=-1",
    "variant_assigned": "variant IS NOT NULL AND variant<>-1",
    "assay_group": "has_group",
    "parameters": "parameterized",
    "properties": "has_props",
    "condition_values": "signature IS NOT NULL",
    "dependent_result": "dependent",
    "toid": "occasion IS NOT NULL",
    "action": "has_action",
    "comment": "has_comment",
    "duplicate_flag": "dup=1",
    "validity_comment": "validity IS NOT NULL",
}


def relation(column):
    return f"""CASE WHEN nullif(trim({column}),'') IS NULL THEN 'blank'
        WHEN {column} IN ('=','<','>','<=','>=','~') THEN {column} ELSE 'other' END"""


def project(source, folder, shard, bounds):
    start = time.process_time()
    with closing(sql.connect(shard)) as db:
        sql.attach(db, "src", source)
        sql.attach(db, "ap", folder / "activity_properties")
        sql.attach(db, "sp", folder / "assay_parameters")
        db.execute("PRAGMA src.cache_size=-131072")
        db.execute(
            f"""
            CREATE TEMP TABLE observations AS
            SELECT *, CASE WHEN reason<>'retained' THEN 0
                WHEN protein AND confidence=9 THEN 2 ELSE 1 END tier
            FROM (SELECT *, {sql.CASE} reason FROM (
            SELECT a.activity_id id,a.molregno m,a.assay_id assay,s.assay_type kind,
                t.tid,s.doc_id doc,s.confidence_score confidence,t.target_type target_type,
                t.target_type='SINGLE PROTEIN' protein,nullif(trim(a.standard_type),'') endpoint,
                nullif(trim(a.standard_units),'') unit,a.standard_relation rel,
                a.standard_value value,a.standard_upper_value upper_value,
                a.potential_duplicate dup,nullif(trim(a.data_validity_comment),'') validity,
                a.relation original,a.upper_value original_upper,
                coalesce(nullif(trim(a.text_value),''),nullif(trim(a.standard_text_value),''))
                    IS NOT NULL has_text,
                a.doc_id adoc,r.doc_id rdoc,s.src_id src,a.src_id asrc,r.src_id rsrc,
                d.doc_id linked,d.doc_type dtype,d.year yr,d.pubmed_id pmid,
                nullif(trim(d.doi),'') IS NOT NULL has_doi,
                nullif(trim(d.patent_id),'') IS NOT NULL has_patent,
                s.assay_tax_id tax,s.cell_id cell,s.tissue_id tissue,s.variant_id variant,
                nullif(trim(s.bao_format),'') IS NOT NULL has_format,
                nullif(trim(s.assay_group),'') IS NOT NULL has_group,
                a.toid occasion,nullif(trim(a.action_type),'') IS NOT NULL has_action,
                nullif(trim(a.activity_comment),'') IS NOT NULL has_comment,
                p.signature,p.dependent,p.id IS NOT NULL has_props,
                q.assay IS NOT NULL parameterized
            FROM src.activities a CROSS JOIN src.assays s ON s.assay_id=a.assay_id
            LEFT JOIN src.target_dictionary t ON t.tid=s.tid
            LEFT JOIN src.compound_records r ON r.record_id=a.record_id
            LEFT JOIN src.docs d ON d.doc_id=s.doc_id
            LEFT JOIN ap.props p ON p.id=a.activity_id
            LEFT JOIN sp.params q ON q.assay=a.assay_id
            WHERE a.rowid BETWEEN ? AND ? AND s.assay_type IN ('B','F')))
        """,
            bounds,
        )
        expected = db.execute(
            """
            SELECT count(*) FROM src.activities a WHERE a.rowid BETWEEN ? AND ?
            AND EXISTS (SELECT 1 FROM src.assays s WHERE s.assay_id=a.assay_id
                        AND s.assay_type IN ('B','F'))
        """,
            bounds,
        ).fetchone()[0]
        if db.execute("SELECT count(*) FROM observations").fetchone()[0] != expected:
            raise ValueError("Activity count changed across context joins")
        sums = ",".join(f"sum(CASE WHEN {expr} THEN 1 ELSE 0 END)" for expr in FIELDS.values())
        metadata = db.execute(f"""
            SELECT tier,kind,coalesce(target_type,''),coalesce(cast(confidence AS TEXT),''),
                count(*),{sums} FROM observations GROUP BY 1,2,3,4
        """).fetchall()
        relations = db.execute(f"""
            SELECT kind,coalesce(cast(src AS TEXT),''),coalesce(endpoint,''),
                {relation("original")},{relation("rel")},reason,count(*),
                sum(original_upper IS NOT NULL),sum(upper_value IS NOT NULL),sum(has_text),
                sum(typeof(value) IN ('integer','real')),
                sum(original IS NOT NULL AND rel IS NOT NULL AND original<>rel)
            FROM observations GROUP BY 1,2,3,4,5,6
        """).fetchall()
        docs = db.execute("""
            SELECT tier,kind,coalesce(cast(src AS TEXT),''),coalesce(dtype,''),doc,count(*)
            FROM observations GROUP BY 1,2,3,4,5
        """).fetchall()
        db.executescript("""
            CREATE TABLE facts AS SELECT tid,kind,m,assay,doc,endpoint,unit,tier,signature
            FROM observations WHERE tier>0;
            CREATE INDEX by_target ON facts(tid);
        """)
        limits = db.execute("SELECT min(tid),max(tid) FROM facts").fetchone()
    return expected, metadata, relations, docs, limits, sql.usage(start)


def summarize(db):
    """All rows for each target meet here, including repeats across physical shards."""
    db.executescript("""
        CREATE TEMP TABLE groups_by_assay AS
        SELECT tid,kind,assay,endpoint,unit,count(*) n,count(DISTINCT m) forms,
            count(signature) observed,count(DISTINCT signature) patterns
        FROM local GROUP BY tid,kind,assay,endpoint,unit;
        CREATE TEMP TABLE quantities AS
        SELECT tid,kind,m,endpoint,unit,count(DISTINCT doc) documents
        FROM local GROUP BY tid,kind,m,endpoint,unit;
    """)
    coverage = db.execute("""
        WITH candidates AS (
            SELECT tid,kind,count(*) groups_n,sum(forms>=2) multi,
                count(DISTINCT assay) assays,
                count(DISTINCT CASE WHEN forms>=2 THEN assay END) multi_assays,sum(n) activities
            FROM groups_by_assay GROUP BY tid,kind
        ), recurrence AS (
            SELECT tid,kind,count(DISTINCT m) forms,count(*) quantities,
                sum(documents>=2) recurring_quantities,
                count(DISTINCT CASE WHEN documents>=2 THEN m END) recurring_forms
            FROM quantities GROUP BY tid,kind
        )
        SELECT tid,kind,activities,forms,assays,groups_n,multi_assays,multi,quantities,
            recurring_quantities,recurring_forms FROM candidates JOIN recurrence USING(tid,kind)
    """).fetchall()
    context = db.execute("""
        SELECT kind,endpoint,unit,sum(n),count(*),sum(forms>=2),
            sum(forms>=2 AND observed=0),sum(forms>=2 AND observed BETWEEN 1 AND n-1),
            sum(forms>=2 AND observed=n),sum(forms>=2 AND patterns>1)
        FROM groups_by_assay GROUP BY kind,endpoint,unit
    """).fetchall()
    provenance = db.execute("""
        WITH mentions AS (
            SELECT tid,m,doc,max(kind='B') b,max(kind='F') f
            FROM local GROUP BY tid,m,doc
        ), shared AS (
            SELECT tid,m,count(*) documents,max(b AND f) common
            FROM mentions GROUP BY tid,m HAVING max(b) AND max(f)
        )
        SELECT tid,count(*),sum(documents=1),sum(documents>1 AND common),
            sum(common=0) FROM shared GROUP BY tid
    """).fetchall()
    db.executescript("DROP TABLE groups_by_assay; DROP TABLE quantities;")
    return coverage, context, provenance


def regroup(shards, bounds):
    start = time.process_time()
    results = {}
    with closing(sql.connect()) as db:
        for i, path in enumerate(shards):
            sql.attach(db, f"s{i}", path)
        query = " UNION ALL ".join(
            f"SELECT * FROM s{i}.facts WHERE tid BETWEEN ? AND ?" for i in range(len(shards))
        )
        db.execute("CREATE TEMP TABLE local AS " + query, bounds * len(shards))
        results["screened"] = summarize(db)
        db.execute("DELETE FROM local WHERE tier<2")
        results["direct"] = summarize(db)
    return results, sql.usage(start)
