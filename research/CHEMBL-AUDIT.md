# ChEMBL 37 coverage audit on Kaggle

[Stage 002](stages/002-data-coverage.md) · [Decision](DECISIONS.md#t-02) · [Runner](../scripts/v2/audit_chembl.py) · [Return workflow](KAGGLE.md)

**2026-12-13 · [First successful return verified](reviews/002-chembl37-results.md)** · [code 99ab52e](https://github.com/omidiz/molecule/commit/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a) · [results 7c1b9ee](https://github.com/omidiz/molecule/commit/7c1b9ee48aafe0b4f713dab7afc64a5380070f9a). The [earlier validation failure](#version-check-recovery) was resolved. No rerun is pending. This guide describes a binding (B) and functional (F) coverage audit. No target, training set or model is selected.

**Historical job.** This page describes the first audit. The current [second audit](CONTEXT-AUDIT.md) uses its own job identity and shares the input and monitoring utilities.

## Notebook

Use the [fixed two-cell notebook](MolCompat-V2.ipynb) and [setup instructions](KAGGLE.md#fixed-v2-notebook). Cell 1 updates the repository. Cell 2 runs [scripts/kaggle_v2.py](../scripts/kaggle_v2.py). Use Python 3.11+ with Kaggle Secrets and Internet enabled. No package install, accelerator or V1 command is needed.

The entry point sets four workers and requests the official download. It runs the resource preview and smoke test before a new scan. It validates the completed files and invokes the push helper separately so that a transfer can be retried without repeating the audit. After a successful remote check the log ends with `RESULTS VERIFIED ON GITHUB` and the result link.

**Alternative inputs.** In the first launcher, a mounted input required changing `SOURCE` in the entry point. The current context job supports an [owner-attached copy of the exact archive](KAGGLE.md#chembl-37-download-recovery) with the same two cells. The underlying audit accepts `--db` with a complete immutable `chembl_37.db` or `--archive` with a release archive. The original archive digest is pinned. An explicit `--sha256` for a local file refers to that file's bytes. Without an expected digest for an expanded database the hash is recorded for provenance and remains unverified against an external digest.

## Live progress

The [fixed notebook](MolCompat-V2.ipynb) streams lines from the runner. The [reporter](../scripts/v2/audit_progress.py) was introduced after the first observed download at [b9a3bc5](https://github.com/omidiz/molecule/commit/b9a3bc57e9455f919b2a9b7a634291dd7d6fafb8). A completed audit is reused.

During long phases expect one line approximately every ten seconds, even while waiting for the server or a worker. Phase changes and completed units can produce additional lines. Example with illustrative values only.

```text
[00:03:00] Download | 1.500/5.368 GiB | 8.00 MiB/s | [##--------] 27.9% | Phase ETA 00:08:16 | Job CPU 1.2% | RAM 0.04 GiB PSS
```

- The clock measures elapsed time within the current monitor. The smoke test, audit and publication use separate clocks. Download, SHA-256 and extraction count transferred, hashed and expanded bytes respectively. Live speeds use the latest sampling interval. A completion line uses the phase average. A resumed download counts existing bytes toward progress but excludes them from speed. A full HTTP 200 response restarts from zero.
- ETA covers the current phase only. Projection and grouping use completed shards and form ranges and their average rate. Unequal work per partition and parallel completion bursts can shift these estimates. Missing size, zero transfer speed and phases without countable units give `--:--:--`. A 100% transfer still requires digest validation.
- Linux job CPU measures user and system CPU time over the sampling interval divided by elapsed time and visible CPUs. The scope is the reporting process and direct children. Short-lived processes can be missed. RAM is proportional memory (PSS), which apportions shared pages. If unavailable, the RSS sum may double-count shared pages. Inaccessible metrics show `n/a`. Notebook-wide readings can differ. These transient logs do not add a ninth file or change the scientific tables.

## Parallel download assessment

**Observed on 2026-12-13.** For the [official ChEMBL 37 release](https://chembl.gitbook.io/chembl-interface-documentation/downloads), a header-only HTTPS request for `chembl_37_sqlite.tar.gz` reported `Accept-Ranges: bytes`, a length of 5,764,252,857 bytes and ETag `"1579384b9-652ef0cfb83a4"`. A second HEAD with `Range: bytes=0-127` returned HTTP 206 and `Content-Range: bytes 0-127/5764252857`. No archive body was retrieved. Two simultaneous GET requests for ranges 0–394 and 395–789 of the small [checksums text](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/checksums.txt) both returned 206. Joining them reproduced the full 790-byte text exactly.

**Interpretation.** These responses support feasibility on this host. A ranged HEAD is only a server observation. [HTTP range semantics](https://www.rfc-editor.org/rfc/rfc9110.html#section-14.2) apply to GET. The checks do not establish throughput on Kaggle, a concurrency allowance for bulk transfers or a speed gain. No provider recommendation for a ChEMBL connection count was identified in the linked download guide.

**Current behavior.** Retain one resumable connection. Four CPU workers apply to SQL processing. A possible future Kaggle comparison would use one versus two bounded transfers under provider guidance, measure total elapsed time including retries and assembly, require matching validators and exact non-overlapping Content-Range values, and verify the pinned archive digest. Fall back to a single stream if range requests are ignored and back off if throttled. No parallel archive test was scheduled.

## Costs and execution

- The [EBI release directory](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/) lists the SQLite archive as 5.4G. The [release checksum](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/checksums.txt) is `33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281`. A partial transfer can resume when the server honors ranges. The verified archive remains cached in the work directory. Only the database member is expanded into a temporary directory.
- The fresh download check budgets 42 GiB of scratch space including the archive. Extraction checks the actual database member size plus 6 GiB for working files. An attached expanded database only needs the scratch allowance. Choose a sufficient temporary volume with `--work-dir` outside the repository. Do not publish the work directory. Disk use can exceed estimates during sorting.
- The [successful audit](reviews/002-chembl37-results.md#resources-observed) took 852.69 seconds, including 640.16 seconds of input preparation and 211.45 seconds of parallel scanning. Actual network throughput and peak system memory remain unknown. An interrupted scan cannot establish missing biological evidence.
- Four worker processes share a queue. Eight disjoint SQLite row ranges feed indexed local files. Then up to 128 form ranges bring every record of a form together across files. Counts of forms, form–target pairs and repeats are independent of the shard boundaries. SQLite auxiliary threads are disabled. The coordinator merges compact counts. No GPU is used. Network, decompression, verification, sorting, disk I/O and final merging can limit utilization.
- The manifest records per-process task CPU seconds, their sum divided by wall time for the parallel scan (`average_worker_cores`), maximum individual worker RSS on Linux, partition bytes and elapsed time. RSS includes mapped pages and is not the whole process tree's peak. A tiny smoke test mostly measures process startup.

## Reading the eight files

Each execution gets a new directory under `results/v2/002/`. Smoke tests use ignored `results/_smoke/002/` and cannot push. A supplied `--run-id` must be fresh. No per-molecule records or model outputs are returned.

| File | Meaning |
|---|---|
| `run.json` | Require `complete`, `synthetic=false`, code commit, script hashes, release, input digest, resource observations and seven output hashes. |
| `summary.md` | Counts by scope and unit, source credit and interpretation limits. |
| `coverage.csv` | Registry, SMILES presence, parent mappings, assays, targets, distinct assay documents, activity rows by class, repeat counts and form counts before and after target linkage. |
| `overlap.csv` | Exclusive B only, F only and both counts. Denominators are the union, B population and F population respectively. A blank rate means an empty denominator. |
| `target_coverage.csv` | By target and scope, counts of distinct forms, activities and pairs citing multiple documents. Only represented targets appear. |
| `endpoint_inventory.csv` | Activity counts by B/F, standardized endpoint, units and relation. Blank fields reflect missing metadata. |
| `quality.csv` | Overlapping diagnostic flags per class. These counts need not add to the total. |
| `exclusions.csv` | One first reason per activity or retained. Each class must reconcile to its own denominator. |

**Release checks.** Compare with the [official notes](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_release_notes.txt). The full input should have 2,921,148 compounds, 24,527,044 activities, 1,970,438 assays and 18,552 targets. These are provider totals. A mismatch stops publication. The runner also checks required fields against the [schema](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/schema_documentation.txt) and reconciles row counts across passes.

### Reading form overlap

The `raw_binding_forms`, `raw_functional_forms` and `raw_both_forms` counts require a form ID and allow a missing target. For each view below, the two `form` classes can overlap even when their targets differ. Split the `both` count in that row of `overlap.csv` into `*_same_target_forms` and `*_different_targets_only` from `coverage.csv`. A form with two shared targets contributes one to the first group and two to the corresponding `form_target` overlap. Dividing the pair count by the form count would give a misleading coverage rate.

### Three diagnostic views

1. **Linked** requires a non-null `molregno` and a target dictionary match. This broad view includes indirect, ambiguous and non-protein target assignments. Form counts allow B and F on different targets. Form–target counts require the same `tid`. Parent mappings are reported separately and never used to merge forms.
2. **Screened** additionally requires a document, no positive potential-duplicate flag, no validity concern other than manual validation, a named endpoint, numeric value, unit, equality relation and no upper bound. These choices illustrate attrition. They can remove informative censored or qualitative observations. Missing pChEMBL alone does not exclude an observation.
3. **Direct** restricts screened rows to single-protein assignments with ChEMBL confidence 9. See the [assay guide](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions). This view can lose useful functional systems. No view is a V2 eligibility rule.

Repeat groups share class, form, target, assay, endpoint and units among screened rows. Additional rows count entries beyond the first. Different values indicate numerical disagreement with no scientific tolerance imposed. Multiple documents and absence of a duplicate warning cannot prove independence. This scan does not reconcile distinct assay protocols, cell systems, timing, biological direction, pretraining exposure or V1 reuse. It cannot validate any score or establish C1–C3.

**Rights.** Attribute ChEMBL 37 to EMBL-EBI under its [provider notice](https://www.ebi.ac.uk/chembl/) and [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The report describes grouping and filtering. Preserve credit, changes and license with the released aggregates. No combined database is published.

## Recovery

### Version check recovery

The owner's log for `chembl37-20261213T060502591480Z` showed 28.387 GiB extracted and a stop during SQLite inspection at 00:12:48. The [previous check](https://github.com/omidiz/molecule/blob/5c4fc953519bff19b412b9fb9effcaecdff47a9b/scripts/v2/chembl_sql.py#L34-L36) required the entire VERSION table to contain one row. The [official release schema](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/schema_documentation.txt) explicitly includes package and ontology versions in that table. The [service status](https://www.ebi.ac.uk/chembl/api/data/status.json) reported `ChEMBL_37` on 2026-12-13. The log did not show the actual rows. A synthetic database with extra component rows reproduced the failure.

The [corrected check](../scripts/v2/chembl_sql.py) requires exactly one database release label matching the whole name and verifies that the version is 37. It ignores unrelated component names and rejects missing, conflicting or wrong database labels. The checksum, schema and four release-total checks still apply. The failed run never reached projection and establishes no coverage counts.

The [successful return](reviews/002-chembl37-results.md#verified-return) supersedes this retry instruction. For a future comparable failure, preserve the session and the failed manifest. After a code correction, cell 1 updates the checkout and cell 2 can start a new attempt. A cached archive in the same scratch directory is verified before reuse. The temporary SQLite copy is normally cleaned up on failure, so extraction repeats. No action is required for the completed run.

### Publication recovery

If only publication failed, keep the session and completed directory. After fixing the cause, retry cell 2. See [recovery conditions](KAGGLE.md#fixed-v2-notebook). If automatic recovery stops, inspect `git status --short --branch`, `git log -1 --oneline` and remote history. Avoid repeating a completed audit or overwriting local work. Verified results still require a separate interpretation.
