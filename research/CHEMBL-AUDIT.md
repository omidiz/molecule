# ChEMBL 37 coverage audit on Kaggle

[Stage 002](stages/002-data-coverage.md) · [Decision](DECISIONS.md#t-02) · [Runner](../scripts/v2/audit_chembl.py) · [Return workflow](KAGGLE.md)

**2026-12-13 · Ready for the first notebook run.** Count binding (B) and functional (F) observations within one release. Determine how often the same registered form has both classes on the same target, how many forms have several targets, and which records would be lost under explicit quality checks. No target, training set or model is selected.

## Notebook

Use the repository root on the checked-out `main` branch. Preserve any pending local results before updating. This standalone runner uses Python 3.11+ and the standard library. No package install, accelerator or V1 command is needed. First check the branch, working tree, temporary disk and a tiny synthetic end-to-end run.

```python
import subprocess
import sys


def checked(*args):
    subprocess.run(args, check=True)


checked("git", "branch", "--show-current")
checked("git", "status", "--short")
checked("git", "pull", "--ff-only", "origin", "main")
checked("git", "rev-parse", "HEAD")
audit = [sys.executable, "-u", "scripts/v2/audit_chembl.py", "--jobs", "4"]
checked(*audit, "--download", "--dry-run")
checked(*audit, "--smoke")
```

With internet enabled and enough space, the following cell retrieves the official archive, verifies its SHA-256, runs the audit and returns only this run's compact results. Attach `GITHUB_TOKEN` through Kaggle Secrets. Omit `--push` to inspect the results before any transfer. If Git has no identity, supply `--author-name` and `--author-email` together with the owner's preferred commit identity.

```python
checked(*audit, "--download", "--push")
```

**Alternative inputs.** Choose one source per execution. Substitute `"--db", str(db_path)` for `"--download"` to read an existing complete, immutable `chembl_37.db` under Kaggle Inputs. Use `"--archive", str(archive_path)` for an attached release archive. Set the path variable to the actual attached file. The original archive digest is pinned. An explicit `--sha256` for a local file refers to that file's bytes. Without an expected digest for an expanded database the hash is recorded for provenance and remains unverified against an external digest.

## Costs and execution

- The [EBI release directory](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/) lists the SQLite archive as 5.4G. The [release checksum](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/checksums.txt) is `33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281`. A partial transfer can resume when the server honors ranges. The verified archive remains cached in the work directory. Only the database member is expanded into a temporary directory.
- The fresh download check budgets 42 GiB of scratch space including the archive. Extraction checks the actual database member size plus 6 GiB for working files. An attached expanded database only needs the scratch allowance. Choose a sufficient temporary volume with `--work-dir` outside the repository. Do not publish the work directory. Disk use can exceed estimates during sorting.
- At an illustrative 10 MiB/s the archive transfer alone would take roughly nine minutes. Actual throughput, scan time and peak system memory are unmeasured. Use the dry run to check free space. A failed transfer, time limit or interrupted scan cannot establish missing biological evidence.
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

If a push fails, keep the completed directory. Check `git status --short`, `git log -1 --oneline` and the remote before retrying. For uncommitted results use the [push helper](../scripts/kaggle_push_results.py) with `--results results/v2/002/<run-id> --no-artifacts --dry-run` and inspect the file list. Remove `--dry-run` only for the intended transfer. If a local result commit already exists, recover that commit instead of running the audit again. A successful push still requires verification of all eight files and a separate interpretation.
