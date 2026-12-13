# ChEMBL 37 | How much binding and functional evidence overlaps?

**2026-12-13 · First verified Kaggle return for [stage 002](../stages/002-data-coverage.md) · Joint interpretation pending**

[Decision T-02](../DECISIONS.md#t-02) · [Audit definitions](../CHEMBL-AUDIT.md) · [Eight returned files](../../results/v2/002/chembl37-20261213T063753855770Z/) · [Session handoff](../RESUME.md)

**Key observation.** Of 538,316 registered forms with both assay classes somewhere, 161,539 have both assigned to at least one common target ID. That ID can be an unchecked assignment. After the numeric screen and the direct single-protein restriction, 39,300 forms remain with both classes on a common target. Whether any given pair of measurements is comparable remains open.

## Verified return

| Check | Evidence |
|---|---|
| Run | [`chembl37-20261213T063753855770Z`](../../results/v2/002/chembl37-20261213T063753855770Z/run.json), started 2026-12-13 06:37:54 UTC. Complete, non-synthetic, on `main`, Python 3.13.18 and SQLite 3.45.1. |
| Provenance | [Executed code 99ab52e](https://github.com/omidiz/molecule/commit/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a) is the sole parent of [result commit 7c1b9ee](https://github.com/omidiz/molecule/commit/7c1b9ee48aafe0b4f713dab7afc64a5380070f9a). The latter added exactly eight files. The [earlier failed attempt](../CHEMBL-AUDIT.md#version-check-recovery) stopped before projection. |
| Input | Kaggle reports `ChEMBL_37` and a verified EMBL-EBI archive. SHA-256 `33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281` matches the [pinned digest](../../scripts/v2/chembl_input.py) from the [release checksums](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/checksums.txt). Codex reviewed the compact return without retrieving the archive. |
| Integrity | Recomputed SHA-256 of all seven outputs and the four listed scripts from Git blobs at their respective commits. All matched. Use Git bytes before platform line-ending conversion. The manifest itself has SHA-256 `679467e3343d634536510a308e0d8db5b95b255b6d020c5d5757533da3d683af`. |
| Reconciliation | The four [release totals](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_release_notes.txt), sum of activity classes, both endpoint totals, exclusive exclusions, 18 overlap denominators and rates, target aggregates and [summary](../../results/v2/002/chembl37-20261213T063753855770Z/summary.md) agree. This checks internal consistency. Row-level joins were not independently rerun. |

### Resources observed

The audit took 852.69 seconds (14 min 13 s) excluding the separate smoke test and GitHub publication. Input preparation took 640.16 seconds, and the parallel scan took 211.45 seconds. Four workers recorded 725.01 CPU-seconds in total, averaging 3.43 of 4 visible cores during the scan (85.72% of four-core capacity). Peak RSS for one worker was 1.15 GiB. This does not measure total RAM. The database occupied 30,480,314,368 bytes and the indexed partitions 1,710,477,312 bytes. The manifest does not separate download, hash and extraction time or establish whether a cached archive was used. [Parallel archive transfer](../CHEMBL-AUDIT.md#parallel-download-assessment) remains untested.

## Observations

In the files, **B** means a binding assay and **F** means a functional assay. In the research framework, family **A** concerns binding and family **B** concerns the desired functional response. An assay class alone does not establish a desired response.

[Coverage](../../results/v2/002/chembl37-20261213T063753855770Z/coverage.csv) records 2,921,148 registered forms, 2,897,819 with SMILES, 1,970,438 assays, 101,020 distinct assay document IDs and 18,552 target records. There are 2,828,129 form-to-parent mappings and 2,798,678 distinct parent IDs. The audit counted forms by `molregno` without merging them by parent. Of 24,527,044 activity rows, 6,991,509 binding and 14,548,869 functional rows have linked form and target IDs.

### Keep the unit fixed

```mermaid
flowchart TD
    A["538,316 forms with both classes anywhere"] --> B["376,777 forms with only different target IDs"]
    A --> C["161,539 forms with at least one common ID"]
    C --> D["93,389 lose all common IDs under the numeric screen"]
    C --> E["68,150 forms still share an ID"]
    E --> F["28,850 lose all common IDs under the direct restriction"]
    E --> G["39,300 forms share a direct single-protein target"]
```

[Overlap](../../results/v2/002/chembl37-20261213T063753855770Z/overlap.csv) distinguishes a form from a form–target pair. A form with two common targets counts once as a form and twice as a pair. The diagram follows forms throughout. Loss of overlap means at least one required record no longer qualifies.

| Nested view | Forms in either class | Forms with both anywhere | Both on a common ID | Both only on different IDs | Common ID / both anywhere |
|---|---:|---:|---:|---:|---:|
| Linked | 2,789,164 | 538,316 | 161,539 | 376,777 | 30.01% |
| Screened | 2,283,124 | 343,002 | 68,150 | 274,852 | 19.87% |
| Direct | 1,196,383 | 130,841 | 39,300 | 91,541 | 30.04% |

| View | Form–target pairs in either class | Pairs with both | Both / union | Both / binding pairs | Both / functional pairs |
|---|---:|---:|---:|---:|---:|
| Linked | 13,549,317 | 217,027 | 1.60% | 6.33% | 2.10% |
| Screened | 6,742,231 | 83,299 | 1.24% | 3.55% | 1.86% |
| Direct | 2,468,626 | 46,845 | 1.90% | 3.08% | 4.70% |

Direct retains 39,300 / 161,539 = 24.33% of the original shared-ID forms. The pair overlap fraction rises from 1.24% to 1.90% in the last step even as the shared count falls. The union shrinks faster. These are nested sensitivity checks, not independent samples or adopted eligibility rules.

### Target identity and concentration

From [target coverage](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv), group by scope and sum the `both` column. A represented target has at least one record. A target with overlap has at least one form in both classes.

| View | Represented targets | Targets with overlap | Exactly one shared form | Share of shared pairs at the ten largest targets |
|---|---:|---:|---:|---:|
| Linked | 17,680 | 1,768 | 400 | 120,221 / 217,027 (55.39%) |
| Screened | 15,089 | 1,413 | 334 | 33,341 / 83,299 (40.03%) |
| Direct | 7,961 | 885 | 259 | 16,642 / 46,845 (35.53%) |

- The single `UNCHECKED` ID `CHEMBL612545` accounts for 84,183 / 217,027 linked shared pairs (38.79%). Another 338 shared pairs have type `NO TARGET`. Zero missing target keys does not establish biological target resolution. Subtracting these pairs from the distinct-form count would mix units.
- The direct view requires screened records, single-protein assignments and confidence 9. It covers 3,130,330 activity rows. One ID, `CHEMBL1293224`, contributes 8,744 / 46,845 direct shared pairs (18.67%). These counts alone do not describe source independence or transfer to a new target.

### Why records leave the numeric screen

[Exclusions](../../results/v2/002/chembl37-20261213T063753855770Z/exclusions.csv) records the first applicable reason per row. [Quality flags](../../results/v2/002/chembl37-20261213T063753855770Z/quality.csv) can overlap. The screen retained 9,948,692 / 21,540,378 rows (46.19%).

| First reason or retained | Binding | Functional |
|---|---:|---:|
| Potential duplicate | 342,868 | 9,811 |
| Validity concern | 105,508 | 200,705 |
| Non-numeric or absent value | 2,247,269 | 704,188 |
| Missing unit | 297,034 | 428,954 |
| Relation other than explicit equality, including blanks | 810,913 | 6,444,436 |
| Retained | 3,187,917 (45.60%) | 6,760,775 (46.47%) |
| Total | 6,991,509 | 14,548,869 |

All other first reasons were zero. Across all functional rows, 7,235,610 have a non-equality flag. The [endpoint inventory](../../results/v2/002/chembl37-20261213T063753855770Z/endpoint_inventory.csv) identifies 6,266,525 blank relations and 969,085 other non-equality entries. A blank is neither a known bound nor proof of equality. These tables do not cross-tabulate the first reason against relation value or individual lost forms. They cannot allocate the 93,389 lost forms to specific causes.

Among screened repeat groups, 49,803 / 58,973 binding groups and 80,939 / 92,087 functional groups contain unequal numeric values. The [grouping code](../../scripts/v2/chembl_sql.py) requires a common class, form, target, assay, endpoint and unit. It tests exact inequality without a tolerance. These differences do not quantify error magnitude or demonstrate independent replication.

## What the aggregates can bound

A target's `pairs_multiple_docs` covers all its form–target pairs, including those with only one assay class. The exact intersection with `both` was not exported. For each target let U be its union of pairs, I its shared count and M its multiple-document count. Inclusion–exclusion bounds the intersection between max(0, I + M − U) and min(I, M). Each pair belongs to one target, so the per-target bounds can be summed.

Across the 46,845 direct shared pairs, **between 1 and 14,203** can have multiple assay document IDs under those margins. At least 32,642 therefore have only one such ID, since screened rows require a document. This bound concerns documentation. One document can report several experiments, and different documents can reuse one experiment.

**Later refinement within 002.5.** The [activity-count bound](002-chembl37-interpretation.md#repetition-documents-and-leakage) also uses the number of activity rows at each target. This tightens the lower bound from 1 to 25 and leaves the upper bound at 14,203. The original calculation above uses only the pair margins.

## Interpretation for discussion

| Claims | Evidence available | What remains unresolved |
|---|---|---|
| A1 binding order, A2 binding gap, A3 binding event | Binding inventory, measurement types, screened counts and repeat flags | Orderable independent comparisons, compatible quantities and uncertainty, defined events and eligible negatives |
| B1 functional order, B2 functional gap, B3 functional event | Functional inventory and matched target IDs | Desired direction, biological system, timing, dose, controls, comparable scales, failed reads and event denominators |
| C1 choice, C2 value gap, C3 joint event | Joint reference not assessed | Matched exposure, effect and harm for the same use, preference anchors and common follow-up |

Shared assay coverage is a starting population for asking about comparability. It supplies no estimate of the correlation between binding and function. It cannot validate a score, establish an independent benchmark, resolve reuse of V1 observations or rank the nine claims. The [thirteen-area map](001-data-feasibility.md#thirteen-areas) remains in scope.

**Discussion only.** Which uncertainty matters most to the owner now? A protocol and provenance check could separate compatible measurements from shared identifiers. A functional-system review could assess direction and missing relations. A separate joint-outcome review could address exposure and safety. These alternatives remain open. No follow-up run, dataset, formula, endpoint, target, model or stage transition has been approved.

**Attribution.** Counts derive from ChEMBL 37, EMBL-EBI, under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). This review combines the returned aggregates, computes conditional fractions and bounds, and documents the limitations. See [source and changes](../CHEMBL-AUDIT.md).
