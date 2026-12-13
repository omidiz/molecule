# 002.5 | Within-assay comparisons and document dependence in ChEMBL 37

**2026-12-13 · Second Kaggle return verified · [T-03](../DECISIONS.md#t-03) · [Stage 002](../stages/002-data-coverage.md) remains open**

[Eight reports](../../results/v2/002/context37-20261213T172347132986Z/) · [Definitions](../CONTEXT-AUDIT.md) · [First return](002-chembl37-results.md) · [Earlier bounds](002-comparison-replication-transfer.md) · [Subsequent source interpretation](002-pubchem-provenance.md) · [Measurement interpretation](002-measurement-meaning.md)

Most direct targets that already have two registered forms also have a candidate within-assay comparison. Cross-document support is much sparser. On 753 of 1,078 such functional targets **no form** recurs for the same standardized type and unit across two assay documents. A single dataset document accounts for 69.88% of direct functional activity rows.

## Verified return

- [Code 04e812a](https://github.com/omidiz/molecule/commit/04e812ae635a241c0e7131e0279cebf7edd6fa54) is the sole parent of [results cad108e](https://github.com/omidiz/molecule/commit/cad108e74af1a82c093e0d16f607e280c837bcaa). The commit added only the eight files for `context37-20261213T172347132986Z`. This supersedes the [failed download attempt](../CONTEXT-AUDIT.md#download-interruption). Neither an outage cause nor the number of retries is established by the successful return.
- [run.json](../../results/v2/002/context37-20261213T172347132986Z/run.json) reports complete, non-synthetic, main, ChEMBL_37, EBI archive and a verified input digest matching the first return. All eight files matched their Git blob IDs. The seven output SHA-256 digests and six recorded script digests matched GitHub file contents at the corresponding revisions. The archive was verified on Kaggle. Only compact reports and code were inspected here.
- Four workers, four visible CPUs, 2.91 mean worker cores during the parallel scan. Of 2,115.92 seconds elapsed, input preparation took 1,756.26 seconds and scanning took 358.62 seconds. Preparation includes more than network time. No inference about download speed or retry efficacy follows.
- Of 24,527,044 release activities, 21,540,378 are B or F. Source and metadata totals reconcile by view and class. Every first exclusion and retained count agrees with [audit one](../../results/v2/002/chembl37-20261213T063753855770Z/exclusions.csv). The 9,948,692 screened and 3,130,330 direct rows reconcile across context and assay reports. Per-target activities, class-specific form counts and shared forms agree with the [first target inventory](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv) across all 15,089 screened and 7,961 direct targets. Condition and provenance partitions balance. No real scan was repeated for verification.

## Candidate comparisons

[assay_coverage.csv](../../results/v2/002/context37-20261213T172347132986Z/assay_coverage.csv) counts each target once per view and class. A local candidate requires at least two distinct registered forms in one assay with the same standardized type and unit. Recurrence requires one form to appear for the same target, class, standardized type and unit under at least two assay document IDs. The two questions use different denominators.

| View | Class | Rows | Targets with any forms | Targets with ≥2 forms | Local candidates / targets with ≥2 | Recurrent form–target combinations / all in class |
|---|---|---:|---:|---:|---:|---:|
| Screened | B | 3,187,917 | 10,271 | 8,321 | 7,903 (94.98%) | 58,489 / 2,349,133 (2.49%) |
| Screened | F | 6,760,775 | 6,795 | 6,084 | 5,803 (95.38%) | 50,327 / 4,476,397 (1.12%) |
| Direct | B | 1,951,857 | 7,737 | 6,115 | 5,798 (94.82%) | 28,136 / 1,519,203 (1.85%) |
| Direct | F | 1,178,473 | 1,472 | 1,200 | 1,078 (89.83%) | 1,958 / 996,268 (0.20%) |

Direct is nested within screened and restricts assignments to single proteins at confidence 9. On **all** direct targets represented in the corresponding class, the local fractions are 74.94% B and 73.23% F. Neither fraction describes how many individual form comparisons are usable. The screened view includes 6,976 shared combinations at a single UNCHECKED ID, CHEMBL612545. A shared ID need not identify a resolved protein.

Among targets with local candidates, 3,889 / 5,798 direct B targets (67.07%) and 753 / 1,078 direct F targets (69.85%) have zero recurring forms. Filter the target table to positive multi_groups and zero recurring_forms to reproduce this. A recurrence elsewhere on a target might concern forms outside its local comparison. At CHEMBL3577, direct F has 75,927 rows for 75,370 forms, two assays, one multi-form group and zero recurring forms. A large screen can contribute many rows to one context.

## Document overlap

[provenance.csv](../../results/v2/002/context37-20261213T172347132986Z/provenance.csv) partitions shared B/F form–target combinations, allowing different endpoints across classes. The reference route is ASSAYS.DOC_ID throughout.

| View | Shared | Only one document | Multiple documents with at least one containing both classes | Disjoint class document sets |
|---|---:|---:|---:|---:|
| Screened | 83,299 | 67,008 | 4,647 | 11,644 |
| Direct | 46,845 | 40,634 (86.74%) | 2,316 (4.94%) | 3,895 (8.31%) |

The [earlier interval of 25 to 14,203](002-chembl37-interpretation.md) is resolved to **6,211** shared direct combinations with multiple documents (13.26%). Of these, 3,895 (62.71%) have no common B/F document. For example, B in one document and F in another suffices for disjoint coverage, even when neither class recurs. At CHEMBL1293224, 8,736 of 8,744 shared direct combinations have just one document each. They need not all use the same document.

**Two derived ceilings.** Of 626 direct targets with at least two shared forms, 575 have a multi-form assay group in each class. The groups could contain different forms. The number with the same two forms together in both classes is therefore at most 575.

The [earlier 540-target ceiling](002-comparison-replication-transfer.md) asked a different question. Could two forms each have both classes in each of the same two documents? At least two forms must fall in multiple_with_common, leaving 219 direct targets. Each class must also have at least two rows beyond its distinct form count, since each of the two forms needs a second row in that class. Joining the two reports by direct target and requiring rows − forms ≥ 2 separately for B and F leaves **at most 211 targets**. These conditions are necessary and insufficient. No exact count of recurring pairs of forms was computed. The ceiling says nothing about replication within one document.

## Condition records and concentration

[context.csv](../../results/v2/002/context37-20261213T172347132986Z/context.csv) partitions multi-form groups by the presence of a non-result activity property with a recorded value. Varying signatures can overlap partial or full coverage.

| Direct class | Multi-form groups | No rows with values | Some rows | All rows | Varying observed signatures |
|---|---:|---:|---:|---:|---:|
| B | 123,574 | 96,938 (78.45%) | 17 | 26,619 | 742 |
| F | 15,000 | 13,254 (88.36%) | 0 | 1,746 | 101 |

These blanks concern structured activity properties. Assay parameters, prose or source documents may contain relevant conditions. A populated field does not ensure the right dose, time or controls were recorded. Variation can reflect a change in units or completeness. The small variation count cannot certify agreement.

- The ten largest direct targets by row count contribute 205,711 B rows (10.54%) and 471,842 F rows (40.04%). The lists were sorted separately. [sources.csv](../../results/v2/002/context37-20261213T172347132986Z/sources.csv) assigns 823,528 of 1,178,473 direct F rows to **one DATASET document** under assay source 7. A deposited collection can contain multiple experiments. Distinct laboratory counts remain unknown.
- **A lower bound from nested views.** Direct F has 800,554 Potency rows in nM across 215 groups, including 213 multi-form groups with no activity-level condition values. In [relations.csv](../../results/v2/002/context37-20261213T172347132986Z/relations.csv), retained F Potency has 1,137,111 rows from source 7 and only 424 from all other sources combined. Direct is a subset, so at least 800,554 − 424 = **800,130** direct F Potency rows belong to that single source-7 document. This lower bound corresponds to approximately 67.90% of all direct F rows. Potency alone gives no response direction.
- [metadata.csv](../../results/v2/002/context37-20261213T172347132986Z/metadata.csv) shows complete assay document links. In direct B, 74,851 rows (3.83%) have an activity document different from the assay document. The compound-record route has the same mismatch count. The aggregates do not show whether these are the same rows. Direct F has zero discrepancies on both routes. Consistent identifiers cannot establish independence.

## What the pre-screen view adds

Of 6,266,525 blank standardized F relations, 6,263,764 were also blank originally. The other 2,761 fall under other. None had explicit original equality. There were 5,565,510 numeric standardized values among the blanks. The first exclusion was not_equality for 5,558,202 rows, non_numeric for 699,742, validity_concern for 8,308 and missing_unit for 273. The ordered screen leaves all these observations outside the retained set.

Of those 5,558,202 relation-first exclusions with blank standardized F relation, 5,553,474 (99.91%) come from assay source 7. That source also contributes most retained direct F rows. Estimating the effect of this missingness requires the source's reporting conventions. Treating every blank as equality or inactivity would impose an unverified meaning. In B, 141,434 of 736,495 blank standardized relations had numeric standard values. Explicit inequalities and ranges require separate interpretation. The original upper-value field is populated on 23,152 B and 25,596 F rows despite zero populated standardized upper fields.

## Interpretation for discussion

These are descriptive counts for a fixed release. They do not form independent random samples. A binomial confidence interval over activity rows would not quantify selection, dependence or protocol uncertainty. The same document can include independent experimental units, and different documents can reuse data. Overlap with [V1](001-ground-truth.md) remains unmeasured.

| Open claim | What remains to establish |
|---|---|
| A1 / B1 · Order | Local candidates exist. A resolvable order needs compatible conditions, meaningful direction and measurement uncertainty. Functional responses also need a specified biological system. |
| A2 / B2 · Gap | Shared labels and units leave scale, controls, censoring and repeat variability unresolved. |
| A3 / B3 · Event | Event definitions, eligible attempts, missing outcomes and reliable negatives remain open. |
| C1 / C2 / C3 · Choice, value gap, joint event | The return supplies no common individual-level effect, exposure and harm evidence, decision preferences or value anchors. |

Possible discussion priorities are protocol compatibility, source-specific reporting and independence, or missing application-level evidence. Protocol review can clarify which local comparisons have meaning but may be limited by sparse structured fields. Source review could clarify blank relations and reuse but cannot supply missing response direction by itself. Application evidence can clarify the C claims but would require separate linkage and provenance. None is selected. This audit cannot adjudicate weighted geometric means or alternative functions. All thirteen areas and nine claims remain open.

**Sources and attribution.** Derived aggregates from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). See the [release schema](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/schema_documentation.txt), [ChEMBL curation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/), [cross-assay analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) and [experimental units](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/). Numerical findings here come from the linked compact reports.
