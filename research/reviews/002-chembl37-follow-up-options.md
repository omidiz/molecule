# 002.5 | What could a second ChEMBL 37 audit clarify?

**2026-12-13 · Design discussion only · No scope approved for implementation or execution**

[Stage 002](../stages/002-data-coverage.md) · [Decision T-02](../DECISIONS.md#t-02) · [First audit](../CHEMBL-AUDIT.md) · [Comparison, replication and transfer](002-comparison-replication-transfer.md)

**Open question.** How much of the apparent coverage allows two distinct registered forms to be compared within a documented assay context, and what can be traced to another source? A candidate comparison, recurrence in another document, independent replication and agreement of measured values are separate results. The owner invited a design discussion. T-02 covered the first descriptive audit only.

## A decision about scope

| Option | Question and possible return | What would remain unresolved |
|---|---|---|
| 1. Within-assay coverage | Within B and F separately, how many targets have at least one assay with two distinct forms for the same reported endpoint and unit? Describe context completeness and documented conflicts. | Whether the evidence recurs elsewhere. A shared assay can still contain different activity-level conditions. |
| 2. Within-assay coverage plus provenance | Add source and document consistency, concentration and the number of distinct form–target combinations recurring across documents within the same class and quantity. For shared forms, distinguish B and F in the same document from links across documents. | Whether the *same two forms together* recur in a second document. Two forms can each have multiple documents without sharing a second document. |
| 3. Recurrence of the same comparison | Add exact counts of distinct unordered form pairs recurring together in distinct documents for compatible within-class comparisons. The [stricter two-class example](002-comparison-replication-transfer.md) could be reported separately. | Potentially high cost of deduplication and checking protocol differences. Even exact document recurrence cannot establish independent experiments. |

**Recommendation for discussion.** Option 2 addresses both the comparability and provenance gaps without requiring exhaustive pair enumeration. Option 1 is sufficient if the immediate uncertainty is whether the metadata support any local comparisons. Option 3 adds value if recurrence of the same contrast would change the next scientific decision. None would estimate predictive transfer or select a training cohort.

## Which population would the answer describe?

- **Direct as a reference view.** The [first return](../../results/v2/002/chembl37-20261213T063753855770Z/) contains 3,130,330 direct activity rows across 7,961 targets. The [target inventory](002-chembl37-interpretation.md#when-does-a-comparison-need-overlap) gives 6,115 targets with at least two B forms, 1,200 with at least two F forms and 626 with at least two shared forms. These are three overlapping starting populations. A B comparison need not have F data, and vice versa. A useful fraction for option 1 would count qualifying targets divided by the corresponding starting population, alongside absolute numbers.
- **Screened as a possible sensitivity view.** Direct retains 64.67% of screened B pairs and 22.26% of screened F pairs. A separate inventory by target type and assignment confidence would reveal which functional settings the direct restriction leaves out. A cell line or complex cannot automatically be treated as one resolved protein.
- **Before numeric screening.** A separate inventory of original and standardized relations could distinguish blank fields, explicit equality, inequalities, ranges and qualitative outcomes. This matters for the 6,266,525 blank standardized F relations. They cannot be studied using only rows already required to have equality. Missingness, disagreement and contributions by source and endpoint could be reported without reclassifying any value.
- **Identity.** Keeping the original registered form and target keys enables comparison to the first audit. A parent-only match changes the unit and could be reported separately. No equivalence of salt forms or reconstruction of V1 standardized structures is assumed.

The proposed emphasis for discussion is direct within-class coverage with separately labeled inventories of exclusions and context. Restricting functional evidence to a single protein can change the scientific question. A broader population remains an option.

## What the public schema actually documents

The [EMBL-EBI ChEMBL 37 schema](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/schema_documentation.txt) was reviewed against the [executed grouping logic](https://github.com/omidiz/molecule/blob/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a/scripts/v2/chembl_sql.py). These are candidate evidence fields. Field presence in documentation establishes neither completeness nor interpretation of a particular record in SQLite.

| Evidence | Possible fields or links | Limitation for interpretation |
|---|---|---|
| Identity and target | `ACTIVITIES.ACTIVITY_ID`, `MOLREGNO`, `RECORD_ID`, `ASSAY_ID`, `ASSAYS.TID`, `CONFIDENCE_SCORE`, `RELATIONSHIP_TYPE`, `VARIANT_ID` | Missing variant information does not establish a wild-type construct. The variant table documents −1 for unclassified variants. |
| Assay context | `ASSAY_TYPE`, `ASSAY_TEST_TYPE`, `ASSAY_CATEGORY`, `BAO_FORMAT`, `ASSAY_TAX_ID`, `CELL_ID`, `TISSUE_ID`, `ASSAY_GROUP` | The assay organism can differ from the target organism. A depositor's grouping suggests comparability in its source context. It cannot certify independent replication. |
| Conditions that may vary by row | `ASSAY_PARAMETERS` by assay, `ACTIVITY_PROPERTIES` by activity, including `RESULT_FLAG` | A dose or time can distinguish conditions within an assay. A property with flag 1 is a dependent result, such as a slope. Treating it as a pre-existing condition risks using the answer to define comparability. |
| Quantity and interpretation | Original and `STANDARD_` type, relation, value, units, upper and text values, plus `STANDARD_FLAG`, `BAO_ENDPOINT`, `ACTION_TYPE`, `ACTIVITY_COMMENT` | A numeric field can coexist with a qualifier. A named action does not establish the response the application values. A blank relation must remain unresolved. |
| Provenance | Compare `ASSAYS.DOC_ID` with `ACTIVITIES.DOC_ID` and `COMPOUND_RECORDS.DOC_ID` through `RECORD_ID`. Source IDs, source assay identifiers, `DOCS.DOC_TYPE`, year, DOI, PubMed ID and patent ID may help. | The original count used the assay document. A document can be a deposited dataset. Missing links, disagreement and matching IDs have different meanings. Avoid silently replacing one route with another. |
| Related observations | `ACTIVITIES.TOID`, `POTENTIAL_DUPLICATE`, `DATA_VALIDITY_COMMENT` | TOID groups related observations where applicable. Its scope and coverage require verification. A zero duplicate flag provides no guarantee of novelty. |

## How to read a candidate comparison

For a within-class count, the candidate group is one target, class, assay, standardized endpoint and unit. A target qualifies for the basic count if at least one such group contains two distinct registered forms. For the optional linked comparison, a B group and an F group on the same target must share the same two forms. B and F can have different assays, endpoints and units. Two separate counts of two forms cannot establish that intersection. These are possible counting conventions for discussion.

**Illustration.** Suppose X and Y share a functional assay, endpoint and percent unit. If their readings were taken at different concentrations, the numbers alone cannot resolve which response is closer to the goal at one fixed concentration. If both concentrations are missing, compatibility remains unknown. Even matched concentrations leave timing, controls and biological direction to be checked. Two reported IC50 values instead summarize curves. A single shared test concentration is not a universal requirement. The relevant conditions depend on the quantity.

Plausible reporting states include agreement on observed relevant fields, an explicit conflict, insufficient metadata and a documented inapplicable field. Two blanks supply no positive match. A known conflict can coexist with missing information elsewhere. Count missingness separately from conflicting evidence. Preserve within-class endpoint distinctions such as Ki, Kd and IC50. The definitions of scientifically material differences remain open.

## Candidate compact returns and checks

| Possible summary | Unit and denominator | Check or interpretation |
|---|---|---|
| Coverage within assays | Targets in the respective starting populations, plus counts of distinct assays and forms by class | Count each target once per question. Multiple rows for one form cannot create a two-form comparison. Report both classes separately before any intersection. |
| Context and relation availability | Distinct activities or assays, labeled by field, class and view | Multiple parameters and properties can multiply joined rows. Preserve the activity key and verify counts before and after each link. A count of properties has a different denominator. |
| Provenance and concentration | Form–target combinations per class and quantity, document types, source distributions and targets | Separate same-document overlap from multiple-document coverage. Preserve disagreement across document routes. Report targets and source concentration alongside totals. |
| Optional exact recurrence | Unique unordered form pairs within target and quantity, plus counts of documents containing both forms | Repeated mentions or multiple assays in one document cannot create a second document. Count a pair once per declared context, with document occurrences reported separately. |

Any comparison to the earlier bounds requires identical scope, keys and document route. For example, the 540-target ceiling concerns both forms having **both** classes in **each** of two documents under the original direct view. It does not apply to a single-class comparison or other evidence of replication. An empty denominator has an undefined fraction. Missing inputs or an unfinished count leave the corresponding question unassessed.

**Cost of the distinction.** From the [existing target table](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv), let n be `binding_only + both`, `functional_only + both` or `both` for one target. Summing n(n−1)/2 over direct targets gives 4,169,512,485 possible B comparisons, 13,996,914,687 possible F comparisons and 45,222,087 comparisons of shared forms. The equivalent sum of squares minus the sum of n, divided by two, gives the same totals. These counts precede assay and protocol matching. They are overlapping counts of possibilities, not independent samples or job-size estimates. A local coverage question can be answered from distinct form counts per context. Summing context-level pair counts can count the same comparison more than once. Exact recurrence requires retaining membership across contexts.

The first 211.45-second scan is a historical observation. Additional joins, data skew, deduplication and temporary storage prevent a reliable time or disk forecast for these alternatives. If work is later approved, real processing belongs on Kaggle under [W-06](../KAGGLE.md), with four CPU workers for parallelizable tasks, progress reporting and verified return of permitted aggregates. There is no identified GPU-specific task here. The fixed notebook, runner and first return remain unchanged.

## What evidence could change the discussion?

- If many nominally eligible targets contain no common assay for two forms, the apparent coverage overstates opportunities for local comparisons. If many common assays exist but relevant conditions are absent, protocol documentation is the limiting evidence.
- If occurrences concentrate in one deposited dataset or the document routes disagree, source tracing becomes more consequential. Few repeated citations do not establish poor reproducibility. Reproducibility requires independent measurements and their outcomes.
- If functional coverage is substantially broader outside the direct view, the intended biological system matters to the choice of denominator. Availability alone cannot determine the desired response.

The options inform feasibility for A and B. They do not establish an order, interpretable gap, calibration, independence from V1, generalization, or joint effect–exposure–harm outcomes for C. All nine claims and thirteen areas remain open. No target, endpoint priority, threshold, model, scoring formula or stage transition has been selected.

**Open decision.** Which scope merits further design, and which populations should be described? Agreement on a discussion scope leaves implementation and execution for separate consideration.

**Sources.** The [ChEMBL curation paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/), [cross-assay analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) and [experimental unit paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/) support the distinctions above. Counts derive from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The existing grouped counts were combined to calculate the numbers of potential comparisons. No raw activity data were retrieved for this discussion.
