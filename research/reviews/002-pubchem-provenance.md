# 002.5 | How much does PubChem shape functional coverage?

**2026-12-13 · Interpretation of the verified [second return](002-context37-results.md) · [T-03](../DECISIONS.md#t-03) · [Stage 002](../stages/002-data-coverage.md) remains open**

PubChem BioAssays accounts for **69.88% of direct functional activity rows**. Yet at least **79.45% of direct functional assays with a local comparison** come from other sources. The two percentages count different things. A large screen can contribute thousands of activity rows and still count as one assay.

## What source 7 means

The [ChEMBL status response](https://www.ebi.ac.uk/chembl/api/data/status.json) identified ChEMBL_37 during this review. The [source record](https://www.ebi.ac.uk/chembl/api/data/source/7.json) identifies source 7 as PubChem BioAssays, a selected subset of PubChem. The [release notes](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_release_notes.txt) list 2,999 assays and 7,434,992 activities for this source across all assay classes.

The [source report](../../results/v2/002/context37-20261213T172347132986Z/sources.csv) counts one DATASET document in the direct functional source-7 stratum. The ChEMBL catalog lists [CHEMBL1201862](https://www.ebi.ac.uk/chembl/api/data/document/CHEMBL1201862.json), titled “PubChem BioAssay data set”, under source 7. That catalog entry is consistent with the report. The compact table omits the actual document ID, so it cannot independently confirm the match. The audit uses the source and document on ASSAYS.

The [release schema](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/schema_documentation.txt) distinguishes an assay's source identifier (for example a PubChem AID), its ChEMBL assay ID, its target and its document. The [ChEMBL integration account](https://chembl.blogspot.com/2011/09/integration-of-filtered-set-of-pubchem.html) describes splitting panel members into separate ChEMBL assays. Neither the number of ChEMBL assays nor the document count identifies the number of independent laboratories, studies or experimental units.

## Observations from the same functional rows

The views are nested. Each percentage in the last column uses the total for that row. The [audit definitions](../CONTEXT-AUDIT.md) retain exact equality among other requirements for screening. Direct also requires a single protein at confidence 9.

| Functional view | Source 7 | Other sources combined | Total rows | Source 7 share |
|---|---:|---:|---:|---:|
| Before screening | 7,130,907 | 7,417,962 | 14,548,869 | 49.01% |
| Screened | 1,363,646 | 5,397,129 | 6,760,775 | 20.17% |
| Direct | 823,528 | 354,945 | 1,178,473 | 69.88% |

The numeric screen retains 19.12% of source-7 functional rows and 72.76% of the others. Of those retained, 60.39% and 6.58% respectively appear in direct. The absolute counts decrease at both steps. The source fraction rises at the second step because the other sources lose a larger proportion. Different endpoints and biological systems can contribute to this composition change. These aggregates cannot isolate a causal source effect or establish higher measurement quality.

### What a blank relation says

The [relation report](../../results/v2/002/context37-20261213T172347132986Z/relations.csv) separates the operator constraining a value from the value itself. The following counts are pre-screen F rows, grouped by assay source. The last column requires a blank standardized relation and first exclusion at the equality check.

| Source | Blank standard relation | Share of its F rows | Numeric among blanks | Numeric share of blanks | Blank and first excluded at equality |
|---|---:|---:|---:|---:|---:|
| PubChem BioAssays | 5,605,527 | 78.61% | 5,560,496 | 99.20% | 5,553,474 |
| All others | 660,998 | 8.91% | 5,014 | 0.76% | 4,728 |

Within source 7, 5,603,047 of the blanks also have a blank original relation. The remaining 2,480 have an original operator grouped as other. None has an explicit original equality. Two endpoint labels account for 5,490,451 of the 5,553,474 blank relation-first exclusions (98.87%) in this source.

| Source-7 F standardized type | All rows | Blank standardized relation | Blank and first excluded at equality | Retained by complete screen |
|---|---:|---:|---:|---:|
| Potency | 4,202,471 | 3,064,723 | 3,063,542 | 1,137,111 |
| GI50 | 2,431,521 | 2,431,521 | 2,426,909 | 0 |
| AC50 | 153,879 | 65,224 | 20,042 | 80,835 |

Every source-7 functional GI50 row has a numeric standard value and blank original and standardized relations. Of these, 4,612 were already excluded for a validity concern. Zero retained GI50 rows in this stratum is a consequence of the screen. It says nothing about whether an effect occurred. The same source has both explicit equality and blanks for Potency. A source-wide replacement rule would need evidence beyond these counts.

[NCBI's PubChem BioAssay specification](https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/asn_spec/pcassay.asn.html) separates a substance's activity outcome from individual result fields. The active-concentration annotation can refer to several types of readout. The ChEMBL integration account describes carrying the activity summary into the activity comment. The current report records comment presence only. It cannot distinguish an exact estimate, a bound, an inconclusive fit or another reporting convention for an individual blank. See also [Wang et al.](https://doi.org/10.1093/nar/gkr1132), [Gaulton et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3245175/) and [ChEMBL curation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/). Historical integration descriptions cannot certify every release-37 record.

## Mathematical limits from existing totals

These calculations leave the recorded rows, screen and identity keys unchanged. They use [assay coverage](../../results/v2/002/context37-20261213T172347132986Z/assay_coverage.csv), [sources](../../results/v2/002/context37-20261213T172347132986Z/sources.csv) and the release inventory. They do not reconstruct individual records or count recurring pairs of forms.

**Form–target coverage.** Direct F has 996,268 distinct registered form–target combinations. At most 354,945 combinations can have a row from another assay source, since there are only 354,945 such rows. Thus at least **641,323 (64.37%)** are represented exclusively through source 7 in this view. This is a lower bound on dependence within ChEMBL's source labels. It does not imply the underlying evidence is absent elsewhere.

**Document recurrence.** Conversely, 823,528 source-7 rows can cover at most 823,528 combinations. At least 172,740 combinations therefore have some support outside source 7. Only 1,958 combinations recur for the same quantity across documents in the full direct F view. Restricting attention to evidence from other sources alone cannot create a new recurrence with the same keys. Even assigning all 1,958 recurrences to the smallest possible remaining denominator gives a ceiling of 1,958 / 172,740 ≈ **1.134%**. The actual fraction is unknown. This bounds documentary recurrence only. Independent measurements can be grouped under one document.

**Assay coverage.** A local comparison requires at least two distinct forms in one assay at the same standardized type and unit. The report counts 14,596 distinct direct F assays with at least one such group, spanning 15,000 groups. The release-wide 2,999 source-7 assays provide a conservative upper bound for this subset. At least 14,596 − 2,999 = **11,597** qualifying assays must therefore belong to other sources. The analogous direct B bound is 120,670 − 2,999 = **117,671**. Each bound allows the full source inventory separately. Both worst cases need not hold together.

**Target coverage.** Each ChEMBL assay maps to at most one target. Sort positive multi_assays counts from smallest to largest within a direct class. If all qualifying assays on a target were from source 7, all of them would consume part of its 2,999-assay total. In F the smallest 869 counts sum to 2,992 and the smallest 870 sum to 3,006. Thus at least **209 of 1,078** locally covered direct F targets have a qualifying assay from another source. In B, 2,532 counts sum to 2,999 and 2,533 sum to 3,001, leaving at least **3,266 of 5,798**. The exact totals may be higher. The source-by-target table is absent.

## Implications for discussion

- **A1 and B1, order.** Local coverage extends beyond one source. An order still needs matched conditions, known direction and sufficient separation relative to uncertainty.
- **A2 and B2, gaps.** Missing operators make quantitative distances ambiguous. Shared type and unit alone cannot establish compatible measurement scales.
- **A3 and B3, events.** A source outcome category and a numerical qualifier answer different questions. Valid negatives, uncertain calls and the eligibility denominator remain unresolved.
- **C1 through C3.** Neither source attribution nor local assay counts link individual effect, exposure and harm or provide preference anchors.

The practical question is which uncertainty matters most to the owner. Protocol comparability affects whether two local readings can be ordered. Source semantics affects which readings and outcome calls can be interpreted. Application evidence affects the meaning of desirability itself. Document recurrence cannot settle any of these alone. No source was removed, no missing operator was filled, and no scientific priority, method or new experiment was adopted.

**Verification and attribution.** The six CSV digests matched [run.json](../../results/v2/002/context37-20261213T172347132986Z/run.json). Separate Python and SQLite summaries of those compact reports agreed on the source totals, blank classifications and target bounds. No raw ChEMBL or PubChem records were retrieved. Counts derived from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
