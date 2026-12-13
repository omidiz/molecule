# 002.1 | What could a first coverage audit establish?

[Stage 002](../stages/002-data-coverage.md) · [Decision](../DECISIONS.md#t-01) · [Source documentation](001-data-feasibility.md#source-inventory) · [Access and reuse](001-data-feasibility.md#access-and-reuse)

**2026-12-12 · Initial assessment for discussion.** This note uses the documentation reviewed in stage 001 and previously published V1 counts. It does not report a new scan. The options address different uncertainties. The subsequent [T-02 decision](../DECISIONS.md#t-02) selects the [ChEMBL 37 coverage check](../CHEMBL-AUDIT.md) for the first audit only.

## A check on the reporting design

The [archived step 5 comparison](001-unit-of-analysis.md#a-coverage-check-using-two-existing-exports) recorded 1,000 distinct SMILES in each of two target exports and 41 exact strings in common. Use those published counts as an arithmetic check before writing any join logic.

| Question | Count | Interpretation |
|---|---:|---|
| How many distinct strings appear in either export? | 1,000 + 1,000 − 41 = 1,959 | A structure contributes once to the union. |
| Among strings in the first export, how many occur in the second? | 41 / 1,000 = 4.10% | The reverse rate happens to be equal because the two pools have equal sizes. |
| Among strings in the union, how many have both records? | 41 / 1,959 ≈ 2.09% | Same numerator, different population. |
| How many structure–target combinations are missing from the two exports? | 2 × 1,959 − 2,000 = 1,918 | Absence in a sampled file leaves the original measurement status unknown. |

**Implication.** An unlabeled overlap percentage would be ambiguous. A compact result should name both populations, the direction of matching, the unit, the numerator and the denominator. The 41 strings do not establish matched assays, biological selectivity or overlap across the full source database.

**A second check.** The same V1 table reports 1,542 unresolved cases for “both positive” and 376 for “at least one positive.” A single count of complete rows would miss that difference. Count evidence against each claim separately.

## Candidate questions

The [thirteen-area inventory](001-data-feasibility.md#thirteen-areas) describes the underlying records. The checks below would use only the fields needed for a specific question. Each input would need its own release and reuse review before processing.

| Possible first question | Candidate documentation and minimum fields | Useful return and principal limitation |
|---|---|---|
| How much binding and functional evidence survives a protocol check within one release? | [ChEMBL 37](https://chembl.blogspot.com/2026/05/chembl-37-is-here-bigger-cleaner-and.html) and [assay guide](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions). Form, parent, target, assay class, endpoint, relation, units, system, conditions, source and flags. | Count forms with binding only, function only or both at a target, then count comparable observations **within** each endpoint. Keep missing conditions separate. Reuse of V1 source records cannot establish external validation. |
| Can a functional response be distinguished from an incomplete or unreliable readout? | [ToxCast v4.3](https://www.epa.gov/comptox-tools/exploring-toxcast-data). Sample, substance, endpoint, series, controls, timing, response, flags and processing version. | Count attempted, readable, inconclusive and missing cases for a documented system. A fitted hit call alone cannot verify the intended functional event. Resolve contributor rights first. |
| Can effect, exposure and harm be observed for the same use? | [ClinicalTrials.gov results](https://www.clinicaltrials.gov/study-basics/how-to-read-study-results), [PK-DB study format](https://matthiaskoenig.github.io/pkdb/study-format/) and [DailyMed versions](https://www.dailymed.nlm.nih.gov/dailymed/webservices-help/v2/spls_setid_history_api.cfm). Product, study, group, intervention, matrix, endpoint, denominator and time. | Distinguish shared ingredient, compatible use, matched arm and explicit joint outcome. A report of separate group rates stops short of C3. Check terms before any reuse. Never infer participant links from shared descriptors. |

Other evidence can be considered separately. [AqSolDB](https://www.nature.com/articles/s41597-019-0151-1) could address form and measurement conditions for solubility. [ORD](https://docs.open-reaction-database.org/en/latest/schema.html) could address route provenance. Neither supplies a clinical denominator. The [product and process review](001-data-feasibility.md#study-product-and-process-records) records separate limits on stability and production evidence.

## What to settle for one input

| Item | Information needed before a real run |
|---|---|
| Scope | The question, eligible population, fixed context, unit of observation, unit of independence and cutoff date. State whether the input is complete or sampled and how selection could bias the answer. |
| Provenance | Provider, exact release or snapshot date, file or table names, source URL, checksum if available, schema version and known overlap with V1. |
| Rights | Recheck terms for the selected release, notebook access, permitted retention, attribution and publication of aggregate results. Leave unresolved uses out of the run. |
| Identity and quality | Define exact and ambiguous matches, compatible measurements, treatment of bounds, repeated citations and missing metadata. Check expected column types before counting. |
| Cost | Published file size, estimated expanded size and temporary workspace, available CPU, RAM, disk and time in Kaggle. Report the scope of any partial scan. |
| Return | Compact aggregate tables and provenance only where permitted. For each count preserve the question, source, population, unit, matching rule, evidence state, count and denominator. |

## Interpretation before choosing

A within-source comparison can reveal how much apparent overlap depends on matching rules. A response audit addresses the reliability of one biological readout. A study-level review addresses whether C has a joint reference at all. The choice should reflect which uncertainty would most change the research direction. It does not commit MolCompat to a training dataset or one definition of desirability.
