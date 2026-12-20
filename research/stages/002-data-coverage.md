# Stage 002 | Empirical data feasibility and coverage analysis

**Opened 2026-12-12 · Active · Both ChEMBL 37 returns verified 2026-12-13 · [Current discussion](../reviews/002-lipophilicity-and-preference.md)**

[Research home](../README.md) · [Transition decision](../DECISIONS.md#t-01) · [Stage 001](001-desirability.md) · [Source assessment](../reviews/002-source-assessment.md) · [Kaggle workflow](../KAGGLE.md)

## Question

How many independent observations could support each proposed claim after checking identity, context, measurement quality, timing and permitted use? Where does apparent coverage disappear, and why?

[Stage 001](../reviews/001-synthesis.md) distinguished nine claims. The [documentation review](../reviews/001-data-feasibility.md) found potential references across thirteen scientific areas. A large catalog can still yield few comparable cases. We will distinguish the availability of a field, the presence of a value and its suitability for an independent comparison.

**Scope.** The owner approved [ChEMBL 37 for the initial coverage audit](../DECISIONS.md#t-02) and [implementation of option 2](../DECISIONS.md#t-03) for the follow-up. All nine paths remain open. No training dataset, target, application, feature, score, threshold for desirability or model has been chosen. The audit excludes training, scoring, model weights and expensive feature extraction.

## Work within this stage

| Part | Question | Deliverable and status |
|---|---|---|
| 002.1 · Sources | Which bounded input could answer a meaningful question under its access terms? | [Initial comparison](../reviews/002-source-assessment.md) · Full ChEMBL 37 SQLite release selected for the first check. |
| 002.2 · Inventory | What is one record, and how many distinct entities and observations are present? | [First inventory](../../results/v2/002/chembl37-20261213T063753855770Z/coverage.csv) verified for ChEMBL. No cross-source linkage or product inventory. |
| 002.3 · Overlap | Which observations can actually be linked? | [Form and form–target counts](../../results/v2/002/chembl37-20261213T063753855770Z/overlap.csv) verified in three diagnostic views. |
| 002.4 · Quality | How many matches retain comparable conditions and independent provenance? | [First screen](../reviews/002-chembl37-results.md#why-records-leave-the-numeric-screen) measured exclusions and unequal repeat values. Protocol and independence checks remain unresolved. |
| 002.5 · Interpretation | Which claims have potentially usable references and which remain uncertain? | [Initial evidence map](../reviews/002-chembl37-results.md#interpretation-for-discussion), [quantitative interpretation](../reviews/002-chembl37-interpretation.md) and [comparability review](../reviews/002-comparability-independence.md) inform the [discussion of comparison, replication and transfer](../reviews/002-comparison-replication-transfer.md). [Option 2](../CONTEXT-AUDIT.md) implemented for all three views. [Return verified](../reviews/002-context37-results.md). [Source interpretation](../reviews/002-pubchem-provenance.md), [measurement meaning](../reviews/002-measurement-meaning.md), [exposure, benefit and harm](../reviews/002-exposure-benefit-harm.md), [harm over time](../reviews/002-harm-over-time.md), [missing harm evidence](../reviews/002-missing-harm-evidence.md) and [linkage across domains](../reviews/002-evidence-linkage.md) inform the [critical synthesis](../reviews/002-critical-synthesis.md) and [comparison of five open questions](../reviews/002-decision-dependencies.md). |

These are questions within 002. A returned report does not advance the stage.

## How to measure coverage

```mermaid
flowchart TD
    A["Define an eligible population and unit"] --> B["Count records and distinct entities"]
    B --> C["Resolve form, target, system or product"]
    C --> D["Match endpoint, conditions and time"]
    D --> E["Trace original evidence and repeated records"]
    E --> F["Report usable and unresolved cases by claim"]
    C --> G["Track ambiguous and missing links"]
    D --> H["Track incompatible or unspecified conditions"]
    E --> I["Track duplicates and unknown provenance"]
    G --> F
    H --> F
    I --> F
    F --> J["Interpret together before deciding"]
```

1. **Declare the denominator first.** For each question state the source release, sampling rule, unit, intended comparison and information cutoff. For a directional join count eligible left-side units, including those with no right-side record. Report the reverse direction separately. Use the union only for an explicitly symmetric question. Report counts alongside percentages. An empty denominator has an undefined rate.
2. **Preserve identity.** Keep submitted form and standardized parent distinct. Count exact, parent-only, ambiguous and unmatched identities separately. A verified identity can have several assay records. Count those records and the matched entity separately. Record join multiplicity before aggregation.
3. **Check comparability.** Retain endpoint type, unit, relation, protocol, system, conditions and window. Distinguish exact values, bounds, failed reads, measured negatives and absent records. Record missing metadata separately from known conflicts. Do not mix a calculated descriptor, a model prediction and an experimental reference.
4. **Check independence.** Trace source documents, original experiments, replicated measurements, imported records and reuse of V1 observations. Separate test outcomes from information available at the proposed decision time. Count distinct source groups alongside pairs. Report untraceable overlap as unknown.
5. **Account for losses.** Within each fixed unit, reconcile the starting count with retained cases and mutually exclusive first reasons for exclusion or deferral. Preserve additional overlapping flags separately. Compare the retained and original populations by source, time and chemical family where available. Document every change of unit.

### What would the audit need to return?

| Claim | Evidence to count after matching | What counts alone cannot settle |
|---|---|---|
| **A1** · Binding order | Independent same-protocol pairs with resolvable orders, including pairs sharing a binary label | Generalization to another target |
| **A2** · Binding gap | Same-quantity measurements with compatible units, bounds and repeat uncertainty | Biological meaning of a proposed score interval |
| **A3** · Binding event | Eligible tested cases with ascertainable events, negatives and uncertain classifications | Calibration in a future population |
| **B1** · Functional order | Matched systems with known response direction, concentration, controls and time | Which response the application values |
| **B2** · Functional gap | Comparable response scales with control and repeat information | Justification of the desired response level |
| **B3** · Functional event | All eligible attempts with known windows, valid outcomes and failed reads separated | Event frequencies outside the sampled setting |
| **C1** · Choice | Comparable uses with linked effect, exposure and harm evidence | Priorities when outcomes conflict |
| **C2** · Value gap | Linked profiles with independent value anchors documented | Whether the anchors apply to another population |
| **C3** · Joint event | Same-case observations or directly reported joint counts with common denominator and follow-up | Joint occurrence from separate marginal rates |

Report an unexamined claim as **not assessed**. A measured zero requires a defined eligible population and a completed check. If a necessary field is unavailable, state which inference remains blocked. Never require complete data in all thirteen areas for a claim that needs only a subset.

## First Kaggle audit

How many registered forms have both binding and functional observations, and how many still have both for a single target? Compare broad linkage, a numeric screen and direct single-protein assignments. Count repeated values and reasons for exclusion. The [run guide](../CHEMBL-AUDIT.md) defines the eight output files, access terms, expected costs and limits.

| Item | First attempt |
|---|---|
| Code | [scripts/v2/audit_chembl.py](../../scripts/v2/audit_chembl.py) on `main`. Capture the executed revision and script hashes in `run.json`. |
| Kaggle command | The [fixed notebook](../MolCompat-V2.ipynb) invokes `python -u scripts/kaggle_v2.py`. The [entry point](../../scripts/kaggle_v2.py) owns input selection, four workers, validation, publication and recovery. |
| Resources | Four worker processes, no GPU. Budget 42 GiB free for a fresh download or 6 GiB scratch for a mounted expanded database. [Measured costs](../reviews/002-chembl37-results.md#resources-observed) include 211.45 seconds of parallel scanning. |
| Return | One new `results/v2/002/<run-id>/` directory with a manifest, six CSV files and summary. No raw inputs, credentials or per-molecule records. |
| Earlier observation | The owner's Kaggle screenshot showed [b9a3bc5](https://github.com/omidiz/molecule/commit/b9a3bc57e9455f919b2a9b7a634291dd7d6fafb8), four visible CPUs, a completed synthetic check and 0.25 GiB downloaded. Neither the preview ID nor the smoke ID identifies the real audit. |
| Failed attempt | `chembl37-20261213T060502591480Z` stopped after extraction at the VERSION check. The [correction and retry](../CHEMBL-AUDIT.md#version-check-recovery) preserved the release requirement. |
| Verified return | [Run chembl37-20261213T063753855770Z](../../results/v2/002/chembl37-20261213T063753855770Z/) · [code 99ab52e](https://github.com/omidiz/molecule/commit/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a) · [results 7c1b9ee](https://github.com/omidiz/molecule/commit/7c1b9ee48aafe0b4f713dab7afc64a5380070f9a). All eight files verified. |

Check that all expected inputs and tables are present, counts reconcile, joins preserve the declared unit and every reported rate has a denominator. Identify both the executed code commit and the separate result commit. Preserve partial attempts and causes. An interrupted scan cannot establish that an endpoint is absent.

## Evidence and interpretation

**Evidence.** The [source assessment](../reviews/002-source-assessment.md) used V1 exports to illustrate denominator choices. The [new audit](../reviews/002-chembl37-results.md) measures overlap in ChEMBL 37 itself. A shared target ID was present for 161,539 linked forms, 68,150 screened forms and 39,300 direct forms. Only 885 direct targets have any overlap. Shared IDs may still group incomparable observations.

**What could change our view?** If many identity matches vanish after protocol matching, the next discussion should focus on what makes measurements comparable. If evidence concentrates in one source, discuss whether it can support the intended transfer claim. If a directly observed joint outcome exists, reconsider C3 for that setting. An unavailable reference leaves a claim untested.

**002.5 · Open discussion.** The [interpretation](../reviews/002-chembl37-interpretation.md) uses the existing aggregate reports to distinguish target coverage, relation blanks and documentary support. Only 626 direct targets have at least two shared forms. The [comparability review](../reviews/002-comparability-independence.md) shows that at least 13,150 of 46,845 shared pairs have only one row in at least one class. The table cannot identify experimental units or establish protocol compatibility. The [two-document example](../reviews/002-comparison-replication-transfer.md) bounds one reporting pattern and shows why marginal counts leave actual recurrence unknown. The [design discussion](../reviews/002-chembl37-follow-up-options.md) separates within-assay coverage, provenance and exact recurrence. The owner subsequently approved [T-03](../DECISIONS.md#t-03). The follow-up asks how many targets support local comparisons, how well conditions are documented and how often one form recurs in distinct documents. Exact recurrence of two forms together remains outside scope. All nine claims remain open. No stage after 002 has been chosen.

**Second return · 2026-12-13.** [Observed and derived findings](../reviews/002-context37-results.md) · Candidate within-assay coverage is high among direct targets with multiple forms. At 753 of 1,078 locally covered direct F targets, no form recurs for the same quantity across documents. Distinct documents do not identify independent experimental units. The [eight reports](../../results/v2/002/context37-20261213T172347132986Z/) contain no estimate of predictive performance. No follow-up study or transition is selected.

**Source interpretation · 2026-12-13.** The [PubChem review](../reviews/002-pubchem-provenance.md) reconciles concentration in one dataset document with wide coverage across other assays. At least 641,323 direct F form–target combinations depend exclusively on assay source 7 in this view. A numeric value alongside a blank relation does not determine the intended comparison operator or outcome. The scope remains unchanged.

**Measurement meaning · 2026-12-13.** [Bounds and examples](../reviews/002-measurement-meaning.md) distinguish an opportunity to compare a form in each class from the ability to order the same two forms on an application-relevant outcome. At least 28,555 shared direct combinations have both local opportunities. The endpoint inventory and illustrative response reversal leave protocol compatibility, measurement uncertainty and desirability unresolved.

**Exposure, benefit and harm · 2026-12-13.** [Two counterexamples](../reviews/002-exposure-benefit-harm.md) separate a time profile from total exposure and separate population rates from a joint outcome. A published comparison of biochemical and cellular potencies also distinguishes rank agreement from agreement in magnitude. The compact reports do not establish which application outcomes or preferences should govern a choice.

**Harm over time · 2026-12-13.** [The risk and duration discussion](../reviews/002-harm-over-time.md) shows that event frequency, persistence and total burden can support different orders even with equal benefit. The published examples concern outcome measurement. The illustrative calculations establish no clinical risk for a ChEMBL record and select no preference rule.

**Missing harm evidence · 2026-12-13.** [The reporting and follow-up review](../reviews/002-missing-harm-evidence.md) separates omitted events, observed zeros and incomplete status. In a hypothetical cohort, identical marginal counts can leave different bounds on benefit without harm once missing status is linked to benefit. The published reporting comparison and source rules provide context. No new audit was run.

**Linkage across domains · 2026-12-13.** The [linkage review](../reviews/002-evidence-linkage.md) finds a common B/F assay document for 91.69% of shared direct combinations but only 63.84% of targets have any such combination. Under the added document condition, 205–452 targets have at least two forms with local opportunities in both classes. The same two forms need not be compared. A separate illustration shows why even all two-way tables may leave a three-way event unresolved.

**Critical synthesis · 2026-12-13.** [The interim synthesis](../reviews/002-critical-synthesis.md) links the two returns to the nine claims. At least 80.6% of direct combinations with both local opportunities have one assay document. The majority conclusion survives setting aside the ten largest shared targets. Independent comparison counts remain unknown. The five questions are open for joint discussion.

**Decision dependencies · 2026-12-14.** The [discussion comparison](../reviews/002-decision-dependencies.md) shows how the population changes common-document coverage even using the same evidence. It relates the five questions to the nine claims and separates historical input time from scan time. No further run or stage transition was agreed.

**Independent reference · 2026-12-14.** The [reference review](../reviews/002-independent-reference.md) distinguishes evidence for orders, gaps, event probabilities and preferences. A synthetic example shows why pooled agreement can coexist with an opposite order in each biological setting. The two verified returns do not evaluate V2 performance.

**Desirability and scales · 2026-12-14.** The [scale review](../reviews/002-desirability-and-scales.md) shows why even exact aggregate outputs can fail to identify weights when component transformations are flexible. The result is conditional. The ChEMBL audits provide no independent scale of application preference.

**Meaning of a raw value · 2026-12-14.** The [measurement discussion](../reviews/002-raw-value-to-desirability.md) distinguishes a conditional physical fraction from a preference. In the direct Kd/nM slice, 4,134 of 5,431 multi-form binding groups have no qualifying activity-level condition values. This does not establish what the original papers reported or whether equilibrium was reached.

**Dependence and ordering · 2026-12-14.** A [mathematical counterexample](../reviews/002-dependence-and-order.md) gives strict rankings that a fixed product of separate terms cannot reproduce even when every row and column increases. Current aggregate reports cannot determine whether these trade-offs occur in one application.

**Reporting unresolved choices · 2026-12-14.** The [comparison of output forms](../reviews/002-scalar-interval-partial-order.md) separates priority ranges from statistical uncertainty and demonstrates a limitation of interval separation. On the fixed V1 step 5 DRD2 front, seven of 15 nondominated alternatives cannot be ranked first by either strictly positive weighted arithmetic or geometric means of the exported layers. This gives no external validation.

**Context and rank · 2026-12-14.** The [cross-target discussion](../reviews/002-context-and-rank.md) derives ceilings on agreement with the V1 overlap labels and bounds cross-target coverage using the existing ChEMBL margins. Among 437,341 direct multi-target forms, at most 7,545 have both classes on each of at least two targets. The number of scientifically comparable cases and the frequency of biological reversals remain unknown.

**Common scales · 2026-12-14.** The [scale comparison](../reviews/002-common-scale.md) distinguishes equality of rank, measured fractions, event probabilities and value. In the direct functional percent slice, 643 of 4,883 multi-form groups have qualifying activity-level condition values on every row with a single recorded signature. This gives no count of comparable protocols or shared reference levels.

**Feature curves · 2026-12-14.** The [curve discussion](../reviews/002-feature-curve.md) isolates the hydrogen bond donor term in four archived V1 formulas. A fitted maximum does not establish a biological optimum. Even identical counts among successes and the same overall rate can coexist with opposite conditional patterns. The existing ChEMBL reports lack the corresponding outcome denominators by donor count.

**Lipophilicity and preference · 2026-12-14.** The [joint interpretation](../reviews/002-lipophilicity-and-preference.md) distinguishes a goal-dependent reversal from a change in sensitivity through overlapping descriptors. The archived step 6 5-HT2A result concerns two paths in the score. It gives no estimate of biological interaction or of how often a preferred order reverses.
