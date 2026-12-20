# Decision log and open questions

[Current status](README.md) · [Initial review](stages/000-scope.md) · [Stage template](stages/TEMPLATE.md)

This log separates working agreements from scientific choices. V2 began with no approved formula or final scientific decision.

## Starting agreements · 2026-12-12

The project owner requested these working arrangements. [Stage 000](stages/000-scope.md) records the evidence available at the start.

| ID | Agreement | Rationale and practical effect |
|---|---|---|
| W-01 | The [research question](README.md) guides discussion. | The existence of a suitable function is a testable hypothesis. Negative results count. |
| W-02 | Interpret each stage before choosing a direction. | A successful run or returned file cannot by itself justify starting the next stage. |
| W-03 | Keep scripts and interpretation in the repository. Run studies on Kaggle. | Save local time and resources by keeping dataset downloads, model execution and computational replication on Kaggle. |
| W-04 | Allow revision at any time. | Preserve the history and document why a change matters for earlier evidence. |
| W-05 | Write all GitHub content in English. | The owner requested this for existing and future contributions. The translation preserves the evidence and leaves the scientific choices open. |

## Notebook agreement · 2026-12-13

**W-06 · Fixed Kaggle cells.** The owner requested a short, stable notebook. The [two cells](MolCompat-V2.ipynb) update the checkout and launch [one repository script](../scripts/kaggle_v2.py). Keep job changes, validation, publication and retry behavior in GitHub. The [workflow](KAGGLE.md#fixed-v2-notebook) preserves pending results. This implements W-03 and leaves the scientific scope unchanged.

## Options raised so far

These topics are open for discussion. Their order carries no priority. Options may be removed or added.

| Open topic | Options and uncertainties | What would help us decide? |
|---|---|---|
| Application | Decision, biological target, desired effect, tissue and prediction time | A real choice between two options and an independent way to assess it |
| Meaning of desirability | Rank, score, probability of a defined outcome or multidimensional report | A clear outcome, intended use and cost of errors |
| Scientific scope | Chemistry, physics, biology, pharmacokinetics, pharmacodynamics, selectivity, safety and interactions | Relevant data, measurement quality and the value of additional information |
| Drug development | Include formulation and manufacturing in the decision or evaluate them separately | Application needs and access to product data |
| Representation and method | Direct aggregation, grouping, feature interactions, context-dependent methods or multitask learning | Fair comparison with a simple baseline and assessment of each component's contribution |
| Constraints and uncertainty | Missing data, critical cases, confidence and the option to abstain | Examples with incomplete information and consequential errors in the chosen application |
| Generalization and interpretation | New structure, different target, independent source or different time period | Tests matched to the claim and checks on explanation stability |

The number of domains, V1's 43 columns, the 33 inputs in each of two saved formulas, weights, desirability functions, thresholds, data splits and metrics are all open to revision. Their use in V1 does not commit V2 to them. See the [evidence behind the counts](V1-EVIDENCE.md).

## Review history

### 2026-12-12 · Keeping three definitions open

[Stage 001](stages/001-desirability.md) examined three meanings of a higher score. The owner chose to keep binding, functional effect, and effect with exposure and safety open for discussion. This choice assigns no weights or priority and does not combine them. Selection awaits discussion of the application and relevant evidence.

### 2026-12-12 · Published approaches reviewed in stage 001

The [literature review](reviews/001-scoring.md) and [evidence tables](reviews/001-evidence.md) document prior work on combining properties and the limits of transferring conclusions across endpoints. The hypotheses are discussion points. All three definitions remain open. No method, experiment or new stage has been selected.

### 2026-12-12 · Application-dependent rankings in stage 001

The [two-target review of V1](reviews/001-context.md) found pairs of structures whose order must reverse to match the labels of the two receptors. This limitation of a fixed ranking leaves open the possibility of a shared context-dependent method. It settles neither the definition of desirability nor how to represent the application or design the scoring architecture.

### 2026-12-12 · Compensation and incomplete evidence in stage 001

The [compensation review](reviews/001-compensation.md) contrasts a low value, a warning, a confirmed conflict with an essential condition and missing information. It records a hypothetical ranking reversal and checks the settings of seven saved V1 fits. No criterion was designated essential. No scoring rule, cutoff or way of handling missing data was selected.

### 2026-12-12 · Feature interactions and the scale of comparison in stage 001

The [interaction review](reviews/001-interactions.md) distinguishes shared information, single-feature nonlinearity, conditional changes and application dependence. Four V1 fits illustrate why a fitted direction can vary even when the reported contribution is small. The review leaves open whether explicit interactions add value. No pair, architecture or test has been selected.

### 2026-12-12 · Ranking and information loss in stage 001

The [scalarization review](reviews/001-scalarization.md) distinguishes representing an agreed ranking from retaining a full profile and predicting an outcome. A worked V1 example shows that changing positive layer weights alone can leave a nondominated candidate unable to rank first under either of two common aggregation rules. The illustrative preference used to select that candidate was chosen after seeing the data. No eligibility rule, scoring method or output format was adopted.

### 2026-12-12 · Independent evidence for a ranking in stage 001

The [ground truth review](reviews/001-ground-truth.md) separates evidence for an order, a meaningful difference and a calibrated probability. It corrects the earlier account of V1 receptor labels in the stage and context notes. V1 takes the highest ID-level median when IDs map to one standardized structure. The pair counts describe the resolution of the five existing binary tasks. No reference outcome, interpretation of the scale or new experiment was selected.

### 2026-12-12 · Uncertainty in stage 001

The [uncertainty review](reviews/001-uncertainty.md) examines nine combinations of three definitions and three score interpretations. Step 5 illustrates the difference between separate and paired performance intervals. A constructed comparison shows why separate estimates can leave the probability of one molecule outranking another unknown. All paths remain open. No method, decision rule, experiment or output format was selected.

### 2026-12-12 · Scope of generalization in stage 001

The [generalization review](reviews/001-generalization.md) examines overlap between receptor pools, the logical limits of changing cutoffs on a fixed score and the dependence of step 6 selection on the earlier full-pool fit. It distinguishes within-task scaffold evaluation from transfer to new chemistry, targets, sources or applications. No transfer setting, architecture, data split or experiment was chosen.

### 2026-12-12 · Interpretability in stage 001

The [interpretability review](reviews/001-interpretability.md) reconstructs three final-fit DRD2 scores from rounded exports, compares one pair and examines a missing layer. It distinguishes fitted weights, local contributions, variation across rows and biological explanations. The example uses a ceiling of 1 to explain a V1 calculation on the log scale. No V2 baseline, explanation method, scoring architecture or experiment was selected.

### 2026-12-12 · Scientific scope in stage 001

The [scope review](reviews/001-scientific-scope.md) compares thirteen scientific areas with the V1 inputs and identifies where an observation could be a predictor, context, a reference outcome or a constraint. It records why formulation matters to some exposure questions and why structural similarity does not measure metabolism. All nine combinations of desirability and score meaning remain open. No new domain, feature set, layer, constraint or experiment was adopted.

### 2026-12-12 · Unit of analysis in stage 001

The [unit of analysis review](reviews/001-unit-of-analysis.md) distinguishes the item being ranked, the context required for prediction, observed records and independent evidence. It considers five possible assessment units and a sixth option for linking several assessments. Two illustrative label questions produce different unresolved counts in the same exports. No unit, joint criterion, missing-data rule, data schema or experiment was selected.

### 2026-12-12 · Scientific synthesis of stage 001

The [synthesis](reviews/001-synthesis.md) brings together the twelve review documents, maps nine possible claims and distinguishes repository findings from conditional arguments and untested hypotheses. A hypothetical comparison isolates the role of missing-value handling in the two original geometric averaging proposals. It provides no basis for selecting either method. Stage 001 remains open. No V2 endpoint, scoring rule, feature set, architecture, dataset, experiment or next stage was adopted.

### 2026-12-12 · Session handoff and proposed continuation

The owner asked to preserve the project for a new Codex session. The [handoff](RESUME.md) links the current findings and includes a reusable prompt. [Data feasibility](DATA-FEASIBILITY.md) is a proposed review of source documentation, linkage, quality, rights and cost for all thirteen areas and nine possible claims. At handoff it had not been conducted. The [subsequent review](reviews/001-data-feasibility.md) now addresses the proposal. This handoff records no scientific selection, stage transition or run request.

### 2026-12-12 · Data feasibility in open stage 001

The owner requested the [documentation review](reviews/001-data-feasibility.md) described in the [brief](DATA-FEASIBILITY.md). It maps thirteen areas and nine claims. Comparable measurements could test specific orders, while meaningful differences and calibrated event probabilities require additional evidence. Separate group rates cannot establish individual co-occurrence. Catalog counts do not measure eligible overlap or establish reuse rights. No datasets or weights were retrieved and no models ran. The stopping point is joint interpretation. No source, formula, feature, priority, experiment, audit or stage change was adopted.

## Stage decisions

### T-01

**2026-12-12 · Close 001 provisionally and open 002 · Approved by the owner**

- **Decision.** Close [001](stages/001-desirability.md#decision-after-discussion) with a revisable interpretation. Start [002 · Empirical data feasibility and coverage analysis](stages/002-data-coverage.md) with source assessment and design. This changes the stage status recorded in the [previous handoff](https://github.com/omidiz/molecule/blob/4903d09040f6467b89827885c953460fe363d941/research/RESUME.md).
- **Reason.** The [synthesis](reviews/001-synthesis.md) distinguishes nine claims. The [documentation review](reviews/001-data-feasibility.md) identifies possible references but cannot measure usable overlap. The next uncertainty concerns actual evidence coverage.
- **Alternatives.** Continuing the audit inside 001 would combine a conceptual question with an empirical one. Selecting a definition first could narrow the search prematurely. The owner chose a separate stage while retaining all nine paths.
- **Scope and revision.** No source, model, formula, feature set, threshold or Kaggle run was selected. V1 and the earlier reviews remain historical evidence. Revisit 001 if the application, available observations or interpretation changes. Interpret coverage before choosing any later stage.
- **Next discussion.** Compare [candidate audit questions](reviews/002-source-assessment.md). Agree on a bounded input and permitted outputs before defining a run.

### T-02

**2026-12-13 · ChEMBL 37 as the first audit input · Approved by the owner**

- **Scope.** Within [stage 002](stages/002-data-coverage.md), inspect the full SQLite release for binding and functional coverage, including overlap on a common target, missing fields, repeat groups and sensitivity to quality checks. Use four CPU workers on Kaggle. The [runner and interpretation guide](CHEMBL-AUDIT.md) records the implementation.
- **Reason.** A single release can reveal how much apparent overlap changes with the unit of analysis and target mapping. Step 5 reused this release, so overlap with V1 remains possible. The [other proposed checks](reviews/002-source-assessment.md) of functional systems and joint clinical outcomes remain available.
- **Limits.** The source choice applies only to this descriptive audit. The numerical screen and direct target subset are diagnostic views. No benchmark dataset, endpoint priority, threshold for desirability, model, formula or later stage has been chosen.
- **Reconsideration.** Confirm the executed revision, input and return files before interpreting real counts. Review the unit, restrictions and exclusions if coverage is concentrated or the observed losses change the question. No follow-on experiment is automatic.

## Evidence checkpoint · 2026-12-13

The owner reported completion on Kaggle and requested a handoff for a new session. Under [T-02](#t-02), the [verified return](reviews/002-chembl37-results.md) supersedes the pending-run status in the [earlier snapshot](https://github.com/omidiz/molecule/blob/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a/research/RESUME.md). The earlier release validation failure remains documented. Successful run provenance · [code 99ab52e](https://github.com/omidiz/molecule/commit/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a) · [results 7c1b9ee](https://github.com/omidiz/molecule/commit/7c1b9ee48aafe0b4f713dab7afc64a5380070f9a).

The [next session](RESUME.md#prompt-for-a-new-codex-session) starts with joint interpretation within 002.5. Discuss target ambiguity, differential exclusions, concentration and the limits of document counts. Shared IDs leave protocol compatibility and independent evidence unresolved. This records evidence only. T-01, T-02 and W-06 stand. Stage 002 remains open, 003 has not started, and no new run or scientific selection is authorized by this checkpoint.

## Interpretation for discussion · 2026-12-13

The [002.5 review](reviews/002-chembl37-interpretation.md) derives concentration, missing-relation and document bounds from the existing return. Including activity counts raises the lower bound on shared direct pairs with multiple assay documents from 1 to 25. The number of independent experiments remains unknown. No new agreement, experiment or stage transition. T-01, T-02 and W-06 stand.

## Comparability and independence review · 2026-12-13

Within 002.5, the owner requested [a scientific review](reviews/002-comparability-independence.md) before considering further work. The current aggregates impose lower bounds on pairs with only one row per class. These bounds cannot establish independent experimental replication. The review distinguishes within-source comparisons, replication and transfer. No eligibility rule, study, outcome priority or stage transition was adopted.

## Comparison, replication and transfer · 2026-12-13

The [002.5 discussion](reviews/002-comparison-replication-transfer.md) maps the three questions across all nine claims. A bound on recurrence of the same two forms in two assay documents illustrates the limits of aggregate counts. Document recurrence is neither necessary nor sufficient for independent experimental replication. No publication requirement, scientific priority, new experiment or stage transition was adopted.

## Follow-up design discussion · 2026-12-13

The owner invited discussion of a possible second ChEMBL 37 audit within 002.5. The [options review](reviews/002-chembl37-follow-up-options.md) compares within-assay coverage, additional provenance and exact recurrence. It documents the release schema and the scale of possible comparisons. The suggested scope is provisional. T-02 remains limited to the first audit. No second study, implementation, execution or stage transition was approved.

### T-03

**2026-12-13 · Owner approval for technical design and GitHub implementation of option 2 in 002.5**

- **Scope.** The owner chose [within-assay coverage plus provenance](reviews/002-chembl37-follow-up-options.md) with all three views. Inventory original and standardized relations before screening. Describe screened and direct coverage separately by class. Count single-form recurrence across assay documents for the same target, class, standardized type and unit. Distinguish shared and disjoint document evidence for B and F.
- **Reason.** The [first return](reviews/002-chembl37-results.md) can establish common target IDs without establishing a shared measurement context. Counts of forms or documents alone cannot identify independent replication.
- **Boundary.** Exclude exact recurrence counts for comparisons between two forms. Preserve [T-02](#t-02), all thirteen areas and A1 through C3. No training population, desirability rule, model or stage change follows.
- **Implementation.** The [second audit guide](CONTEXT-AUDIT.md) documents operational definitions and checks. The fixed notebook now calls the context job via the repository entry point. Actual execution remains with the owner on Kaggle. At this checkpoint only synthetic checks have run for this job. Verify any return and discuss its limitations before a further decision.

## Evidence checkpoint after T-03 · 2026-12-13

The owner reported completion. [Verification and joint interpretation](reviews/002-context37-results.md) link the code and result commits and supersede the interrupted download. Of 46,845 shared direct form–target combinations, 40,634 have a single assay document. Local comparisons, documentary recurrence and transfer remain distinct. This is an evidence update within 002.5. No new experiment, scientific selection or stage transition was approved.

## Evidence clarification within T-03 · 2026-12-13

The [source review](reviews/002-pubchem-provenance.md) links assay source 7 to PubChem BioAssays using ChEMBL documentation. The concentration of direct functional rows and the distribution of assays answer different questions. Existing aggregates bound both. No source was removed and no missing relation was reinterpreted. This documentation update leaves the thirteen areas, all nine claims and stage 002 open.

## Measurement interpretation within 002.5 · 2026-12-13

The [measurement review](reviews/002-measurement-meaning.md) derives form-level bounds from existing group counts under T-03 and explains the limits of ranking by a reported concentration. The examples describe possible interpretations. They establish no scoring rule, comparison threshold, assay preference or new study. All thirteen areas and nine claims remain open.

## Interpretation of exposure and joint outcomes within 002.5 · 2026-12-13

The [discussion note](reviews/002-exposure-benefit-harm.md) clarifies when dominance on separate outcomes would resolve a preference and when missing joint information can reverse an order. The examples establish no criterion, aggregation rule or new experiment. The scope of T-03 is unchanged.

## Interpretation of rare and persistent harm within 002.5 · 2026-12-13

The [discussion of severity and timing](reviews/002-harm-over-time.md) separates a joint event order from a value judgment. The numerical trade-offs depend on illustrative assumptions. No time horizon, severity scale, risk tolerance or new experiment has been agreed. Stage 002 remains open.

## Interpretation of absent and zero event counts within 002.5 · 2026-12-13

The [evidence review](reviews/002-missing-harm-evidence.md) distinguishes reporting limits, uncertainty after zero events and bounds from incomplete follow-up. The regulatory reporting frequency and illustrative confidence level set no MolCompat threshold. No data source, imputation rule or new experiment has been agreed.

## Interpretation of links across domains within 002.5 · 2026-12-13

The [linkage review](reviews/002-evidence-linkage.md) uses existing T-03 summaries to distinguish target coverage, document overlap and comparison opportunities. Document overlap is an illustrative condition. The review adopts no evidence filter, linkage policy, ranking priority or experiment. The nine claims and thirteen areas remain open.

## Interim synthesis within 002.5 · 2026-12-13

The [critical synthesis](reviews/002-critical-synthesis.md) derives a conditional bound on single-document coverage from existing aggregate reports and compares five open questions. The concentration check selects no target or eligibility rule. No further experiment, scientific priority or stage transition has been agreed. T-03 remains unchanged.

## Comparing five discussion questions within 002.5 · 2026-12-14

The [dependency and cost review](reviews/002-decision-dependencies.md) contrasts two ways of averaging the same coverage event and a separate target-level existence question. No averaging rule, use, priority or experiment was selected. The five questions do not revise T-03 or assign an order to the nine claims.

## Independent references in 002.5 · 2026-12-14

The [reference discussion](reviews/002-independent-reference.md) illustrates how pooled agreement with event forecasts can coexist with a reversed order within each setting. The example is mathematical and provides no estimate of V2 performance. No reference, metric, priority or experiment was selected.

## Interpretation of component scales in 002.5 · 2026-12-14

The [desirability discussion](reviews/002-desirability-and-scales.md) separates measured consequences, defined events and value judgments. The algebraic examples describe limitations of interpreting geometric weights when the component scales can change. They select no scale, weight, method, scientific priority or experiment. All nine claims remain open.

## Interpreting raw values within 002.5 · 2026-12-14

The [measurement discussion](reviews/002-raw-value-to-desirability.md) uses equilibrium occupancy as an illustration of the distinction between order, magnitude and preference. No Kd requirement, normalization, endpoint, geometric rule, model or experiment was selected. T-03 and the current stage remain unchanged.

## Dependence and ordering in 002.5 · 2026-12-14

The [ranking discussion](reviews/002-dependence-and-order.md) gives a conditional limit of separate feature contributions and a reproducible arithmetic check. It establishes no frequency of such cases in the project. No feature pair, aggregation rule, experimental scope or stage transition has been selected.

## Partial orders and output interpretation in 002.5 · 2026-12-14

The [output discussion](reviews/002-scalar-interval-partial-order.md) distinguishes unresolved trade-offs, unknown outcomes and indifference. The V1 front calculation is descriptive. No shortlist, output format, priority, weight, new experiment or transition has been agreed.

## Context and rank in 002.5 · 2026-12-14

The [context discussion](reviews/002-context-and-rank.md) distinguishes one fixed ordering from one method that can respond to changes of use. The label ceilings and coverage bounds select no evaluation metric, context input, target, method or new experiment. T-03 remains unchanged.

## Cross-application scales in 002.5 · 2026-12-14

The [common-scale discussion](reviews/002-common-scale.md) asks what evidence would justify comparing scores across uses. The hypothetical anchors and the review of percent units in T-03 select no reference, normalization, eligibility criterion, scientific priority or experiment. Stage 002 remains open.

## Shape of a feature curve in 002.5 · 2026-12-14

The [feature discussion](reviews/002-feature-curve.md) distinguishes the family specified in V1, the parameters fitted within it and the evidence needed to interpret the curve. The donor-count illustration and fictional populations select no V2 feature, transformation, reference group, method or experiment. Both geometric hypotheses and alternatives remain open.

## Lipophilicity and conditional preferences in 002.5 · 2026-12-14

The [lipophilicity review](reviews/002-lipophilicity-and-preference.md) uses a fictional goal and existing V1 coefficients. Neither the goal nor the archived descriptor ranges are V2 criteria. No raw or composite feature, architecture, experiment or stage transition was selected.

## Final scientific decisions

None recorded. Replace this sentence with the first decision when made. The following template can be used for substantive changes.

```markdown
### ID and date | Short title

- Status and scope of validity
- Links to the stage record, interpretation and evidence
- Choice and rationale
- Alternatives considered and reasons for rejection or deferral
- Limitations, uncertainty and conditions for reconsideration
- Earlier decision affected and implications for prior evidence
- Next action if agreed, or reason for stopping
```

When a decision changes, retain the original text and reasoning. Link its replacement beside it. The [research home page](README.md) points to the current record.
