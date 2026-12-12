# Stage 001 | What does a higher score mean?

**Date** 2026-12-12 · **Work type** Review of existing evidence · **Status** Closed 2026-12-12 with a provisional conclusion · [Stage 002](002-data-coverage.md)

[Research question](../README.md) · [Stage 000](000-scope.md) · [Decision log](../DECISIONS.md) · [V1 evidence](../V1-EVIDENCE.md) · [Scientific synthesis](../reviews/001-synthesis.md)

When comparing two molecules for a specific application, which observation would justify giving one a higher rank? This stage explores the meaning of that ranking. No function, weight, threshold, receptor or dataset has been selected for V2.

## Three candidate definitions with equal standing

In each case we assume the choice precedes the outcome used for evaluation. Keep the outcome for each sample separate from its prediction inputs. Row order carries no priority.

| Definition | Claim behind a higher rank | Independent observation for evaluation | Limits of repository evidence |
|---|---|---|---|
| A · Binding | We expect stronger binding to a specified target under comparable conditions. | Independent binding measurement for the same target with known measurement type and conditions | The two V1 receptor labels distinguish two classes. They cannot establish the exact order of two members of one class. |
| B · Functional effect | We expect a response closer to the desired direction and magnitude in the same context. Report exposure and safety separately. | Comparable functional assay matching a previously described effect, with context and observation time | None of the five reviewed tasks defined a corresponding functional observation to evaluate this claim. |
| C · Effect with exposure and safety | We expect the desired effect at an achievable exposure with acceptable risk under the intended conditions. | Matched evidence of effect, amount and timing of drug exposure at the relevant site, and safety outcomes in the same context | Current reports do not link all three for the same compounds and conditions. How to evaluate trade-offs is also open. |

In definition C, “acceptable” has no numerical threshold yet. Missing safety data alone establish neither safety nor harm.

## An example that separates the definitions

This is a hypothetical illustration. Molecule A binds more strongly in a comparable assay. Molecule B comes closer to the desired functional effect. Exposure and safety data are insufficient for a comparison.

| Question | Conclusion supported by the example |
|---|---|
| Which molecule showed stronger binding? | A |
| Which came closer to the desired effect? | B |
| Which was more suitable overall in terms of effect, exposure and safety? | Insufficient evidence to choose a winner. |

The choice changes because success means something different in each question. Changing weights alone cannot tell us which question to answer.

## Repository observations

The [V1 task definitions](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/src/molcompat/benchmark/tasks.py#L49-L102) orient each label so that one indicates the preferred outcome for that task. Its meaning varies across tasks.

| Earlier task | Molecules | Negative evaluation label | Negatives |
|---|---:|---|---:|
| `clintox-tox` | 1,398 | Recorded clinical trial failure due to toxicity | 103 |
| `clintox-approved` | 1,398 | No approval label in the data | 39 |
| `approved-withdrawn` | 2,175 | Flagged for market withdrawal | 270 |
| `neuro-drd2` | 1,000 | Below the working DRD2 binding cutoff | 218 |
| `neuro-5ht2a` | 1,000 | Below the working 5-HT2A binding cutoff | 167 |

Counts come from the [step 4 report](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/results/step4_v3_benchmark/summary.md), [step 5 report](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/results/step5_planner/summary.md) and [five-task comparison](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/results/fingerprint_baselines/summary.md). Adding them would double-count molecules.

### One collection, two meanings of success

The `meta.trained_on.molecule_hashes` lists in the [toxicity fit](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/results/step4_v3_benchmark/clintox-tox/formula.json) and [approval fit](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/results/step4_v3_benchmark/clintox-approved/formula.json) are identical, with 1,398 distinct identifiers each. The identifiers come from [short hashes of structural representations](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/src/molcompat/benchmark/pipeline.py#L220-L223).

**Inference from counts.** Even if all 39 approval negatives were among the 103 toxicity negatives, at least 64 records would have different labels across tasks. This is a lower bound. We did not reconstruct the joint label table, so the exact count remains unknown.

**Interpretation limit.** This result concerns processed labels. [ClinTox preparation](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/src/molcompat/data/datasets.py#L123-L131) aggregates approval and toxicity flags separately. The discrepancy does not tell us about an individual patient, why a drug was approved or whether a source record was incorrect.

### What does the binding evidence cover?

The [V1 receptor label logic](https://github.com/omidiz/molecule/blob/f5e84193ed8e246bdd5a6e186d918ff2f9553454/src/molcompat/data/neuro.py#L1-L58) accepts eligible binding measurements of `Ki`, `Kd` and `IC50`. V1 takes the median `pChEMBL` per ChEMBL molecule ID, then [keeps the largest median for each standardized structure](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L390-L403) before applying the cutoff. V2 has no chosen threshold.

The [ChEMBL guide](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions) records binding and functional assays in distinct categories. A shared scale enables approximate comparisons. A [study of assays from multiple sources](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) also shows how differences in assay conditions can affect comparisons even for one target. Assay compatibility remains open for evaluating continuous binding strength.

## Interpretation and conditions for reconsideration

- **Definition A** has relevant binding classification evidence. Establishing an exact ranking requires comparable data and independent evaluation.
- **Definition B** can be tested directly if a relevant functional observation becomes available. Current evidence cannot distinguish an undesirable effect from missing functional information.
- **Definition C** needs evidence specific to the application. Combining separate binding, approval and toxicity results without matching molecule, context and exposure conditions cannot provide an independent reference.

We used the [OECD principles for evaluating structure–activity models](https://www.oecd.org/content/dam/oecd/en/topics/policy-sub-issues/assessment-of-chemicals/oecd-principles-for-the-validation-for-regulatory-purposes-of-quantitative-structure-activity-relationship-models.pdf) to distinguish a measurable endpoint from the domain of applicability, and [ICH E4 guidance](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/e4-dose-response-information-support-drug-registration) for the relationship between exposure and desirable and undesirable effects. These sources leave the choice among definitions to the project.

## Review of published methods

We compared [24 approaches across six groups](../reviews/001-evidence.md) by score meaning, inputs, evaluation and limitations. The [review synthesis](../reviews/001-scoring.md) covers prior work, differences from V1 and testable hypotheses.

**Observation.** [QED](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22270643/) combines property desirabilities using a geometric mean. A [2008 paper](https://pubmed.ncbi.nlm.nih.gov/18855460/) proposed combining potency, bioavailability and safety. [CQS](https://pubmed.ncbi.nlm.nih.gov/37660984/) combined on-target potency with pharmacokinetic parameters.

**Interpretation.** Can we explain why one new molecule ranks above another and use an independent observation to confirm or challenge that ranking?

**Limitation.** The methods were evaluated on different endpoints and populations. This review cannot establish a best method, definitive novelty or a superior definition.

## When the molecule stays the same and the application changes

The [review of context-dependent rankings](../reviews/001-context.md) connects traceable repository rows with published examples of tissue-dependent responses and competing clinical outcomes.

**Observation.** Of 41 shared structure strings in the V1 step 5 outputs, two met the earlier binding cutoff only for DRD2 and seven only for 5-HT2A. QED and CNS-MPO4 scores for each structure were identical across files.

**Conditional inference.** If label one outranks zero for each target, each of the 14 pairs formed across these groups requires opposite orders for the two targets. A fixed ranking cannot satisfy both preferences. A shared method that accounts for the application remains an option.

**Limitation.** The 14 pairs comprise nine structures. The data cannot establish biological selectivity, functional effect or overall drug preference. No experiment was run to assess model superiority.

## Can strengths compensate for weaknesses?

The [compensation review](../reviews/001-compensation.md) addresses the earlier question about conclusions supported by binding evidence alone. A narrow binding claim can stand when functional response, exposure or safety remains unknown. Those missing observations limit any broader claim.

**Illustration.** A fictional profile of 95, 98, 99, 93 and 10 ranks above a uniform 70 under the equal-weight arithmetic mean and below it under the equal-weight geometric mean. Both rank it above a uniform 60. Omitting the final entry reverses its geometric ranking against the uniform 70 without adding evidence.

**Repository observation.** Five saved full-data fits from V1 steps 4 v3 and 5 used soft veto penalties. Both reviewed step 6 fits had the gate off. These settings provide no evidence that a specific safety requirement is valid.

**Interpretation and limit.** A confirmed violation of an essential requirement would prevent qualification under that requirement. Missing evidence can leave qualification unknown. Whether any particular property should be essential depends on the application and remains open.

## When does one feature change the value of another?

The [feature interaction review](../reviews/001-interactions.md) distinguishes a change in the size of an advantage from a reversal of the preferred choice. It traces the contributions of individual and composite inputs and compares four saved fits.

**Observation.** In steps 5 and 6, the fitted QED term decreases for DRD2 and increases for 5-HT2A. Its reported contribution varies little across training examples in all four fits. Within DRD2, the direction of the median RDKit strain term changes between steps.

**Interpretation and limit.** With the same fit, available columns and positive veto factor, the V1 geometric aggregation is additive on the log scale. Separate single-column terms alone cannot reverse a preference for the same two feature values when only a second column changes. Composite inputs can carry dependencies between their components. Differences across fitted models do not establish a biological interaction.

## What can a single score preserve?

The [scalarization review](../reviews/001-scalarization.md) considers preference representation, multi-criteria decision analysis, multi-attribute utility and Pareto dominance. A finite list with complete, transitive preferences admits a numerical ordering. The ordering alone cannot recover the underlying profiles or tell us whether the method will generalize.

**Observation.** The step 5 DRD2 front contains 15 rows. Biology is constant. Lines 4, 11 and 8 of its CSV illustrate a trade-off between chemistry and physics.

**Inference.** With those layer scores fixed, the candidate on line 11 cannot rank first under any fixed positive weighted sum or weighted geometric mean. The other two candidates' coordinate-wise arithmetic and geometric means each exceed its chemistry and physics values and match its biology value. Under either method, at least one of those two candidates must score higher.

**Limitation.** This is an example about a choice of aggregation. It does not identify a biologically superior candidate, disprove the possibility of a single score or evaluate an independent outcome.

## What evidence could test an ordering?

The [review of independent evidence](../reviews/001-ground-truth.md) asks what would support or contradict a score of 90 for one molecule and 70 for another under each definition. It also clarifies how V1 combines measurements across identifiers.

**Observation.** In the step 5 DRD2 pool, 170,476 of 499,500 distinct pairs have different binary labels. On the recorded front, 14 of 105 pairs do. All three examples in the preceding section share a label.

**Interpretation.** The labels leave the relative binding strengths of the three examples unresolved. A comparable independent measurement could help test their order. A claim about the biological size of the gap or the probability of success would require additional evidence.

**Limitation.** These counts describe whole pools and depend on class balance. The reported ROC-AUC compares opposite classes within held-out folds. The fitted front offers no independent validation.

## How certain is a ranking?

The [uncertainty review](../reviews/001-uncertainty.md) considers ranking, magnitude and probability for each definition of desirability. All nine combinations remain open. The review distinguishes uncertainty in measurements and predictions from disagreement about priorities.

**Observation.** In step 5, separate ROC-AUC intervals for the V1 formula and logistic regression overlap on both targets. The 95% paired interval for the formula minus logistic regression is [−0.080, −0.007] on DRD2 and [−0.029, 0.074] on 5-HT2A.

**Interpretation.** The DRD2 comparison favors logistic regression under this evaluation. The 5-HT2A comparison remains unresolved. Evaluating the difference directly retains information about how estimates vary together.

**Limitation.** These intervals describe comparisons of methods using fixed held-out predictions. They cannot tell us how likely one molecule is to outrank another. Even complete separate distributions for two molecules can leave their joint behavior unknown.

## What could generalize to a new application?

The [generalization review](../reviews/001-generalization.md) distinguishes one fixed ordering, a frozen function with context inputs, local adaptation and separate fits. The possibilities remain open for each definition and score meaning.

**Observation.** The two step 5 pools share 41 exact SMILES and 113 distinct scaffold keys. For each target, all 120 step 6 rows match step 5 structures, scaffold keys and labels. The step 6 selector uses objectives from the step 5 fit.

**Conditional inference.** One molecule-only ordering with a higher-is-better cutoff for each target produces nested positive sets. The matched labels contain both DRD2-only and 5-HT2A-only positives. At least two of the 82 recorded labels must disagree with any such rule. A shared function with context-dependent ordering can avoid that logical restriction.

**Limitation.** This is a constraint on reproducing recorded labels. The V1 scaffold folds evaluate separate tasks. They do not establish transfer to unseen targets, and step 6 does not supply a new external sample.

## What would an interpretable score explain?

The [interpretability review](../reviews/001-interpretability.md) traces the saved V1 computation and distinguishes explaining a single prediction from comparing two candidates, describing a fitted rule or investigating a biological mechanism.

**Observation.** On line 3 of the step 6 DRD2 exports, the final fit gives approximately 0.207575 from the rounded layers. The held-out prediction is 0.792404. On line 39 the final fit gives about 0.982916 with no biology layer available.

**Interpretation.** Relative to a reference of 1 for each layer, physics accounts for 89.95% of the log shortfall on line 3 despite having a smaller weight than biology. The reference, scale, fitted model and available inputs all matter.

**Limitation.** This attribution concerns the final fit. It does not explain the held-out prediction or establish a biological mechanism. The compact layer scores alone do not reveal the individual physics contributions.

## Which scientific areas belong in the comparison?

The [scope review](../reviews/001-scientific-scope.md) considers thirteen overlapping areas. It distinguishes molecular structure, biological context, a proposed use and the feasibility of a particular product. The four domains in the research question leave the choice of evidence open.

**Observation.** Both step 6 fits use the same 33 of 43 columns. Two of the six biology columns estimate binding and four report confidence in a predicted structure. The two metabolite similarity columns describe structural resemblance. None directly measures the molecule's metabolic fate, functional response or exposure over time.

**Interpretation.** A formulation can change peak exposure while leaving the active ingredient unchanged. For a question about exposure, the formulation may need to be specified or held fixed. For a narrowly defined binding comparison the release profile may be irrelevant.

**Limitation.** The product example does not identify a superior treatment. The review describes possible evidence roles. It establishes neither a required feature set nor an additional biological endpoint.

## What receives a score?

The [unit of analysis review](../reviews/001-unit-of-analysis.md) compares a structure, a molecule–target pair, a pair within a biological system, a proposed use and a drug product. The sixth option links assessments made at several of these levels. Each decision may compare molecules while holding a different context fixed.

**Observation.** The two step 5 prediction exports contain 2,000 structure–target rows for 1,959 distinct SMILES. Only 41 structures have records for both targets. Requiring two positive labels leaves 1,542 cases unresolved. Asking whether either label is positive leaves 376 unresolved.

**Interpretation.** One negative label rules out two positives. One positive label establishes at least one positive. The amount of evidence needed depends on the question even when the candidate set stays unchanged.

**Limitation.** The files are sampled. A missing row does not establish a negative result or absence from the original source. Both questions illustrate evidence coverage. Neither is an adopted biological objective.

## Reading the findings together

The [scientific synthesis](../reviews/001-synthesis.md) maps the three definitions against rank, magnitude and probability. The resulting nine claims can share a method, but each requires its own reference evidence. The reviews distinguish mathematical limits, observations from V1 and hypotheses still requiring independent tests.

**Conditional result.** With identical positive inputs, fixed normalized weights and geometric means at both levels, a direct calculation using the corresponding effective weights gives the same result. In a [constructed example](../reviews/001-weight-example.svg), removing a single value leaves one calculation unchanged and reverses the order under a different redistribution of weight. Grouping by itself cannot explain that reversal.

**Discussion.** A useful way to examine the alternatives is to take one pair of candidates and state what remains fixed, what a higher score would assert and which independent observation could overturn the comparison. The synthesis lists possible evidence for each path. None has priority.

## Can the nine claims be checked with available evidence?

The [documentation review](../reviews/001-data-feasibility.md) addresses the [original brief](../DATA-FEASIBILITY.md) across all thirteen areas. The [handoff at review time](https://github.com/omidiz/molecule/blob/4903d09040f6467b89827885c953460fe363d941/research/RESUME.md) preserved the findings for discussion.

**Observation.** Sources distinguish molecular forms, assay endpoints, systems, products and study groups. Matching a target and unit can still leave different protocols. V1 step 5 already drew on ChEMBL 37. A second export could reuse the same observations.

**Conditional inference.** In a ten-person illustration, eight people meet each of three criteria separately. Between four and eight could meet all three. Separate rates cannot identify the joint event. Even linked observations would leave the priorities for C1 and value scale for C2 open.

**Limit.** Documentation does not establish usable intersections, permission for every derived output, or runtime on the owner's notebook. An absent reference leaves a claim untested. No data audit or Kaggle run was initiated.

## Decision after discussion

**Closed provisionally on 2026-12-12.** The owner approved [T-01](../DECISIONS.md#t-01) after interpreting the [synthesis](../reviews/001-synthesis.md) and [data feasibility review](../reviews/001-data-feasibility.md). Desirability depends on the intended use and conditions of assessment. Whether a single interpretable function can generalize remains an open hypothesis. Each claim needs an independent, comparable reference. [Stage 002](002-data-coverage.md) will examine the availability of that evidence before a choice of endpoint or scoring method.

All three definitions and all three meanings of a score remain open. The amount of binding evidence gives binding no priority. Open choices include the following.

- Which item receives the assessment, what stays fixed for the comparison and which observations provide independent evidence?
- Which outcomes or conditions matter enough to reverse a preference or rule out a candidate?
- What can we claim for pairs with the same label, missing evidence or unresolved trade-offs?
- When would uncertainty justify a conditional ranking, several alternatives or withholding an order?
- What scope of generalization and local adaptation would serve the application?
- Which explanations would a reader need and how could their accuracy be checked?

This stage reviewed code, compact reports and scientific sources. No raw datasets were retrieved, no models were run or fitted and no new Kaggle command was needed. No experiment was selected. Revisit this conclusion if a concrete application or new evidence changes what a higher score can legitimately claim.
