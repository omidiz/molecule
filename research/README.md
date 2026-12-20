# MolCompat V2 research

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

This question guides the project. How much relevant information can a single number retain? Finding that a single score is inadequate for a particular application would be a valid research result.

**[Resume in a new Codex session](RESUME.md) · [Copy the start prompt](RESUME.md#prompt-for-a-new-codex-session) · [Data feasibility review](reviews/001-data-feasibility.md)**

## Current status

Update this table and the linked stage record whenever the stage changes or results arrive.

| Topic | Status |
|---|---|
| Current stage | [002 · Empirical data feasibility and coverage analysis](stages/002-data-coverage.md) · Active, at joint interpretation within 002.5 |
| Latest work | [Lipophilicity and preference](reviews/002-lipophilicity-and-preference.md) · A hypothetical log D goal reverses the preferred log P across two pKa values. In a separate V1 calculation, updating a composite changes the sign of a small score effect in one fit. |
| Feature curves | [What determines a feature curve?](reviews/002-feature-curve.md) · Four saved V1 donor-count terms peak at the same integer with different sensitivities. [Five examples](reviews/002-feature-curve.svg) show how the eligible population changes the shape of the success rate. |
| Common scales | [A common scale across applications](reviews/002-common-scale.md) · Two local rankings of two candidates allow six strict orders across uses. In the direct functional percent slice, 4,155 of 4,883 multi-form groups lack qualifying activity-level condition values. |
| Cross-target rank | [Context and rank](reviews/002-context-and-rank.md) · A fixed ranking can agree with 95.57% of the distinguishable within-receptor comparisons in the V1 overlap while missing one direction for every conflicting pair. The direct ChEMBL margins bound multi-target coverage with both classes at 20 to 7,545 forms. |
| Output choices | [Scalar scores, ranges and partial orders](reviews/002-scalar-interval-partial-order.md) · Of 15 nondominated V1 DRD2 front members, the same eight can win under either family of positive arithmetic or geometric weights on the fixed layer scores. |
| Dependence and ordering | [Dependence and ordering](reviews/002-dependence-and-order.md) · Separate positive component functions with fixed geometric weights cannot represent six of the 42 strictly increasing orders on a hypothetical 3 × 3 grid. Biological prevalence remains unknown. |
| Raw values | [From raw measurement to desirability](reviews/002-raw-value-to-desirability.md) · A geometric product can preserve the order of a physical fraction while failing to reproduce its magnitude. The example uses hypothetical concentrations. |
| Component scales | [Desirability and measurement scales](reviews/002-desirability-and-scales.md) · With flexible component scales, different weights can represent the same geometric score. Independent scale evidence affects what can be inferred about importance. |
| Independent references | [Independent references and a reversal across contexts](reviews/002-independent-reference.md) · In a worked example, pooled event frequencies match both forecasts while the order reverses in each setting. |
| Decision dependencies | [Dependencies and costs of five discussion options](reviews/002-decision-dependencies.md) · Common-document coverage is 91.69% across shared direct form–target combinations and 55.04% when each of the 885 targets counts equally. |
| Critical synthesis | [Critical synthesis of both returns](reviews/002-critical-synthesis.md) · Among shared direct combinations with a local comparison opportunity in each class, at least 80.6% have only one assay document. Independent reference counts remain unknown. |
| Evidence linkage | [Linking evidence across domains](reviews/002-evidence-linkage.md) · 42,950 of 46,845 shared direct combinations have a common B/F document. Only 565 of 885 targets have any such combination. Even full two-way tables can leave a three-way outcome unresolved. |
| Missing evidence | [Missing and zero adverse event counts](reviews/002-missing-harm-evidence.md) · Reporting rules affect visibility. Which outcomes are missing can determine whether a joint event order is identifiable. |
| Harm over time | [Rare persistent and frequent transient harm](reviews/002-harm-over-time.md) · A joint event can favor one alternative while its expected burden is higher. The examples distinguish risk, timing and value. |
| Exposure review | [Exposure, benefit and harm](reviews/002-exposure-benefit-harm.md) · Worked examples show why equal exposure area can hide opposite response orders and why better separate rates can leave joint outcomes unresolved. |
| Measurement review | [Measurement meaning and bounds on local comparisons](reviews/002-measurement-meaning.md) · At least 28,555 of 46,845 shared direct combinations have a comparator in each class. The comparator can differ across classes. |
| Source review | [PubChem provenance and blank relations](reviews/002-pubchem-provenance.md) · Source 7 contributes 69.88% of direct functional activity rows. At least 11,597 of 14,596 direct functional assays with local comparisons come from other sources. |
| Second return | [Second ChEMBL 37 return verified](reviews/002-context37-results.md) · [T-03](DECISIONS.md#t-03) · Direct targets with a candidate comparison within one assay and quantity include 5,798 of 6,115 B and 1,078 of 1,200 F targets with at least two forms. |
| Interpretation | [Document overlap](reviews/002-context37-results.md#document-overlap) · The [earlier 540-target ceiling](reviews/002-comparison-replication-transfer.md) falls to 211 for the narrow two-form, two-class, two-document pattern. Actual recurrence and independence remain unresolved. |
| Evidence limits | [Comparability and independence](reviews/002-comparability-independence.md) · At least 9,473 of 46,845 shared direct pairs have exactly one binding row and one functional row. The number of independent experiments remains unknown. |
| Coverage | The [first bounds](reviews/002-chembl37-interpretation.md) are refined by [document counts](reviews/002-context37-results.md#document-overlap). Of 46,845 shared direct combinations, 40,634 have one assay document and 6,211 have several. |
| First return | [Verified ChEMBL 37 findings](reviews/002-chembl37-results.md) · 161,539 forms share a target ID across assay classes in the broad view. 39,300 share a direct single-protein target after screening. [T-02](DECISIONS.md#t-02) covers this audit only. |
| Previous stage | [001 closed provisionally](stages/001-desirability.md#decision-after-discussion) by [T-01](DECISIONS.md#t-01). All nine claims remain open with equal standing. |
| Open question | How many independent observations survive identity, context, measurement, timing and reuse checks for each claim? |
| Next discussion | Would the intended use require a single choice or a shortlist? Which comparisons depend on uncertain measurements, and which depend on priorities? [Five questions](reviews/002-decision-dependencies.md) remain open. |
| Kaggle | [First return](../results/v2/002/chembl37-20261213T063753855770Z/) · [Second return](../results/v2/002/context37-20261213T172347132986Z/) · [code 04e812a](https://github.com/omidiz/molecule/commit/04e812ae635a241c0e7131e0279cebf7edd6fa54) · [results cad108e](https://github.com/omidiz/molecule/commit/cad108e74af1a82c093e0d16f607e280c837bcaa) · Keep the [two fixed cells](MolCompat-V2.ipynb). Neither audit needs a rerun. |

## Where to continue

| Purpose | Document |
|---|---|
| Interpret the completed first audit | [Results and limits](reviews/002-chembl37-results.md) · [Report definitions](CHEMBL-AUDIT.md) · [Stage 002 design](stages/002-data-coverage.md) · [Source assessment](reviews/002-source-assessment.md) |
| Check what the source documentation can establish | [Data feasibility](reviews/001-data-feasibility.md) and [original brief](DATA-FEASIBILITY.md) |
| Read the findings together and compare open paths | [Scientific synthesis, conflicts and evidence needed for a first study](reviews/001-synthesis.md) |
| Revisit the starting point | [000 · Scope and prior evidence](stages/000-scope.md) |
| Understand why changing the target can reverse a ranking | [Two receptors, tissue context and decision criteria](reviews/001-context.md) |
| Distinguish a trade-off, a failed requirement and an unknown outcome | [Compensation and incomplete evidence](reviews/001-compensation.md) |
| Distinguish overlapping inputs from feature interactions | [Conditional effects, ranking reversals and V1 evidence](reviews/001-interactions.md) |
| Understand what a single score can preserve | [Preference, Pareto dominance and a DRD2 example](reviews/001-scalarization.md) |
| Check what an independent observation could settle | [The meaning of 90 versus 70 and pair counts for five tasks](reviews/001-ground-truth.md) |
| Distinguish uncertainty about benchmark performance, one outcome and a pair of molecules | [Paired intervals and nine open interpretations](reviews/001-uncertainty.md) |
| Check which kinds of transfer V1 evaluated | [New structures, targets and biological applications](reviews/001-generalization.md) |
| Trace a score and distinguish a weight from a contribution | [Individual explanations, missing layers and variation across fits](reviews/001-interpretability.md) |
| Distinguish molecular properties, use conditions, outcomes and development constraints | [Thirteen scientific areas and the roles of the 43 V1 columns](reviews/001-scientific-scope.md) |
| Identify the item being scored and the observations that can support it | [Six assessment options and a two-target coverage check](reviews/001-unit-of-analysis.md) |
| Compare definitions of desirability with published work | [Findings and open questions](reviews/001-scoring.md) and [methods, evaluation and sources](reviews/001-evidence.md) |
| Distinguish agreements from open choices | [Decision log and options under consideration](DECISIONS.md) |
| Connect the question, data, method and interpretation | [Research architecture](ARCHITECTURE.md) |
| Understand the roles of GitHub and Kaggle | [Running a study and returning results](KAGGLE.md) |
| Check the difference between 43 columns and 33 features | [V1 evidence and complete column inventory](V1-EVIDENCE.md) |
| Document a new question after a decision | [Editable stage template](stages/TEMPLATE.md) |
| Return to the V1 implementation and paper | [Repository guide](../README.md) and [V1 handoff](../HANDOFF.md) |

## How we proceed

Each stage identifies the uncertainty it addresses. A documented review can inform a decision as effectively as a computational run.

```mermaid
flowchart TD
    Q["One specific question"] --> E{"Enough evidence?"}
    E -->|Yes| R["Review the evidence"]
    E -->|No| P["Choose how to gather evidence"]
    P --> L["Read literature or prior results"]
    P --> K["Run a defined task on Kaggle"]
    L --> R
    K --> R
    R --> I["Interpret and document limitations"]
    I --> D{"Decision after discussion"}
    D -->|Revise| Q
    D -->|Continue| N["Define the next question"]
    D -->|Stop| H["Record why and when to revisit"]
```

- **Before a run**, state what it should clarify and what result could change our view.
- **After a run**, check completeness and identify the script version that produced the output. Record observations, interpretations and limitations separately.
- **After a decision**, link to the evidence. When changing course, document why and link to the earlier decision. Record numbers serve as references and do not prescribe an experiment sequence.

V2 names the new research track. The repository retains the V1 software version, results and methods.
