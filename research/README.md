# MolCompat V2 research

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

This question guides the project. How much relevant information can a single number retain? Finding that a single score is inadequate for a particular application would be a valid research result.

**[Resume in a new Codex session](RESUME.md) · [Copy the start prompt](RESUME.md#prompt-for-a-new-codex-session) · [Data feasibility review](reviews/001-data-feasibility.md)**

## Current status

Update this table and the linked stage record whenever the stage changes or results arrive.

| Topic | Status |
|---|---|
| Current stage | [002 · Empirical data feasibility and coverage analysis](stages/002-data-coverage.md) · Active, at joint interpretation within 002.5 |
| Latest work | [T-03](DECISIONS.md#t-03) · [Second ChEMBL 37 audit](CONTEXT-AUDIT.md) implemented for Kaggle. Option 2 covers within-assay comparisons and provenance in all three views. The [download attempt](CONTEXT-AUDIT.md#download-interruption) stopped before analysis. [Recovery instructions](KAGGLE.md#chembl-37-download-recovery) are available. No verified second return yet. |
| Interpretation | [Comparison, replication and transfer](reviews/002-comparison-replication-transfer.md) · The same evidence can answer different questions. At most 540 direct targets could have the same two forms and both classes in each of two documents. Independent replication remains unresolved. |
| Evidence limits | [Comparability and independence](reviews/002-comparability-independence.md) · At least 9,473 of 46,845 shared direct pairs have exactly one binding row and one functional row. The number of independent experiments remains unknown. |
| Coverage | [002.5 interpretation](reviews/002-chembl37-interpretation.md) · Median of four shared forms across 885 direct targets with overlap. At least 32,642 of 46,845 shared pairs have a single assay document ID. Discussion remains open. |
| First return | [Verified ChEMBL 37 findings](reviews/002-chembl37-results.md) · 161,539 forms share a target ID across assay classes in the broad view. 39,300 share a direct single-protein target after screening. [T-02](DECISIONS.md#t-02) covers this audit only. |
| Previous stage | [001 closed provisionally](stages/001-desirability.md#decision-after-discussion) by [T-01](DECISIONS.md#t-01). All nine claims remain open with equal standing. |
| Open question | How many independent observations survive identity, context, measurement, timing and reuse checks for each claim? |
| Next discussion | After a verified return, compare local coverage, documented conditions and source dependence. Exact recurrence of two forms together remains outside scope. |
| Kaggle | [Eight verified reports](../results/v2/002/chembl37-20261213T063753855770Z/) · [code 99ab52e](https://github.com/omidiz/molecule/commit/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a) · [results 7c1b9ee](https://github.com/omidiz/molecule/commit/7c1b9ee48aafe0b4f713dab7afc64a5380070f9a) · Keep the [two fixed cells](MolCompat-V2.ipynb). The first audit is complete. The launcher now looks for a separate context37- return. |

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
