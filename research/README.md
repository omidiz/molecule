# MolCompat V2 research

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

This question guides the project. How much relevant information can a single number retain? Finding that a single score is inadequate for a particular application would be a valid research result.

**[Resume in a new Codex session](RESUME.md) · [Copy the start prompt](RESUME.md#prompt-for-a-new-codex-session) · [Data feasibility review](reviews/001-data-feasibility.md)**

## Current status

Update this table and the linked stage record whenever the stage changes or results arrive.

| Topic | Status |
|---|---|
| Current stage | [002 · Empirical data feasibility and coverage analysis](stages/002-data-coverage.md) · First audit prepared |
| Latest work | [ChEMBL 37 audit](CHEMBL-AUDIT.md) checks binding and functional coverage on four CPU workers. [T-02](DECISIONS.md#t-02) limits the choice to this audit. |
| Previous stage | [001 closed provisionally](stages/001-desirability.md#decision-after-discussion) by [T-01](DECISIONS.md#t-01). All nine claims remain open with equal standing. |
| Open question | How many independent observations survive identity, context, measurement, timing and reuse checks for each claim? |
| Next discussion | Compare form-only and same-target overlap, then interpret changes under the quality checks. All nine scientific paths remain open. |
| Kaggle | [Fixed two-cell notebook](MolCompat-V2.ipynb) · First download observed at `b9a3bc5`. [Live progress](CHEMBL-AUDIT.md#live-progress) applies to subsequent launches. Verify returned files before interpreting coverage. |

## Where to continue

| Purpose | Document |
|---|---|
| Run and interpret the first audit | [Notebook commands and report definitions](CHEMBL-AUDIT.md) · [Stage 002 design](stages/002-data-coverage.md) · [Source assessment](reviews/002-source-assessment.md) |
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
