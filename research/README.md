# MolCompat V2 research

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

This question guides the project. How much relevant information can a single number retain? Finding that a single score is inadequate for a particular application would be a valid research result.

## Current status

Update this table and the linked stage record whenever the stage changes or results arrive.

| Topic | Status |
|---|---|
| Current stage | [001 · What does a higher score mean?](stages/001-desirability.md) |
| Latest work | [What could one molecular score generalize to?](reviews/001-generalization.md) examines scaffold overlap, the limits of target-specific cutoffs and the connection between the step 5 and step 6 samples. |
| Definitions under review | Binding, functional effect, and effect considered together with exposure and safety all remain open. None has priority. |
| Kaggle | This review required no run. No V2 research run has been defined. |
| Open question | For a new application, should we assess a frozen function using context alone, adaptation with some local outcomes, a full local fit or several of these settings? |
| Next step | To be decided after interpretation and discussion. No experiment is queued. |

## Where to continue

| Purpose | Document |
|---|---|
| Revisit the starting point | [000 · Scope and prior evidence](stages/000-scope.md) |
| Understand why changing the target can reverse a ranking | [Two receptors, tissue context and decision criteria](reviews/001-context.md) |
| Distinguish a trade-off, a failed requirement and an unknown outcome | [Compensation and incomplete evidence](reviews/001-compensation.md) |
| Distinguish overlapping inputs from feature interactions | [Conditional effects, ranking reversals and V1 evidence](reviews/001-interactions.md) |
| Understand what a single score can preserve | [Preference, Pareto dominance and a DRD2 example](reviews/001-scalarization.md) |
| Check what an independent observation could settle | [The meaning of 90 versus 70 and pair counts for five tasks](reviews/001-ground-truth.md) |
| Distinguish uncertainty about benchmark performance, one outcome and a pair of molecules | [Paired intervals and nine open interpretations](reviews/001-uncertainty.md) |
| Check which kinds of transfer V1 evaluated | [New structures, targets and biological applications](reviews/001-generalization.md) |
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
