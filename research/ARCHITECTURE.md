# Research architecture

[Current status](README.md) · [Decisions](DECISIONS.md) · [Computational workflow](KAGGLE.md)

This document maps the work and the information it requires. The diagrams organize the research. At this stage we have implemented no new model, fixed layer count, mandatory data format or software interface.

## From application to evaluation

To evaluate a ranking, we need to know which decision it supports, what information is available at decision time and which later observation will serve as the reference.

```mermaid
flowchart TD
    C["Application and decision time"] --> X["Available information"]
    C --> Y["Define the reference observation"]
    X --> M["Method proposed for this stage"]
    X --> B["Comparator if needed"]
    M --> P["Output and rationale"]
    P --> V["Evaluation"]
    B --> V
    Y --> V
    V --> R["Evidence, errors and limitations"]
    R --> D["Interpretation and research decision"]
```

A learned model may use labels in its training set. Keep the outcome to be predicted for a test sample separate from both its prediction inputs and method tuning.

| Component | Design question | What can change? |
|---|---|---|
| Application | Which choice should the score inform? | Target, tissue, effect type, timing or even the unit of analysis |
| Evidence | What was observed and what did another model estimate? | Source, version, units, assay conditions and quality criteria |
| Input representation | What is available at decision time? | Descriptors, groups, structural representation and handling of missing data |
| Method | Which claim can these inputs support? | Simple baseline, direct aggregation, multiple components or any other testable hypothesis |
| Evaluation | Which reference and type of new sample matter for assessing improvement? | Comparator, data split, metric and uncertainty estimate |
| Interpretation | What would contradict our interpretation? | Alternative explanation, limitations, applicability and reasons for changing direction |

## Why context matters

Suppose two compounds have similar predicted binding scores. An independent binding assay could tell us which binds to the target. Binding alone cannot identify the type of effect on that target. The stage record should distinguish observations from unknowns. This example illustrates the architecture and leaves the project objective open.

## Classifying information by its role

| Information | Possible example | Interpretation |
|---|---|---|
| Molecular property | Chemical or geometric descriptor | Several composite indices can count the same underlying factor repeatedly. |
| Application context | Target, tissue, desired effect, route of administration or exposure conditions | Desirability can change with context. |
| Experimental outcome | Binding, functional response, pharmacokinetic or safety observation | The question and timing determine whether it is an input, a reference outcome or outside scope. |
| Evidence quality | Provenance, units, coverage or confidence of a supporting model | Confidence in a structure prediction gives no direct evidence of biological desirability. |
| Product development | Stability, dosage form or manufacturability | Relevance to a specific decision can be discussed later. |

Each proposed feature should address a specific question. For discussion, record its name, definition, source, measurement range, cost, time of availability, leakage risk, overlap and what evidence would justify dropping it. Scientific categories leave the number of formula components open.

## What changes when the decision changes?

The [scientific scope review](reviews/001-scientific-scope.md) maps thirteen areas to possible evidence roles. Consider a comparison in which the active ingredient stays fixed but the release formulation changes. A question about binding can hold the target and assay conditions fixed. A question about peak exposure may need a distinct record for each product. A question about production feasibility may additionally depend on the process and scale.

For a proposed comparison, describe what stays fixed, what varies and which data were available before the prediction. Record the distinction between an observed value, a computed descriptor and a model prediction. An outcome measured later may serve as a reference. If that outcome becomes available before a different decision, document its new role there. This is a way to reason about scope while the data model remains open.

## What identifies a comparison?

The [unit of analysis review](reviews/001-unit-of-analysis.md) separates four questions that can otherwise be hidden inside a row identifier.

| Question | Example with two receptor tasks |
|---|---|
| What alternatives are compared? | Two molecules under the same target conditions |
| What identifies one prediction? | The molecule and the target, with the endpoint and conditions fixed for this comparison |
| What observations support it? | Source records, measurement type and aggregation history behind a V1 label |
| What must be independent for evaluation? | The withheld unit depends on the claim, such as a new scaffold, a new target or both. |

A task can supply context shared by every row. If reports from several tasks are combined, retain the origin of each row. In V1 the same exact structure string can have opposite labels across tasks. Matching only by structure would erase that distinction. Conversely, counting each row as a new molecule would inflate the number of structures. The examples describe questions for review and leave the storage format open.

## What counts as a different method?

The [stage 001 synthesis](reviews/001-synthesis.md) distinguishes a change in how a score is displayed from a change in how it is calculated. For the two original geometric averaging proposals, identical effective weights on the same transformed inputs yield identical scores. A grouped explanation can accompany a direct calculation.

When comparing proposals, describe which assumptions actually differ. Examples include the inputs allowed to change with the application, the treatment of a missing measurement, a constraint applied before ranking, a feature interaction or the use of local labels for adaptation. The [worked example](reviews/001-weight-example.svg) changes only the redistribution of missing weight. It illustrates how a comparison can isolate one assumption without fixing the V2 architecture.

## Existing repository components

| Location | Role in V1 | Possible reuse |
|---|---|---|
| [Data](../src/molcompat/data/) | Retrieval, standardization, reporting and splitting | Check whether the source and split fit the new question |
| [Feature computation](../src/molcompat/backends/) and [layers](../src/molcompat/layers/) | Generate or retrieve existing features and scores | Use relevant features independently of previous weights and scores |
| [Formula](../src/molcompat/formula/) and [aggregation](../src/molcompat/scoring.py) | Implement the previous method | Potential comparator |
| [Evaluation](../src/molcompat/benchmark/) and [reporting](../src/molcompat/reporting/) | Test, compare and produce reports | Review metrics and assumptions before reuse |
| [Optimization](../src/molcompat/optimization.py) and [planner](../src/molcompat/planner/) | Multiobjective selection and decision replay | Relevant only for questions about selection or cost |
| [Scripts](../scripts/) | Run computations and transfer results | Connect to the Kaggle notebook through the [workflow guide](KAGGLE.md) |

## Changing direction while preserving evidence

```mermaid
flowchart TD
    A["Stage record"] --> B["Script and input versions"]
    B --> C["One or more identified runs"]
    C --> D["Report and interpretation"]
    D --> E{"What changed?"}
    E -->|Execution error| F["Document correction and rerun"]
    F --> B
    E -->|Scientific assumption| G["Record decision and link prior evidence"]
    G --> H["Revised record or new question"]
    E -->|Sufficient evidence| I["Conclude or stop"]
```

A wording correction can reference the same run. A change to the method or inputs calls for distinguishable outputs. When the meaning of an endpoint changes, explain whether the numbers remain comparable before presenting them together. For a literature review, direct references take the place of script versions and runs.
