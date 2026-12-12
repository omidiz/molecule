# Stage 001 synthesis | What would a higher score claim?

[Research question](../README.md) · [Stage record](../stages/001-desirability.md) · [Open choices](../DECISIONS.md) · [Architecture](../ARCHITECTURE.md)

**2026-12-12 · Open for discussion.** The evidence supports a distinction between the decision, the outcome and the meaning of the number. We have no demonstration yet that a single interpretable score generalizes across applications. A context-dependent function remains plausible. No V2 method or experiment has been selected.

## Start with one comparison

Suppose X binds more strongly, Y comes closer to the desired response and the achievable exposure of Y is unknown. Under A, the binding comparison favors X. Under B, the functional comparison favors Y. Under C, the information given cannot settle the choice. This is a thought experiment. The three answers are consistent because they address different outcomes.

Changing a weight cannot supply the missing observation. Even if both profiles become fully measured, a trade-off between benefit and harm may still require a stated preference.

## A map of the choices

Read the branches as questions that may be revisited. A single research project can investigate several branches. Each claim needs its own evaluation.

```mermaid
flowchart TD
    D["Which decision and which alternatives?"] --> U["Specify the unit and fixed conditions"]
    U --> A["A · Binding"]
    U --> B["B · Functional response"]
    U --> C["C · Effect, exposure and safety"]
    A --> S{"What would the number mean?"}
    B --> S
    C --> S
    S --> R["Rank"]
    S --> M["Magnitude"]
    S --> P["Event probability"]
    R --> T{"Can independent evidence test this claim?"}
    M --> T
    P --> T
    T -->|Insufficient| L["Describe the gap or narrow the claim"]
    L --> D
    T -->|Available| E["Compare alternatives on held-out cases"]
    E --> V["Check uncertainty, explanations and transfer"]
    V --> F["Interpret before choosing a direction"]
```

The [six assessment options](001-unit-of-analysis.md) allow a structure, a molecule–target pair, a pair in a biological system, a proposed use or a product. The sixth option links assessments made at several levels. One could rank molecules for a fixed target and assess formulation feasibility separately. The [thirteen scientific areas](001-scientific-scope.md) supply possible evidence, context and constraints. They do not determine the number of terms in a function.

### Nine claims and what would test them

| Meaning of higher | Rank | Magnitude | Probability |
|---|---|---|---|
| A · Stronger binding | **A1** Compare the order against independent measurements of the same quantity under comparable conditions. | **A2** Check whether predicted gaps match measured differences on a declared scale. | **A3** Check calibration for a specified binding event on new cases. |
| B · Closer to the desired effect | **B1** Compare the order against a matched functional response in the intended system. | **B2** Measure error in distance from the desired response, with units and time window. | **B3** Compare predicted chances of meeting a response criterion with observed frequencies. |
| C · Effect with feasible exposure and acceptable risk | **C1** Assess choices against linked outcomes and an independently justified preference. | **C2** Establish an interpretable value scale and examine how gaps change under plausible priorities. | **C3** Assess a defined joint event on matched cases in the intended population and time horizon. |

**Compatibility.** A probability can induce an order for the same event. A ranking alone leaves its scale unknown. A score of 90 versus 70 could preserve exactly the same order after a nonlinear transformation, with a different gap. A 20-point gap and a 90% event probability therefore need separate justification. For C, multiplying marginal probabilities would require a justified dependence assumption. A preference over outcomes and a probability of meeting all criteria answer different questions.

## What the evidence establishes

The following observations refer to the reviewed artifacts. The last column limits the inference that can be drawn from each one.

| Evidence | Observation | Boundary |
|---|---|---|
| [Literature review](001-scoring.md) and [24 approaches](001-evidence.md) | [QED](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22270643/) summarizes drug-like properties. [Estrogen receptor models](https://pmc.ncbi.nlm.nih.gov/articles/PMC7873171/) evaluated binding, agonism and antagonism separately. | Published precedents use different outcomes. They cannot establish a best method or the novelty of a proposed application. |
| [Scope and inventory](../V1-EVIDENCE.md) | Both step 6 fits use 33 of 43 columns. Two biology outputs estimate binding and four describe structural confidence. | No direct functional response, tissue exposure or joint safety outcome appears in those columns. More input columns do not supply missing endpoints. |
| [Reference outcomes](001-ground-truth.md) | Of 499,500 possible DRD2 pairs, 329,024 share a label. | The label leaves their order within the class unknown. A pooled pair count is neither a model metric nor a count of independent tests. |
| [Context](001-context.md) and [unit of analysis](001-unit-of-analysis.md) | Only 41 of 1,959 distinct SMILES occur in both step 5 exports. Nine have different labels. Asking for both positives leaves 1,542 cases unresolved, versus 376 for at least one. | The unresolved counts change with the question. Missing records cannot be treated as measured negatives. |
| [Compensation](001-compensation.md) and [interpretability](001-interpretability.md) | Step 6 DRD2 line 39 has a reconstructed final score near 0.983 with no biology value. On line 3, the final score is about 0.208 and the held-out prediction is 0.792. | The first score omits a layer. The two line 3 values come from different fits. A calculation can be explained exactly while the biological mechanism remains unknown. |
| [Uncertainty](001-uncertainty.md) | The paired 95% ROC-AUC interval for the formula minus logistic regression lies below zero on DRD2 and spans zero on 5-HT2A. | The intervals compare methods in those evaluations. They give no probability that one particular molecule outranks another. |
| [Generalization](001-generalization.md) | V1 fitted the receptor tasks separately. Each step 6 subset reuses 120 structures from its step 5 pool and selection used the earlier full-pool fit. | The reports do not test a frozen function on unseen targets. [Pairwise evaluation design](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/) depends on what must be new. |

**Implication for the nine paths.** The existing binary labels allow limited tests of class discrimination and calibration for the specific V1 events. They cannot establish a full affinity ordering or its magnitude. The reviewed tasks lack the matched outcomes needed for B and C. This difference in coverage gives A no scientific priority.

## Conditional results, including the two original proposals

**When the grouped and direct calculations agree.** Suppose every desirability is positive and present, the transformations are identical, the groups are disjoint, and the only operations at both levels are weighted geometric means with fixed normalized weights. On the log scale each average becomes a weighted sum. Expanding the grouped sums gives each feature the product of its group weight and its within-group weight. A direct calculation with these effective weights returns the same score and order. The group breakdown can still help a reader understand the result.

**A counterexample when data are missing.** This synthetic example uses three features to make the arithmetic visible. It supplies no proposed V2 weights. Give two groups equal weight. The first contains F1 and F2 with equal shares. The second contains F3 alone. For X the desirabilities are 0.25, 0.25 and 1.00. For Y all three are 0.56 and remain available.

![With all values present X scores 0.500. Dropping F2 can keep the score at 0.500 or raise it to 0.630, reversing the order against Y at 0.560.](001-weight-example.svg)

1. With full data the effective weights are one quarter, one quarter and one half. Both calculations give X the square root of 0.25, or 0.500.
2. Hide F2 for X. Preserving each group's share gives F1 and F3 one half each. X stays at 0.500, below Y.
3. Instead, preserve the original ratio of F1 to F3 among available features. Their weights become one third and two thirds. X now receives the cube root of 0.25, about 0.630, above Y.

The reversal comes from how the missing weight is reassigned. Either implementation could reproduce the other by using the same effective weights for that row. The point of a comparison would be to isolate an actual difference in assumptions, such as missingness, a group requirement or an interaction. Repackaging identical arithmetic alone cannot demonstrate a scientific advantage.

### Which other ideas can coexist?

| Ideas under consideration | Condition or conflict | What remains possible |
|---|---|---|
| One function and different target rankings | A fixed structure-only order with higher-is-better cutoffs gives nested positive sets. The two DRD2-only and seven 5-HT2A-only positives violate nesting. At least two of the 82 recorded labels must disagree. | A common function can accept application information and change the order. [Local adaptation and separate fits](001-generalization.md) make different claims from frozen transfer. |
| Independent feature terms and [interactions](001-interactions.md) | With a fixed set of available terms and a fixed positive gate, additive log terms for distinct inputs cannot reverse the preference for two values of one feature solely because another changes. | Composite inputs, explicit interactions or context-dependent transformations can express dependencies. Their added value is untested. |
| One score and [multiple defensible choices](001-scalarization.md) | One step 5 DRD2 Pareto candidate cannot win under either a positive weighted sum or a positive weighted geometric mean on those fixed layer scores. | A number can order a finite set under complete, transitive preferences. A profile or several alternatives can preserve information when preferences remain incomplete. |
| Compensation and an essential condition | If a condition is genuinely required, an aggregate that lets other strengths override a confirmed breach cannot implement that decision. | Warnings, confirmed breaches and insufficient evidence can have different consequences. No criterion has been designated essential. |

## Hypotheses still requiring a test

| Hypothesis | Evidence that would support it | Evidence that would weaken it |
|---|---|---|
| Context improves a ranking. | A context-aware method improves agreement with an independent outcome on matched held-out cases. | The advantage disappears after controlling for source, chemical similarity or the availability of labels. |
| A single number improves a decision. | Under explicit priorities it leads to better independently assessed choices than a component profile or a simpler rule. | The aggregate hides consequential differences or small plausible changes in priorities reverse the choice. |
| An explanation helps a reader understand a decision. | The explanation reconstructs the correct fit and helps the reader anticipate when the order changes. | It explains a different prediction, ignores missing evidence or is unstable under relevant refits. |
| An uncertainty report identifies unreliable comparisons. | Larger reported uncertainty corresponds to more errors on independent comparisons, with coverage reported for unresolved cases. | Errors remain common among supposedly reliable cases, especially after a change of source or target. |

A test without appropriate outcomes or adequate coverage can be inconclusive. A negative result from an informative test and a question that cannot yet be tested have different implications.

## What a first practical study would need

The following questions can guide discussion in any order. They do not schedule a study.

- **Decision.** Who compares which two alternatives, at what time, and what stays fixed? What would change the choice?
- **Reference.** Which independently observed outcome could contradict the comparison? Check units, timing, uncertainty, missingness and overlap with the inputs. For a probability, specify the event and assess [calibration](https://pubmed.ncbi.nlm.nih.gov/31842878/).
- **Claim of transfer.** What will be new at evaluation? Which related cases must stay together? How much local information, if any, may the method use?
- **Comparison.** What is the simplest credible alternative? What pattern of results would support the claim, weaken it or leave it unresolved? How would we recognize a misleading explanation or a result driven by missing data?

For A, an immediate evidence question is whether comparable measurements distinguish candidates sharing a binary label. For B, it is whether functional responses match the intended system and timing. For C, it is whether effect, exposure and harm can be linked for the same use and whether the priorities are justified. These are parallel possibilities.

If a study is later chosen, the [stage template](../stages/TEMPLATE.md) and [Kaggle guide](../KAGGLE.md) describe how to record inputs, code revision, comparator, omissions, errors and compact results. No download, training run or new benchmark is needed for this synthesis. Stage 001 remains open.
