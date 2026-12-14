# Is molecular desirability a measurable property?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Interpretation for discussion

**Working answer.** For a specified chemical entity, an exact mass can be calculated without knowing the intended use. A preference between two molecules can change when the use changes, even if every physical measurement stays the same. The evidence supports distinguishing what a molecule does in a setting from how much that outcome matters for a decision. A general rule could still take the setting and the objective into account. Its existence and predictive performance remain open.

## What can be learned and what must be specified?

| Question | What observations can establish | What must be made explicit |
|---|---|---|
| What material is being described? | Composition, structure and properties under stated conditions | Chemical form, measurement convention and conditions |
| What happens in a biological setting? | Binding, response and exposure, each with uncertainty | System, quantity, time, population and information available when deciding |
| How often is a defined goal met? | The observed frequency among eligible cases and, with suitable evidence, a forecast for comparable cases | The event, denominator, handling of incomplete outcomes and intended generalization |
| Which outcome is preferable? | Consequences, observed choices, and sometimes an order that is robust to a range of priorities | Desired direction, acceptable trade-offs and whose priorities the score represents |

The distinction matters even with perfect information. If only one measured response matters and more is always preferred over the relevant range, its order is sufficient for that decision. If X improves one valued outcome and worsens another, even exact outcomes can leave the preference open. Observed choices can inform a descriptive model of a particular group's priorities. Whether those priorities should govern a different use calls for a separate justification.

**A published example.** [Bickerton et al. (2012), Figure 3e–f](https://pmc.ncbi.nlm.nih.gov/articles/PMC3524573/) derived QED property functions from 771 approved oral drugs. The authors also compared the scores with judgments on 17,117 compounds from a survey of 79 chemists about willingness to pursue a hit. Mean QED was 0.67 for the 5,457 compounds judged attractive and 0.49 for the other 11,660. This is evidence of an association with a specific judgment. It does not show that a score of 0.67 predicts 67% biological success or that those judgments generalize to another objective. The study also examined weights based on the entropy of scores. A criterion for spreading out scores differs from a criterion for predicting benefit.

## Two mathematical limits for the original geometric hypotheses

[Stage 001](001-synthesis.md#conditional-results-including-the-two-original-proposals) showed when a grouped geometric mean can be flattened into a direct one. Here the question is whether the meaning of the *weights* is identifiable if the component scales are also free. The following examples are algebraic illustrations, not fitted models or proposals for V2.

### 1. Keeping the weights fixed can still reverse the order

Assume two positive component scores a and b on the unit interval. Higher is better on each. Only their individual orderings and endpoints are justified. Compare the equal-weight geometric mean before and after squaring a alone.

| Fictional option | a | b | √(ab) | √(a²b) |
|---|---:|---:|---:|---:|
| X | 0.90 | 0.40 | 0.6000 | 0.5692 |
| Y | 0.60 | 0.70 | 0.6481 | 0.5020 |
| Preferred by the expression | | | Y | X |

Squaring a preserves its order and fixes 0 and 1. It changes what values between the endpoints mean. X wins under √(aᵏb) precisely when (1.5)ᵏ > 1.75, or k > log(1.75)/log(1.5) ≈ 1.3802. That crossing belongs only to this hypothetical pair. By contrast, squaring the **final** score preserves its order on this range. Transforming an input before aggregation and transforming the final output have different consequences.

If a already means a calibrated probability, squaring it changes its interpretation. The two versions are then distinguishable with evidence about that component. The illustration applies where the ordering alone is defensible. [Stevens (1946)](https://doi.org/10.1126/science.103.2684.677) discusses the connection between measurement scales and permissible transformations.

### 2. Changing the weights can leave every score identical

Consider two descriptions of the very same function.

| Description | Component scales | Normalized weights | Result |
|---|---|---|---|
| I | a and b | 1/2 and 1/2 | a^(1/2) b^(1/2) |
| II | a² and b^(2/3) | 1/4 and 3/4 | (a²)^(1/4) (b^(2/3))^(3/4) |

In II the exponents multiply to 2 × 1/4 = 1/2 and (2/3) × 3/4 = 1/2. Every positive input gives the same output in both descriptions. A reported 75% weight for the second component can therefore coexist with the exact behavior of an equal-weight expression.

More generally, let dᵢ be positive component desirabilities and let wᵢ and vᵢ be two sets of strictly positive weights, each summing to one. If the admissible transformations include the powers below, then

$$
\prod_i d_i^{w_i} = \prod_i \left(d_i^{w_i/v_i}\right)^{v_i}.
$$

Final scores alone cannot distinguish the two parameterizations, even with unlimited exact observations. Under the earlier flattening assumptions this also applies to the effective weights of a grouped mean. The argument does not cover zero weights, arbitrary missing-data rules or models whose admissible component scales exclude these transformations. Even when the curves are fixed, redundant inputs can make weights hard to distinguish.

**Interpretive consequence.** A model can reproduce a score exactly and still leave a unique statement about domain importance unsupported. A more concrete explanation would specify what happens to the score when an input changes between two scientifically meaningful values, with the other inputs held fixed where feasible. That is a statement about the calculation. A causal effect on biology needs separate evidence.

## What would make the competing interpretations distinguishable?

| Possible meaning | Independent evidence that could constrain it | Limit |
|---|---|---|
| A1/A2 or B1/B2 · Order or difference in a measured quantity | Comparable measurements on a scale with documented units, controls and uncertainty | An order alone leaves spacing open. A desired response may have an optimum. |
| A3/B3/C3 · Probability of a stated event | Outcome frequencies for the specified event and population. C3 also needs the joint reference. | A transformed probability has to justify its probability interpretation again. Pooled agreement can hide [context reversals](002-independent-reference.md). |
| C1 · Preference | One option dominates on the agreed consequences, or independently justified priorities resolve the trade-off | A decision can remain unresolved when priorities differ. |
| C2 · Difference in value | Independent value anchors and a justification for interpreting intermediate differences | Naming endpoints 0 and 1 alone permits both component curves in the first example. |

The two ChEMBL returns describe the coverage and provenance of candidate observations. They provide no independent scale of preference over applications or relative importance of the thirteen areas. A useful next distinction for discussion is whether a high value means a larger physical response, closer agreement with an application-specific goal, a higher event probability or greater preference. The answer can differ by claim.

**Status.** No component scale, formula, weight, application, target, preference rule, model or experiment has been selected. The two geometric hypotheses and alternative methods remain open. Stage 002.5 continues with all thirteen areas and nine claims.
