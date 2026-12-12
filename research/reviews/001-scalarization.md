# What can one number preserve?

**Stage 001 · 2026-12-12** · [Research question](../README.md) · [Three definitions](../stages/001-desirability.md) · [Decision log](../DECISIONS.md)

**Short answer.** One number can preserve an agreed ranking for a particular decision. That ranking alone cannot explain the trade-offs, recover all underlying evidence or distinguish a genuine tie from an unresolved comparison. Even when a single ranking is appropriate, the choice of aggregation can rule out some candidates before the weights are chosen.

## Three different claims

| Claim | What would make it defensible? | What remains unknown? |
|---|---|---|
| A score reproduces the intended order. | On a finite list, every pair can be compared, including genuine ties, and the preferences are transitive. | The size of the advantage, its cause and performance on future molecules. |
| A score summarizes a profile. | We know which differences may be ignored for this decision. | A total alone generally leaves multiple possible profiles. A separate record can retain the details. |
| A score forecasts success. | The outcome, population and time frame are defined and the predictions have been independently evaluated for calibration. | A high rank alone gives no probability of success. |

For a finite list, a **complete** preference compares every pair. **Transitivity** requires that if A is at least as good as B and B at least as good as C, then A is at least as good as C. We can then assign consecutive numbers to ordered groups of equivalent options. Any strictly increasing transformation preserves that order. This [ordinal representation result, Theorem 1.2](https://ocw.mit.edu/courses/14-123-microeconomic-theory-iii-spring-2015/a03ee2dcc7d1729d563f9333b4526586_MIT14_123S15_Chap1.pdf#page=4) gives no guarantee that a predictive function will generalize.

Consider two fictional profiles with two equally weighted criteria, (90, 40) and (40, 90). Both arithmetic means are 65. The first profile is weaker on the second criterion and the second profile is weaker on the first. A decision that prioritizes one of the criteria can distinguish them.

An unresolved comparison also differs from a tie. A number used by itself for ordinary ranking forces one of three outcomes, higher, lower or equal. A fourth state such as “insufficient evidence” needs to be communicated separately.

## What the decision frameworks contribute

| Framework | Question it addresses | Consequence for MolCompat |
|---|---|---|
| [Multi-criteria decision analysis (MCDA)](https://pubmed.ncbi.nlm.nih.gov/27021745/) | What are the options, criteria, evidence, stakeholder judgments and uncertainties? | Preserve the criteria table so the origin of a preference is visible. |
| [Multi-attribute utility theory (MAUT)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3049911/) | How are outcomes involving several attributes valued, including choices under uncertainty? | We need preferences over outcomes and, for expected utility, a defensible account of uncertainty and attitudes to risk. Ordinary rank numbers cannot simply be averaged over uncertain outcomes. |
| [Pareto dominance](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/src/molcompat/pareto.py#L27-L46) | Is one candidate at least as good on every chosen objective and strictly better on at least one? | The front contains candidates with no such rival in the comparison set. Membership does not establish equal value, safety or a single winner. |
| [Scalarization](https://link.springer.com/content/pdf/10.1007/s11047-018-9685-y.pdf#page=7) | Which rule maps a profile to a single value? | A strictly increasing score respects dominance, but a positive weighted sum can miss some nondominated alternatives for every choice of weights. |

A [guide to weighting and preferential independence](https://analysisfunction.civilservice.gov.uk/policy-store/an-introductory-guide-to-mcda/) explains why a criterion's range matters. Comparing a change across one range with a change across another is more informative than asking which criterion sounds important. If the preferred trade-off depends on the level of a third criterion, a fixed additive value model needs further justification. This concerns preferences. [Dependencies in measured outcomes](001-interactions.md) are a separate question.

## A counterexample in V1

The [step 5 DRD2 front](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-drd2/pareto_front.csv) contains the following three rows. We chose them after inspecting the table to illustrate a mathematical limitation. Line numbers include the header. All three objectives are maximized, and the [planner report](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-drd2/planner_report.md#L3-L11) identifies biology as constant across the pool.

| Example | CSV line | Chemistry | Physics | Biology | Binding label |
|---|---:|---:|---:|---:|---:|
| A | 4 | 0.750097 | 0.482831 | 0.5 | 1 |
| B | 11 | 0.750597 | 0.387108 | 0.5 | 1 |
| C | 8 | 0.751462 | 0.337727 | 0.5 | 1 |

B improves on A in chemistry and on C in physics. Neither dominates B. Its presence on the exported front confirms that no other row in the comparison pool dominated it either.

![Three DRD2 front members. The midpoint of A and C exceeds B on chemistry and physics, with biology held constant.](001-drd2-front.svg)

### Why B cannot win either weighted comparison

Use the same strictly positive weights for all three candidates and keep the exported layer values fixed. These arguments concern the layer scores alone, before any separate eligibility or veto rule.

| Reference constructed from A and C | Chemistry | Physics | Biology |
|---|---:|---:|---:|
| Arithmetic midpoint M | 0.7507795 | 0.410279 | 0.5 |
| Coordinate-wise geometric mean G, rounded | 0.7507792 | 0.4038132 | 0.5 |

1. **Weighted sum.** M exceeds B on both varying axes. For every choice of positive weights the weighted sum at M is therefore higher than at B. The sum at M is exactly the average of the sums at A and C. At least one of A and C must strictly beat B.
2. **Weighted geometric mean.** G also exceeds B on both varying axes. For fixed positive weights, the weighted geometric score of G is exactly the geometric mean of the scores of A and C. Again, at least one must strictly beat B. Equivalently, use the same midpoint argument on logarithmic axes.

M and G are mathematical reference points. Neither has to be a feasible molecule. This proof covers every fixed positive weighting of these three layer columns, including the case where the weight on biology is large. Biology alone would tie the entire pool.

**Could a different preference select B?** Yes. Among the displayed front's 15 rows, keep the rows with chemistry at least as high as B's, then prefer the highest physics score. B wins that comparison. This condition was chosen after seeing B to show existence. It has no independent scientific justification and sets no V2 threshold.

**Scope.** The [exporter](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/scripts/run_step5_kaggle.py#L275-L293) rounds objectives to six decimals. The gaps between B and both reference points exceed this rounding precision. The [replay uses per-layer scores](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/scripts/run_step5_kaggle.py#L458-L469), while the [formula total can apply a separate gate](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/src/molcompat/formula/model.py#L209-L226). The proof does not cover refitting the layers, changing feature weights inside them, changing scales nonlinearly, or applying different penalties to the candidates. It makes no claim that B should win biologically.

## How the V1 fronts relate to independent evidence

The report links give pool sizes and the front links give individual labels. The two rightmost columns count the recorded labels on each front. A zero means below the V1 binding cutoff.

| Step and target | Pool | Front size | Label 1 | Label 0 |
|---|---:|---:|---:|---:|
| [5 · DRD2](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-drd2/planner_report.md#L3-L11) | 1000 | [15](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-drd2/pareto_front.csv) | 14 | 1 |
| [5 · 5-HT2A](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-5ht2a/planner_report.md#L3-L11) | 1000 | [17](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-5ht2a/pareto_front.csv) | 14 | 3 |
| [6 · DRD2](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step6_boltz2/neuro-drd2/planner_report.md#L3-L11) | 120 | [7](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step6_boltz2/neuro-drd2/pareto_front.csv) | 7 | 0 |
| [6 · 5-HT2A](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step6_boltz2/neuro-5ht2a/planner_report.md#L3-L11) | 120 | [19](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step6_boltz2/neuro-5ht2a/pareto_front.csv) | 15 | 4 |

The [replay implementation](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/src/molcompat/planner/replay.py#L3-L14) evaluates recovery of a front defined by fitted layer scores. Those scores used labels from the same pool. The counts describe the files and cannot serve as independent validation. Step 6 also uses selected subsets. Comparing front sizes or positive fractions across steps cannot establish superiority. V1's [crowding-distance order](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/src/molcompat/optimization.py#L141-L151) helps select diverse options within a front and supplies no biological preference by itself.

## Interpretation for the three open definitions

- **A · Binding.** One rank could answer a narrow question about comparable binding measurements. Equal binary labels, as in A, B and C above, cannot settle the exact order of strengths.
- **B · Functional effect.** A rank could reflect closeness to an agreed response in a specific system. The intended direction and timing remain necessary for interpretation.
- **C · Effect with exposure and safety.** A rank could express agreed trade-offs for a particular application. Missing evidence, an unmet essential condition and a genuine tie call for different explanations. See [compensation and incomplete evidence](001-compensation.md).

One possibility for discussion is to retain the profile and evidence status alongside a decision-specific score whenever a ranking is justified. The project has yet to choose between a score, a set of alternatives or a combined report.

**Open question.** If several choices remain defensible and no trade-off is agreed, should the result show the alternatives, a conditional ranking under explicit assumptions or both?

This is a review of existing outputs with illustrative arithmetic. No V2 objective, formula, weight, threshold, experiment or next stage was selected.
