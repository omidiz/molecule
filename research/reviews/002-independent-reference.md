# What observation could show that a score is wrong?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Joint interpretation, no experiment selected

**Answer.** A reference has to measure the claim in the intended setting and be capable of disagreeing with the score. For a prediction, its evaluation outcomes must be independent of score construction and method selection. For a preference, whose priorities govern the decision also matters. A single molecule need not have a unique, observable ground-truth desirability.

The [stage 001 reference review](001-ground-truth.md) traced the V1 labels and their limits. The [coverage discussion](002-decision-dependencies.md) showed why changing the population changes a summary. Here the two issues meet. Even perfect agreement between predicted and observed frequencies after pooling can conceal a reversed order in every context of interest.

## Same scores, different ways to be wrong

Suppose X receives 0.85 and Y receives 0.70. These numbers are illustrative. No scoring function has been chosen.

| Claim | What could adjudicate it independently? | What could count against it? | What would leave it open? |
|---|---|---|---|
| A1 or B1 · X ranks above Y | Comparable measurements of the same binding quantity or the intended response under matching conditions, with direction and uncertainty understood | Reproducible measurements favor Y for the specified comparison | Shared binary labels, incompatible conditions or an unresolved difference |
| A2 or B2 · The 0.15 gap has a physical or response interpretation | A defined mapping to a common scale and independent measurements of the difference | The measured gap is inconsistent with that mapping after accounting for uncertainty, even when X ranks higher | Knowing only the order |
| A3 or B3 · The number forecasts an event frequency | A defined event among comparable eligible cases with known outcomes and a relevant denominator | Persistent disagreement between observed and predicted frequencies in the intended setting | One outcome, only selected positives, or unclassified missing cases |
| C1 · X is preferred | Comparable consequences under feasible uses, with independently justified priorities for the intended decision maker | Those consequences and priorities favor Y | Conflicting benefits and harms with no basis for a trade-off |
| C2 · A 0.15 difference measures value | A value scale whose intervals have meaning outside the proposed formula | Independently grounded differences contradict the claimed magnitude | An ordinal preference or the score's own weights |
| C3 · The number forecasts joint success | Linked benefit, exposure and harm, or equivalent joint counts with common eligibility, timing and follow-up | Joint frequencies systematically inconsistent with forecasts for the intended population | Separate rates or even [all two-way tables](002-evidence-linkage.md#even-every-two-way-table-can-leave-the-three-way-event-unknown) may leave the joint event unresolved |

The numerical difference is 0.15. Squaring both scores on the unit interval preserves the order while changing that gap to 0.2325. If the outputs are calibrated probabilities of the same event, a gap of 0.15 represents 15 percentage points of predicted probability. It does not by itself quantify biological response, causal gain from switching options or a preference difference.

## A counterexample using two contexts

**Illustration, not a Kaggle result.** X and Y now denote groups of eligible cases receiving the two scores. Imagine one binary event defined consistently in two biological settings, with complete ascertainment. Entries are events divided by cases. For the arithmetic, treat the table as the full finite population of interest.

| Setting | X, forecast 0.85 | Y, forecast 0.70 | Observed X minus Y |
|---|---:|---:|---:|
| I | 81/90 = 90% | 47/50 = 94% | −4 percentage points |
| II | 4/10 = 40% | 23/50 = 46% | −6 percentage points |
| Each group's own mix | 85/100 = 85% | 70/100 = 70% | +15 percentage points |
| Same mix, half in each setting | 65% | 70% | −5 percentage points |

At both score values the pooled observed frequency exactly equals the forecast. X contains 90% setting I cases while Y contains 50%. The higher background frequency in setting I changes the pooled order.

**No choice of a common mix can rescue that order in this table.** Let w be the share from setting I, the same for X and Y. The difference in percentage points is −4w − 6(1 − w) = −6 + 2w. Every w from zero to one gives a difference between −6 and −4. Equal weighting is merely one example. No population weight is proposed.

The pooled forecast answers a descriptive question for the original mixture. It could mislead someone choosing between alternatives within either setting. This is a form of [Simpson's reversal](https://doi.org/10.1111/j.2517-6161.1951.tb00088.x). [Hebert-Johnson et al. (2018)](https://proceedings.mlr.press/v80/hebert-johnson18a.html) formalize calibration across specified subpopulations. Their work supplies a conceptual distinction, not a molecular validation standard. In sampled data, sparse cells, dependence and measurement error also affect uncertainty. The example establishes a logical possibility. It supplies no causal comparison and no estimate of how often reversals occur.

## Which existing evidence can challenge which claim?

- **V1 observations.** On the [41 matched strings](001-generalization.md#3-can-target-specific-cutoffs-rescue-a-single-fixed-order), 32 have both processed positives, two are positive only for DRD2 and seven only for 5-HT2A. One fixed order with target-specific cutoffs cannot reproduce every label because its positive sets would be nested. This challenges exact reproduction under those assumptions. It leaves context-dependent functions open. The labels combine records and use historical cutoffs, so the contradiction does not establish a biological error rate.
- **ChEMBL 37 observations.** [Common-document coverage](002-decision-dependencies.md#one-report-three-coverage-questions) is 91.69% across shared direct form–target combinations and 55.04% averaged equally across the represented targets. This establishes that aggregation matters for documentation. Neither coverage figure measures score accuracy, calibration or a reversal in real response. [Endpoint-specific evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) illustrates why even a numerical reference can be uncertain across assays.
- **Application-level claims.** Agreement with a value generated by applying a geometric mean to the very same inputs verifies the calculation. An independent measurement could challenge a predicted component. An external preference assessment could challenge a proposed trade-off in its stated population. A linked joint outcome could challenge an event forecast. None of these observations automatically validates the other two claims.

## What makes the reference independent?

1. **Origin.** A new database record or paper can refer to an old experiment. Shared assays, repeated citations, related structures and [V1 selection history](001-generalization.md#4-what-does-step-6-add) can restrict the transfer claim. Identical inputs across methods are compatible with fair comparison when the reference evidence remains separate.
2. **Timing.** Measured binding could be legitimate prior information for a later functional decision. Feeding the measurement into a claim to predict that very same measurement would make the comparison circular. The intended decision time determines which role is defensible.
3. **Meaning.** A precise reference for the wrong endpoint can give a confident answer to the wrong question. An independent preference can test agreement with that person's judgment. Agreement alone cannot establish clinical benefit or universal validity.
4. **Scope.** A clear reversal can refute a universal pairwise claim. A noisy model intended to work on average can make individual errors. A single failure at a forecast of 0.85 is compatible with that probability. A missing or ambiguous reference leaves the claim unassessed.

**Open discussion.** What would the score be used to do when two candidates disagree across measurements? Selecting one in a fixed context, quantifying a difference and estimating an event frequency require different references. A preference over benefits and harms adds a question about whose values count. These distinctions keep all thirteen areas and nine claims open. No experiment, threshold, evaluation metric, source, application or scoring rule has been selected. Stage 002 remains active.

**Attribution.** [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The observations above summarize existing project reviews. The two-context table is synthetic.
