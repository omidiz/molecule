# Rare persistent harm or frequent transient harm?

[Stage 002.5](../stages/002-data-coverage.md) · Joint interpretation · 2026-12-13

**Question.** Suppose X carries a 1% risk of a severe irreversible harm and Y a 20% risk of a mild reversible harm. Both provide the same benefit. Which is preferable?

**Answer.** The two risks alone cannot order the alternatives by overall value. X has fewer affected people. Y avoids the specified severe outcome. These are different advantages. Even a conclusive ordering by the probability of benefit without any harm can disagree with an ordering by burden.

All numbers for X and Y below are invented. The letters denote new alternatives, unrelated to the [earlier examples](002-exposure-benefit-harm.md). Assume comparable populations, feasible uses, a common time origin and complete ascertainment over each stated window. Each person has at most one episode of the specified type and no other harm. All other consequences are equal. These assumptions isolate the question and do not describe the ChEMBL returns.

## What the rates imply before assigning values

| Outcome per 100 people, in expectation | X | Y |
|---|---:|---:|
| No harm | 99 | 80 |
| Mild reversible harm | 0 | 20 |
| Severe irreversible harm | 1 | 0 |

At the level of **any harm**, X has the lower risk. At the level of **severe harm**, Y has the lower risk. The cumulative risks cross. An ordering of severity categories alone cannot determine a winner across all increasing loss scales.

**Conditional calculation.** Suppose benefit contributes equally and independently of how harm is valued. If losses can be averaged across people, let S and M be the total losses per severe and mild episode on the same cardinal scale, with no harm assigned zero and S > M > 0. The expected losses per 100 people are S and 20M. X has lower expected loss for S/M below 20, Y for S/M above 20. Equality yields equal means while leaving the distributions different.

The factor 20 comes entirely from the two hypothetical risks. It gives no evidence that one severe episode is worth twenty mild ones. Clinical grades are ordinal and cannot supply that ratio. A separate limit on severe risk, if independently justified, would change the question. See [compensation and constraints](001-compensation.md).

## Duration and onset can change the answer

As a sensitivity illustration, assume the mild episode starts immediately and lasts seven days. The severe one persists from onset through the horizon. Count one fictional burden unit per mild day and four per severe day, with equal value per day over time and no additional penalty for permanence. The fourfold contrast is arbitrary and has no clinical calibration. The probability of each episode is held fixed across the rows.

| Window from a common start | Severe episode starts | X mean burden per person | Y mean burden per person | Lower mean |
|---|---|---:|---:|---|
| 7 days | Immediately | 0.28 | 1.40 | X |
| 35 days | Immediately | 1.40 | 1.40 | Equal |
| 90 days | Immediately | 3.60 | 1.40 | Y |
| 90 days | After 60 days | 1.20 | 1.40 | X |

For instance, 0.01 × 4 × 90 = 3.60, whereas 0.20 × 1 × 7 = 1.40. In the last row only 30 affected days fall inside the window. Delaying the onset changes the measured loss within 90 days. The later consequences remain uncounted. No observation here justifies a 35-day evaluation window or a fourfold weight.

**Interpretation.** A harm that ends after a week, one that recurs, and one that has not resolved by the final observation can have the same reported incidence. Evidence of non-recovery by the last visit leaves the subsequent course uncertain. Irreversibility in the example is an assumption. If total episode losses already incorporate duration and recovery, multiplying by duration again would duplicate their contribution.

## An event probability and a preference can point in opposite directions

Assume in addition that all cases meet the exposure condition and exactly 90% in each group benefit within 90 days. Count any episode in the window as harm, even when it resolves. The [bounds for benefit without harm](002-exposure-benefit-harm.md) apply for benefit rate p and harm rate h.

**max(0, p − h) ≤ P(benefit and no harm) ≤ min(p, 1 − h).**

| Common benefit rate | X, with 1% harm | Y, with 20% harm | What the bounds establish |
|---|---:|---:|---|
| 90% | 89–90% | 70–80% | X exceeds Y by at least 9 percentage points |
| 70% | 69–70% | 50–70% | Either order is possible |

The second row changes only the common benefit rate. The intervals are sharp logical bounds for exact marginals. They exclude sampling uncertainty. At 90% benefit, even the most unfavorable overlap for X beats the most favorable overlap for Y on this particular joint event. Yet Y has lower mean burden in the immediate-onset 90-day illustration. Both statements can hold simultaneously. A C3 event order can be identifiable even when the exact frequencies and the C1 preference remain unresolved.

The calculation does not require independence of benefit and harm. Equal benefit rates alone would be insufficient to cancel the benefit term if the value of benefit depended on who also experienced harm.

## Published evidence and measurement limits

- [Iveson et al., SCOT randomized trial, 2018, Results and Figure 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC5883334/) reported grade 2 or worse peripheral neuropathy in 103/420 (25%) versus 237/409 (58%) in the safety subset for three versus six months of treatment. In a separate patient-reported analysis, neuropathy peaked at months 6 and 9 respectively. Group differences persisted for at least five years. The authors flagged substantial missing long-term data. The peak, the proportion ever affected and recovery in a particular individual answer distinct questions. This comparison concerned treatment duration and cannot rank the illustrative molecules.
- [Dueck et al., PRO-CTCAE validation, 2015, Table 1 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC4857599/) examined patient reports including frequency, severity and interference with usual activities. Of 124 items, 119 met at least one construct validity criterion. Validating symptom measurement does not establish an exchange rate between symptoms.
- [FDA serious adverse event reporting criteria](https://www.fda.gov/safety/reporting-serious-problems-fda/what-serious-adverse-event) include consequences such as hospitalization. Regulatory seriousness, symptom intensity and persistence should be interpreted separately. A reported adverse event alone does not establish attribution to the molecule.

**Rare-event uncertainty.** Even if the true risk were 1%, the probability of observing zero events in 100 independent, completely followed people with the same risk would be 0.99¹⁰⁰ ≈ 36.6%. With zero observed, the exact one-sided 95% binomial upper limit would be 1 − 0.05<sup>1/100</sup> ≈ 2.95%. The statistical model and confidence level are illustrative. Missing follow-up, clustering or incompatible observation windows require separate reasoning. Assay records cannot serve as this denominator.

## Consequences for MolCompat

The [ChEMBL comparison audit](002-context37-results.md) describes registered forms, targets, assays and documents. It supplies no eligible participant denominator or linked course of harm for this example. The [source assessment](002-source-assessment.md) distinguishes study-level, arm-level and joint evidence. A flat or hierarchical mean using only the rate of any harm cannot recover its severity or duration. Changing weights cannot restore those observations.

| Open interpretation | Evidence that would matter | Remaining limitation |
|---|---|---|
| C1 · Prefer less total burden or give priority to avoiding severe harm | Comparable uses, severity distribution, onset, follow-up, recovery, recurrence and whose priorities govern | Averages can conceal rare outcomes. A priority rule needs independent justification. |
| C2 · Quantify a value difference | A defensible value scale with anchors for the consequences and duration in this population | An ordinal grade supplies no cardinal gap. Preferences can vary across contexts. |
| C3 · Estimate a joint event | Explicit harm definition, same-case benefit and exposure, denominator, timing and handling of incomplete follow-up | Separate rates can sometimes bound an order. Calibration needs observed joint outcomes or equivalent evidence. |

The binding and functional claims A1–B3 retain their own reference requirements. No harm value follows from a binding or functional rank. All thirteen areas and nine claims remain open.

**Next discussion.** What could a source establish about occurrence, persistence and recovery, and what would still require an independent value judgment? In particular, how should we distinguish an unreported event, zero observed events, and unknown status after follow-up ends? No experiment, threshold, weight, application, data source or stage transition has been selected.
