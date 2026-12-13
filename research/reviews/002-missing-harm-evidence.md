# What does a missing or zero adverse event count tell us?

[Stage 002.5](../stages/002-data-coverage.md) · Joint interpretation · 2026-12-13

**Main finding.** An explicit zero has meaning only for the event sought, the people assessed and the time observed. A missing row may reflect the reporting rule. Even with the same number of missing outcomes, knowing *whose* status is unknown can settle or reverse a comparison of benefit without harm.

The [ChEMBL 37 returns](002-context37-results.md) describe assays, documents and form–target combinations. Their 46,845 shared direct combinations supply no denominator of people at risk. The examples below use invented counts. The source review concerns published methods and reporting rules. No individual trial records or new datasets were processed.

## Distinguish the statements a source can support

| Evidence available | Defensible statement | What remains unknown |
|---|---|---|
| No applicable study or no assessment of this event | The source provides no observation for this use | The event rate |
| An event term is absent from a results table | No row was found under that term | Whether the event was sought, grouped elsewhere, omitted by a reporting rule or never seen |
| Explicit zero affected among n assessed | Zero people were recorded with this event in that group and window | Events missed by ascertainment, later events and risk in another population |
| Some people lack a known status at the horizon | Their contribution can be bounded if the eligible denominator and known statuses are documented | The missing outcomes and whether loss to follow-up depends on harm |
| An event occurred and recovery was last assessed before the horizon | Occurrence is known and later recovery is unresolved | Persistence, recurrence or irreversible loss |
| Complete, sensitive assessment with a sufficiently precise upper bound | Risks above a specified value may be inconsistent with those observations under a stated model | Whether that value is acceptable for this application |

An event before loss to follow-up still counts for “ever occurred by day 90”. The same person may have unknown status for “still symptomatic on day 90”. A study reporting only unresolved symptoms at day 90 could miss every earlier episode that resolved. A documented event following exposure also leaves causal attribution open.

## Why published sources can disagree

**Reporting rule.** For applicable trials covered by [42 CFR § 11.48(a)(4)](https://www.ecfr.gov/current/title-42/chapter-I/subchapter-A/part-11/subpart-C/section-11.48), the ClinicalTrials.gov results provisions distinguish all collected serious adverse events from other adverse events exceeding 5% in **any** arm. They also specify the time frame, collection approach, and numbers of people affected and at risk. For a non-serious event affecting 4/100 and 3/100 people, the frequency provision alone would not require a row. At 4/100 and 6/100 it would require reporting by arm. The first arm has the same count in both cases. A row can therefore appear because another arm changed. Actual reporting can be more inclusive. Applicability, definitions, coding and compliance must be checked before inferring even an upper bound from omission. The 5% reporting rule says nothing about acceptable risk.

**Empirical comparison.** [Tang et al., BMC Medicine (2015)](https://doi.org/10.1186/s12916-015-0430-4) sampled 300 phase III/IV randomized trials with at least one serious adverse event posted at ClinicalTrials.gov. Among 202 matched publications, 26 omitted mention of serious adverse events, four reported none and 33 lacked totals by treatment group. Of the 139 remaining comparisons, 44 disagreed on group counts. Selection on a posted event prevents interpreting these proportions as rates for all trials. Neither document is automatically correct. A registry entry and the paper about its trial are dependent reports, so counting both as replications or placing them on opposite sides of a validation split could mislead.

**Spontaneous reports.** [FDA documentation for the openFDA adverse event API](https://open.fda.gov/apis/drug/event/) describes voluntary reporting by consumers and clinicians, multiple products and reactions in a report, and the inability to estimate incidence from these reports. Report counts can draw attention to a possible association. Dividing by all reports does not recover the number of people exposed and followed. A search with no matching reports cannot support a binomial zero in exposed people.

## When does zero constrain risk?

Extend the [rare-event example](002-harm-over-time.md). For n independent people with the same probability p of the specified event over the same period, complete observation and perfect detection, the probability of zero is (1 − p)ⁿ. Setting it to 0.05 gives the exact one-sided 95% upper confidence bound after zero observations, 1 − 0.05<sup>1/n</sup>.

| Observed affected / assessed | Upper bound with perfect detection | Upper bound with 50% detection sensitivity |
|---|---:|---:|
| 0/100 | 2.95% | 5.90% |
| 0/1,000 | 0.299% | 0.598% |

The second column of bounds assumes known sensitivity s = 0.5, perfect specificity and independent observations. The probability of a recorded event is then sp, so divide the perfect-detection bound by s and cap at one. With unknown sensitivity and no positive lower bound, even a large sample of zeros cannot rule out high true risk. A blank publication entry supplies neither s nor a verified zero. The confidence level and sensitivity are illustrations.

For a claim of low risk, the upper limit would need comparison with an independently justified tolerance for the event, severity, horizon and population in question. This would still leave comparative or attributable risk unresolved without an appropriate comparator. No tolerance has been chosen.

## Same missing count, different joint conclusions

**Hypothetical finite cohort.** All 100 people meet the exposure condition. Benefit by day 90 is known for everyone and occurs in 70. Harm status by day 90 is known for 90 people, with zero events among them. For the other ten, occurrence is unknown. The full cohort could have anywhere from 0 to 10 affected people. These are limits on observed-cohort completions, separate from statistical uncertainty about a population risk.

For C3, only people with benefit can qualify for “benefit without harm”. Count beneficiaries known to have no harm for the lower bound. Add beneficiaries with unknown harm status for the upper bound.

| Possible linkage of the same totals | Beneficiaries with unknown harm status | Beneficiaries known to be harm-free | Benefit without harm among all 100 | Compared with a fully observed 65/100 |
|---|---:|---:|---:|---|
| A | 2 | 68 | 68–70% | Higher in every completion |
| B | 10 | 60 | 60–70% | Lower, equal or higher |

In A, the eight remaining missing statuses concern people without benefit. They matter for overall harm and do not change this joint event. In B, all ten can change the joint count. If only the totals survive, both arrangements are compatible with them. Counting all missing statuses as harm-free assigns 70% to both. Discarding the ten changes the denominator and the question. The comparator is illustrative and the comparison is descriptive. These bounds do not establish causal superiority or population-level separation.

## Implications for MolCompat

- **A1–B3.** Binding and functional evidence keeps its own interpretation. Missing clinical follow-up cannot be resolved by more assay rows.
- **C1 and C2.** A ranking or value gap may change with plausible missing outcomes. Encoding missing safety data as perfect safety rewards incomplete observation. Assigning the worst outcome imposes a preference. Dropping a missing domain and renormalizing a geometric mean changes what is being compared.
- **C3.** For this example, a count of beneficiaries with unknown harm status plus the count known to be harm-free suffices for bounds. Individual identities are unnecessary. If benefit or exposure is also missing, these two counts alone need not suffice. Testing predicted probabilities requires suitable observed joint references.

**Open discussion.** What could be concluded from separate arm summaries, a cross-tabulation that preserves unknown outcomes, or an explicitly reported joint endpoint with follow-up? The [source assessment](002-source-assessment.md) distinguishes these levels of evidence. No source, imputation rule, score, threshold or experiment was selected. All thirteen areas and nine claims remain open.
