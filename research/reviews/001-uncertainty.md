# How certain is a molecular ranking?

[Stage 001](../stages/001-desirability.md) · [Independent evidence](001-ground-truth.md) · [Decision log](../DECISIONS.md)

**2026-12-12 · Review only.** All nine combinations of desirability and score meaning remain open. The examples below explore what each claim would require. No V2 uncertainty method, threshold or reporting rule has been selected.

## Can we choose between 90 ± 25, 80 ± 3 and 75 ± 1?

Call the three hypothetical molecules X, Y and Z. X has the highest point estimate. The symbols alone leave the reliability of that ordering unknown.

- **If the numbers describe guaranteed bounds** on a common higher-is-better scale, X could range from 65 to 115, Y from 77 to 83 and Z from 74 to 76. Y must outrank Z. X could rank first or last given only these bounds. If the scale ends at 100, 115 exposes a mismatch that needs explanation.
- **If they describe standard deviations**, they summarize spread. They impose no hard limits. We also need to know what varied, such as repeated measurements or fitted models.
- **If they describe intervals**, a confidence interval for a mean and a prediction interval for a future observation answer [different questions](https://www.itl.nist.gov/div898/handbook/pmd/section1/pmd132.htm). We need the quantity, units, coverage level, population and construction method. Two separate 95% intervals do not automatically give a 95% interval for a difference.

Greater uncertainty alone supplies no reason to subtract points. A preference for less risk depends on the intended decision and consequences of error.

### Why the two estimates need to be considered together

**Constructed example.** Imagine three equally likely conditions. The two columns below describe alternative ways in which X and Y could vary together. Each entry shows X followed by Y.

| Condition | Both move together | Different pairing |
|---|---:|---:|
| 1 | 70 vs 65 | 70 vs 75 |
| 2 | 80 vs 75 | 80 vs 85 |
| 3 | 90 vs 85 | 90 vs 65 |
| Cases with X above Y | 3 of 3 | 1 of 3 |

X always has the same three possible values. So does Y. Even their mean difference stays at five points. Yet the chance that X outranks Y changes from one to one third. These probabilities belong only to the invented conditions. With shared measurement errors or a shared model, information about how the two estimates move together matters. [NIST's uncertainty guidance](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-appendix-law-propagation-uncertainty) includes covariance when combining uncertain quantities.

## What V1 actually measured

**Observations.** Each step 5 report covers 1,000 molecules, five scaffold folds and 1,000 bootstrap draws. Brackets give the reported 95% intervals. The last column subtracts logistic regression from the formula on each shared resample. Higher ROC-AUC means better discrimination of that task's binary labels.

| Report | Formula ROC-AUC | Logistic regression ROC-AUC | Formula SD across folds | Paired difference |
|---|---:|---:|---:|---:|
| [DRD2](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/results/step5_planner/neuro-drd2/report.md#L5-L60) | 0.612 [0.567, 0.658] | 0.655 [0.612, 0.698] | 0.054 | −0.043 [−0.080, −0.007] |
| [5-HT2A](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/results/step5_planner/neuro-5ht2a/report.md#L5-L60) | 0.648 [0.597, 0.698] | 0.626 [0.573, 0.676] | 0.074 | +0.022 [−0.029, 0.074] |

![The two method intervals overlap for both receptors. Only the DRD2 paired difference excludes zero.](001-paired-intervals.svg)

**Interpretation.** On DRD2, the separate intervals overlap. The paired interval lies below zero, supporting better discrimination by logistic regression in this evaluation. On 5-HT2A, the point estimate favors the formula but the paired interval includes zero. That comparison remains unresolved. Equivalence would require a separate argument. [Austin and Hux](https://pubmed.ncbi.nlm.nih.gov/12096281/) explain why visual overlap can mislead.

**What varied.** The [cross-validation implementation](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/src/molcompat/benchmark/cv.py#L234-L298) first fits the methods and records held-out predictions. It then [resamples scaffold groups within test folds](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/src/molcompat/benchmark/cv.py#L87-L100) and recomputes performance using those fixed predictions. V1 takes [percentiles of valid draws](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/src/molcompat/benchmark/metrics.py#L184-L193). The fold SD instead describes the spread of five fold results.

**Limits.** This bootstrap does not repeat training, choose new splits or simulate a change of assay or target. Its paired differences compare methods across molecules. The [prediction export](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/src/molcompat/benchmark/report.py#L244-L255) contains one score and probability per method per row. These reports give no interval for the outcome of one molecule or for the difference between two molecules.

**A separate calibration observation.** In the highest predicted-probability group of the [DRD2 report](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/results/step5_planner/neuro-drd2/report.md#L47-L60), the mean prediction was 87.1% and 78 of 100 rows had label 1. That is a 9.1 percentage point gap in this group. The [equal-count groups](https://github.com/omidiz/molecule/blob/4e05ca50091a51d91afea60c6a5faf6fe641a363/src/molcompat/benchmark/metrics.py#L92-L118) describe pooled held-out predictions. This single gap cannot quantify an individual's error or establish a persistent bias. The event is the [processed V1 label](001-ground-truth.md). General claims about probabilities need [calibration evidence](https://pubmed.ncbi.nlm.nih.gov/31842878/) for the intended event and population.

## Where uncertainty can enter

These nine questions overlap. For example, a missing assay condition can make explainable variation look random. The [aleatoric and epistemic distinction](https://arxiv.org/abs/1910.09457) depends on the information available. Adding all nine entries as independent penalties would double-count some sources.

| Question | Evidence or method worth considering | Limitation |
|---|---|---|
| Measurement | Compare repeat measurements and check protocols, units and provenance. | Replicates can share systematic errors. [Cross-assay variation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) can persist for the same target. |
| Aleatoric variation | Study the distribution of repeated outcomes under specified conditions. | Residual variation can include unmeasured context or model error. |
| Epistemic uncertainty | Examine data support and how predictions change with additional independent evidence. | Similar structures can have different outcomes. |
| Model choice | Compare plausible model families or repeated fits on matched cases. | Models can agree and share a bias. |
| Input features | Vary uncertain inputs jointly within supported ranges and track the output. | Correlated features and common upstream predictions matter. |
| Missing data | Compare conclusions under plausible missing values and reasons for missingness. | Absence alone establishes neither harm nor safety. |
| Distribution shift | Examine errors and coverage across chemical families, time periods or targets relevant to the claim. | A scaffold split alone cannot demonstrate transfer to a new target. |
| Preferences | Vary defensible priorities while holding measured outcomes fixed. | A [sensitivity analysis](https://assets.publishing.service.gov.uk/media/5a790545e5274a2acd18b975/1132618.pdf#page=33) reveals reversals. A frequency across arbitrary weights has no intrinsic probability interpretation. |
| Ranking | Compare both molecules under the same plausible conditions and inspect reversals. | Stability under assumed conditions needs independent evidence of correctness. |

A [molecular property study under data shifts](https://pmc.ncbi.nlm.nih.gov/articles/PMC12848971/) evaluated uncertainty estimates under temporal and other shifts. This motivates checking whether uncertainty remains informative in the intended use. Its results cannot validate a MolCompat method.

One option for a future measured outcome is [conformal prediction](https://arxiv.org/abs/2107.07511). With exchangeable calibration and future cases, standard split conformal methods can target marginal coverage. We would also want to examine interval width or set size. [Marginal coverage](https://arxiv.org/abs/2305.12616) alone gives no guarantee for each chemical family, a selected top candidate or the order of a particular pair.

## Nine open interpretations

Each cell asks what we would need to assess. Each claim remains optional. A probability of meeting a criterion differs from the probability of outranking another molecule.

| Definition | Ranking | Magnitude | Probability |
|---|---|---|---|
| A · Binding | Does the order hold across comparable measurements of the same quantity? | How uncertain is the difference in a specified binding measure and unit? | Are probabilities of meeting a defined binding criterion calibrated on independent cases? |
| B · Functional effect | Which molecule more consistently approaches the desired response in the same system and time window? | What range of differences in distance to the desired response is supported? | How reliable is the predicted chance of reaching a specified response range? |
| C · Effect with exposure and safety | Does the preferred molecule change with uncertain outcomes or plausible priorities? | Can the gap be interpreted on an agreed value scale, and how sensitive is it to those priorities? | Can we calibrate a defined joint event using linked evidence of effect, exposure and safety? |

For C, multiplying the marginal probabilities would require justification, such as independence of the events. Better measurement alone cannot settle which trade-offs are acceptable. For all three definitions, if we leave some pairs unresolved, an evaluation could report both the fraction compared and errors among those compared. Otherwise a method might appear reliable by avoiding the hardest cases.

**Open question.** When the evidence leaves the winner uncertain, would the intended decision benefit most from a conditional order, several defensible alternatives, an explicit unresolved comparison, or a combination? The answer can vary by application.
