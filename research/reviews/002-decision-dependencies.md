# Which uncertainty would change the conclusion?

[Stage 002.5](../stages/002-data-coverage.md) · [Critical synthesis](002-critical-synthesis.md#decision-for-discussion) · Discussion only · 2026-12-14

The five questions in the synthesis serve different purposes. The intended decision determines what counts as an answer. Measurement, event denominators and linkage address different outcomes. Independence limits what can be claimed about transfer in every case. The numbers below refer to the five discussion questions, separate from the earlier technical options in [T-03](../DECISIONS.md#t-03).

## One report, three coverage questions

**Derived from the existing second return.** In [provenance.csv](../../results/v2/002/context37-20261213T172347132986Z/provenance.csv), keep the direct view. For each of 885 distinct targets with shared forms, let n be the number of registered forms with binding and functional records at that target. Let c count those with at least one assay document in common across classes. The two expressions single_doc + multiple_with_common and shared − disjoint_docs agree for c on every row.

| Question about these data | Calculation | Result |
|---|---|---:|
| How often does a uniformly sampled shared form–target combination have a common document? | Sum of c divided by sum of n, or 42,950 / 46,845 | 91.69% |
| How often if a target is sampled uniformly first and a shared form uniformly within it? | Mean of the 885 fractions c/n | 55.04% |
| What fraction of targets have any such form? | Number with c positive divided by 885, or 565 / 885 | 63.84% |

The first two use the same event. They differ by **36.65 percentage points** before rounding because the first gives targets with many shared forms more influence. The third asks about existence and treats a single matching form as sufficient. It is an upper bound on the second, since c/n cannot exceed the indicator that c is positive.

**Does this depend entirely on single-form targets?** The 259 targets with one shared form account for 76 common-document combinations. Among the remaining 626 targets with at least two shared forms, the pooled share is 42,874 / 46,586 = **92.03%** and the mean of target fractions is **65.67%**. The gap persists at **26.36 percentage points**. This sensitivity calculation describes the existing report and selects no eligibility rule. The target means also agree with one minus the mean disjoint fraction.

These figures concern documentation. A common document cannot certify that two forms were compared together or that a result transfers. A target with a single shared form contributes to coverage but cannot supply two shared forms for a within-target comparison. The [80.6% lower bound](002-critical-synthesis.md#new-bound-on-documentary-support-among-local-comparisons) answers a different question about having **only one** document among combinations with both local opportunities. None of these percentages estimates score accuracy. The averaging here concerns the population being described, independently of any weights inside a molecular score.

## Dependencies and scientific value

The logical order depends on what the owner wants to infer. This table describes implications, without a proposed run sequence.

| Discussion question | When the answer matters | What a favorable answer would unlock | Limit and principal cost |
|---|---|---|---|
| 1. Intended use and meaning | For every claim, what is being compared, for whom, and with what information available at decision time? | Distinguishes order, magnitude and probability. Identifies whether the relevant unit is a form, a target, a use or a person. | Conceptual work requires no data scan. It cannot establish that an independent reference exists. |
| 2. Measurement comparability | A1/A2 and B1/B2 require comparable measurements. A3/B3 also require interpretable event classifications. | An order may be resolvable even if a numerical gap remains uncertain. | Protocol interpretation, controls, bounds and repeat variability can require substantial source review. Reprocessing cannot recover an unreported condition. |
| 3. Independence and V1 | A claim of generalization needs a definition of what is new. A new combination, new molecule, new target and new laboratory impose different exclusions. | Separates potentially independent evidence from reanalysis of familiar material. | Tracing original experiments, aliases and selection history can dominate computational cost. Untraceable exposure stays unknown. |
| 4. Event denominators | A3, B3 and C3 require a defined eligible population, a time window and interpretable outcomes. | Distinguishes recorded positives among selected cases from a frequency in the intended population. | Reconstructing eligibility can require other records. Adding selected observations cannot reveal unreported failures. |
| 5. Evidence for the same use | C1/C2 require comparable consequences and defensible preferences. C3 requires evidence about co-occurrence. | A valid joint count and denominator can identify a frequency even when individual records are unavailable. | Product, population, exposure, timing and outcome linkage may need additional sources and access review. A joint count supplies no value scale. |

### How the dependencies change across the nine claims

- **A1 and B1.** A meaningful within-context order depends on questions 1 and 2. Question 3 matters for a claim that the order will hold elsewhere. A binding order need not await linked clinical outcomes.
- **A2 and B2.** The same comparisons need a meaningful scale and uncertainty on the difference. More orders alone cannot supply either.
- **A3 and B3.** Questions 2 and 4 are complementary. Reliable event labels on a selectively reported subset can coexist with an unknown population rate.
- **C1 and C2.** Questions 1 and 5 distinguish comparable outcomes from the priorities used to value them. C2 additionally needs independent anchors for a difference. A complete joint event rate is unnecessary for some preferences over separate population outcomes.
- **C3.** Questions 4 and 5 must concern the same population and horizon. Even three complete pairwise tables can leave the triple event [undetermined](002-evidence-linkage.md#even-every-two-way-table-can-leave-the-three-way-event-unknown). A directly observed joint reference need not depend on first establishing every A and B claim.

Independent evaluation applies across all nine. [Pahikkala et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/) distinguish prediction settings for unfamiliar drugs and targets. In the [V1 review](001-generalization.md#4-what-does-step-6-add), all 120 selected step 6 rows in each of two receptor pools matched a step 5 row by exact SMILES. This documents reuse inside V1. It gives no V1–V2 overlap count. [Landrum and Riniker](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) illustrate endpoint-dependent changes in agreement under curation. Their results cannot set a universal cutoff for ChEMBL 37.

## What the actual Kaggle timings can tell us

**Observed and derived from the two run manifests.** Both used four workers and the same verified release digest. Input preparation covers more than network transfer. The scan time and average worker cores refer to the parallel scan. Elapsed time includes a small residual outside these two phases.

| Existing audit | Elapsed | Input preparation | Input share | Scan | Mean worker cores |
|---|---:|---:|---:|---:|---:|
| [First inventory](../../results/v2/002/chembl37-20261213T063753855770Z/run.json) | 852.69 s | 640.16 s | 75.08% | 211.45 s | 3.43 |
| [Context and provenance](../../results/v2/002/context37-20261213T172347132986Z/run.json) | 2,115.92 s | 1,756.26 s | 83.00% | 358.62 s | 2.91 |

The second elapsed time exceeded the first by 1,263.23 seconds. Of that difference, 1,116.10 seconds (88.35%) were in input preparation and 147.16 seconds in scanning. The jobs performed different work under uncontrolled conditions. The timings cannot isolate download speed, predict any proposed study or establish a benefit from a GPU. For questions 2–5 the amount of missing metadata, source access and manual interpretation are unknown. Assigning minutes or a common cost score would give false precision.

## What would change the direction of discussion?

| If the intended question is… | The key uncertainty is… | A result that would narrow the claim |
|---|---|---|
| Which option is preferable in a known setting? | Can the reference distinguish the alternatives under the stated priorities? | A defensible order with an uncertain gap supports only a narrower interpretation. |
| Does the answer hold in a new setting? | What is genuinely new and what evidence is independent of selection? | Reuse can support a within-pool comparison while leaving transfer untested. |
| How likely is a defined event? | Is the eligible denominator known, and are the required outcomes jointly observed? | Missing cases or disconnected tables may support only bounds. |
| How much more valuable is one option? | Is there an independent interpretation for a unit of difference? | Preference without a calibrated value scale can still support an order. |

**Open decision.** Which uncertainty would change what the owner wants to conclude from a higher score? No discussion priority, aggregation method, target, application, source, weight, threshold, model or experiment has been selected. All thirteen areas and nine claims remain open in 002.5. No exact recurrence of form comparisons was counted.

**Attribution.** [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The coverage calculations summarize previously published project aggregates. The timing figures come from the project manifests.
