# What evidence could test a molecular ranking?

[Stage 001](../stages/001-desirability.md) · [Previous review](001-scalarization.md) · [Research home](../README.md)

**2026-12-12 · Evidence review.** No V2 endpoint, cutoff, score or experiment has been selected.

Suppose X scores 90 and Y scores 70. Which observation could show that we put them in the wrong order? The answer depends on what we predicted. Even if an independent measurement supports the order, it leaves the size of the gap unexplained.

## Three ways to test the same proposed order

Here, independent means that the evaluation outcomes were unavailable when making the predictions and choosing among methods. A value used to compute the score cannot also provide independent confirmation of that score. The intended application and what counts as better need to be clear before looking at the comparison.

| Meaning of higher | Evidence that could support X over Y | Evidence that could reverse the order | What V1 provides |
|---|---|---|---|
| A · Stronger binding | Comparable measurements of the same binding quantity for the same target and conditions favor X beyond measurement uncertainty. | Corresponding measurements favor Y. | Two receptor tasks provide thresholded activity labels. |
| B · More desirable functional effect | In the same biological system and time window, X comes closer to the intended direction and magnitude of response. | Y comes closer, even if X binds more strongly. | None of the five tasks reports this matched functional endpoint. Exposure and safety remain separate questions. |
| C · Effect under feasible exposure and acceptable risk | Matched evidence on effect, exposure at the relevant site over time and harms favors X under the intended conditions and agreed priorities. | For example, only Y achieves the desired response within agreed exposure and safety constraints. | Separate historical flags do not establish this joint outcome for a given application. |

For C, measurements can describe the trade-off. If X offers a larger benefit and Y less harm, a preference between those profiles still needs justification. Reconstructing the same weighted preference from the same inputs would test implementation consistency. A claim of clinical benefit would also require evidence that the outcome represents that benefit in context, as discussed in the [FDA overview of surrogate endpoints](https://www.fda.gov/about-fda/innovation-fda/fda-facts-biomarkers-and-surrogate-endpoints).

## What the V1 labels actually record

**Observation.** The [DRD2](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/results/step5_planner/neuro-drd2/report.md#L69) and [5-HT2A](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/results/step5_planner/neuro-5ht2a/report.md#L69) step 5 reports specify ChEMBL 37 and equal active and inactive cutoffs of 6. The code has two aggregation steps before classification.

1. V1 accepts [eligible binding records](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L46-L58) including `Ki`, `Kd` and `IC50` and takes the [median pChEMBL per ChEMBL molecule ID](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L317-L341).
2. When IDs [standardize to the same structure](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/preprocess.py#L24-L83), V1 [retains the largest of their medians](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L390-L403). The [parent and salt test](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/tests/test_neuro.py#L155-L180) illustrates this with a constructed record.
3. The [label rule](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L344-L349) assigns 1 at or above 6 and 0 below 6 for these runs.

**Illustration.** Suppose two IDs map to one structure. The first has values 5.2 and 5.4. The second has only 6.4. V1 takes the larger of 5.3 and 6.4, giving label 1. Pooling the three values first would give a median of 5.4 and label 0. This example shows why the order of operations matters. The reports reviewed here do not quantify how often the label would change.

**Measurement limit.** [ChEMBL](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions) puts several activity types on a common logarithmic scale. Even within one measurement type, [comparisons across assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) can introduce substantial variation. A difference between processed values alone does not establish a reproducible difference in affinity.

**Other tasks.** In the [V1 task definitions](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/benchmark/tasks.py#L59-L102), label 1 means no recorded trial failure due to toxicity for `clintox-tox`, recorded FDA approval for `clintox-approved` and no recorded withdrawal for `approved-withdrawn`. Each describes a different event. An absent toxicity flag cannot establish safety. Reasons for nonapproval and withdrawal can extend beyond toxicity.

## How many pairs can the binary labels distinguish?

**Observation.** Counts come from the [step 5 summary](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/results/step5_planner/summary.md#L5-L33) and [step 4 v3 summary](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/results/step4_v3_benchmark/summary.md#L5-L39). For each task, count each pair of distinct rows once. Multiply the two class counts to get the number of different-label pairs. Subtract that from the total to get the same-label count.

![Different-label pairs range from 5.43% for ClinTox approval to 34.13% for DRD2.](001-label-pairs.svg)

| Task | Label 1 | Label 0 | All pairs | Different | Same | Different share |
|---|---:|---:|---:|---:|---:|---:|
| `neuro-drd2` | 782 | 218 | 499,500 | 170,476 | 329,024 | 34.13% |
| `neuro-5ht2a` | 833 | 167 | 499,500 | 139,111 | 360,389 | 27.85% |
| `clintox-tox` | 1,295 | 103 | 976,503 | 133,385 | 843,118 | 13.66% |
| `clintox-approved` | 1,359 | 39 | 976,503 | 53,001 | 923,502 | 5.43% |
| `approved-withdrawn` | 1,905 | 270 | 2,364,225 | 514,350 | 1,849,875 | 21.76% |

**Interpretation.** In DRD2, 782 × 218 gives 170,476 pairs with a direction for the binary task. The remaining 329,024 pairs share a label. Two above-cutoff molecules could differ greatly in affinity. Two on opposite sides could be very close.

The [DRD2 Pareto front](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/results/step5_planner/neuro-drd2/pareto_front.csv#L1-L16) makes the limitation concrete. Fourteen of 15 rows have label 1. Only 14 of 105 pairs have different labels. The three examples on lines 4, 11 and 8 in the [previous review](001-scalarization.md) all have label 1. Each of their six possible strict rankings is consistent with those three labels.

**Limits.** These shares depend on the class balance in each reported pool. Pairs reuse molecules and cannot be treated as independent samples. The front was selected using [scores fitted on the same pool](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/planner/replay.py#L3-L14). Its counts provide no independent performance estimate.

## Why a reported ROC-AUC cannot settle this pair

The [DRD2 formula report](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/results/step5_planner/neuro-drd2/report.md#L3-L22) gives ROC-AUC 0.612 with a 95% scaffold-cluster bootstrap interval of 0.567–0.658. [V1's ROC-AUC](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/benchmark/metrics.py#L29-L44) compares a label 1 against a label 0, giving half credit for a tied score. See also [Hanley and McNeil](https://pubmed.ncbi.nlm.nih.gov/7063747/).

V1 [averages the ranking metric across five held-out scaffold folds](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/benchmark/cv.py#L1-L24). The whole-pool pairs above span folds. They cannot be used as the denominator for the reported result. Swapping two positive scores within one test fold leaves ROC-AUC unchanged, even if the two molecules differ in affinity.

## Reading 90 versus 70

- **Order.** A sufficiently clear, comparable observation can support or contradict the direction for this pair. Testing generalization takes more independent cases representative of the intended use.
- **Unresolved comparison.** Shared labels, missing measurements, incompatible contexts or imprecise estimates can each leave the order open. Practical equivalence would require evidence that differences fall within a justified tolerance.
- **Distance.** A 20-point gap has no defined biological magnitude on an ordinal scale. A strictly increasing transformation can change the gap while preserving the order.
- **Probability.** Interpreting 90 as a 90% chance requires a defined event, population and time horizon where relevant, plus [calibration evidence](https://pubmed.ncbi.nlm.nih.gov/31842878/) across many predictions. One pair cannot establish calibration.

**Open question.** If the evidence supports a class distinction but leaves the order within a class unresolved, what should a higher score be allowed to claim? All three definitions remain open.
