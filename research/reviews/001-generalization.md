# What could one molecular score generalize to?

[Stage 001](../stages/001-desirability.md) · [Context](001-context.md) · [Uncertainty](001-uncertainty.md) · [Decisions](../DECISIONS.md)

**2026-12-12 · Evidence review.** A new molecule, a new target and a new use pose different questions. V1 estimates performance on held-out scaffold groups within each task. The reviewed results leave transfer of one fitted function to an unseen target open.

## What stays fixed?

| Meaning of “one function” | What may change | What a successful test could establish |
|---|---|---|
| One ordering based only on the molecule | Possibly a different decision cutoff for each target | The same ordering suffices for the specified target comparisons. The V1 example below shows a limit. |
| One frozen function with context inputs | Target or application information available at prediction time, including target-dependent features | Performance on a held-out context without using its outcome labels for fitting or tuning. The order can change. |
| A common method with local adaptation | A specified amount of new labeled data for recalibration or refitting | How well the method adapts given that information. Evaluation needs separate examples after adaptation. |
| Separate fits for each application | Parameters and possibly features | Performance within each application and a comparison point for shared approaches. |

The distinction matters even if every run uses the same equation. A shift in output scale could affect probabilities without changing ranks. A genuine reversal requires the relative order to change.

## What the repository shows

### 1. Within a target

The [five main benchmark tasks](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/paper/tasks.md#L3-L9) have separate results. For step 5 the [recorded revision](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step5_planner/environment.json#L118) [calls training separately for each task](https://github.com/omidiz/molecule/blob/f358ec4023a1efabd5a1b04354d1174f0876d9d2/scripts/run_step5_kaggle.py#L427-L449). The code groups rows by [Murcko scaffold](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/src/molcompat/benchmark/tasks.py#L128-L145) and [checks that each scaffold appears in one outer fold](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/src/molcompat/benchmark/cv.py#L220-L227). The [nested evaluation](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/src/molcompat/benchmark/cv.py#L1-L20) keeps tuning within training data.

**Observation.** The [step 5 formula ROC-AUC](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step5_planner/summary.md#L5-L38) was 0.612 for DRD2 and 0.648 for 5-HT2A. Each estimate concerns one receptor's binary task. Neither value measures training on one receptor and predicting the other.

**Limit.** Holding out a [scaffold key](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/src/molcompat/chem/scaffold.py#L12-L18) excludes that exact key. Different scaffolds can still be [chemically similar](https://pmc.ncbi.nlm.nih.gov/articles/PMC12153141/). We did not estimate chemical distances, audit pretrained model exposure or reproduce the folds.

### 2. Between receptor pools

**Observation.** Each CSV has 1,000 unique `smiles` strings. There are 113 distinct `scaffold` strings common to the two pools. Several molecules can share a scaffold, so the row totals differ by direction.

![Two pools share 41 exact structure strings. Another 153 DRD2 rows and 204 5-HT2A rows have only a scaffold match.](001-receptor-overlap.svg)

| Rows being checked | Distinct scaffold keys | Exact SMILES in other pool | Only scaffold in other pool | Scaffold absent from other pool |
|---|---:|---:|---:|---:|
| [DRD2](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step5_planner/neuro-drd2/oof_predictions.csv) | 727 | 41 | 153 | 806 |
| [5-HT2A](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step5_planner/neuro-5ht2a/oof_predictions.csv) | 622 | 41 | 204 | 755 |

**Reproduction.** Use the saved `smiles`, `scaffold` and `label` fields. Check unique SMILES and nonempty scaffolds. For each row, check exact SMILES membership in the other file first, then scaffold membership for the remaining rows. Reverse the files and repeat. All 41 exact matches have identical scaffold keys. No additional chemical normalization was applied.

**Interpretation.** Suppose DRD2 were the source and 5-HT2A the destination. A single result over the 1,000 destination rows would mix 41 previously seen structures, 204 new strings on familiar scaffolds and 755 rows on unseen scaffold keys. A new target and new chemistry can be examined separately. This is an inventory of overlap. These counts establish neither a transfer performance value nor leakage between folds of the separate V1 fits.

### 3. Can target-specific cutoffs rescue a single fixed order?

The [matched label table](001-context.md) contains 32 structures positive for both receptors, two positive only for DRD2 and seven positive only for 5-HT2A. These are [processed activity labels](001-ground-truth.md).

**Conditional inference.** Consider the 82 recorded labels for these 41 structures. Assume a deterministic score identical across targets for a given structure, with higher scores always preferred. Each target predicts positive at or above its cutoff.

- With one common cutoff, each of the nine discordant structures must have at least one mismatched label. That gives at least **nine mismatches**.
- With two cutoffs, the positives at the stricter cutoff must be a subset of the positives at the looser one. If DRD2 has the stricter cutoff, the two DRD2-only cases are impossible to match exactly. If 5-HT2A has the stricter cutoff, the seven 5-HT2A-only cases are impossible. Even the better direction leaves at least **two mismatches**.
- The bound of two is attainable on paper by putting the 32 shared positives above both cutoffs and all nine discordant structures between them, with DRD2 stricter. This construction uses the answers and has no predictive value.

**Limit.** This logical constraint applies only to reproducing these labels under the stated assumptions. It gives no biological error rate. A shared function that changes the ordering in response to the target escapes the constraint. Its predictive value remains untested.

### 4. What does step 6 add?

| Target | Step 6 score export | Selection records | Exact step 5 matches | Same scaffold and label |
|---|---:|---:|---:|---:|
| DRD2 | [120 rows](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/neuro-drd2/oof_predictions.csv) | [90 top + 30 controls](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/neuro-drd2/selection.csv) | 120 | 120 |
| 5-HT2A | [120 rows](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/neuro-5ht2a/oof_predictions.csv) | [90 top + 30 controls](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/neuro-5ht2a/selection.csv) | 120 | 120 |

**Observation.** For each receptor, join the selected rows to its step 6 predictions and then its step 5 predictions by exact SMILES. All joins are one-to-one on the matched rows. This counts benchmark rows regardless of the availability of any individual feature.

The [5-HT2A run](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/environment.json#L520) and [DRD2 run](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/environment.json#L768) name the step 5 formula files. The [step 5 final fit](https://github.com/omidiz/molecule/blob/f358ec4023a1efabd5a1b04354d1174f0876d9d2/src/molcompat/benchmark/pipeline.py#L266-L300) used all rows for that receptor. The recorded selection code for [5-HT2A](https://github.com/omidiz/molecule/blob/c8c281791435e63142941cb551b697a28697ac8e/scripts/run_step6_boltz2_kaggle.py#L706-L717) and [DRD2](https://github.com/omidiz/molecule/blob/f615b65bf3470ba0e340519fc5e607e60916bd2d/scripts/run_step6_boltz2_kaggle.py#L706-L717) loads this formula and passes its inexpensive objectives to the selector. The function selecting rows does not take labels directly. The objectives already depend on a fit that used pool labels.

**Interpretation and limit.** Step 6 examines additional features on a [selected subset](https://github.com/omidiz/molecule/blob/d54cf7216b1d46f5f0d8d2265ae1e676ae9069a1/results/step6_boltz2/summary.md#L1-L7). Its controls come from the same pool. An independent external test of the step 5 formula or the entire selection process would require fresh examples. The overlap alone cannot tell us how much selection affected performance or in which direction.

## What would count as evidence for a broader claim?

These are alternative questions. None is queued for execution.

| Change under consideration | Evidence that would address it | Remaining limitation |
|---|---|---|
| New chemistry, known target | Hold out chemical groups and describe similarity to training cases. | Novelty depends on the definition of a group. |
| New target, familiar molecules | Withhold that target's labels from every fitting and selection step. Evaluate familiar molecules separately. | Related targets may still provide close precedents. |
| New chemistry and new target | Exclude both the relevant chemical groups and targets from training across all tasks. | Holding out pairs alone can leave both members familiar. |
| New target family | Withhold a defined family and evaluate multiple independent families when available. | Two receptor tasks cannot establish broad family transfer. |
| Later observations or different sources | Freeze the procedure and inputs available at the cutoff. Evaluate later records or independent sources, checking duplicates and measurement comparability. | A retrospective time split can only approximate future use. |
| Different biological application | Define the desired response, context and trade-offs again. Obtain matched independent outcomes. | A change in what counts as success may create a different prediction problem. |

This distinction between new molecules, targets and pairs follows [Pahikkala et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/). [Sheridan](https://pubmed.ncbi.nlm.nih.gov/23521722/) studied time-based evaluation. The [OECD assessment framework](https://www.oecd.org/content/dam/oecd/en/publications/reports/2024/11/q-sar-assessment-framework-guidance-for-the-regulatory-assessment-of-quantitative-structure-activity-relationship-models-and-predictions-second-edition_cc89955e/bbdac345-en.pdf#page=37) connects the response and chemical space to the model's domain of applicability.

## Consequences for the nine open paths

For **A**, transfer requires comparable binding endpoints. For **B**, the response, biological system and observation window determine whether the question remains the same. For **C**, matched exposure and safety evidence plus consistent priorities matter. A new priority can legitimately change the preferred molecule.

For each definition, **ranking** asks whether independent comparisons still favor the predicted order. **Magnitude** asks whether a given gap retains its meaning on a common scale. **Probability** asks whether the defined event occurs at the predicted frequency in the destination setting. [External calibration](https://pmc.ncbi.nlm.nih.gov/articles/PMC10788734/) can change even when ordering remains useful.

**Open question.** When we say the function generalizes, which information about a new application may it use before making its first prediction? Distinguishing context alone, a limited set of local labels and a full local fit would make future results interpretable. All nine paths remain open.
