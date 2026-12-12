# Can we explain an individual molecular score?

[Stage 001](../stages/001-desirability.md) · [Interactions](001-interactions.md) · [Uncertainty](001-uncertainty.md) · [Generalization](001-generalization.md)

**2026-12-12 · Evidence review.** The examples unpack a saved V1 calculation. All nine V2 interpretations remain open. No explanation method, architecture, baseline or scoring rule has been adopted.

## First identify the prediction

A reviewer asks why one DRD2 molecule scored 0.792404. In the same run, the final formula gives that molecule approximately 0.207575. Which result are we trying to explain?

**Observation.** The first two data rows and the row with missing biology in the step 6 DRD2 exports illustrate the distinction. CSV line numbers include the header. We checked exact SMILES and labels across the [layer scores](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/objectives.csv#L1-L39), [Boltz-2 feature values](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/boltz2_features.csv#L1-L39) and [out-of-fold predictions](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/oof_predictions.csv#L1-L39).

| CSV line | V1 label | Chemistry | Physics | Biology | Reconstructed final score | Held-out score |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0.982623 | 0.999426 | 0.999529 | 0.999108 | 0.997977 |
| 3 | 0 | 0.967448 | 0.042774 | 0.742899 | 0.207575 | 0.792404 |
| 39 | 1 | 0.750466 | 0.995984 | Missing | 0.982916 | 0.978319 |

The [recorded Kaggle revision](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/environment.json#L271) uses the [final fit for the layer export](https://github.com/omidiz/molecule/blob/f615b65bf3470ba0e340519fc5e607e60916bd2d/scripts/run_step6_boltz2_kaggle.py#L941-L967). This fit [used all 120 rows](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/report.md#L69-L75). The held-out column instead comes from `formula:score` in the [benchmark export](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/src/molcompat/benchmark/report.py#L244-L255). Each test row was excluded from the corresponding outer fold's training data. [Earlier subset selection](001-generalization.md) remains a separate limitation.

**Interpretation.** These are different fitted models. An explanation of 0.207575 cannot explain why the held-out model returned 0.792404. Explaining the latter would require linking the row to its exact fold, preprocessing, feature values, fitted transformations and prediction link. The CSV gives no fold ID. We did not reconstruct that prediction. This single discrepancy cannot diagnose overfitting or estimate performance.

## Why did the final score fall to 0.207575?

**Method.** We used the [saved weights and gate settings](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/formula.json#L4-L342) with the [V1 aggregation code](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/src/molcompat/formula/model.py#L173-L198) as the arithmetic reference. The gate is off and the probability link is the identity. Reconstructed scores are approximate because the [export rounds inputs](https://github.com/omidiz/molecule/blob/f615b65bf3470ba0e340519fc5e607e60916bd2d/scripts/run_step6_boltz2_kaggle.py#L1049-L1077).

To read the existing geometric mean, use an illustrative reference in which all three layer scores are 1. This is the mathematical ceiling and may be unattainable. For each available layer, multiply the negative natural logarithm of its score by its normalized weight. These quantities add to the negative logarithm of the total. The last column divides each quantity by their sum.

| Line 3 layer | Weight | Layer score | Log shortfall | Share of log shortfall |
|---|---:|---:|---:|---:|
| Chemistry | 2.20% | 0.967448 | 0.000727 | 0.05% |
| Physics | 44.87% | 0.042774 | 1.414217 | 89.95% |
| Biology | 52.93% | 0.742899 | 0.157317 | 10.01% |

![Biology has the largest weight. Physics accounts for 89.95% of the log shortfall on line 3.](001-score-explanation.svg)

**Interpretation.** The three terms sum to about 1.572261. Exponentiating its negative recovers 0.207575. Physics has a smaller weight than biology and a much lower layer score. This combination explains its large share. The percentages describe one calculation relative to a chosen reference on a log scale. They do not measure biological causation or percentage points lost on the raw score. Rounding can make the shares sum to slightly more than 100%.

**Why line 2 outranks line 3.** Use line 2 as the comparator instead of the ceiling. Subtract its log shortfalls from those of line 3. Chemistry, physics and biology account for approximately 0.000342, 1.413959 and 0.157068 of the 1.571369 log score gap. The order of the two final scores is driven mainly by the physics terms in aggregate. The compact layer export alone cannot identify the individual physics descriptor responsible.

## Which feature mattered inside biology?

**Observation.** Line 3 has six exported biology inputs. Applying the [saved sigmoid curves and weights](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/formula.json#L261-L319) to all six [rounded inputs](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/boltz2_features.csv#L3) gives approximately 0.742900 for the biology layer, within 0.000001 of its exported value. Two features illustrate the difference between weight and local contribution.

| Biology feature | Exported input | Weight within biology | [Transformed desirability](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/src/molcompat/formula/desirability.py#L29-L50) | Log shortfall within biology |
|---|---:|---:|---:|---:|
| `boltz2_affinity_pred_value` | −0.685608 | 10.92% | 0.066069 | 0.296736 |
| `boltz2_affinity_probability_binary` | 0.558310 | 73.70% | 0.999954 | 0.000034 |

The higher-weight term is near the upper plateau of its fitted curve. The lower-weight term accounts for almost all of this layer's shortfall. The transformed value 0.999954 expresses how the fitted rule treats an input. It gives no independent probability of biological success.

**Across molecules.** The [report](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/report.md#L104-L111) lists effects of 0.243 and 0.238 for these same two inputs. V1 [computes effect](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/src/molcompat/formula/model.py#L250-L289) as the standard deviation of each weighted contribution to the log total over rows where the term is present. A large constant contribution can have zero spread. Neither a fitted weight nor that spread can substitute for a specific row's contribution.

## What if evidence is missing or the fit changes?

**Missing layer.** All six biology fields are blank on [line 39](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/boltz2_features.csv#L39). V1 renormalizes over chemistry and physics. Their effective weights become 4.67% and 95.33%. The resulting 0.982916 contains no biology term. A high total alone cannot tell the reader how much evidence was available. The [V1 explanation object](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/src/molcompat/formula/model.py#L315-L363) can identify missing terms, effective weights, layer scores, the pre-gate score and the gate factor when supplied with the inputs and veto information.

**Fit variation.** The [three outer fits](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/benchmark.json#L218-L1519) and the [final fit](https://github.com/omidiz/molecule/blob/393f732943a571dbcc65434649ad348914bc0114/results/step6_boltz2/neuro-drd2/formula.json) give these normalized layer weights when all layers are present. Fold numbers follow the stored order.

| Model | Training rows | Chemistry | Physics | Biology |
|---|---:|---:|---:|---:|
| Fold 1 | 75 | 2.61% | 45.27% | 52.12% |
| Fold 2 | 82 | 4.33% | 34.08% | 61.59% |
| Fold 3 | 83 | 0.88% | 5.81% | 93.31% |
| Final fit | 120 | 2.20% | 44.87% | 52.93% |

The physics weight ranges from 5.81% to 45.27% across the three folds. That variation motivates checking explanations across refits. It cannot identify which fold produced the line 3 prediction or establish that a particular explanation reverses. The fitted curves also vary.

## What would make an explanation useful?

- **Trace the calculation.** Identify the endpoint, model revision, fitted parameters, prediction scale, available inputs and reference. Check whether the parts reproduce the exact output to the precision of the stored values. Trace predicted and composite inputs [back to their sources](001-interactions.md).
- **Test fidelity and stability separately.** Can the explanation anticipate how the output changes under coherent input changes? Does it tell a similar story across relevant refits? A constant explanation can be stable while conveying little, as discussed by [Yeh et al.](https://proceedings.neurips.cc/paper_files/paper/2019/hash/a7471fdc77b3435276507cc8f2dc2569-Abstract.html).
- **Distinguish direct and post-hoc explanations.** A transparent calculation can expose its own steps. A separate attribution method such as [SHAP](https://proceedings.neurips.cc/paper/2017/file/8a20a8621978632d76c43dfd28b67767-Paper.pdf) needs a reference distribution and a treatment of [dependent features](https://proceedings.mlr.press/v108/janzing20a). [Rudin](https://pmc.ncbi.nlm.nih.gov/articles/PMC9122117/) discusses why a surrogate explanation may diverge from the predictor.
- **State the scientific boundary.** Explaining how a [molecular prediction model](https://pmc.ncbi.nlm.nih.gov/articles/PMC10134429/) used an input leaves the biological mechanism unresolved. A mechanism needs independent evidence. [NIST](https://nvlpubs.nist.gov/nistpubs/ir/2021/NIST.IR.8312.pdf#page=10) also distinguishes fidelity, meaning for the intended reader and limits of knowledge.

## Nine open questions for V2

| Desirability | Ranking | Magnitude | Probability |
|---|---|---|---|
| A · Binding | Which terms account for the order at this target? | How does the predicted gap map to a comparable binding measure? | Which event is predicted and what supports calibration? |
| B · Functional effect | Why is one response closer to the desired effect? | What do the sign and size of the deviation mean in this system? | Which response range, system and time define success? |
| C · Effect with exposure and safety | Which constraint or preference changes the choice? | How much of the difference comes from outcomes versus priorities? | What linked evidence supports the joint event and its probability? |

**Open question.** For a particular decision, does the reader need to reconstruct one number, compare two candidates, understand the behavior of the rule across cases or assess a biological hypothesis? Each requires different evidence.
