# When does the value of a feature depend on another feature?

**Stage 001 · 2026-12-12** · [Three definitions](../stages/001-desirability.md) · [Application context](001-context.md) · [Compensation](001-compensation.md) · [Decision log](../DECISIONS.md)

**Working interpretation.** A feature can have a reproducible value while its usefulness for a decision depends on another property, the target or the endpoint. We found published examples of conditional relationships and a limit of the V1 scoring architecture. Whether any particular interaction would improve MolCompat on new molecules remains open.

## Four explanations for a change in rank

| Explanation | What changes? | What can we infer? |
|---|---|---|
| Shared information | Two columns track the same underlying property or one is computed partly from the other. | A model may count related information more than once. Correlation alone cannot demonstrate an interaction. |
| Nonlinear response to one feature | A change near the peak of a single curve has a different effect than one far from the peak. | A single-feature curve may explain the pattern. |
| Feature interaction | The effect of the **same** change in one feature differs across levels of a second, on a specified outcome scale and under comparable conditions. | A joint pattern deserves examination. The pattern alone cannot establish a causal mechanism. |
| Application dependence | The target, tissue, endpoint or preference changes. | The preferred ordering may change, even if the feature relationships within each application are simple. |

[Compensation](001-compensation.md) asks whether an advantage can offset a weakness. Interaction asks whether the size or direction of that advantage itself changes with another property. Either can occur without the other.

## A small example that separates scale from preference

These are fictional values of an outcome for which higher is preferred. Every row compares the same two levels of X. Only the background Y changes. The numbers illustrate reasoning and have no clinical meaning.

| Background Y | X at level 1 | X at level 2 | Change in points | Ratio, level 2 over level 1 | Preferred level |
|---|---:|---:|---:|---:|---|
| A | 20 | 30 | +10 | 1.50 | 2 |
| B | 40 | 60 | +20 | 1.50 | 2 |
| C | 40 | 30 | −10 | 0.75 | 1 |

**A versus B.** The gain doubles in points, but the relative change stays at 50%. The effect differs on the additive scale and is constant on the multiplicative scale. The preferred level stays the same. [Knol and VanderWeele](https://pubmed.ncbi.nlm.nih.gov/22253321/) explain the importance of distinguishing interaction scales in empirical analyses.

**A versus C.** The preference reverses. Any strictly increasing rescaling preserves this reversal. A fixed preference for level 2 cannot reproduce both rows. In real data, comparable measurements, overlap between groups and uncertainty matter before interpreting a reversal.

## What the V1 formula can express

The following statements refer to one saved fit. Hold fixed the set of available columns and layers, the positive gate factor and all other input columns. Compare the same two values of X at each level of Y.

1. [Sigmoid and Gaussian curves](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/formula/desirability.py#L29-L79) allow nonlinear responses to one column. A Gaussian can favor an intermediate value. The preferred range of a single term stays fixed within the fit.
2. [Aggregation](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/formula/model.py#L173-L198) adds weighted log desirabilities within and across layers. If X and Y enter solely as distinct single-column terms, subtracting the two log scores at each level of Y cancels the Y contribution. The change in log score from X is the same in both backgrounds. Thus the raw score difference can vary as in A versus B, but the preference cannot reverse as in A versus C.
3. [Missing inputs](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/formula/model.py#L181-L198) can change effective weights. [Vetoes](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/formula/gate.py#L13-L42) can change the total separately. Check these before attributing a difference to biological interaction.

**Why the column distinction matters.** V1 stores both [individual descriptors and composite features](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/chem/descriptors.py#L14-L45). For example, `chemistry.cns_mpo4` sums [four transformed properties](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/chem/cns.py#L35-L49), including molecular weight and polar surface area. A nonlinear transformation of that sum can make the contribution of a change in one underlying property depend on the others. Holding the composite fixed while changing one of its components may describe an impossible input. The separability argument applies to the supplied columns. It does not rule out all dependence among the underlying molecular properties.

```mermaid
flowchart TD
    M["Molecular weight"] --> X["Individual MW term"]
    P["Polar surface area"] --> Y["Individual TPSA term"]
    M --> C["CNS-MPO4"]
    P --> C
    O["Lipophilicity and donor count"] --> C
    C --> N["Nonlinear composite term"]
    X --> S["Chemistry contribution"]
    Y --> S
    N --> S
```

The diagram traces selected paths in V1. Other inputs, such as QED and Lipinski violations, also share information with individual descriptors. These paths need not contribute equally.

## Four saved fits from the repository

We read the final fit sections of four reports and checked the slope signs and values against their saved formulas. The first column links to the report and the second to the formula. The two examples are `chemistry.qed` and `physics.rdkit_strain_median_kcal`. The latter measures conformational strain of the molecule itself.

| V1 step and target | Fit rows | QED slope | QED effect | Strain slope | Strain effect |
|---|---:|---:|---:|---:|---:|
| [5 · DRD2](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step5_planner/neuro-drd2/report.md#L72-L100) | [1,000](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step5_planner/neuro-drd2/formula.json) | -0.0349 | 0.001 | -0.00181 | 0.000 |
| [5 · 5-HT2A](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step5_planner/neuro-5ht2a/report.md#L72-L100) | [1,000](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step5_planner/neuro-5ht2a/formula.json) | +0.415 | 0.001 | -0.00388 | 0.000 |
| [6 · DRD2](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step6_boltz2/neuro-drd2/report.md#L69-L95) | [120](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step6_boltz2/neuro-drd2/formula.json) | -3.29 | 0.000 | +1.64 | 0.195 |
| [6 · 5-HT2A](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step6_boltz2/neuro-5ht2a/report.md#L68-L94) | [120](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step6_boltz2/neuro-5ht2a/formula.json) | +3.24 | 0.000 | -0.103 | 0.000 |

**How to read the columns.** The sign of a sigmoid slope gives the direction of the fitted desirability for that column. The [default specification](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/formula/spec.py#L143-L148) gives QED an upward direction, but the [benchmark also allows free directions](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/benchmark/methods.py#L425-L449). The [reported effect](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/formula/model.py#L250-L289) is the standard deviation of that feature's weighted contribution to the log score across training rows with the feature. It measures variation in this fit. It does not estimate the change in predictive accuracy from removing the feature. [Three-decimal reporting](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/benchmark/report.py#L300-L323) means `0.000` can hide a small nonzero value.

**Observations.** In both steps the fitted QED curve falls for DRD2 and rises for 5-HT2A. The reported effect is small in all four fits. Within DRD2, the strain slope changes sign between steps. Its reported effect changes from 0.000 to 0.195.

**Limits.** The [final fits used all rows](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/src/molcompat/benchmark/pipeline.py#L284-L323). Each [step 6 subset](https://github.com/omidiz/molecule/blob/85615629fccb29b5bd8c8be631fa3832c24f66df/results/step6_boltz2/summary.md#L1-L7) contains 90 top-ranked candidates and 30 random controls from the earlier pool. The features and gate settings also differ. The two steps cannot count as independent replications. A slope difference across fits cannot isolate a target effect or establish an interaction within a fit. The [14 reversed pairs](001-context.md) illustrate a change in target-specific labels, with no controlled comparison of two individual descriptors.

## What published evidence adds

| Study | Reported observation | Limit for MolCompat |
|---|---|---|
| [Martin, 2005](https://pubmed.ncbi.nlm.nih.gov/15857122/) | Different properties helped categorize oral bioavailability depending on predominant charge. For anions the analysis used polar surface area. For other groups it used rule-of-five status. | A grouped predictor for a particular endpoint does not identify a universal weighting scheme. |
| [Yukawa and colleagues, 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025387/) | Among 284 preclinical compounds, associations of lipophilicity and polar surface area with toxicity findings differed between basic and neutral compounds. | Group differences in this collection do not establish causal effects, human safety or transfer to V1 binding labels. |
| [Nonadditivity in structure–activity data, 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4372821/) | The authors documented apparent nonadditivity from measurement uncertainty and explored structural explanations for strong cases. | A pattern in a chemical series cannot by itself establish an interaction between two computed descriptors. |

**A concrete gap in V1.** Both step 6 formula files above list `chemistry.formal_charge` under `meta.fit.dropped_features` because it was constant in the training rows. That column supplies no within-fit variation for a charge comparison. Even a varying formal charge on a stored structure would need justification before using it as a proxy for the predominant charge under the conditions described by Martin.

## What would change our interpretation?

- **A · Binding.** Comparable measurements for the same target and endpoint could distinguish a repeated conditional pattern from changes in assay conditions. A pattern lost after matching assays would weaken the claim.
- **B · Function.** A difference in response direction or magnitude would need a matched functional readout in the relevant system. A binding label alone cannot test it.
- **C · Effect, exposure and safety.** First determine whether a change appears in an observed endpoint, in exposure conditions or only in how the decision weighs outcomes. A preference change alone is insufficient evidence of biological interaction.

A useful question for discussion is **whether the same property change ever reverses the preferred choice within one application, or only changes the size of the advantage**. A claim of practical value would also require an improvement on independent examples over a comparator that already permits nonlinear single-feature responses.

This review used existing reports, code and literature. It selected no feature pair, model, formula, weight, threshold, new experiment or next stage.
