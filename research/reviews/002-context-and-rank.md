# Can one molecular ranking serve different applications?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Joint interpretation

A structure can have a reproducible descriptor under a fixed representation. Calling a higher value *better* adds a preference about an outcome. A fixed ordering can serve several applications when their required comparisons are compatible. The [V1 overlap](001-context.md) already provides conflicting processed labels. Here we ask how much of that conflict a high overall agreement can hide, and how much cross-target coverage the two ChEMBL reports guarantee.

## What changes with the application?

| Question | Example of what may change | Consequence for interpretation |
|---|---|---|
| What material is being described? | Registered form, stereochemistry or formulation | Establish which properties refer to the same entity before comparing them. |
| What happens to that material? | Target, tissue, biological state, route, exposure or time | The observed response can change even when the desired outcome stays fixed. |
| Which consequences are preferred? | Central activity might be wanted in one use and costly in another. | The same exposure evidence can support opposite judgments. |
| How strong is the evidence? | Assay conditions, missing observations or shared provenance | A comparison can become unresolved while the underlying preference stays the same. |

These distinctions describe the claim. They impose no feature list. A condition held constant across an application can be specified in its scope. A changing condition might enter a shared function, a separate assessment or the final decision. Merely adding a common offset to all candidates in a context, or applying a strictly increasing transformation of a fixed score, preserves every strict order.

**Finite-set criterion.** Draw an arrow from the preferred candidate to the other for each required strict comparison across all uses. A fixed score respecting those arrows exists exactly when the graph has no directed cycle. A cycle would require a number to exceed itself. Conversely, assign descending numbers in a topological ordering of an acyclic graph. For required equalities, merge the tied candidates first and reject any resulting self-loop. Leaving a comparison open imposes no arrow. Completing that order can add unsupported distinctions, as the [partial-order discussion](002-scalar-interval-partial-order.md) explains.

A direct reversal is sufficient to exclude a fixed order. Even with no pair judged twice, three illustrative requirements X above Y, Y above Z and Z above X in different settings would do the same. A compatible order in a finite archive alone gives no evidence of transfer to new settings.

## How high can agreement look despite the V1 conflict?

**Archived observation.** In the [step 5 table](001-context.md) 41 exact SMILES strings occur in both receptor tasks. Of these, 32 carry both positive labels, two are positive only for DRD2 and seven only for 5-HT2A. None is negative for both. The [previous cutoff analysis](001-generalization.md) counted label errors. Here the unit is a within-receptor comparison between a positive and a negative, with equal labels left unordered.

**Deduction.** Assume the sole requirement is to put the positive above the negative. Use the same ranking for both receptors. A tie earns half credit in the agreement calculation and satisfies neither strict requirement.

| Receptor | Positive × negative | Comparisons involving a shared positive | Comparisons demanding opposite orders |
|---|---:|---:|---:|
| DRD2 | 34 × 7 = 238 | 32 × 7 = 224 | 14 |
| 5-HT2A | 39 × 2 = 78 | 32 × 2 = 64 | 14 |
| Total | 316 | 288 | 28 |

There are 14 conflicting pairs of structures, each judged twice. For each pair any fixed ranking earns exactly one unit of credit across the two receptors. All 288 other comparisons can be satisfied by placing the 32 shared positives first. This construction uses the labels and establishes an attainable ceiling.

| Weighting of these comparisons | Best possible agreement of a fixed order |
|---|---:|
| Equal weight per within-receptor comparison | (288 + 14) / 316 = **95.57%** |
| Equal weight per receptor | (224 / 238 + 78 / 78) / 2 = **97.06%** |
| Only the 14 pairs distinguished by both receptors, counting both judgments | 14 / 28 = **50%** |

The second row gives more credit per comparison on the smaller task. Put the seven 5-HT2A-only positives above the two DRD2-only positives to attain it. For the third row, **zero of 14** can have both strict directions correct simultaneously. The first row only aggregates comparisons made inside each receptor. It never compares a DRD2 measurement with a 5-HT2A measurement.

**Limits.** These ceilings describe three different questions about the same labels. Predictive performance remains unmeasured here. The 14 pairs share nine structures. The 316 comparisons are dependent. V1 used processed binding labels with a cutoff and mixed measurement types. The example cannot resolve underlying biological selectivity, error near the cutoff or the prevalence of reversals beyond these records. Neither the calculation nor a high overall agreement validates a V2 score.

## How many forms have evidence on more than one target?

**Observed margins.** In the direct single-protein view, [coverage](../../results/v2/002/chembl37-20261213T063753855770Z/coverage.csv) counts **437,341** registered forms on multiple targets using either assay class. The [aggregation code](../../scripts/v2/chembl_sql.py) counts distinct targets per form across the union. For 91,541 forms both classes occur but never together on the same target. All of those necessarily have multiple targets.

**Derived bounds.** Read form and combination totals from [overlap](../../results/v2/002/chembl37-20261213T063753855770Z/overlap.csv) and the 39,300 same-target forms from coverage. For each target use the direct class-specific `forms` in [assay coverage](../../results/v2/002/context37-20261213T172347132986Z/assay_coverage.csv) or the direct `shared` count in [provenance](../../results/v2/002/context37-20261213T172347132986Z/provenance.csv). B and F below are ChEMBL assay classes.

| Evidence required at each target | Targets | Forms N | Form–target combinations S | Necessary bounds on forms meeting that requirement on ≥2 targets |
|---|---:|---:|---:|---:|
| Binding | 7,737 | 879,051 | 1,519,203 | 495 to 437,341 |
| Functional | 1,472 | 448,173 | 996,268 | 11,039 to 437,341 |
| Both classes on each target | 885 | 39,300 | 46,845 | **20 to 7,545** |

**Reproduction.** Let m denote the unknown number of multi-target forms under one row's requirement and let c(t) count qualifying forms at target t. The N − m single-target forms contribute one combination each. At most min(c(t), m) combinations at t can belong to the multi-target forms. Hence

$$
S-N \leq \sum_t \min(c(t),m)-m.
$$

Starting at zero, increase m until the right side reaches S − N. Equivalently, the increment at step m equals the number of targets with c(t) ≥ m minus one. Both calculations agree.

| Evidence | S − N | Capacity at lower bound minus one | Capacity at lower bound |
|---|---:|---:|---:|
| Binding | 640,152 | 639,803 | 640,463 |
| Functional | 548,095 | 548,077 | 548,104 |
| Both | 7,545 | 7,378 | 7,633 |

Every multi-target form contributes at least one excess combination and belongs to the 437,341-form union, giving the upper bound min(S − N, 437,341). These are necessary bounds. Simultaneous attainability under all database constraints is unknown.

Of the 437,341 multi-target forms, at least **429,796 (98.27%)** have fewer than two targets with both assay classes. Yet at least **345,800** forms have some single class represented across multiple targets. Remove the 91,541 with disjoint B and F targets from the union. Each remaining form either has just one class across several targets or has both classes at a target and at least one of them elsewhere. The removed group could also contain repeated coverage within one class.

**Interpretation.** Requiring both classes at each target can discard substantial evidence relevant to a binding-only or function-only question. The forms guaranteed to have both classes at multiple targets need not share the same two targets, comparable protocols or independent documents. These margins give no estimate of how frequently an ordering changes. No recurring pairs of forms were enumerated. V1 also used ChEMBL 37, so these observations cannot be assumed independent of V1.

## A published example with the endpoint held fixed

In [Mok et al., 2009, IPASS](https://doi.org/10.1056/NEJMoa0810699) ([abstract](https://pubmed.ncbi.nlm.nih.gov/19692680/)), 1,217 previously untreated patients in East Asia with advanced pulmonary adenocarcinoma who were nonsmokers or former light smokers were randomized to gefitinib or carboplatin plus paclitaxel. The primary endpoint was progression-free survival.

| Group | Participants | Hazard ratio for progression or death, gefitinib relative to chemotherapy (95% CI) |
|---|---:|---:|
| Intention-to-treat population | 1,217 | 0.74 (0.65–0.85) |
| EGFR mutation positive | 261 | 0.48 (0.36–0.64) |
| EGFR mutation negative | 176 | 2.85 (2.05–3.98) |

The reported direction favored different regimens in the two biomarker groups despite the same endpoint. The two groups account for only 437 participants. Their hazard ratios cannot be averaged to recover the overall ratio or read as individual event probabilities. This is evidence about regimens and one endpoint in a trial population. It supplies no general ranking of isolated molecules, overall benefit–harm preference or validation of MolCompat. A change in the *desired outcome* is a separate issue illustrated by the [STAR comparison](001-context.md).

## Implications for the nine open claims

| Claims | What a change of context could affect | Evidence still missing from the coverage counts |
|---|---|---|
| A1, B1, C1 | Which alternative is preferred | Comparable directions within each use, with a justified way to resolve competing outcomes for C1 |
| A2, B2, C2 | How large a difference means the same thing across settings, even if order is stable | Common units or independently anchored scales, with evidence of comparability and uncertainty |
| A3, B3, C3 | Frequency of the defined event at a given score | Eligible denominators and outcomes by context, with linked observations for a joint event |

**Open decision.** Which changes should preserve the ranking, which may legitimately reverse it, and which leave too little evidence to compare? One shared context-dependent function, separate local approaches and a partial order remain possible. No context variable, output, weight, target, training set, experiment or stage transition was chosen. All thirteen areas and nine claims remain open in 002.5.

**Attribution.** The bounds use compact aggregate returns from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
