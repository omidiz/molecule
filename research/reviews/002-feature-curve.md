# What determines the shape of a desirability curve?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Joint interpretation

**Working answer.** Start by identifying what the vertical axis claims. A feature distribution among successful molecules, a measured response, the chance of success and the value assigned to an outcome can all have different shapes. Even the location of a fitted peak tells us little about how strongly the formula favors that peak.

The [common-scale review](002-common-scale.md) asked when equal scores have equal meaning. Here the horizontal axis is one feature in a fixed use. We ask what evidence can identify the curve in the first place.

## How much did V1 learn about the shape?

**Archived observation.** V1 calculated the [hydrogen bond donor count](../../src/molcompat/chem/descriptors.py) (HBD). The [default specification](../../src/molcompat/formula/spec.py#L144-L160) assigns a Gaussian to this column. The [benchmark grid](../../src/molcompat/benchmark/methods.py#L427-L450) can relax sigmoid directions. Its choices do not compare a Gaussian against all possible shapes for HBD. All four saved receptor formulas below contain a Gaussian HBD term. The [fitter](../../src/molcompat/formula/fit.py) estimates parameters within the specified family.

**Calculation on the archived coefficients.** In every case the nearest nonnegative integer to the center is one. Compare one donor with three to see how much this apparent agreement means. These are hypothetical column values. No molecule was edited, scored or fit.

| Final fit and saved coefficients | Center | Width | Effective exponent w | Component at 1 | Component at 3 | Total score ratio, 3 versus 1 |
|---|---:|---:|---:|---:|---:|---:|
| [Step 5 · 5-HT2A](../../results/step5_planner/neuro-5ht2a/formula.json#L37-L44) | 0.9380 | 0.6429 | 0.195963 | 0.995363 | 0.005842 | **0.365363** |
| [Step 5 · DRD2](../../results/step5_planner/neuro-drd2/formula.json#L37-L44) | 1.0177 | 14.8892 | 0.002948 | 0.999999 | 0.991177 | 0.999974 |
| [Step 6 · 5-HT2A](../../results/step6_boltz2/neuro-5ht2a/formula.json#L37-L44) | 1.0017 | 10.3057 | 0.005061 | 1.000000 | 0.981377 | **0.999905** |
| [Step 6 · DRD2](../../results/step6_boltz2/neuro-drd2/formula.json#L37-L44) | 1.4324 | 18.6115 | 0.001303 | 0.999730 | 0.996459 | 0.999996 |

Assume every exported term is available, every other input stays fixed and the same positive gate factor applies. In [V1 aggregation](../../src/molcompat/formula/model.py#L173-L198), w equals the normalized chemistry layer weight times the normalized HBD weight within chemistry. For the [Gaussian](../../src/molcompat/formula/desirability.py#L57-L70) with center c and width h, the direct contribution to the log score is −w(x − c)²/(2h²). Hence

$$
\frac{S(3)}{S(1)} = \left(\frac{d(3)}{d(1)}\right)^w
= \exp\left[-\frac{2w(2-c)}{h^2}\right].
$$

Both expressions were checked with the unrounded coefficients. At 5-HT2A the direct term implies a **63.46%** decrease in step 5 and a **0.0095%** decrease in step 6. For fixed c, the curvature of the log contribution depends on w/h². Reporting only the location of the best integer hides this difference.

**Limits.** This isolates one mathematical term. Real changes can affect [other inputs and composites](001-interactions.md), including CNS MPO. Missing inputs can change the exponent. The [step 6 selection](../../results/step6_boltz2/summary.md) used 90 highly ranked candidates and 30 random controls per task from the earlier pool. Input sets and gate settings also changed. These full-data fits are dependent. The calculation cannot attribute the difference to any one cause, establish a biological optimum of one donor or quantify a change in binding probability.

## Why a peak among successes can be misleading

**Primary source.** In [Bickerton et al. (2012), Figure 1c](https://www.nature.com/articles/nchem.1243/figures/1), HBD count is one of eight properties whose histograms were modeled for 771 orally absorbed small-molecule drugs. The [QED paper](https://doi.org/10.1038/nchem.1243) addresses drug-likeness. A curve describing resemblance to a reference collection answers a different question from the probability of a specified outcome among eligible candidates.

**Counterexample.** In each fictional population the low, middle and high feature bins contain 10, 40 and 10 successful cases. There are always 240 eligible cases and 60 successes. Only the distribution of eligible cases across the bins changes. The bins are generic and do not represent the archived HBD data.

![Five populations with the same 10, 40 and 10 successes and different eligible counts give increasing, decreasing, flat, middle-highest or middle-lowest rates.](002-feature-curve.svg)

The middle bin contains two thirds of all successes in every example. With 80 eligible cases in each bin, the middle has the highest rate, 40/80 = 50%. With 20, 200 and 20 eligible cases, the middle has the lowest rate, 40/200 = 20%, compared with 10/20 = 50% on each side.

For a feature bin x and success event E, both with positive probability in a fixed population, Bayes' rule gives

$$
P(E\mid X=x)=\frac{P(X=x\mid E)P(E)}{P(X=x)}.
$$

Even knowing the distribution among successes and the overall event frequency leaves the denominator by bin unknown. A selected archive may also distort the numerator. A representative denominator can identify a conditional frequency under adequate outcome ascertainment. It cannot by itself establish a causal effect of changing the feature or how a decision maker values success. Three bins also leave the continuous shape between them open.

## What the ChEMBL reports contribute

The [second return](../../results/v2/002/context37-20261213T172347132986Z/context.csv) records 65,079 direct functional rows with standardized type `Inhibition` and unit `%`. Of 758 groups with multiple registered forms, 671 have no qualifying activity-level condition values. The [condition review](002-common-scale.md) explains the denominator. Neither these rows nor the 72 groups with full coverage and one recorded signature supply a table of eligible molecules and successes by HBD count. A single form can contribute multiple activity rows. Missing condition properties may be described elsewhere.

The two aggregate returns cannot distinguish the five patterns for a chosen application. This is an information gap in the reports. No inference about the absence of such evidence in the underlying studies follows.

## What would support different shapes?

| Candidate interpretation | Evidence that would help | What could mislead |
|---|---|---|
| Linear over a limited range | Comparable increments in the claimed quantity for equal changes in the feature | Local linearity may disappear on a wider range or a different scale. |
| Monotone or saturating | Consistent direction over the supported range, with measured tails for a plateau | Ordered examples alone leave slope, inflection and asymptotes unresolved. |
| A preferred middle range | Comparable evidence on both sides or an independently justified target range | A concentration of successful cases near the center can reflect how often that region was sampled. Symmetry is an additional assumption. |
| Threshold or discontinuity | A real decision boundary or evidence of abrupt change at an appropriate resolution | A binary label can introduce a step into a gradual response. |
| Several peaks or dependence on another property | Support around peaks and valleys within comparable settings and across relevant values of the second property | Pooling different targets or protocols can create apparent peaks. Sparse tails can hide them. |

**Where judgment enters.** Suppose a response is known to rise throughout the observed range. If greater response is always preferred, its order may suffice. If the aim is closeness to an intermediate response, the same evidence can support an interior optimum. The target level and penalties for falling short or exceeding it require justification. Observed preferences can help describe a group's priorities. Applying them elsewhere is a separate claim.

**Consequences for the nine claims.** For A1/B1/C1, a supported ordering can be enough within a use, though component ordering alone may fail after [aggregation](002-desirability-and-scales.md). For A2/B2/C2 the spacing, units or value anchors matter. For A3/B3/C3 the event, eligible denominator, missing outcomes and calibration matter, with linked outcomes for C3. Both original geometric hypotheses leave the interpretation of their inputs open.

**Discussion point.** Should a particular curve describe similarity to a reference, predict a consequence, or express the value of that consequence? Which of those roles can an independent reference actually support? No feature, curve family, weight, cutoff, model, experiment or stage transition was selected. All thirteen areas and nine claims remain open.

**Attribution.** The ChEMBL counts use the compact [ChEMBL 37](https://www.ebi.ac.uk/chembl/) return, EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The diagram uses fictional counts only.
