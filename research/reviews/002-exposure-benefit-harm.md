# When would a less potent molecule be preferable?

[Stage 002.5](../stages/002-data-coverage.md) · Joint interpretation · 2026-12-13

**Conditional answer.** Suppose X has lower relative EC50. Suppose Y gives more benefit and less harm under feasible conditions of use. If the two outcome summaries fully describe what matters, the population and time horizon match, all other relevant burdens are equal and preference increases strictly with benefit and safety, Y is preferred. This follows from dominance on the stated axes. No exchange rate between them is needed to establish that order. The size of the advantage remains unknown.

The crucial assumption is **which outcomes fully describe the choice**. A higher assay response need not be a benefit. People may care about experiencing benefit without harm in the same period. Better separate rates can then leave even the order in doubt. The two examples below are separate mathematical illustrations. Neither is a result for a ChEMBL compound.

## What the evidence supports

**Project observation.** The [two ChEMBL 37 returns](002-context37-results.md) and [bounds on local comparisons](002-measurement-meaning.md) place 28,555 to 46,540 of 46,845 shared direct form–target combinations alongside another form in each assay class within the audited groups. The other form may differ between classes. These counts contain no linked time course of free concentration at the site of action, desired response and harm in the same case. They cannot establish an application preference. This is a limit of the compact reports, not a claim about every original publication.

**Published observation.** [Mateus et al., PNAS (2017), Fig. 2B–D](https://pmc.ncbi.nlm.nih.gov/articles/PMC5544291/) studied 35 MAPK14 inhibitors. Biochemical and cellular pIC50 had a Spearman correlation of 0.83, although potency in the biochemical assay was about tenfold greater on average. After accounting for intracellular bioavailability, predicted cellular potencies were closer in level to the measured values. The reported rank correlation was 0.79. This example separates agreement in magnitude from agreement in order. The difference in correlations alone establishes no statistically reliable change. [The same study, Fig. 4 and Discussion](https://doi.org/10.1073/pnas.1701848114), describes limits of whole-cell exposure for a localized target. Neither a universal correction nor a patient outcome follows from that study.

**Decision context.** The [FDA benefit–risk guidance](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/benefit-risk-assessment-new-drug-and-biological-products) describes the role of benefits, risks and risk management in regulatory decisions. The preference assumptions below are illustrative and carry no regulatory endorsement.

## Equal exposure area can hide opposite response orders

Reuse the [previous hypothetical curves](002-measurement-meaning.md). With free concentration c in nM, X gives 40c/(10+c) and Y gives 100c/(100+c) percent of one common reference. X reaches half its own maximum at 10 nM and Y at 100 nM. The responses cross at 50 nM for positive c.

For illustration only, both molecules experience each profile equally. Assume immediate, reversible response with no delay, persistence or adaptation. Take the average response over two hours as a quantity to compare.

| Free concentration at site in hour 1 and hour 2 | Area under concentration curve (nM·h) | X mean response | Y mean response | Larger response |
|---|---:|---:|---:|---|
| 40 then 40 nM | 80 | 32.00% | 28.57% | X |
| 80 then 0 nM | 80 | 17.78% | 22.22% | Y |

For the second row, X averages (35.56 + 0)/2 and Y averages (44.44 + 0)/2 after rounding. Both rows have mean concentration 40 nM. Evaluating the response at that mean would give the first row twice. The nonlinear response and the change in which curve is higher explain the reversal.

These are idealized profiles. Their attainability, the mapping from response to benefit and the relevant timescale of harm are unknown. Potency may matter through achievable exposure or burden. If those consequences already enter a comparison, rewarding potency again requires a distinct reason. The same issue arises if several domains encode one downstream consequence.

## Better separate rates can hide opposite joint outcomes

Consider two alternatives in comparable populations with complete follow-up to the same horizon. Assume that **all cases meet the exposure condition** to isolate one uncertainty in C3. Let E denote a desired benefit and H a specified harm. In each group of 100, X has 70 benefits and 20 harms, Y has 75 benefits and 15 harms. These invented rates are independent of the curve example.

For any preference strictly increasing in the two rates P(E) and P(no H), Y ranks higher. For the question “who benefits without harm?”, the relevant frequency is q = P(E and no H) = P(E) − P(E and H). The overlap of E and H has not been supplied.

| Possible world | Alternative | Benefit only | Both | Neither | Harm only | Benefit without harm |
|---|---|---:|---:|---:|---:|---:|
| 1 | X | 50 | 20 | 30 | 0 | 50% |
| 1 | Y | 75 | 0 | 10 | 15 | 75% |
| 2 | X | 70 | 0 | 10 | 20 | 70% |
| 2 | Y | 60 | 15 | 25 | 0 | 60% |

Every row sums to 100 across the four exclusive states. Only the overlap changes within each alternative. At most all harms can coincide with benefit, and no more people can benefit without harm than either benefit or avoid harm. Thus

**max(0, P(E) − P(H)) ≤ q ≤ min(P(E), 1 − P(H)).**

X permits 50–70% and Y permits 60–75%. The sharp difference q(Y) − q(X) ranges from **−10 to +25 percentage points**. The table attains both extremes. These are identification bounds for exact marginals, not sampling confidence intervals. Separate studies with incompatible populations or follow-up cannot automatically be combined even this way. When exposure also varies, the [three-event example](001-data-feasibility.md) explains the additional missing information.

**Does this only matter if the joint event is the sole priority?** No. Consider a hypothetical value per case equal to the indicator of benefit without harm plus a small positive ε times the sum of the benefit and no-harm indicators. This value strictly rewards benefit and avoiding harm, holding the other outcome fixed. Its mean difference Y minus X is 0.25 + 0.10ε in world 1 and −0.10 + 0.10ε in world 2. For every 0 < ε < 1 the order reverses. This is an existence proof. No preference coefficient has been estimated or adopted.

**Implication for the original geometric-mean hypotheses.** The product of the two favorable rates gives 56% for X and 63.75% for Y. Interpreting those products as joint probabilities would assume within-alternative independence of the two events. A geometric mean has a different scale again. Any fixed function receiving only those same marginal inputs, whether flat or grouped by domain, must output the same result in both worlds. No change of weights can recover the missing overlap. This limits the information supplied to a method and leaves aggregation choices open.

## What would resolve the ambiguity?

| Claim | What the distinction changes | What would support an interpretation |
|---|---|---|
| A1–A3 · Binding order, gap or event | A valid binding comparison can coexist with either response order | Comparable binding quantities, conditions and uncertainty, with event definitions where relevant |
| B1–B3 · Functional order, gap or event | Relative potency, response on a common scale and response over time can order the same molecules differently | Comparable response definitions, direction, baseline, maximum, exposure location and timing as relevant to the question |
| C1 · Choice | Dominance suffices on complete agreed axes. Different priorities or unobserved co-occurrence can leave a partial order | Applicable population, feasible uses, alternatives, relevant burdens, evidence on outcomes and whose preferences count |
| C2 · Value gap | Even an unambiguous order gives no unit for a difference in value | Independent preference anchors and justification for interpreting intervals |
| C3 · Joint event | A joint proportion can differ even with favorable separate rates | Linked statuses or an appropriate joint count, a common denominator, a defined horizon and treatment of missing follow-up |

A reported joint frequency alone cannot establish causal superiority or transfer to a new population. Comparability, uncertainty and independent validation remain separate questions. If only a marginal ordering is justified, an unresolved joint ordering should remain explicitly unresolved.

**For joint discussion.** Would improvement in the two population rates suffice for the intended application, or would it matter who experiences both outcomes? A third possibility is that the severity or timing of a particular harm changes what is acceptable regardless of average benefit. Each interpretation would require its own justification. No application, preference, model, data source, experiment or stage transition has been selected. All thirteen areas and nine claims remain open.
