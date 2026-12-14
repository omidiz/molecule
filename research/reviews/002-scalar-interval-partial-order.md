# Must every comparison produce a single winner?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Joint interpretation

**Answer.** A scalar can represent a complete, transitive preference on a finite set. If some comparisons should remain open, a single number with the ordinary rules for greater than, less than and equality cannot always express the evidence faithfully. Even a separate interval for each candidate can lose a comparison that holds for every shared set of priorities.

The [previous review](002-dependence-and-order.md) considered a complete order that a particular family of formulas could not express. Here the evidence itself may warrant only a partial order. These are different problems.

## One set of profiles, four ways to report it

Suppose four fictional candidates have two completely known component scores. Both are positive and higher is preferred. The components describe a desired functional response and the suitability of an exposure profile. The numbers are illustrative with no clinical units or validated scale.

| Candidate | Response | Exposure suitability | Equal-weight geometric mean | Range over all shared weights |
|---|---:|---:|---:|---:|
| X | 0.90 | 0.50 | 0.671 | 0.50–0.90 |
| Y | 0.50 | 0.90 | 0.671 | 0.50–0.90 |
| Z | 0.80 | 0.40 | 0.566 | 0.40–0.80 |
| W | 0.40 | 0.80 | 0.566 | 0.40–0.80 |

- **Profile.** X has a larger response score than Y and a smaller exposure score. The profile keeps the reason for the trade-off visible.
- **Scalar.** Equal geometric weights give X and Y the same score. That equality follows from the symmetry of the chosen rule. The example supplies no independent reason to be indifferent between the two.
- **Partial order.** Under strict preference for improvements on both criteria, X outranks Z and Y outranks W. The other four comparisons remain open without a trade-off rule. X and Y are the two nondominated alternatives. A genuine tie, an unresolved trade-off and a missing measurement have different meanings.
- **Ranges.** The range for each candidate describes sensitivity to hypothetical priorities. All four ranges overlap. These are neither sampling confidence intervals nor prediction intervals.

For the last two columns, use the illustrative family G = response^w × exposure^(1−w) with the **same** w between 0 and 1 for every candidate. The endpoints include single-criterion priorities for illustration. X/Y on this scale equals (0.90/0.50)^(2w−1). X wins above one half, Y wins below one half and the two tie at one half. No weight distribution or probability of either choice is implied.

### Overlapping ranges can hide an unambiguous comparison

For X and Z the ratio G(X)/G(Z) = (9/8)^w × (5/4)^(1−w) always lies between 9/8 and 5/4. X wins for **every** shared w. Comparing the low end for X (0.50) with the high end for Z (0.80) uses different weights for the two candidates. It creates a reversal that cannot occur under a common rule. Y and W behave symmetrically.

In this example even inventing different intervals cannot encode exactly the intended partial order under the rule “A wins if its entire interval lies strictly above B's.” Let L and U denote lower and upper endpoints. The two desired comparisons require L(X) > U(Z) and L(Y) > U(W). If L(X) ≥ L(Y), then X also beats W. Otherwise Y also beats Z. Both extra conclusions are unwarranted. This is the two-disjoint-chains obstruction for interval orders, also called **2 + 2**. It limits this comparison rule. It does not prevent reporting intervals alongside the shared scenarios or the partial order.

See [Fishburn (1970)](https://doi.org/10.1016/0022-2496%2870%2990062-3) on interval representations and [Greco, Mousseau and Słowiński (2008)](https://doi.org/10.1016/j.ejor.2007.08.013) on necessary and possible preferences across compatible value functions. The numerical example and short proof above are self-contained.

## What the archived V1 front adds

**Existing observation.** The [step 5 DRD2 planner report](../../results/step5_planner/neuro-drd2/planner_report.md) describes 15 nondominated alternatives in a pool of 1,000. The biology layer is constant. The [archived front](https://github.com/omidiz/molecule/blob/13058cd5089543296d2e522e1888c5e9e6992304/results/step5_planner/neuro-drd2/pareto_front.csv) and [current copy](../../results/step5_planner/neuro-drd2/pareto_front.csv) agree byte for byte. All 15 exported profiles trade off chemistry against physics. The [stage 001 review](001-scalarization.md#a-counterexample-in-v1) gave one example of a front member that could never win under either of two aggregations.

**New deduction from the 15 published rows.** Hold the layer scores fixed and vary all strictly positive weights. Compare rows under a common weight vector, before separate gates or penalties. Only **8 of 15** can come first under the weighted arithmetic mean. Exactly the same eight can come first under the weighted geometric mean. The other seven remain nondominated. They cannot win even by tying for first under either rule on these columns.

| As the relative chemistry weight increases | CSV lines, counting the header as line 1 |
|---|---|
| Possible winners in order for both families | 9, 5, 12, 2, 7, 8, 13, 6 |
| Never first under either family | 3, 4, 10, 11, 14, 15, 16 |

The two families do not select the same winner at every common weight ratio. In the table below r is the weight on chemistry divided by the weight on physics. The constant biology term does not affect the order. The reported numbers are approximate crossover ratios, not recommended weights.

| Transition between CSV lines | Arithmetic r | Geometric r |
|---|---:|---:|
| 9 → 5 | 11.6223 | 13.2548 |
| 5 → 12 | 37.6636 | 52.2498 |
| 12 → 2 | 76.1029 | 113.5422 |
| 2 → 7 | 108.5903 | 189.2834 |
| 7 → 8 | 126.4714 | 262.8578 |
| 8 → 13 | 206.4150 | 499.0246 |
| 13 → 6 | 512.1101 | 1,731.6882 |

For example, r = 100 puts line 2 first for the arithmetic comparison and line 12 first for the geometric comparison. These ratios reflect the exported scales. They do not measure scientific importance.

### Derivation and checks

For each candidate i let c and p be its exported chemistry and physics coordinates. Take f to be the identity for the arithmetic mean and the natural logarithm for the geometric mean. Dropping common terms and positive scaling factors, the comparison reduces to r f(c) + f(p). To tie or beat every candidate j requires

$$
r\,[f(c_i)-f(c_j)] \ge f(p_j)-f(p_i) \quad \text{for all } j,\qquad r>0.
$$

Each positive coefficient of r gives a lower bound and each negative coefficient gives an upper bound. Intersect these constraints for each row. All chemistry values are distinct. Eight intersections have positive width, seven are empty. Computing the upper convex hull in raw and log coordinates independently gave the same ordered lists. This covers the full range of positive weight ratios without choosing a grid.

**Rounding check.** Repeating the inequalities with 48-digit decimal arithmetic, lower each focal row's chemistry and physics by 0.0000005 and raise every competitor's by that amount. Each of the eight can still win for some ratio. Reverse the perturbations in favor of each excluded row. None of the seven can win. This sensitivity check covers rounding of these two coordinates under the stated constant biology condition. It does not cover measurement error, refitting, alternative transformations or a nonconstant biological outcome.

**Limits.** This is a calculation on a compact V1 report. It neither estimates V2 performance nor establishes a biological reason to prefer a particular row. The [V1 reference review](001-ground-truth.md#how-many-pairs-can-the-binary-labels-distinguish) reports that 14 of these 15 front members share one processed label. That label cannot adjudicate all the trade-offs. The [ChEMBL 37 coverage audits](002-critical-synthesis.md) provide no independent preference scale for these profiles.

## What should remain explicit?

| Source of an open comparison | What could resolve it | Information lost by forcing a tie |
|---|---|---|
| Consequences are known but priorities are unsettled | An independently justified trade-off for this decision, or an order stable under all accepted priorities | Which priorities reverse the choice |
| Priorities are fixed but outcomes are uncertain | Comparable measurements and uncertainty on the **paired** difference, preserving dependencies | The size and direction of plausible differences |
| A necessary outcome was never observed | Relevant evidence or defensible bounds on missing outcomes | The difference between absence of evidence and equivalence |
| The decision maker genuinely values the profiles equally | A supported indifference judgment under the intended interpretation | Equal value can coexist with different underlying profiles |

The [uncertainty review](001-uncertainty.md) discusses paired statistical uncertainty. The scenarios above instead vary priorities while fixing the evidence. Both can occur together. A range of possible scores alone does not say which source of uncertainty is present.

**Discussion point.** If the intended use requires a shortlist, a partial order can sometimes remove inferior alternatives before any exchange rate is fixed. If a single action is required, the justification for resolving the remaining trade-off matters. Neither choice establishes a value gap or a calibrated probability. The ordering questions A1, B1 and C1 remain distinct from A2–C2 and A3–C3.

**Status.** No output format, preference rule, model, weight, new experiment or stage transition was selected. All thirteen areas and nine claims remain open in 002.5. V1 and both Kaggle cells are unchanged.
