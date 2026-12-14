# When can separate feature scores fail to preserve an order?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Mathematical interpretation

**Finding.** Even if increasing either property is always preferred, a fixed weighted geometric mean of separate positive component functions can fail to reproduce the preferred order. This can happen with independent inputs and complete information. The restriction comes from how the score combines the inputs. No evidence so far establishes how often such a pattern occurs in MolCompat.

The [occupancy example](002-raw-value-to-desirability.md) showed an order that a product preserves even though the physical magnitudes differ. The [stage 001 interaction review](001-interactions.md) showed why a reversal of the preferred direction of a single feature rules out some products. The example below goes further. It keeps both directions fixed and uses only comparisons, with no numerical interpretation of gaps.

## Which kind of independence matters?

| Question | Meaning for interpretation |
|---|---|
| Are the inputs statistically independent? | This concerns their joint distribution. A correlation can make some combinations scarce. It cannot by itself determine the appropriate aggregation rule. |
| Does one input duplicate another? | A composite descriptor may already contain a property supplied separately. Counting it twice can change its influence without adding information. |
| Does one feature's effect change with the other? | On a specified measurement scale, the magnitude of an effect can vary with its background. This need not change an order. |
| Can the trade-offs be represented by separate contributions? | Even consistent directions can hide incompatible trade-offs. This is the question addressed below. |
| Are the observations independent? | Reuse of measurements, documents or molecules changes the strength of the evidence for an order. It is separate from dependence between descriptors. |

## A counterexample with no change in direction

Assume one use, two properties X and Y, each with three ordered levels, and no other differences. All nine hypothetical combinations are available. Larger entries denote better ranks, with 9 best. No physical units, event probabilities or equal intervals are implied.

| X level / Y level | Low | Middle | High |
|---|---:|---:|---:|
| Low | 1 | 2 | 6 |
| Middle | 3 | 5 | 7 |
| High | 4 | 8 | 9 |

Every row and column increases. If each cell were equally frequent, X and Y would also be statistically independent. But three comparisons conflict with a score that adds separate contributions on any order-preserving scale.

1. **3 beats 2.** Beginning at low levels, improving X to middle is preferred to improving Y to middle.
2. **8 beats 7.** Beginning at middle levels, improving X to high is preferred to improving Y to high.
3. **6 beats 4.** Beginning at low levels, improving Y all the way to high is preferred to improving X all the way to high.

**Proof.** With fixed positive weights, complete positive component values and all other contributions fixed, a separate-input geometric mean has log score A(X) + B(Y) up to a constant. Absorb the weights into A and B. Use subscripts 0, 1 and 2 for low, middle and high. The first two comparisons require

$$
A_1-A_0 > B_1-B_0, \qquad A_2-A_1 > B_2-B_1.
$$

Adding them forces A₂ − A₀ > B₂ − B₀. Thus the product must rank (high, low) above (low, high). The third comparison requires the opposite. The numbers 3, 2, 8, 7, 6 and 4 were used only to establish order. The contradiction is a form of **double cancellation** from additive conjoint measurement. See [Luce and Tukey (1964)](https://doi.org/10.1016/0022-2496%2864%2990015-X).

This is a coherent, transitive ranking of nine alternatives. The contradiction concerns a particular way of representing it. Retuning separate curves or weights and applying a strictly increasing transformation to the final score cannot repair it. The same restriction applies to a fixed weighted sum of separate terms and to the [geometric hierarchy when it flattens](001-synthesis.md#conditional-results-including-the-two-original-proposals). A joint component, varying weights or another nonseparable rule can escape this argument. That alone gives no evidence that one is needed or would generalize.

## How large is this mathematical limitation?

**Finite check.** Among all strict rankings of a complete 3 × 3 grid that increase across every row and column, 42 are possible. Separate additive contributions can reproduce 36. The other six violate the comparison implication above or its mirror image. These counts apply to the specified grid only. There is no assumption that the rankings are equally likely in biology.

Two independent arithmetic checks agreed. One generated rankings by adding a cell only after its lower neighbors. The other allocated ranks to increasing rows and retained increasing columns. Here is a compact reproduction using only integers, with no project data.

```python
from itertools import combinations, product

ranks = set(range(1, 10))
orders = set()
for row0 in combinations(sorted(ranks), 3):
    left = ranks.difference(row0)
    for row1 in combinations(sorted(left), 3):
        row2 = tuple(sorted(left.difference(row1)))
        if all(x < y < z for x, y, z in zip(row0, row1, row2)):
            orders.add(row0 + row1 + row2)

# Row-major positions 3 vs 1, 7 vs 5, and 6 vs 2 represent the three trades.
excluded = {p for p in orders if (p[3] > p[1]) == (p[7] > p[5]) != (p[6] > p[2])}
witnessed = set()
for a, b, c, d in product(range(1, 6), repeat=4):
    scores = [x + y for x in (0, a, a+b) for y in (0, c, c+d)]
    if len(set(scores)) == 9:
        witnessed.add(tuple(sorted(scores).index(v) + 1 for v in scores))
assert (len(orders), len(witnessed), len(excluded)) == (42, 36, 6)
assert witnessed == orders - excluded
```

The finite search supplies positive examples only. Impossibility for the other six follows from the inequalities for **all real contributions**, independently of the search range. Exponentiating each additive contribution after subtracting its own maximum gives a positive component at most one. Taking an equal-weight geometric mean then preserves its additive ordering. This establishes representability for the 36 cases when the component functions are free on the three levels. Specific curve families may be more restrictive.

**Why the claim matters.** Additive row contributions (0, 5, 8) and column contributions (0, 4, 10) reproduce 35 of the 36 unordered pair comparisons in the displayed example. They exchange ranks 7 and 8. This is the best possible pair count for that table because perfect agreement is impossible. The 36 comparisons share nine cases. They are dependent and do not estimate prediction accuracy in the project. A seemingly small disagreement could matter if the disputed comparison is the actual decision. A universal representation claim and useful average performance require different evidence.

## What empirical evidence would bear on the argument?

- **Published evidence.** [Yukawa et al. (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025387/) studied 284 preclinical compounds and reported different associations of lipophilicity and polar surface area with toxicity findings across ionization groups. [Kramer, Fuchs and Liedl (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4372821/) discuss measurement uncertainty and apparent nonadditivity in structure–activity data. Neither establishes the three strict comparisons above for MolCompat.
- **Existing project evidence.** The [ChEMBL 37 summaries](002-critical-synthesis.md) establish opportunities to compare forms within an assay. They contain no such controlled grid of component levels and independently resolved outcomes. The [V1 review](001-interactions.md) documents a restriction for separate input terms and notes that composite features and gates can change it. Cross-target label reversals cannot establish this within-application pattern.
- **Scientific limits.** A real pair of descriptors can be correlated or chemically constrained. A full grid may be physically inaccessible. The algebraic contradiction itself only requires the six cells in the three comparisons, in one context with comparable backgrounds and sufficiently resolved orders. If a necessary comparison is unavailable or uncertain, this particular argument is inconclusive. Rounding or a tie cannot substitute for a strict preference. An observed contradiction could also reflect confounding or errors in the reference.

For A1, B1 and C1 the issue is whether an order can be represented. For A2, B2 and C2, a successful order would still leave the scale of differences open. A3, B3 and C3 additionally require independent evidence for event probabilities. This example does not invalidate either geometric hypothesis in the intended application and gives no reason by itself to select a more complex model.

**Open discussion.** If the evidence leaves a trade-off unresolved, should the result express a partial ordering, a range of choices under explicit assumptions or a single prediction with uncertainty? The merits depend on the intended use. No feature pair, aggregation method, metric, threshold, model, experiment or stage transition has been selected. All thirteen areas and nine claims remain open.
