# Can the preferred log P depend on another property?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Joint interpretation

**Yes, under some objectives.** An additive physical relationship can yield a reversal of preference once a goal is specified. A separate calculation on the archived V1 formulas shows how one descriptor can influence the same score through two paths. Neither result establishes a target value for lipophilicity in MolCompat.

## A change in preference with no interaction on the log D scale

**Physical assumptions.** P describes partitioning of the neutral species between two phases. D counts all relevant species at a specified pH. For a monoprotic base, assume equilibrium, one neutral and one protonated form, ideal aqueous speciation and negligible partitioning of the charged form into the organic phase. With pKa referring to the conjugate acid, the aqueous neutral fraction is 1/(1 + 10^(pKa − pH)). Multiplying P by this fraction gives

$$
\log_{10} D = \log_{10} P - \log_{10}(1+10^{\mathrm{p}K_a-\mathrm{pH}}).
$$

The [SAMPL5 analysis, equation 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5209301/) describes this approximation for cyclohexane–water. [SAMPL6](https://pmc.ncbi.nlm.nih.gov/articles/PMC7138020/) separately studied neutral-species octanol–water log P. The phase pair must stay fixed within a comparison. Multiple ionization states, ion pairing or substantial partitioning of the charged species can invalidate the approximation.

**Fictional decision.** Hold pH at 7.4. For illustration only, prefer the log D closest to 2 in absolute log units. No application-specific evidence motivates that goal here.

| pKa | log D at log P = 2 | log D at log P = 3 | Change in log D | Preferred log P |
|---:|---:|---:|---:|---:|
| 6.4 | 1.9586 | 2.9586 | +1 | 2 |
| 8.4 | 0.9586 | 1.9586 | +1 | 3 |

![The log D closest to the fictional goal comes from log P 2 in the first setting and log P 3 in the second.](002-logd-goal.svg)

The midpoint between the two log D values is 2.4586 in the first row and 1.4586 in the second. **Every goal strictly between the two unrounded midpoints gives the same reversal.** At either boundary one row ties. If the aim were simply to maximize log D, log P = 3 would win in both rows. No change in the physical equation is needed.

The comparison requires no claim that a real molecular modification could hold every other property fixed. It demonstrates what a specified objective can imply. It cannot establish membrane permeability, solubility, target engagement, toxicity or overall desirability.

### Consequence for the two geometric hypotheses

For positive separate terms with fixed weights and all other factors unchanged, the score ratio for log P 3 versus 2 is [d(3)/d(2)]^w. Any separate pKa factor cancels. That ratio cannot switch sides of one. A fixed hierarchical product has the same restriction under the [flattening assumptions](001-synthesis.md#conditional-results-including-the-two-original-proposals). A strictly increasing transformation of the final score preserves the contradiction.

A joint term evaluating distance from a goal using both variables could express this ordering. A geometric aggregation containing such a term remains possible. Counting the raw inputs again could give them additional influence. Statistical correlation alone establishes neither a reversal nor the need for such a term. See the [ordering review](002-dependence-and-order.md) for a different limitation that requires no reversal.

## What happens in V1 when one input enters twice?

**Archived observation.** [V1 descriptors](../../src/molcompat/chem/descriptors.py) include RDKit Crippen `clogp` directly and within `cns_mpo4`, a sum of four [component functions](../../src/molcompat/chem/cns.py#L35-L49). This calculated descriptor differs from an experimental partition measurement. The four-term sum omits log D and pKa from the [six-property CNS MPO of Wager et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3368654/).

**Arithmetic on saved coefficients.** Compare the hypothetical change in `clogp` from 3 to 5 at two molecular weights (MW), holding topological polar surface area at 60 Å² and hydrogen bond donor count at one. First isolate the direct term. Then also update the four-term sum. Assume complete inputs and a fixed positive gate. Hold all other columns, including QED, fixed. These are partial sensitivities of a formula. The resulting inputs may not describe realizable molecules.

| Archived final fit | Direct term alone | Both paths at MW 360 Da | Both paths at MW 500 Da |
|---|---:|---:|---:|
| [Step 5 · 5-HT2A](../../results/step5_planner/neuro-5ht2a/formula.json) | +52.559982% | +52.521540% | +52.521011% |
| [Step 5 · DRD2](../../results/step5_planner/neuro-drd2/formula.json) | +0.000034% | +0.004983% | +0.004908% |
| [Step 6 · 5-HT2A](../../results/step6_boltz2/neuro-5ht2a/formula.json) | **+0.000828%** | **−0.018978%** | **−0.040563%** |
| [Step 6 · DRD2](../../results/step6_boltz2/neuro-drd2/formula.json) | +0.000523% | +0.030869% | +0.009810% |

Each cell is 100 × (S(5)/S(3) − 1) within one MW setting. In step 6 for 5-HT2A, including the composite reverses the sign relative to the direct term. Changing MW changes the size of this effect. **Within each fit, the two MW settings give the same direction when both paths are included.** The negative changes are below 0.05% in magnitude. No practical importance follows from the sign alone.

### Reproduction and range check

Let a and b be the effective exponents for the direct and composite columns. Multiply the normalized layer weight by each normalized within-layer weight as in [V1 aggregation](../../src/molcompat/formula/model.py#L173-L198). The log P contribution to the composite decreases from one to zero. The other three contributions sum to t = 17/6 at MW 360 and 11/6 at MW 500. For the direct Gaussian with center c and width h and the fitted composite sigmoid q,

$$
\ln\frac{S(5)}{S(3)}=\frac{2a(c-4)}{h^2}+b\,[\ln q(t)-\ln q(t+1)].
$$

Omit the second term for the direct column alone. The ratios of powered component values and the log expression agreed using the unrounded exports and 45-digit decimal arithmetic.

For [step 6, 5-HT2A](../../results/step6_boltz2/neuro-5ht2a/formula.json#L118-L125), q has positive slope parameter k. Throughout 3 < x < 5, the composite is z = t + (5 − x)/2 with 0 ≤ t ≤ 3. The derivative of the two log contributions is

$$
\frac{a(c-x)}{h^2}-\frac{bk}{2}[1-q(z)]
\leq \frac{a(c-3)}{h^2}-\frac{bk}{2}[1-q(4)] < 0.
$$

The positive upper bound on the first term is about 0.00002355, below the minimum subtracted amount of 0.00005788. Thus the two paths together decrease across this interval for every allowed background sum. This bound applies only to the specified paths and availability assumptions. The [earlier donor-count review](002-feature-curve.md) explains why the fits across steps are dependent and why other molecular columns can change together.

## What evidence would distinguish these cases?

[Yukawa et al. (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025387/) report different associations between lipophilicity, polar surface area and toxicity findings for basic and neutral compounds in a collection of 284 preclinical compounds. Differences in association strength alone cannot demonstrate the specific preference reversal above. The [ChEMBL summaries](002-critical-synthesis.md) contain no matched table of these four profiles with independently valued outcomes. Their coverage cannot establish the frequency of reversals.

For A1/B1/C1, the key distinction is whether the same change reverses the order under the same objective or only changes the size of an advantage. For A2/B2/C2, the measurement or value scale matters even when the order is stable. For A3/B3/C3, a score ratio cannot substitute for event frequencies and calibration in the relevant settings.

**Open question.** When a raw descriptor also enters a composite, what independent evidence would justify a separate contribution for it? A second measured consequence could supply a reason. Repeating the same information could obscure the interpretation. No choice of feature, objective, curve, weight, architecture, experiment or stage transition follows. All thirteen areas and nine claims remain open in 002.5.
