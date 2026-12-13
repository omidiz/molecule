# 002.5 | When can two measurements support a ranking?

**2026-12-13 · Interpretation of the [second return](002-context37-results.md) · [T-03](../DECISIONS.md#t-03) · [Stage 002](../stages/002-data-coverage.md) remains open**

Of 46,845 direct form–target combinations with both binding (B) and functional (F) evidence, **at least 28,555** have another form alongside them in a matching group in each class. At least **24,959** have this opportunity while all their B and F records at that target fall under one assay document. A local comparison can be available even when separate documentary support is absent.

These are mathematical bounds on the published counts. A group fixes the target, assay class, assay ID, standardized type and unit. The other form can differ between classes. An order still depends on what the numbers mean, the conditions and uncertainty.

## From targets to individual forms

The [earlier analysis](002-context37-results.md#candidate-comparisons) asked whether a target had *any* group containing at least two registered forms. Here the question is how many distinct registered forms on that target participate in *at least one* such group. Count a form once per target and class. A form registered on two targets contributes two combinations. No individual comparisons were enumerated.

| View and class | Distinct form–target combinations | Lower bound with a local comparison | Upper bound |
|---|---:|---:|---:|
| Screened B | 2,349,133 | 2,166,845 | 2,335,536 |
| Screened F | 4,476,397 | 4,203,042 | 4,471,572 |
| Direct B | 1,519,203 | 1,388,510 (91.40%) | 1,506,029 (99.13%) |
| Direct F | 996,268 | 989,431 (99.31%) | 995,172 (99.89%) |

The 99.31% floor for direct F is compatible with only 1,078 of 1,472 represented targets having a candidate comparison. The former counts forms within targets and gives large screens greater influence. The latter counts each represented target once.

| View | Shared combinations | With local comparisons in both classes | Of all shared combinations, at least this many have both local opportunities and one document |
|---|---:|---:|---:|
| Screened | 83,299 | 44,471–82,999 | 38,581 |
| Direct | 46,845 | 28,555–46,540 (60.96–99.35%) | 24,959 (53.28%) |

The views overlap. These are conservative logical limits, with no sampling model, confidence level or assertion that both endpoints are attainable. At least 305 shared direct combinations cannot have a local comparison in both classes under this grouping. The number of scientifically resolvable orders remains unknown.

### Derivation and checks

Use [assay_coverage.csv](../../results/v2/002/context37-20261213T172347132986Z/assay_coverage.csv) and [provenance.csv](../../results/v2/002/context37-20261213T172347132986Z/provenance.csv) under the [executed grouping rules](https://github.com/omidiz/molecule/blob/04e812ae635a241c0e7131e0279cebf7edd6fa54/scripts/v2/context_sql.py). Work separately in each view.

1. For one target and class, let N be forms, R be rows, M be multi_groups and S be groups minus M. Each of the S remaining groups contains one distinct form, possibly measured repeatedly.
2. With M = 0 both bounds are zero. Otherwise at most S forms can lack a local comparison, and at least two forms occur in a multi-form group. The lower bound L is max(2, N − S). At least S rows belong to single-form groups. Thus the upper bound U is min(N, R − S).
3. On each target with shared evidence let I be shared forms, J be single_doc forms and D be (N_B − L_B) + (N_F − L_F). At most D shared forms can lack a comparison in either class, by the union bound. The shared count with local comparisons in both classes lies between max(0, I − D) and min(I, U_B, U_F). Replacing I by J in the lower bound gives the single-document floor. Sum bounds **after** matching target IDs and computing each target separately.
4. The four compact CSVs used in this review matched their [manifest](../../results/v2/002/context37-20261213T172347132986Z/run.json) SHA-256 digests. Separate Python and SQLite summaries agreed. A small offline check also verified the inequalities on synthetic group memberships with up to four forms and three groups per class. No raw ChEMBL records were opened.

**Concentration matters.** For CHEMBL1293224 the direct B counts give 102 − 66 = 36 single-form groups. All three direct F groups contain multiple forms. Of 8,744 shared forms, at least 8,708 therefore have a local comparison in both classes. Of the 8,736 with one document, at least 8,700 do. This target alone contributes 30.50% of the total lower bound. The other 884 shared targets still contribute a floor of 19,847 out of 38,101 shared combinations.

**Why the comparator remains unknown.** Suppose X, Y and Z are all present in both classes on one target. B has one group containing X and Y, and one with Z alone. F could group X with Y and leave Z alone, or group X with Z and leave Y alone. The class totals and document counts can be identical. In the second layout X has a comparator in each class, but no pair of forms occurs together in both. The bounds cannot establish whether a binding order carries over to function.

## What is actually being compared?

The [context report](../../results/v2/002/context37-20261213T172347132986Z/context.csv) shows all six labels below in both direct classes. The table shows only rows whose reported standardized unit is exactly nM. This is a descriptive slice for comparing labels, with no unit conversion or endpoint priority. Other units remain in the reports.

| Standardized type | B rows | B multi-form groups | F rows | F multi-form groups | Interpretation to check |
|---|---:|---:|---:|---:|---|
| Kd | 46,589 | 5,431 | 3,515 | 387 | Equilibrium dissociation constant for the specified interaction and binding model. Check equilibrium, receptor state and free concentrations. |
| Ki | 297,625 | 20,731 | 6,667 | 495 | Inhibition constant under an identified mechanism or competition model. Check how it was inferred. |
| IC50 | 827,880 | 49,585 | 68,183 | 3,249 | Concentration producing half inhibition under the stated reference, assay conditions and time. A conversion to Ki requires model assumptions. |
| EC50 | 77,235 | 4,513 | 66,297 | 4,738 | Check what defines half response, the direction, the baseline and achievable maximum. |
| GI50 | 1,430 | 184 | 136 | 5 | In a growth-inhibition assay, check the growth definition, initial and control populations and exposure period. A growth reduction alone does not demonstrate cell death. |
| Potency | 104,579 | 9 | 800,554 | 213 | A broad label. Recover the actual readout, response direction and curve definition before interpreting it. |

**Two denominator checks.** Direct F Potency in nM contributes 67.93% of all 1,178,473 direct F rows and 1.42% of the 15,000 multi-form groups. EC50 in nM contributes 5.63% of rows and 31.59% of those groups. Row coverage and the number of distinct measurement settings can rank endpoint labels in opposite orders. Neither denominator measures independent evidence.

**Scope of the GI50 finding.** In [relations.csv](../../results/v2/002/context37-20261213T172347132986Z/relations.csv), all 2,431,521 source-7 F GI50 rows have blank relations and none are retained. Across other sources, 160,949 F GI50 rows survive screening across units. Only 136 direct F GI50 rows remain, all in nM. These observations coexist because source, screen and target assignment change the denominator. The [source review](002-pubchem-provenance.md) does not justify treating blanks as equality or inactivity.

**Unit labels need interpretation.** For example, the direct B IC50 inventory has 35 distinct unit strings, including 15 rows marked %. The screen checks for a populated unit. It cannot certify dimensional compatibility. Separate labels may describe convertible quantities, a relative readout, or a recording issue. No such row was relabeled here.

## Three numerical illustrations

The examples are fictional. They introduce no scoring rule, cutoff or fitted model.

**1. An inequality can settle an order without settling a gap.** Under compatible conditions suppose X has IC50 < 10 nM and Y has IC50 > 30 nM. For positive concentrations the reported constraints imply X is lower and Y/X exceeds 3. They do not give an exact ratio or account for experimental error. If Y instead has IC50 < 30 nM, either order is possible. A blank operator supplies no such inequality. Censored rows appear in the pre-screen inventory and are excluded by the current equality screen.

**2. A lower EC50 can coexist with a smaller response.** Consider two increasing responses on one common reference scale, with zero baseline, each EC50 defined relative to its own maximum and an illustrative unit Hill slope. For concentration c in nM let X respond as 40c/(10+c) and Y as 100c/(100+c), in percent of the common reference.

| Concentration | X response | Y response | Larger response |
|---|---:|---:|---|
| 10 nM | 20.00% | 9.09% | X |
| 50 nM | 33.33% | 33.33% | Equal |
| 100 nM | 36.36% | 50.00% | Y |

X has a tenfold lower relative EC50 but cannot reach 50% of the common reference. Even with perfect measurements, the order by effect at a specified exposure can reverse. Whether more effect is desirable depends on the application.

**3. Identical units cannot supply a missing mechanism.** In the simple reversible competitive enzyme model, IC50 = Ki × (1 + [S]/Km). At [S]/Km of 1 and 9, a fixed Ki of 10 nM corresponds to IC50 values of 20 and 100 nM. This fivefold difference is compatible with identical Ki. The relationship cannot be applied automatically to cell-based endpoints or to all competition assays. No ChEMBL value was converted.

## Implications for the nine open claims

| Claim | What the evidence can and cannot settle |
|---|---|
| A1 / B1 · Order | Local group membership identifies opportunities. Establish compatibility, direction, precision and the actual comparator before assigning an order. |
| A2 / B2 · Gap | A bound may constrain a ratio. Estimating a gap requires a common scale, a valid measurement model and uncertainty. |
| A3 / B3 · Event | An outcome definition, window, eligible attempts, reliable negative evidence and uncertain calls are still needed. |
| C1 / C2 / C3 · Choice, value gap, joint outcome | The examples show why intended response and exposure matter. No linked benefit, harm or preference evidence was added. |

A strictly monotone rescaling of EC50 alone preserves its order up to direction. It cannot recover an exposure-dependent reversal without more information. This limits what any aggregation can infer from that input alone, including a weighted geometric mean. The evidence leaves aggregation methods open.

**Discussion.** For a proposed application, would a lower half-response concentration, greater response at a specified exposure or a better balance of effects and harms constitute the relevant improvement? These questions need different evidence. No application, endpoint priority, threshold, model, experiment or stage transition has been selected.

## Sources and scope

- [Neubig et al., IUPHAR quantitative pharmacology terminology](https://doi.org/10.1124/pr.55.4.4) and [Hulme and Trevethick, equilibrium binding](https://pmc.ncbi.nlm.nih.gov/articles/PMC3000649/) for terms and binding assumptions.
- [Cheng and Prusoff](https://doi.org/10.1016/0006-2952%2873%2990196-2) for the conditional inhibition relationship. [Black and Leff](https://doi.org/10.1098/rspb.1983.0093) for the distinction between agonist properties and the response system. The curves above are illustrative.
- [Shoemaker, NCI60](https://doi.org/10.1038/nrc1951) and [Hafner et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4887336/) for growth-based responses and their dependence on timing and cell division.
- [NCBI PubChem BioAssay specification](https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/asn_spec/pcassay.asn.html) for the distinction between active-concentration annotations and outcome calls. [Landrum and Riniker](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) for observed cross-assay variability in a separate ChEMBL analysis. Its error rates are not estimates for this release.

Counts and mathematical bounds derive from the [ChEMBL 37](https://www.ebi.ac.uk/chembl/) compact reports, EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
