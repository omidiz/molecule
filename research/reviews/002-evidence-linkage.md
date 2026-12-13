# Which links preserve the meaning of the evidence?

[Stage 002.5](../stages/002-data-coverage.md) · Joint interpretation · 2026-12-13

**Finding.** In the direct ChEMBL 37 view, 91.69% of shared form–target combinations have binding and functional evidence in at least one common assay document. Only 63.84% of the represented targets have even one such combination. A common document can help trace the evidence. It does not show that the same two forms were compared in both classes, or that exposure, benefit and harm were observed together.

## What changes when the unit changes?

**Existing evidence.** The [verified second return](002-context37-results.md#document-overlap) partitions 46,845 shared registered form–target combinations on 885 direct single-protein targets by assay document ID. B and F here mean the ChEMBL assay classes. The letter B in the nine research claims refers to functional response.

**New arithmetic on the compact reports.** For a given combination, call the document evidence shared if at least one assay document contains both classes for that form and target. The 40,634 single-document combinations qualify, as do 2,316 with multiple documents and at least one in common. The remaining 3,895 have disjoint class document sets.

| Question | Count | Denominator | Share |
|---|---:|---:|---:|
| Does this combination have a common document? | 42,950 | 46,845 combinations | 91.69% |
| Does this target have at least one such form? | 565 | 885 targets | 63.84% |
| Does this target have at least two such forms? | 458 | 885 targets | 51.75% |

For the last row the common document may differ between forms. For 218 targets every shared form has a common document, 347 have a mixture, and 320 have none. Those 320 targets account for just 1,057 of 46,845 combinations (2.26%). The apparent coverage depends strongly on whether each combination or each target receives equal weight. Neither percentage estimates transfer to an unseen target.

### Can we also compare the forms locally?

A local opportunity means that at least one other form occurs in the same class, target, assay, standardized type and unit. Consider forms that have both local opportunities **and** a common B/F document. The document need not contain the local comparisons.

- **26,671–42,864** of the 42,950 common-document combinations meet these three conditions.
- **205–452** of the 885 targets have at least two such forms. Six of the 458 targets with two or more common-document forms lack a multi-form group in at least one class.
- **At most 452 targets** could have the same two forms compared together in both classes with each form supported by a common B/F document. The lower bound of 205 concerns individual opportunities. It gives no positive lower bound on this stricter paired comparison. The [earlier ceiling of 575](002-context37-results.md#document-overlap) has no common-document condition. The 211 ceiling concerns a separate two-document recurrence question.

**Why this matters.** Imagine that X and Y each have binding and functional measurements in one document. Binding groups contain X with P and Y with Q. Functional groups contain X with R and Y with S. X and Y each have both local opportunities, yet they were never compared together. Even a confirmed X–Y comparison in both classes would still require interpretation of protocol, response direction and uncertainty.

**Reproducible calculation.** Use only the direct rows of [provenance.csv](../../results/v2/002/context37-20261213T172347132986Z/provenance.csv) and [assay_coverage.csv](../../results/v2/002/context37-20261213T172347132986Z/assay_coverage.csv), matching target IDs with a separate row for each class. For each target set J = single_doc + multiple_with_common = shared − disjoint_docs. Count targets with J above zero or at least two. Apply the [previously derived local bounds](002-measurement-meaning.md#derivation-and-checks) to this subset.

1. For each class let N be forms, R rows, M multi_groups and S groups minus M. If M is zero, all N forms lack a local comparison and the upper count with a comparison is zero. Otherwise at most D = min(S, N − 2) forms lack it and at most U = min(N, R − S) have it. Use D = N and U = 0 for M = 0.
2. At most D_B + D_F forms can miss either opportunity. The target's lower bound is max(0, J − D_B − D_F) and its upper bound is min(J, U_B, U_F). Sum by target for combination bounds. Count targets whose respective bounds reach two for target bounds.
3. Both expressions for J yielded the same totals. Substituting all shared forms recovered the earlier 28,555–46,540 bounds. These are conservative logical limits. No recurring pairs were enumerated. The document condition is an interpretation of existing evidence, not an adopted filter.

## Where a link can lose meaning

| Connection | Evidence that could support it | What a shared identifier leaves open |
|---|---|---|
| Structure to material tested | Original record, release, stereochemistry, components, form and any parent mapping | Distinct salts or formulations can map to one parent. Material actually tested may be unclear. |
| Material to binding and response | Same tested form, intended target and construct, compatible readouts, system, conditions and controls | A target ID alone cannot align protocols or establish mechanism. Some functional outcomes do not require a binding measurement. |
| Functional response to exposure | Relevant analyte, free or total concentration, site, matrix, time profile and relation to the response system | Total plasma exposure need not describe the active species at the site. |
| Exposure to product and use | Formulation, route, regimen, population, study, group and time origin | A shared active ingredient can span several products, populations and uses. |
| Use to benefit and harm | Matching analysis population and horizon, linked outcomes or a joint numerator and denominator with missingness accounted for | The same study ID or equal denominators can hide different participants and different follow-up. |

**Published examples.** [Bento et al. (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7458899/) describe separate structure standardization and parent generation, including removal of salts and solvents. [Mateus et al. (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5544291/) show why cellular access and localization can matter when relating biochemical and cellular potency. Neither paper measures the prevalence of valid links in these ChEMBL 37 reports.

[Grzegorzewski et al., PK-DB, Figure 3 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7779054/) provide a concrete warning about aggregation. In one subgroup the published mean peak concentration was 2.06 ng/mL and the peak calculated from the group mean profile was 1.64 ng/mL. The paper describes differences between reported and reconstructed quantities. The two operations can differ mathematically. For example, two people with profiles (2, 0) and (0, 2) have an average individual peak of 2 but a peak of 1 in the mean profile. A group curve cannot restore each person's exposure. The [study format](https://matthiaskoenig.github.io/pkdb/study-format/) distinguishes group and individual records.

The [clinical trial results provisions](https://www.ecfr.gov/current/title-42/chapter-I/subchapter-A/part-11/subpart-C/section-11.48) distinguish participants analyzed for outcomes from people assessed for adverse events. The [previous review](002-missing-harm-evidence.md) explains how incomplete follow-up changes joint bounds. A trial and its paper can describe the same participants. Links to the same experiment should preserve provenance and dependencies, including possible V1 reuse. A quantity learned after the intended decision time cannot be treated as an input already available then.

## Even every two-way table can leave the three-way event unknown

**Mathematical illustration for C3.** Imagine the same 100 fully followed people and a common time window. Let E denote benefit, P the stated exposure condition and S freedom from the specified harm. Each favorable event occurs in 60 people. Each pair of favorable events occurs in 40 people, including those meeting all three. No independence assumption is made.

| Information available about those same people | Possible count with E, P and S together |
|---|---:|
| Three separate totals only | 0–60 |
| Totals and the E/S overlap of 40 | 0–40 |
| Totals and all three pairwise overlaps of 40 | 20–40 |
| A complete three-way table or direct joint count of 30 with the same definition | 30 |

The first two rows follow from intersection bounds. For the third, write t for the triple count. Each pair alone has 40 − t people, each single event alone has t − 20, and 40 − t meet none. Nonnegative counts require 20 ≤ t ≤ 40. Both endpoints are attainable.

| Possible population | All three | Each of three pair-only cells | Each of three single-only cells | None | Total |
|---|---:|---:|---:|---:|---:|
| I | 20 | 20 | 0 | 20 | 100 |
| II | 40 | 0 | 20 | 0 | 100 |

Every two-way table is identical in the two populations. Against a fully observed comparator with 30 joint successes per 100, the order reverses. All 21 integer completions from 20 to 40 satisfy the totals. A fixed function of the two-way tables alone cannot recover the missing three-way count. These are bounds on a finite cohort. If the component tables come from different groups, even these bounds cannot be assumed. Directly reported aggregate joint counts can suffice for the observed frequency without identifying participants. They do not establish causal superiority or external calibration.

## What each claim would need

These are evidence requirements for discussion. Requiring every domain for every claim could discard usable evidence and favor extensively studied molecules.

| Claim | Minimum reference for the stated comparison | Open issue in the current evidence |
|---|---|---|
| A1 · Binding order | Same two forms under a comparable binding protocol with a resolvable order | Group membership alone gives no direction |
| A2 · Binding gap | Matched binding quantity and scale with bounds and repeat uncertainty | An order alone gives no magnitude |
| A3 · Binding event | Defined binding event and eligible tested denominator with negatives and unknowns distinguished | Selected records do not establish event probability in a new population |
| B1 · Functional order | Matched system, exposure conditions, controls, timing and intended response direction | A shared target cannot determine the desired response |
| B2 · Functional gap | Comparable response scale, baseline, reference and uncertainty | Relative potency can conceal different maxima |
| B3 · Functional event | Defined response window, eligible attempts, failures and interpretable outcomes | Missing or invalid reads can distort the denominator |
| C1 · Choice | Comparable uses, relevant outcomes and independently justified priorities | A frequency can leave a trade-off unresolved |
| C2 · Value gap | Linked outcome profiles and independent anchors for value differences | Neither assay units nor counts supply preference units |
| C3 · Joint event | Same-case benefit, exposure and harm or an equivalent joint reference with denominator and follow-up | Even complete two-way information can leave the order unresolved |

**Next discussion.** Which uncertainty matters most to resolve first? The possibilities include interpretability of local orders, availability of eligible event denominators and evidence for a joint outcome in the same use. Each question has a different information requirement. No source, minimum sample size, algorithm, application or new experiment has been selected. All thirteen areas and nine claims remain open.
