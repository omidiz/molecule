# 002.5 | When do two records support a comparison?

**2026-12-13 · Scientific and statistical review for discussion · Stage 002 remains open**

[Research index](../README.md) · [Stage 002](../stages/002-data-coverage.md) · [Coverage interpretation](002-chembl37-interpretation.md) · [Verified return](002-chembl37-results.md) · [T-02](../DECISIONS.md#t-02)

**Conclusion.** The current reports count candidate links. They cannot establish how many independent, comparable measurements support a ranking. In the direct view, **at least 9,473 of 46,845 shared form–target pairs have exactly one binding row and one functional row**. Those two rows describe different assay classes. The underlying experiments may have included replicates that the database summarizes in one value.

This review uses the existing aggregate reports, the grouping code and six primary papers. It introduces no study design, eligibility rule, method choice, new data collection or run. All thirteen areas and nine claims remain open.

## Separate three questions

| Question | What would support an answer? | What a shared identifier leaves open |
|---|---|---|
| Do two measurements address the same quantity under comparable conditions? | Compatible material, endpoint definition, target construct and conditions relevant to that endpoint | Same target, units and equality sign can coexist with different assay systems or variants. |
| How many independent experimental units generated the results? | Original study provenance, allocation, samples, runs, controls and relationships between summaries and measurements | A curve can summarize many observations. Multiple rows can come from the same material or run. |
| Is the evaluation independent of information used to build the prediction? | Time of availability and separation from selection, fitting, tuning and upstream training appropriate to the transfer claim | A new document can repeat an old result. A new combination can reuse a known compound and a known target. |

These distinctions allow a useful paired comparison inside one study even if it supplies no independent replication across laboratories. Conversely, two laboratories may independently measure different quantities. Missing protocol information leaves compatibility unresolved. A documented difference matters when it changes the scientific question.

## What the row totals force

**Observed inputs.** The [target table](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv) reports 7,961 direct targets. Of these, 885 have at least one shared form and [626 have at least two](002-chembl37-interpretation.md#when-does-a-comparison-need-overlap). The [SQL](../../scripts/v2/chembl_sql.py) assigns each retained activity row to one class and one form–target pair. Direct is the screened single-protein view with target assignment confidence 9. These counts apply only inside this view.

For each target let U = `binding_only + functional_only + both`, I = `both`, N = `activities` and M = `pairs_multiple_docs`. One row per pair and a second row for every shared pair consume U + I rows. The number of rows left is R = N − U − I. It is nonnegative for every direct target.

| Property of shared pairs | Necessary lower bound per target | Sum of lower bounds | Share of 46,845 |
|---|---|---:|---:|
| Exactly one B and one F row | max(0, I − R) | 9,473 | 20.22% |
| Exactly one B and one F row, both citing the same assay document ID | max(0, I − R − M) | 9,120 | 19.47% |
| Fewer than two rows on at least one side | max(0, I − floor(R / 2)) | 13,150 | 28.07% |

**Derivation.** A third row on any shared pair consumes at least one spare row. At most M pairs can cite multiple documents, and all direct rows have a document. Achieving at least two B and two F rows on one pair consumes at least two spare rows. Some spare rows may belong to single-class pairs or accumulate on one pair. This can only reduce the number of shared pairs with extra rows. Apply each bound separately to each target before summing. The categories overlap and must never be added. Rounded percentages display the fractions of the lower bounds.

**Arithmetic cross-check.** At most S = N − `binding_only` − `functional_only` rows can belong to shared pairs. If x shared pairs have only two rows, they require at least 2x + 3(I − x) rows in total. Hence x ≥ 3I − S. Likewise if y pairs lack a second row on at least one side, S ≥ 2y + 4(I − y). Summing the nonnegative integer bounds by target reproduces 9,473 and 13,150.

### One target drives much of the bound

For CHEMBL1293224, U = 61,374, I = 8,744, N = 71,230 and M = 13. Only 1,112 rows remain after allocating the minimum. At least 7,632 shared pairs have exactly two rows and at least 7,619 have exactly two rows with one document ID per pair. They need not all cite the same document. **At most 556 of 8,744 pairs (6.36%) could even have two rows in each class.** Repeated rows could describe different endpoints.

This target contributes 7,632 of the 9,473 guaranteed two-row pairs. Across the other 884 targets with overlap the corresponding lower bound is 1,841 of 38,101 (4.83%). The bounds alone do not measure the actual difference in repeat prevalence between groups. The [concentration of possible comparisons](002-chembl37-interpretation.md#concentration-depends-on-what-gets-counted) makes the distinction important.

**Limits.** Exactly two rows cannot show within-class variation from separate rows for that pair in this view. A single value could nevertheless summarize multiple independent units, and a single observation may still inform an order. Even four rows cannot establish replication. The [screened repeat groups](002-chembl37-interpretation.md#repetition-documents-and-leakage) have a different scope and require matching class, form, target, assay, endpoint and unit. Their percentages cannot be applied to this direct intersection. No confidence interval or effective sample size follows from these deterministic bounds.

## What the original studies establish

This is a targeted review of source papers. Different releases, filters and populations limit numerical transfer.

| Primary source | Finding or methodological point | Implication for MolCompat |
|---|---|---|
| [Papadatos et al. (2015), ChEMBL activity, assay and target curation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/) | The authors describe repeated citations, apparently repeated measurements of different materials and incomplete assay descriptions. Metadata can rule out obvious mismatches. | A valid dictionary match or absence of a duplicate warning cannot certify material equivalence, compatible conditions or independent provenance. |
| [Kalliokoski et al. (2013), ChEMBL 14](https://pmc.ncbi.nlm.nih.gov/articles/PMC3628986/) | After extensive filtering, including author-overlap and duplicate checks, the fitted spread of paired pIC50 differences was about 25% larger than that for pKi. The authors described a moderate relative increase in noise for broad analyses. | This compares two heterogeneous sources of variation. It does not show that absolute disagreement is small enough to rank two close candidates. Different authors are an imperfect proxy for independent experiments. |
| [Landrum and Riniker (2024), ChEMBL 32, Table 1 and Figures 2–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) | With activity-only versus maximal curation, the standard IC50 rows in Table 1 report 38,022 versus 340 compounds, Kendall τ of 0.51 versus 0.71 and 27% versus 13% of differences above one log unit. For Ki, τ changed from 0.43 to 0.27 before further source-specific exclusions. | The trade-off depends on the endpoint and retained sources. Neither a fixed tolerance nor a universal improvement from stricter filtering follows. Their same-endpoint comparisons differ from B–F overlap. |
| [Ciallella et al. (2021 issue), estrogen receptor assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC7873171/) | The study distinguished binding, agonism and antagonism. Several of the 18 assays contributed to multiple scores. | Separate outputs can share evidence. Matching a target does not specify the desired response or create independent confirmation. |
| [Lazic, Clarke-Williams and Munafò (2018), experimental units](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/) | The experimental unit depends on independent assignment and application of the intervention. Multiple readouts can belong to one unit. | Neither activity count nor assay count recovers the experimental design. |
| [Pahikkala et al. (2015 issue), drug–target prediction](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/) | The authors distinguish unseen pairs, drugs, targets and both components unseen. Measured performance depends on this distinction. | A claim of generalization has to specify what is new and what data were available before the prediction. |

The two ChEMBL variability studies answer different questions. A moderate increase relative to an already noisy reference can coexist with large absolute differences. Changing the retained population can also change the apparent agreement. No published percentage above estimates the error rate of this ChEMBL 37 audit.

## Why an order and a gap can have different evidential support

**Illustration only.** Suppose a higher value is preferred on a common scale. One source reports X = 8 and Y = 7. A second reports X = 6 and Y = 5. Both favor X by one unit. Comparing X from the second source with Y from the first would reverse the order. The illustration shows a possible source effect. It does not diagnose one in these data.

For paired values X and Y, Var(X − Y) = Var(X) + Var(Y) − 2 Cov(X,Y). A common additive offset cancels within a pair. A compound-specific response to the protocol need not cancel. A strictly increasing transformation preserves order but can change the gap. A shared source can therefore help estimate a contrast while limiting claims about independent replication. This identity selects no model or scoring formula.

- **A1–A3.** A binding order may be resolvable even with bounds. A gap requires an interpretable common scale and measurement uncertainty. An event probability also needs eligible attempts, outcomes and calibration. Ki, Kd and IC50 remain distinct.
- **B1–B3.** A functional order requires a desired direction, system and window. A gap additionally needs compatible controls and response scale. An event probability requires a denominator with failed reads distinguished from negatives.
- **Combined A and B questions.** Comparing two rankings first requires a defensible comparison within each class for the same forms. Binding and function can use different quantities. Cross-class agreement cannot be read from shared IDs.
- **C1–C3.** The return still lacks a joint reference for effect, achievable exposure and harms. Preferences, meaningful value differences and joint event frequencies remain distinct.
- **V1 reuse.** [Step 5](001-ground-truth.md) used the same release and [step 6](001-generalization.md) reused selected structures. The current aggregates cannot show which source observations, parent aliases, chemical families or pretrained inputs overlap. External independence remains unresolved.

## Discussion point

A reliable comparison within one source, replication across sources and transfer to a new molecule or target answer different questions. Which would most change the interpretation for the intended use? A comparison can be informative for one and inconclusive for another. These alternatives remain open for discussion. No new experiment or stage transition has been agreed.

**Attribution.** Counts derive from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The existing [Kaggle return](../../results/v2/002/chembl37-20261213T063753855770Z/) was grouped by target to derive lower and upper bounds. See [source and changes](../CHEMBL-AUDIT.md).
