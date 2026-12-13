# 002.5 | Can one evidence framework cover comparison, replication and transfer?

**2026-12-13 · Interpretation for discussion · Stage 002 remains open**

[Stage 002](../stages/002-data-coverage.md) · [Coverage](002-chembl37-interpretation.md) · [Comparability and independence](002-comparability-independence.md) · [Audit definitions](../CHEMBL-AUDIT.md)

**Yes, if the three questions keep separate answers.** Start with what is being compared, under which conditions, which outcome would settle the comparison, and which evidence was available when the decision was made. Then distinguish what stays fixed from what changes. These questions can share descriptions of evidence. They have different units, denominators and failure modes.

This note uses the existing ChEMBL 37 aggregate return and the sources reviewed in 002.5. The documentary examples illustrate what counts can establish. They introduce no eligibility rule, study, training set or requirement to have two publications.

## Three questions about the same claim

| Question | What stays fixed and what changes? | Relevant unit and denominator | What the return establishes |
|---|---|---|---|
| Within-source comparison | Compare X with Y under one relevant context and a compatible measurement definition. | Distinct candidate comparisons within the relevant protocol or study, including those whose order remains unresolved. | Counts of targets with two forms give ceilings. The table lacks form membership by protocol, observed values and uncertainty for the comparison. |
| Independent replication | Keep X, Y, outcome and relevant context fixed. Ask whether independent evidence supports the same conclusion. | Original comparisons with identifiable independent evidence, distinguishing absence of that evidence from conflicting results. | Document counts constrain certain patterns of reporting. The linkage, primary provenance and agreement remain unknown. |
| Transfer | Keep the meaning of the prediction fixed. Change a declared aspect such as chemical family, target, time or source. | Eligible new cases in the destination setting, with an explicit account of previous exposure and any adaptation. | The audit has no prediction history, training membership, independent outcomes linked to predictions or performance estimate. |

**These questions do not form a mandatory sequence.** The same two familiar forms could be measured independently in another laboratory without testing new chemistry. A new form could have a single well-characterized independent outcome useful for evaluating a prior prediction without any second publication. A new target can change the true order of the same two molecules. Correctly predicting that reversal could support transfer of a context-aware method. It would be inappropriate to count the reversal itself as failed replication of the old target.

The [V1 example](001-context.md) illustrates this distinction. Two DRD2-only positives and seven 5-HT2A-only positives yield 14 oppositely ordered comparisons under those binary labels. They involve nine structures. The labels neither establish a mechanism nor test transfer of a shared predictor.

## What the target totals can rule out

**Illustration with a narrow meaning.** For one target, could the same two registered forms each have records in the same two distinct assay document IDs for the class or classes in question? In the last row below, each document would contain B and F for each form. This concerns documentation alone. Several independent experiments can appear in one document, or one observation can appear in several documents.

The [target table](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv) has 7,961 direct targets. For each target write b for `binding_only`, f for `functional_only`, I for `both`, M for `pairs_multiple_docs` and N for `activities`. The [grouping logic](../../scripts/v2/chembl_sql.py) assigns each row one assay class and one assay document ID in this view. The minimum row count is b + f + 2I. Let R = N − b − f − 2I denote the remaining rows.

| Records asked about | Targets with at least two relevant forms | Also M ≥ 2 | Also enough extra rows, an upper bound on targets |
|---|---:|---:|---:|
| Binding on both forms | 6,115 | 1,777 | 1,774 |
| Functional on both forms | 1,200 | 704 | 701 |
| Both classes on both forms | 626 | 549 | 540 |

The first column checks b + I ≥ 2, f + I ≥ 2 or I ≥ 2, respectively. Both forms would have to occur under multiple document IDs, so M ≥ 2 is necessary. A repeat of one class on each of two forms requires R ≥ 2. A repeat of both classes on both forms requires R ≥ 4. Each column keeps the preceding conditions. Target sets across rows overlap. The margins do not show whether the multiple-document pairs are the relevant forms or whether the documents coincide. For the last row, 77 targets lack enough multi-document pairs and 9 more lack enough extra rows.

### Why the target count can hide a much larger loss of comparisons

Count each unordered pair of distinct forms once per target, regardless of how many documents might report it. In the both-class example a form needs at least four rows, two more than the minimum for a shared form. Hence at most

**K = min(I, M, floor(R / 2))**

forms per target can qualify. Even if every such form occurs in the same two documents, the count of distinct comparisons cannot exceed K(K − 1)/2 for that target. Summing this ceiling over targets gives **826,148**, at most **1.83%** of the [45,222,087 possible comparisons](002-chembl37-interpretation.md#concentration-depends-on-what-gets-counted) based on shared forms alone. This is a conservative upper bound for a particular reporting pattern. The actual count, agreement and independent sample size are unknown.

**Cross-check.** Starting with one candidate form and adding one at a time, the kth shared form could join this group only while k ≤ M and b + f + 2(I − k) + 4k ≤ N. Each such addition contributes k − 1 possible comparisons. Summing these increments separately by target reproduces 826,148. Exactly 540 targets have K ≥ 2.

For CHEMBL1293224, I = 8,744, M = 13 and R = 1,112. Thus K ≤ 13 and the ceiling falls from 38,224,396 to **78** comparisons for the two-document question. The earlier 84.53% share of potential comparisons has a different denominator. The target's share among actually repeated comparisons cannot be calculated from these ceilings.

### Same reported totals, different answers

Consider a fictional target with four forms. Each appearance in the table represents one binding row and one functional row for that form. Each column describes a different possible record layout.

| Document | Layout 1 | Layout 2 |
|---|---|---|
| D1 | X, Y | X, Y |
| D2 | X, Y | Y, Z |
| D3 | Z, W | Z, W |
| D4 | Z, W | W, X |

Both layouts have b = f = 0, I = 4, M = 4 and N = 16. Each form occurs in two documents. Each document covers two forms. Layout 1 has two distinct comparisons that recur across documents. Layout 2 has none. Even these extra marginal counts leave the answer unidentified. Neither layout establishes experimental independence.

## How the nine claims fit

The same questions about identity, provenance, time and novelty apply across the [thirteen scientific areas](001-data-feasibility.md#thirteen-areas). Neither the ChEMBL unit nor a two-document condition is required for every claim.

| Claim | What could be compared in context? | What would replication address? | What must remain meaningful in transfer? |
|---|---|---|---|
| A1 | Order for a specified binding quantity | Agreement on direction for the same forms and target | Correct order for new cases, allowing target-specific reversals |
| A2 | Gap on a common binding scale | Agreement on magnitude given uncertainty | Meaning and accuracy of gaps on that scale |
| A3 | Observed event frequencies among eligible attempts versus predictions | Calibration in an independent comparable population | Calibration for the same event in the destination population |
| B1 | Order by proximity to a desired response | Agreement under comparable systems and timing | The intended response and direction |
| B2 | Gap in distance to the response goal | Comparable controls, scale and uncertainty | Meaning of the gap in the new system |
| B3 | Response event within a stated window | Calibration with failures distinguished from negatives | Valid ascertainment and calibration in new cases |
| C1 | Preference given linked effect, exposure and harm | Independent support under the same priorities | Applicability of those priorities and outcomes |
| C2 | Value gap on an independently anchored scale | Evidence for the outcome gap and the anchors | Validity of the anchors in the destination setting |
| C3 | Joint event in a common population and horizon | Joint frequencies with compatible follow-up | Joint ascertainment and calibration for the new use |

For probabilities, repeating the outcome of one molecule twice cannot establish calibration. For C, the ChEMBL return does not assess joint suitability. For A or B alone the relevant comparisons may lie outside the shared intersection.

## Sources and limits

- [Papadatos et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/) describe repeated citations and incomplete assay metadata. [Landrum and Riniker](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) show why target matching alone cannot establish measurement agreement.
- [Lazic et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/) distinguish experimental and observational units. [Pahikkala et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/) distinguish unseen pairs, drugs, targets and both components unseen. These papers inform the interpretation. The ceilings above are derived here.
- The [verified Kaggle return](002-chembl37-results.md) and [prior row bounds](002-comparability-independence.md) remain unchanged. V1 reuse and upstream model exposure are unresolved. No results were inferred for unseen cases.

**Discussion.** For a provisional comparison supported by one well-described source, what should remain undecided until independent confirmation? A local order, a claim of reproducibility and a prediction about new cases can be reported separately. No approach has been adopted. Stage 002 remains active.

**Attribution.** [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The [existing return](../../results/v2/002/chembl37-20261213T063753855770Z/) was summarized by target to derive bounds. The two illustrative layouts are fictional.
