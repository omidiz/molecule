# What can the two ChEMBL 37 audits support?

[Stage 002.5](../stages/002-data-coverage.md) · Critical synthesis for discussion · 2026-12-13

**Current answer.** There is substantial opportunity to compare registered forms within assays. The number of independent comparisons that resolve an order, a gap or an event for an intended use is still unknown. No application-level desirability reference was established. Neither the feasibility nor the impossibility of a generalizable score follows. This is an interim assessment within 002.5.

## What the two returns settle

| Question | Observed in the fixed release | Remaining uncertainty |
|---|---|---|
| Do binding and functional data coexist? | [First return](002-chembl37-results.md). Of 538,316 forms in both classes anywhere, 161,539 share a target ID, 68,150 retain one after the numeric screen, and 39,300 retain one under direct single-protein assignment. | These are registered forms. A parent structure, an as-tested material and an independent experimental unit can differ. The broad overlap includes 84,183 **form–target combinations** at one UNCHECKED ID. |
| Is the direct overlap large? | The 39,300 forms yield 46,845 shared form–target combinations across 885 targets. These are 1.90% of the 2,468,626 direct combinations in either class. The ten largest targets supply 35.53% of the shared combinations. | A method for one endpoint may need only one class. Restricting every question to the intersection would change the population. |
| Is local comparison possible? | [Second return](002-context37-results.md). Among targets with at least two forms in that class, 5,798/6,115 binding targets and 1,078/1,200 functional targets have a multi-form group. | Group membership leaves direction, controls, comparability and uncertainty open. The comparator can differ across classes. |
| What does the numeric screen remove? | [Source review](002-pubchem-provenance.md). Of 5,558,202 functional rows excluded first for a blank relation under the equality check, 5,553,474 came from assay source 7. | The missing operator has no universal interpretation. Retained values also need endpoint-specific checks. A row-level exclusion cannot be assigned directly to a lost form. |
| What does document overlap mean? | [Linkage review](002-evidence-linkage.md). A common B/F document exists for 42,950/46,845 shared direct combinations and for at least one form on 565/885 targets. | One document may contain many experiments. Several documents can cite the same experiment. Shared provenance and independent replication are different questions. |

Both audits describe the same release. The second refines the first. They cannot serve as two independent validations. In the source files B denotes binding and F denotes functional assays. In the claim families below A concerns binding and B concerns a desired functional response.

## New bound on documentary support among local comparisons

**Question.** Among direct form–target combinations that have another form alongside them in a matching group in *each* class, what fraction have all their direct B and F records at that target in just one assay document?

**Answer.** The fraction is at least **80.6%**. The previously reported 53.28% uses all 46,845 shared combinations as its denominator. Here the denominator is the unknown subset with both local opportunities. These results concern the focal form's records. They impose no condition on how many documents mention its comparators.

| Direct targets retained | Shared combinations | Minimum qualifying with one document, L | Maximum qualifying with multiple documents, U | Lower bound L / (L + U), rounded |
|---|---:|---:|---:|---:|
| All 885 | 46,845 | 24,959 | 5,977 | 80.68% |
| Other 884 after setting aside the largest | 38,101 | 16,259 | 5,969 | 73.15% |
| Other 875 after setting aside the ten largest | 30,203 | 11,547 | 5,284 | 68.61% |

**Derivation from the existing reports.** A group fixes target, class, assay ID, standardized type and unit. One local opportunity means membership in at least one group with two or more distinct forms. Use direct rows of [assay_coverage.csv](../../results/v2/002/context37-20261213T172347132986Z/assay_coverage.csv) and [provenance.csv](../../results/v2/002/context37-20261213T172347132986Z/provenance.csv). Match by target and keep the classes separate.

1. For each class let N be forms, R rows, M multi_groups and S groups minus M. When M is positive, at most D = min(S, N − 2) forms can lack a local opportunity and at most V = min(N, R − S) can have one. For M = 0 use D = N and V = 0. See the [earlier derivation](002-measurement-meaning.md#derivation-and-checks).
2. On each target let J = single_doc and K = multiple_with_common + disjoint_docs. At least max(0, J − D_B − D_F) one-document combinations have both local opportunities. At most min(K, V_B, V_F) multiple-document combinations can have both. Sum the first quantity to obtain L and the second to obtain U.
3. If the true counts are x ≥ L and y ≤ U, the fraction x/(x + y) increases with x and decreases with y. Its lower bound is L/(L + U). For all targets this gives 24,959 / (24,959 + 5,977). The denominator 30,936 is a calculation with bounds, **not an observed subset size**. Even using all 6,211 multiple-document combinations as a loose ceiling gives 80.07%.
4. Two arithmetic passes agreed, using both expressions for K and checking one B and one F summary per shared target. Sorting by shared combinations reproduces the [earlier concentration totals](002-chembl37-results.md#target-identity-and-concentration) of 8,744 and 16,642 for the largest one and ten targets. The sensitivity rows recompute the bounds on the remaining targets. These are descriptive checks on concentration. No target was chosen for study.

The majority conclusion survives both exclusions. Neither the fraction of independent observations nor the number of repeated two-form comparisons can be inferred. The bounds are conservative and need not be sharp. No raw ChEMBL records were opened and no recurring pairs were enumerated.

### Three ceilings answer different questions

| Ceiling on direct targets | Necessary condition under discussion |
|---:|---|
| 575 | The same two forms could occur together in a matched group in each class. |
| 452 | The preceding condition plus a common B/F document for each form. The document may differ between forms. |
| 211 | Two forms could each have both classes in each of the same two documents. This recurrence question does not require the two forms to be in the same assay. |

The [first and third ceilings](002-context37-results.md#document-overlap) and [second ceiling](002-evidence-linkage.md) are upper limits on distinct propositions. Reading 575 → 452 → 211 as a sequence of measured losses would be incorrect.

## Which conclusions would be premature?

**Measurement.** In [Landrum and Riniker (2024), Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/), changing the level of curation altered both the population and agreement, with different patterns for IC50 and Ki. Their results concern ChEMBL 32. They supply no error tolerance for release 37. [Papadatos et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/) describe the curation issues behind repeated citations and incomplete assay information. Distinct documents, distinct values and independent experimental outcomes remain separate units. V1 overlap, parent aliases, reimports and availability at the decision date matter for any claim of transfer.

**Interpretation.** The [exposure example](002-exposure-benefit-harm.md) shows that the same total exposure can yield opposite response orders. The [harm example](002-harm-over-time.md) separates the frequency of benefit without harm from the burden of harm. [Missing follow-up](002-missing-harm-evidence.md) and [two-way tables](002-evidence-linkage.md) can leave a joint order unresolved. These are mathematical counterexamples to specific inferences from incomplete inputs. They give no estimate of how often the reversals occur in practice.

**Original aggregation hypotheses.** The [stage 001 equivalence](001-synthesis.md#conditional-results-including-the-two-original-proposals) still holds for positive, complete, identically transformed inputs in disjoint groups with fixed normalized geometric weights at both levels. The direct effective weight is the product of the group and within-group weights. Under those conditions, a performance comparison using those same effective weights has no power to distinguish the two expressions. Different handling of missing inputs, transformations or interactions can change that conclusion. No aggregation can recover a unique outcome from inputs that are identical across cases requiring opposite answers. These limits leave alternative mathematical methods open.

## Decision for discussion

The value of further information depends on the claim it could change. There is no evidence-based global ranking of these options. They are questions for the owner, with no experiment or data source selected.

| Question for discussion | Potential scientific gain | What could change our view | What would remain unresolved |
|---|---|---|---|
| **1. What decision would a higher score change?** | Clarify when A1, B1 or C1 ordering, A2, B2 or C2 differences, or A3, B3 or C3 probabilities would matter. | If the same candidate can be preferred for one legitimate use and disfavored for another, a fixed context-free order cannot represent both. | Conceptual agreement cannot supply measurements or establish available sample size. |
| **2. When is a local comparison scientifically resolvable?** | Distinguish evidence for A1/B1 order from A2/B2 magnitude. | Compatible conditions and uncertainty small relative to differences could support local order. Unresolved directions or overlapping bounds may leave neither claim testable. | Independent transfer, representative event rates and application value. |
| **3. What evidence is independent of prior records and V1?** | Clarify the credibility of transfer for all nine claims. | Tracing reports to distinct original experiments could support a narrower transfer claim. Reuse across sources could undermine it. | Provenance can be incomplete. Independent observations can still measure incompatible outcomes. |
| **4. Which event denominators are defensible?** | Clarify feasibility for A3/B3 and the component events of C3. | Known eligible attempts, failures, negatives and uncertain classifications could support frequency estimation in a defined population. | Selection and missingness can limit generalization. Separate event rates leave dependence open. |
| **5. Can evidence describe the same application and outcome?** | Distinguish C1 priorities, C2 independent value anchors and C3 joint observations. | Linked exposure, benefit and harm with a common denominator could support C3. Independent preferences could support C1 or C2. | Group summaries, incomplete follow-up and incompatible uses can defeat linkage. Joint frequency alone cannot select priorities. |

**Status.** The [nine reference requirements](002-evidence-linkage.md#what-each-claim-would-need) remain open. No count of eligible independent references has been established for any of the nine claims. Unknown counts must not be recorded as zero. All thirteen areas remain available. No further experiment, score, threshold, model, target, training dataset or stage transition has been agreed.

**Attribution.** [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). This note derives bounds and fractions from the two existing aggregate returns under [T-02](../DECISIONS.md#t-02) and [T-03](../DECISIONS.md#t-03).
