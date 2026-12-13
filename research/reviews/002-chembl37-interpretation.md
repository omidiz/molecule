# 002.5 | What does the ChEMBL overlap let us compare?

**2026-12-13 · Interpretation for discussion · Stage 002 remains open**

[Stage 002](../stages/002-data-coverage.md) · [Verified return and original bounds](002-chembl37-results.md) · [Audit definitions](../CHEMBL-AUDIT.md) · [T-02](../DECISIONS.md#t-02) · [Eight reports](../../results/v2/002/chembl37-20261213T063753855770Z/)

**Finding.** The direct view has 46,845 form–target combinations with both assay classes. The median target among the 885 with overlap contributes four forms. Only 626 targets have even two such forms. Whether two measurements can support a particular comparison remains unknown. Binding alone or function alone can have a different and much larger evidence base.

**Scope.** This note interprets the existing ChEMBL 37 aggregates, including all 40,730 target rows and 16,252 endpoint combinations. The [manifest](../../results/v2/002/chembl37-20261213T063753855770Z/run.json) identifies [code 99ab52e](https://github.com/omidiz/molecule/commit/99ab52e0c4cfd89e0ad23678eecf30e46aa7053a) and the [result commit](https://github.com/omidiz/molecule/commit/7c1b9ee48aafe0b4f713dab7afc64a5380070f9a) contains the return. Calculations below are descriptive arithmetic and logical bounds on these files. The views are nested within a single release. Sampling intervals treating rows as independent trials would give misleading precision about new experiments. No raw-data access, new run, scoring or scientific selection occurred.

## Units and losses

In ChEMBL, B denotes a binding assay and F a functional assay. In MolCompat, A denotes binding and B the desired response. The [SQL](../../scripts/v2/chembl_sql.py) groups activity rows by registered form (`molregno`) and target (`tid`). A form can have several targets, each with several assays, endpoints and records. An experimental unit depends on how the observations arose. A database key cannot establish independent replication.

[Coverage](../../results/v2/002/chembl37-20261213T063753855770Z/coverage.csv) counts 2,921,148 forms, 2,828,129 mappings to 2,798,678 distinct parent IDs, 1,970,438 assay IDs and 101,020 assay document IDs across the release. A ChEMBL parent and a structure produced by a separate standardization pipeline may differ. The intersection after either kind of merging is unknown. A parent-only match could combine B on one salt with F on another form. Material, charge, stereochemistry and protocol still matter.

Of 24,527,044 activities, 6,991,509 are B and 14,548,869 are F. Their 21,540,378 linked rows cover 1,624,817 B forms and 1,702,663 F forms. The 538,316 forms in both make up 33.13% of B, 31.62% of F and 19.30% of their union.

| Nested conditions on forms | Forms left | Lost at this step | Retained from previous | Retained from both anywhere |
|---|---:|---:|---:|---:|
| B and F anywhere | 538,316 | — | — | 100% |
| At least one common target ID | 161,539 | 376,777 | 30.01% | 30.01% |
| Common ID survives numeric screen | 68,150 | 93,389 | 42.19% | 12.66% |
| Common ID survives direct assignment restriction | 39,300 | 28,850 | 57.67% | 7.30% |

The first loss means the B and F target sets were disjoint. The next two losses mean every formerly shared ID lost at least one required side. A form can still have both classes on different IDs. Direct retains 130,841 forms with both anywhere, including 91,541 with only different targets. No report maps each lost form to a unique row-level cause.

[Overlap](../../results/v2/002/chembl37-20261213T063753855770Z/overlap.csv) counts each form once per distinct target in the table below. B and F columns include shared pairs.

| View | B pairs | F pairs | Shared | Union | Shared / union |
|---|---:|---:|---:|---:|---:|
| Linked | 3,429,634 | 10,336,710 | 217,027 | 13,549,317 | 1.60% |
| Screened | 2,349,133 | 4,476,397 | 83,299 | 6,742,231 | 1.24% |
| Direct | 1,519,203 | 996,268 | 46,845 | 2,468,626 | 1.90% |

The direct restriction retains 64.67% of screened B pairs and 22.26% of screened F pairs. The shared percentage rises because the union contracts faster. Among direct B pairs, 3.08% also have F. Among direct F pairs, 4.70% also have B. These are conditional coverage fractions. The 7,545 excess shared pairs over 39,300 forms imply at most 7,545 forms with multiple shared targets. At least 31,755 forms (80.80%) therefore have only one shared target, even if they have other single-class targets.

## Target resolution and selection

[Target coverage](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv) has one row per represented target and view. Sum `both` by target type. Zero missing dictionary matches and zero null confidence fields leave biological ambiguity unresolved. The audit cannot identify all misassignments.

| Assignment | Linked shared pairs | Screened shared pairs | Direct shared pairs |
|---|---:|---:|---:|
| UNCHECKED, CHEMBL612545 | 84,183 | 6,976 | 0 |
| NO TARGET | 338 | 106 | 0 |
| UNKNOWN | 78 | 18 | 0 |
| SINGLE PROTEIN | 123,397 | 70,991 | 46,845 |
| Other types combined | 9,031 | 5,208 | 0 |

- The first three categories together account for 84,599 of 217,027 linked shared pairs (38.98%). Subtracting them leaves 132,428 pairs. The distinct forms left must number between 76,940 and 132,428. Each removed pair can eliminate at most one form, and each remaining form requires at least one remaining pair. Exact membership is unavailable. A cell line or complex can be relevant to function even when it cannot identify one protein.
- The one unchecked ID accounts for 77,207 of the 133,728 shared pairs lost to screening (57.73%). This locates losses by ID. It cannot identify which quality check removed a form.
- Of 36,454 shared pairs lost from screened to direct, 12,308 have other target types and 24,146 already have a single-protein type but lack a confidence-9 record on at least one side. Confidence 9 concerns assignment. It supplies no accuracy guarantee for a measurement or direction for a response.

### When does a comparison need overlap?

**002.5 discussion update · 2026-12-13.** Consider comparing two distinct registered forms at one target. The minimum number of forms follows from the question. It is not a sample-size recommendation. For each of the 7,961 direct rows in [target coverage](../../results/v2/002/chembl37-20261213T063753855770Z/target_coverage.csv), let B = `binding_only + both`, F = `functional_only + both` and I = `both`.

| Question about available records | Necessary count condition | Targets meeting it |
|---|---|---:|
| Could two forms be compared on binding alone? | B ≥ 2 | 6,115 |
| Could two forms be compared on function alone? | F ≥ 2 | 1,200 |
| Could both comparisons be considered separately, possibly on different forms? | B ≥ 2 and F ≥ 2 | 1,007 |
| Could both comparisons concern the same two forms? | I ≥ 2 | 626 |

These counts overlap. Among the 1,007 targets with at least two forms in each class, 250 have zero shared forms, 131 have one and 626 have two or more. For example, CHEMBL3797 has 625 binding forms and 3,098 functional forms with none in common in this view. Neither within-class order can be compared with the other on the same two forms there.

The count of 626 is an upper bound on targets that could support this particular matched comparison within the direct view. Applying it to binding-only or function-only questions would discard potential evidence. Conversely, counting 1,007 targets as supporting a comparison of both orders on the same forms would include 381 that lack even the required overlap. No count establishes comparability within an endpoint, independent evidence, a desired response, or a reference for C. No eligibility rule, study or priority has been adopted.

### Concentration depends on what gets counted

Among 7,961 direct targets, 7,737 have B, 1,472 have F and 1,248 have both classes somewhere. On 363 of the latter the sets of forms are disjoint. Of the 885 with a shared form, 259 have only one. Within these 885, the mean is 52.93 and the median is 4. The largest 10 account for 16,642 shared pairs (35.53%). The largest 23 cover 23,253 and the largest 24 cover 23,617 (50.42%).

**Arithmetic illustration.** For a target with k shared forms there are k(k−1)/2 unordered comparisons of distinct forms at that target before checking endpoints or conditions. Counting all such comparisons would amplify concentration.

| Counting unit | CHEMBL1293224 | Across direct targets with overlap | Share of this ID |
|---|---:|---:|---:|
| Target with overlap | 1 | 885 | 0.11% |
| Shared form–target pair | 8,744 | 46,845 | 18.67% |
| Possible within-target comparison of two shared forms | 38,224,396 | 45,222,087 | 84.53% |

These comparisons reuse forms and can span incompatible protocols. They are neither observed outcomes nor independent tests. Performance for a typical recorded pair, for a typical target and for a future target are different questions. Concentration creates a risk of selection bias relative to an intended use. The reports cannot measure the direction of that bias. No weighting rule follows from this example.

## Why a numeric record may still be hard to compare

The [exclusive first reasons](../../results/v2/002/chembl37-20261213T063753855770Z/exclusions.csv) and [overlapping flags](../../results/v2/002/chembl37-20261213T063753855770Z/quality.csv) answer different questions. The first reason depends on the order in the [code](../../scripts/v2/chembl_sql.py). The diagnostic screen requires known form, target and document, no positive potential-duplicate flag, no validity concern except manual validation, a named endpoint, numeric value, unit, explicit equality and no upper value.

| First reason or result | B rows | F rows |
|---|---:|---:|
| Potential duplicate | 342,868 | 9,811 |
| Validity | 105,508 | 200,705 |
| Absent or nonnumeric value | 2,247,269 | 704,188 |
| Missing unit | 297,034 | 428,954 |
| Relation other than explicit equality, including blank | 810,913 | 6,444,436 |
| Retained | 3,187,917 (45.60%) | 6,760,775 (46.47%) |

All other first reasons were zero. Similar retention rates conceal different losses. For example, 1,557,376 B rows have a missing-unit flag, but 297,034 reach that first reason. Missing pChEMBL affects 4,550,518 B and 12,128,268 F rows. It is not an exclusion by itself.

### What can be inferred about blanks?

Sum the [endpoint inventory](../../results/v2/002/chembl37-20261213T063753855770Z/endpoint_inventory.csv) before screening, preserving case and using the reported relation.

| Relation | B rows | F rows |
|---|---:|---:|
| Explicit equality | 5,433,820 | 7,313,259 |
| Blank | 736,495 | 6,266,525 |
| Ordinary inequalities (`<`, `>`, `<=`, `>=`) | 819,443 | 966,457 |
| Other symbols (`~`, `>>`, `<<`) | 1,751 | 2,628 |

Of all F rows, 43.07% lack a relation. Two combinations, Potency in nM (3,064,737) and GI50 in nM (2,431,821), account for 5,496,558 of the blanks (87.71%). Missingness is concentrated by endpoint. These aggregates cannot distinguish a reporting convention, a failed read or other causes.

**New bound.** The missing-unit check precedes the relation check. Of all F blanks, 613,750 have empty units, leaving 5,652,775 with units. Only 944,684 F rows have units and a nonblank relation other than equality. Consequently, between 6,444,436 − 944,684 = **5,499,752** and **5,652,775** of the F first exclusions for relation must have a blank (85.34% to 87.72%). Earlier exclusions can remove either type. Exact cross-tabulation and the consequences for shared forms remain unknown.

A blank leaves the relation unspecified. A bounded observation can retain information even when it fails the screen. For example, for comparable Kd measurements with negligible uncertainty, <10 nM versus >100 nM resolves the direction while leaving the exact gap unknown. Two values <10 nM alone leave the order open. A zero count of upper-value fields does not preclude inequalities. No threshold is proposed.

The inventory contains 2,197,277 B and 1,271,048 F rows named IC50. It also contains Ki, Kd, kinetic rates, response percentages and other endpoints. These totals precede screening. Equal names, units or logarithmic scales do not make protocols or quantities interchangeable. A functional criterion can depend on system, agonism versus antagonism, concentration, timing, controls, response ceiling and viability. Published [cross-assay work](https://pmc.ncbi.nlm.nih.gov/articles/PMC10934815/) found IC50 differences exceeding one log unit in 27% of comparisons with minimal curation and 13% with maximal curation, with less coverage. Those study-specific rates cannot be assigned to this audit. An [estrogen receptor study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7873171/) treated binding, agonism and antagonism separately.

### Repetition, documents and leakage

Screened groups share class, form, target, assay, endpoint and units. B has 58,973 repeat groups and 67,698 rows beyond the first. F has 92,087 groups and 114,321 additional rows. The minimum differs from the maximum in 49,803 B groups (84.45%) and 80,939 F groups (87.89%). No tolerance was applied. A small rounding discrepancy and a large disagreement both qualify. Neither exact equality nor inequality identifies the original experimental unit. See [Lazic et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/).

**A tighter bound on multiple documents.** The [first review](002-chembl37-results.md#what-the-aggregates-can-bound) used only pair margins and obtained 1 to 14,203. The same target table also includes activity counts. At each direct target define U as the sum of the three pair categories, I as shared pairs, M as pairs with multiple assay document IDs, and N as activities. Let X count pairs in both I and M.

- Every pair uses one row. Each pair in either I or M needs at least one extra row. A pair in both can use the same extra row for both conditions. Thus N ≥ U + I + M − X.
- Combining that inequality with the original margins gives **max(0, I + M − U, I + M + U − N) ≤ X ≤ min(I, M)**.
- At CHEMBL3637, U = 109, I = 14, M = 14 and N = 129. Only 20 extra rows are available, forcing at least 8 shared pairs to be multi-document.
- Sum the bounds separately over all 7,961 direct target rows. Twelve targets contribute a positive lower bound. **25 to 14,203** shared pairs can have multiple document IDs under these constraints. At least **32,642 of 46,845 (69.68%)** have only one. At CHEMBL1293224 only 13 of all 61,374 pairs have multiple documents, so at least 8,731 of 8,744 shared pairs have a single document ID. They need not all cite the same document.

These are necessary bounds, not estimates of experimental independence. Multiple documents can reuse a measurement. A single document can report several independent experiments. Even multiple documents per pair do not ensure separate sources for each endpoint.

[V1 step 5](001-ground-truth.md) used ChEMBL 37 and retained the largest ID-level median pChEMBL per standardized structure before classification. [Step 6](001-generalization.md) reused selected rows from those pools. The current report lacks per-record links to V1. Reuse is possible and its extent unknown. Input or tuning access to evaluation outcomes, parent aliases, source imports, common assay series, future observations and upstream model training can compromise an independence claim. Which overlaps matter depends on whether a new pair, scaffold, target, source or application is claimed. See [Pahikkala et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/).

## Implications for the nine claims

No B–F overlap is required merely to evaluate binding alone or a response alone. A comparison involving both needs a defensible link. These counts supply no binding–function correlation, validation of a score, calibration, causal effect or effective sample size.

| Claim | What the return contributes | What would support an assessment |
|---|---|---|
| A1 · Binding order | B inventory, restricted subset and repeat flags | Independent comparable measurements resolving an order, including within a binary class |
| A2 · Binding gap | Endpoint and unit frequencies | A common quantity, protocol, scale, uncertainty and treatment of bounds |
| A3 · Binding probability | Recorded rows only | Defined event, eligible attempts, measured negatives, unresolved cases and independent calibration population |
| B1 · Response order | F inventory and possible links | Intended direction and response in a matched system with comparable conditions |
| B2 · Response gap | Heterogeneous concentrations and response scales | Distance to a stated goal on a comparable scale with controls, timing and repeat uncertainty |
| B3 · Response probability | Blank relations and incomplete readout information | Defined response window, attempted cases, interpretable outcomes, failures and calibration |
| C1 · Choice | Joint suitability unassessed | Comparable effect, achievable exposure and harms for a particular use with justified priorities |
| C2 · Value gap | Value scale unassessed | Matched profiles and independent anchors for trade-offs and magnitudes |
| C3 · Joint probability | Co-occurrence unassessed | Same-case observations or explicit joint counts with common denominator, follow-up and calibration |

Separate marginal rates cannot determine C3. In the [ten-person example](001-data-feasibility.md#nine-claims), three criteria each met by eight people allow four to eight people to meet all three. No weighting scheme reconstructs membership from those margins.

The [thirteen areas](001-data-feasibility.md#thirteen-areas) remain open as possible sources of inputs, context, constraints or references. An explanation would need the exact calculation, available evidence and the reason a comparison changes. The [conditional equivalence of the two geometric proposals](001-synthesis.md#conditional-results-including-the-two-original-proposals) remains intact. Missingness makes redistribution assumptions consequential but selects no method.

## Discussion options without priority

| Question | Scientific value | Cost or limitation |
|---|---|---|
| What decision, comparison and time of prediction would make an outcome decisive? | Separates prediction, measurement and value judgments | Conceptual clarification alone cannot count available cases |
| Which ChEMBL measurements are comparable within an endpoint? | Distinguishes protocol compatibility from identifier overlap | Missing conditions and attrition can narrow the population |
| What is independent of V1 and of other source records? | Clarifies the scope of any transfer claim | Provenance, related compounds and upstream exposure may be untraceable |
| Which functional responses are interpretable in a specified system? | Clarifies direction, blank relations, controls and failed reads | Systems may differ across ChEMBL and sources such as ToxCast. Contributor rights and coverage require review |
| Can effect, exposure and harm be linked for the same use? | Distinguishes a joint observation from separate rates | Study summaries, product mismatches and access conditions can block linkage. Priorities remain separate |

See the [source alternatives](002-source-assessment.md) and [access review](001-data-feasibility.md#access-and-reuse). These questions leave all paths open. No experiment, source for further work, target, model, scoring choice or stage transition has been agreed.

**Attribution.** [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). This note groups existing aggregate counts and derives fractions, bounds and an illustrative count of possible comparisons. [Provider definitions and processing details](../CHEMBL-AUDIT.md#reading-the-eight-files).
