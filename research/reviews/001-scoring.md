# What does a molecular score measure?

**Stage 001 literature review** · 2026-12-12 · [Evidence and sources for 24 approaches](001-evidence.md) · [Three open definitions](../stages/001-desirability.md) · [Decision log](../DECISIONS.md)

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

**Interpretation.** Researchers have already used single numbers to summarize multiple properties. The open question for MolCompat is whether a ranking agrees with an independent outcome for a particular decision on new molecules, and whether we can explain changes in rank. We found insufficient evidence in the reviewed sources for one score with equal validity across all three definitions of success.

## When can we compare two scores?

Consider two hypothetical molecules for the same target. The first more closely resembles reference oral drugs and binds more strongly. The second produces a more desirable functional response. Tissue exposure for the second is unknown. Each claim needs evidence appropriate to its meaning.

| Meaning of a higher value | What can we infer in this example? | What remains open? |
|---|---|---|
| Drug-likeness, as in [QED](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22270643/) | The first molecule's properties better match the reference distribution. | Which compound produces the more desirable response? |
| A · Binding strength | With comparable assays, binding evidence favors the first. | Type of response and access to the site of action |
| B · Functional effect | Assuming the same context and timing, the functional result favors the second. | Exposure and safety require separate evaluation. |
| C · Effect with exposure and safety | The evidence is insufficient to rank these two options. | Whether the effect is achievable and what risks accompany it under the same conditions |

This is a thought experiment. Missing exposure information for the second molecule gives no evidence that exposure is low.

## Which parts of the idea have precedents?

| Aspect | Published observation | Implication for MolCompat |
|---|---|---|
| Summarizing several features in one number | [QED](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22270643/) takes a geometric mean of eight property desirabilities. [CNS MPO](https://pmc.ncbi.nlm.nih.gov/articles/PMC3368654/) sums six desirabilities. | Summation, weighting and geometric means alone do not establish novelty. The reference data and outcome shape what desirability means. |
| Balancing potency with conditions for achieving it | A [2008 study](https://pubmed.ncbi.nlm.nih.gov/18855460/) proposed combining potency, bioavailability and safety in a desirability framework. [CQS](https://pubmed.ncbi.nlm.nih.gov/37660984/) combines on-target potency with PK parameters. | Both are close to definition C. The first abstract describes activity and cellular toxicity in its example. The second develops proxies for exposure and dose. Joint assessment of effect and risk at the relevant site and time needs further evidence. |
| Separating binding and response | An [estrogen receptor study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7873171/) evaluated separate scores for binding, agonism and antagonism. | Assay type can change the meaning of rank. Two molecules that bind the same target may have different directions of response. |
| Reporting weak components and decision sensitivity | The [Human ADME Score](https://pubmed.ncbi.nlm.nih.gov/43095986/) examines five components alongside the aggregate. [Sensitivity analysis](https://pubmed.ncbi.nlm.nih.gov/26901568/) considers the influence of particular criteria on selection. | Displaying components, explaining rank changes and checking stability are separate tasks. |

## How do the two original proposals differ?

**Mathematical observation.** Suppose both stages use only weighted geometric means, all desirabilities are positive and present, and weights at each level are fixed and normalized. Multiplying each feature's within-group weight by its group's weight gives its effective weight. With these weights, direct aggregation yields exactly the same score and ranking. On the logarithmic scale, both stages become weighted arithmetic means.

Displaying three groups can still make contributions easier to read. A separate intermediate condition on a group or different ways of adjusting weights for missing data can break the equivalence. This reasoning addresses the two original proposals and leaves the V2 aggregation method open.

## Connections to V1

1. **Overlapping chemistry inputs.** [Feature extraction](https://github.com/omidiz/molecule/blob/ba3e6592972fcefe78fbf155bbca0cb21d9d31f6/src/molcompat/chem/descriptors.py) includes molecular weight, lipophilicity and hydrogen bond donor and acceptor counts, alongside summaries such as QED and Lipinski violations. More columns need not supply as many independent pieces of evidence. Effective duplication depends on how the model uses them.
2. **Exact comparator version.** The [V1 CNS code](https://github.com/omidiz/molecule/blob/ba3e6592972fcefe78fbf155bbca0cb21d9d31f6/src/molcompat/chem/cns.py) accepts two additional inputs. The earlier extraction path supplies only MW, ClogP, TPSA and HBD, producing `CNS-MPO4` on a zero-to-four scale. The [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3368654/) also includes ClogD and pKa, with a zero-to-six scale. Direct transfer of thresholds or performance between these versions is unjustified.
3. **Strain, binding and effect.** The [feature inventory](../V1-EVIDENCE.md) describes strain for conformations of the molecule itself. [Relative binding free energy calculations](https://pubmed.ncbi.nlm.nih.gov/25625324/) concern the molecule–target system. Of V1's six Boltz-2 outputs, two relate to binding and four to structural confidence. None measures the direction and magnitude of a functional response.
4. **Evaluation scope.** [V1 step 6](../stages/000-scope.md) selected the top 90 samples from an earlier ranking and 30 random controls per target. Performance on that subset cannot directly establish ranking quality for the full library. Across the [five previous tasks](../stages/001-desirability.md), approval, toxicity, withdrawal and exceeding a binding cutoff also have distinct labels. None alone provides a joint reference for effect, exposure and safety under matched conditions.

## How to read a claim against its evidence

This diagram helps interpret published work. The branches do not prescribe a project execution order.

```mermaid
flowchart TD
    A["Claim of a better ranking"] --> B{"Does the evaluation match the claimed endpoint?"}
    B -->|No| C["Conclusion limited to the proxy"]
    B -->|Yes| D{"Is the test outcome independent of inputs and training?"}
    D -->|Unknown| E["Possible leakage or data overlap"]
    D -->|No| E
    D -->|Yes| F{"New application or sample evaluated?"}
    F -->|No| G["Evidence within the tested domain"]
    F -->|Yes| H["Check errors and rank stability in the new setting"]
    C --> I["Document scope and uncertainty"]
    E --> I
    G --> I
    H --> I
```

For example, [CASF-2016](https://pubmed.ncbi.nlm.nih.gov/30481020/) separated numerical scoring, ranking, pose prediction and screening. In a [receptor function study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11241240/), 120 external complexes came from six ligands. When comparing numbers across studies, identify both the question and the independent unit of analysis.

## Gaps worth examining

A potential contribution is to demonstrate the value of application-specific information for an independently assessable decision. Each row proposes a falsifiable hypothesis. Topic, data and experiment selection await discussion.

| Open question | What would support it? | What would weaken the claim? |
|---|---|---|
| A · Does knowing the target improve binding rankings for new molecules? | On the same samples with comparable assays, using target information gives a more accurate order than a simple structure-only comparator. | The advantage disappears when related chemical families are separated, or shuffling target identities in multitarget data makes no difference. |
| B · Does functional information add value beyond binding? | Among molecules with similar binding, information available before the decision distinguishes the direction and magnitude of an independent response better than binding alone. | Improvement requires using the very assay outcome being predicted or fails to replicate in an independent source. |
| C · Does one score improve decisions? | Against a predefined independent criterion for the application, a single ranking leads to better choices than separate reporting of effect, exposure and safety. | Similar ranks conceal very different risks, or a small change in an uncertain assumption changes the winner. |

Restricting any comparison to molecules with complete data may overrepresent compounds previously selected for study. Without an independent criterion or adequate coverage, report the claim as unassessable. This differs from rejecting a hypothesis.

For **interpretability**, ask which evidence changed the order of two options and whether the explanation remains stable under plausible changes to uncertain inputs. For **generalization**, specify what is new. A new molecule for a known target, a new structural family and a new target are separate claims. A result may support only one.

## Review methods and limitations

- This targeted narrative review covers English-language sources available through December 12, 2026. Web searches located articles and records on PubMed, PubMed Central and publisher sites. The [evidence tables](001-evidence.md) connect claims to sources.
- Searches started with Lipinski, QED and CNS MPO and expanded to terms including `drug-likeness`, `ADMET score`, `binding affinity benchmark`, `agonism antagonism binding`, `compound quality scores`, `multiobjective desirability` and `benefit-risk multicriteria`.
- We selected methods with a describable score or rule and evidence of evaluation, scope of application or independent critique. Coverage emphasized methods relevant to the three definitions and those used in V1. Review entries are not statistically equivalent units.
- Where only an abstract was reviewed, conclusions are limited to that abstract. The Boltz-2 source cited here is a preprint. The review did not include a comprehensive patent search, systematic searches of all databases, formal risk-of-bias assessment or meta-analysis. Absence from this list cannot establish that a method does not exist.
- Study numbers come from authors' reports and V1 numbers from existing outputs. We ran no computations, downloaded no datasets and refitted no models for this review.

**Status after review.** All three definitions remain open. No application, feature set, function, weights, missing-data policy or acceptance criteria have been chosen. This document initiates no Kaggle run or new stage.

[Return to stage 001](../stages/001-desirability.md) · [Current research status](../README.md)
