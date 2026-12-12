# What receives a score?

[Stage 001](../stages/001-desirability.md) · [Scientific scope](001-scientific-scope.md) · [Architecture](../ARCHITECTURE.md) · [Decisions](../DECISIONS.md)

**2026-12-12 · Review only.** A molecule can be the item being ranked even when every prediction depends on a target. If every candidate is assessed against the same target, the target can be fixed for that comparison. If the target changes, the same molecule can receive two defensible answers. The difference matters when combining results.

## Four questions behind the word “unit”

Consider a choice between two molecules for one receptor. The **decision** compares molecules. The **prediction** concerns each molecule paired with that receptor under the stated conditions. The **observations** supporting each prediction may include several records. The **independent evidence** available for a generalization claim depends on which structures, sources or targets those records share.

Repeated observations can help quantify variation without adding a new chemical entity. [Lazic and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/) explain the distinction between observations and independent replication in experiments. In a retrospective benchmark, [Pahikkala and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4364066/) show how the intended use changes which members of a pair need to be held out.

## Six options, with no priority order

| What is assessed | What varies and what stays fixed | What would test the claim? | What could defeat it? |
|---|---|---|---|
| 1 · Molecular structure | Compare representations under one identity convention. Any application conditions are fixed or irrelevant to this property. | An independent determination of a defined property for the specified form. | A score based solely on structure cannot distinguish two uses with identical inputs. |
| 2 · Molecule and target | Change the structure or the target. Specify the target form, binding endpoint and comparable conditions. | Independent measurements of the same quantity for the relevant pairs. | Two observations from incompatible assays may disagree for reasons unrelated to the target. |
| 3 · Molecule, target and biological system | State the system, response, concentration and observation window. Compare like conditions or explicitly study a change. | Functional observations matching the desired response and system. | The same binding label can coexist with different cellular responses. |
| 4 · Molecule in a proposed use | Identify the intended use, population, route, exposure conditions, comparator and time horizon. | Matched evidence of effect, exposure and specific harms. A clinical comparison would also need a defined outcome and population summary. | Changing the population or endpoint can change what counts as success. |
| 5 · Drug product | Distinguish active form, formulation and release profile. Hold the use conditions fixed for a product comparison. | Independent product-level evidence for the claim, such as a concentration profile or stability observation. | A parent structure alone loses product distinctions. |
| 6 · Several linked assessments | Keep, for example, a binding assessment per pair and a separate exposure assessment per product and use. | Check each against its own reference. If a combined recommendation is made, evaluate that decision as well. | Accurate components can still support a poor recommendation if their contexts or trade-offs conflict. |

**Interpretation.** The first five options describe objects that may receive an assessment. Option 6 describes how several assessments might be presented and related. The options can therefore coexist. A product can have multiple uses, and one use can involve different products. No single sequence from option 1 to 5 is implied.

### Three checks with the molecule held fixed

- **Change the target.** The [V1 example](001-context.md) has two structures whose order reverses between DRD2 and 5-HT2A if a positive label outranks a negative one. A target fixed for one comparison must remain identifiable when the results are combined.
- **Change the biological system.** [Shang and Brown](https://pubmed.ncbi.nlm.nih.gov/11923541/) reported tissue-dependent responses to tamoxifen in the systems they studied. A target name alone may leave the functional question underspecified.
- **Change the formulation.** In the [metformin comparison](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=de09f7a1-1e9f-60f4-e053-2a95a90a93d8) discussed in the [scope review](001-scientific-scope.md), peak plasma concentration differed while overall exposure was comparable. Holding the binding question fixed need not change its answer. A prediction of peak exposure needs to distinguish the products.

The last two examples come from published sources. Neither is a V1 model result. For clinical treatment comparisons, [ICH E9(R1), section A.3](https://www.ema.europa.eu/en/documents/scientific-guideline/ich-e9-r1-addendum-estimands-and-sensitivity-analysis-clinical-trials-guideline-statistical-principles-clinical-trials-step-5_en.pdf#page=10) discusses how to specify the treatment conditions, population, endpoint, intercurrent events and population summary. This is relevant to a clinical claim under option 4 and does not impose a clinical trial design on a molecular benchmark.

## What one row means in V1

**Code observation.** [Molecule](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/src/molcompat/molecule.py#L7-L11) carries a SMILES string and an optional name. [Target](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/src/molcompat/target.py#L21-L43) has a separate identity. [TaskData](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/src/molcompat/benchmark/tasks.py#L107-L117) associates the target with the task. The [prediction CSV writer](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/src/molcompat/benchmark/report.py#L244-L256) records the structure, scaffold, label and model outputs. The receptor identity comes from the surrounding task.

The V1 label is already a summary. The loader [takes the median per ChEMBL molecule ID](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/src/molcompat/data/neuro.py#L317-L341) and [keeps the largest median when identifiers merge](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/src/molcompat/data/neuro.py#L390-L403) before classification. See the [worked example](001-ground-truth.md). One row can represent several observations. Whether related forms should share an identity depends on the claim, as illustrated by [ChEMBL structure curation](https://pmc.ncbi.nlm.nih.gov/articles/PMC7458899/).

**Consequence for interpretation.** Merging the two exports and dropping duplicates by SMILES would discard 41 target-specific rows, including nine cases with discordant labels. The target plus SMILES distinguishes rows in this particular two-file review. A broader study might also need the assay, product, endpoint or time to distinguish observations.

## A coverage check using two existing exports

**Method.** Read only `smiles` and `label` for the calculation from the step 5 [DRD2](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/results/step5_planner/neuro-drd2/oof_predictions.csv) and [5-HT2A](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/results/step5_planner/neuro-5ht2a/oof_predictions.csv) prediction exports. Verify unique SMILES within each file, retain both task names, then match the union of strings exactly with no further normalization. Keep an absent label unknown. The [recorded run](https://github.com/omidiz/molecule/blob/b614a888dedf3c9518ad777585f97cd77924e77b/results/step5_planner/environment.json#L31-L47) used a limit of 1,000 per task. The [script](https://github.com/omidiz/molecule/blob/f358ec4023a1efabd5a1b04354d1174f0876d9d2/scripts/run_step5_kaggle.py#L317-L328) passes that limit to a [seeded sampler](https://github.com/omidiz/molecule/blob/f358ec4023a1efabd5a1b04354d1174f0876d9d2/src/molcompat/benchmark/pipeline.py#L94-L107). Absence from a file does not establish that the combination was never measured.

**Observation.** The two files contain 2,000 structure–target rows, 1,959 distinct SMILES and two targets. Only 41 structures (2.09%) have both labels here. Of the 3,918 possible pairings within this union, 1,918 are absent from these exports.

| DRD2 label | 5-HT2A positive | 5-HT2A negative | 5-HT2A absent | Total |
|---|---:|---:|---:|---:|
| Positive | 32 | 2 | 748 | 782 |
| Negative | 7 | 0 | 211 | 218 |
| Absent | 794 | 165 | — | 959 |
| **Total** | **833** | **167** | **959** | **1,959** |

The dash is outside the union by construction. Zero means no matching rows in that cell. Positive and negative refer only to the earlier V1 activity cutoff. Neither term describes a clinical result.

### How changing the question changes the answer

Use two illustrative questions about the recorded binary labels. Neither question defines desirability or selectivity for V2.

| Question about a structure | Yes | No | Unresolved | Unresolved share |
|---|---:|---:|---:|---:|
| Positive for both targets? | 32 | 385 | 1,542 | 78.7% |
| Positive for at least one target? | 1,583 | 0 | 376 | 19.2% |

![With the same 1,959 structures, 78.7% remain unresolved for both targets versus 19.2% for at least one.](001-unit-coverage.svg)

- For **both**, one observed negative settles the question. A positive with the other label missing leaves 748 + 794 = 1,542 cases open.
- For **at least one**, one observed positive is enough. A negative with the other label missing leaves 211 + 165 = 376 cases open. No structure in this union has two recorded negatives.

**Limit.** The 32 double positives are 32 of 41 complete cases. They are also the 32 confirmed double positives among 1,959 structures. Treating the remaining 1,927 as negative would silently assign answers to 1,542 unresolved cases. The counts measure logical coverage in selected files. They cannot establish population prevalence, activity on an unobserved pair, biological selectivity or predictive accuracy. [Schrynemackers and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC3848415/) discuss problems with treating unknown interactions as negatives.

## Implications for all nine open paths

| Meaning | A · Binding | B · Functional response | C · Effect, exposure and safety |
|---|---|---|---|
| Rank | Order within a defined target comparison | Order by proximity to the desired response in a system | Preference among specified uses under agreed priorities |
| Magnitude | Gap on a common binding scale | Difference in a defined response over a stated window | Difference on an interpretable value scale for that use |
| Probability | Event for a molecule–target pair under defined conditions | Response event for a system and observation window | Joint event for a defined population, use and time horizon |

A shared mathematical method remains possible across units. If changing one condition changes the correct answer, a method needs access to that distinction or a stated restriction to a fixed context. Supplying the distinction alone cannot demonstrate generalization.

**Open question.** In a first comparison, what should remain fixed, what may change and what observation could reverse the ranking? The review selects no unit, formula, feature, split, threshold or experiment.
