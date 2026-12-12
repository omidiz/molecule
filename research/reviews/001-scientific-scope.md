# Which properties belong in a molecular desirability assessment?

[Stage 001](../stages/001-desirability.md) · [Research architecture](../ARCHITECTURE.md) · [V1 inventory](../V1-EVIDENCE.md) · [Decision log](../DECISIONS.md)

**2026-12-12 · Scope review.** Chemistry, physics, biology and pharmacokinetics are useful headings for the research question. They leave three things unspecified. What are we comparing? Under which conditions? What observation would establish that one option is better? The thirteen areas below can help answer those questions. They overlap and do not prescribe thirteen layers.

## One active ingredient, two exposure profiles

**Published observation.** [Section 12.3 of a metformin hydrochloride extended-release label](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=de09f7a1-1e9f-60f4-e053-2a95a90a93d8) compares the extended-release product with immediate-release tablets at the same dose. Peak plasma levels were about 20% lower with extended release, while total exposure measured by the area under the concentration–time curve (AUC) was comparable.

**Inference.** A deterministic predictor given the same active structure and otherwise identical inputs must return the same value for both products. Even perfect structure descriptors cannot tell it which release profile applies. A question about peak exposure needs product information or a restriction to a specified formulation. A question about total exposure asks something different.

**Limit.** The comparison concerns this label and these endpoints. It establishes no general preference for a release profile, no difference in clinical benefit and no ranking of the two products. The example is independent of the V1 datasets.

## What exactly would receive the score?

| Possible comparison | Conditions that give the claim meaning | Independent evidence that could evaluate it |
|---|---|---|
| A · Binding | Specified target, molecular form, measurement type and comparable conditions | A held-out measurement of the same binding quantity |
| B · Functional response | Biological system, desired direction and magnitude, concentration and observation window | A matched response measurement. Exposure and safety remain separate questions. |
| C · Effect with exposure and safety | Intended use, population, route, formulation, relevant site, time and acceptable trade-offs | Linked evidence of response, achievable exposure and specified harms under compatible conditions |
| Feasibility of developing a product | Material, proposed process, scale, product specifications, storage and resources | Evidence of reproducible production and quality under those conditions |

The last row shows a possible additional decision that cuts across A, B and C. It could be a separate assessment, a constraint or a later question. It has no status as a fourth definition of biological desirability.

## Thirteen areas and the limits of V1

The table describes possible roles at a given decision time. The V1 column refers to the two step 6 input lists unless it explicitly names a separate task.

| Area | What could matter and what it depends on | Evidence in V1 and what remains unknown |
|---|---|---|
| 1 · Chemistry | Identity, stereochemistry, charge state and structural descriptors for a specified representation | [Descriptors](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/chem/descriptors.py#L13-L45) include mass, calculated lipophilicity and polar surface area. [Standardization](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/chem/standardize.py#L24-L32) can remove counterions. A standardized parent alone cannot identify the original product form. |
| 2 · Physics | Shape, conformational energy, solubility or solid-state properties under stated conditions | [RDKit](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/backends/physics/rdkit_strain.py#L44-L59) and [MACE](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/backends/physics/mace.py#L45-L52) report conformer properties. Relative strain provides no direct measurement of solubility, shelf life or receptor binding. |
| 3 · Biology | Target identity, binding and the system in which the target operates | [Boltz-2](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/backends/biology/boltz2.py#L317-L320) supplies two binding predictions and four structural confidence outputs. Separate receptor labels support a limited comparison of binding classes. |
| 4 · Pharmacodynamics (PD) | The direction, magnitude and timing of a response at a given exposure | No matched functional response in the [five benchmark tasks](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/results/paper/tasks.md#L3-L9). Binding alone leaves the response open. |
| 5 · Pharmacokinetics (PK) | How exposure changes with time and site after administration, including absorption, distribution, metabolism and excretion | No concentration–time profile or measured tissue exposure. The [four-term CNS index](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/chem/cns.py#L1-L11) summarizes descriptors. It cannot establish exposure in the brain. |
| 6 · Toxicology | Specific adverse outcomes, affected systems, exposure, duration and population | [Structural alerts](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/chem/alerts.py#L17-L46) flag patterns. A separate [ClinTox task](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/benchmark/tasks.py#L62-L80) records trial history. Neither supplies a complete safety assessment. |
| 7 · Selectivity | Relative activity at intended and other relevant targets under comparable conditions | The [two receptor pools](001-generalization.md) share 41 exact SMILES. Thresholded labels from separate tasks do not give a quantitative selectivity profile. |
| 8 · Metabolism | Biotransformation, clearance pathways and activity of metabolites, where relevant | [Two similarity columns](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/src/molcompat/chem/similarity.py#L64-L88) compare structure with reference metabolites. They cannot identify what this molecule becomes in the body or how fast. |
| 9 · Drug interactions | Co-administered agents and possible changes to exposure or response | No paired co-medication outcome. A structure-only descriptor cannot identify which other agent is present. |
| 10 · Formulation | Release profile, dosage form, excipients and delivery route | No product identifier or release profile in the 43 columns. The metformin example shows why this can matter. |
| 11 · Stability | Degradation of a specified substance or product under defined storage and packaging conditions | No shelf-life evidence. Metabolic stability, storage stability and conformer energies answer different questions. |
| 12 · Synthesizability | Feasibility given a route, available materials and resources | No route evidence. A structure-based accessibility estimate, if considered, would still need validation against the intended feasibility question. |
| 13 · Manufacturability | Ability to meet product specifications reproducibly at the intended scale | No process, batch variability or product quality records. Making a small sample does not establish production feasibility. |

**Scientific basis.** The [FDA discovery overview](https://www.fda.gov/patients/drug-development-process/step-1-discovery-and-development) covers disposition, administration, adverse effects and interactions. [Exposure–response guidance](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/exposure-response-relationships-study-design-data-analysis-and-regulatory-applications) and [preclinical safety considerations](https://www.fda.gov/patients/drug-development-process/step-2-preclinical-research) help distinguish exposure, response and harm. [Chemical probe guidance](https://pmc.ncbi.nlm.nih.gov/articles/PMC4706458/) discusses selectivity in context. [ICH M12](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/m12-drug-interaction-studies) addresses enzyme- and transporter-mediated PK interactions. [ICH Q8](https://www.ema.europa.eu/en/documents/scientific-guideline/international-conference-harmonisation-technical-requirements-registration-pharmaceuticals-human-use-considerations-ich-guideline-q8-r2-pharmaceutical-development-step-5_en.pdf#page=5) covers product and process development, while [ICH Q1A](https://www.ema.europa.eu/en/documents/scientific-guideline/ich-q-1-r2-stability-testing-new-drug-substances-and-products-step-5_en.pdf#page=20) covers stability. [Ertl and Schuffenhauer](https://pubmed.ncbi.nlm.nih.gov/20298526/) describe a structure-based estimate of synthetic accessibility.

## Recounting the 43 columns by what they report

**Observation.** We compared `options.columns` from [DRD2](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/results/step6_boltz2/neuro-drd2/run.json#L5-L49) and [5-HT2A](https://github.com/omidiz/molecule/blob/da843f8604761beeb1fc02fae93376faefde4504/results/step6_boltz2/neuro-5ht2a/run.json#L5-L49) with each saved formula's layer and feature names. The ordered lists agree between targets. The following grouping assigns each [inventory number](../V1-EVIDENCE.md) once to make the count reproducible. It describes the existing outputs. V2 feature selection remains open.

| Information reported | Column numbers | Recorded per run | In each final fit |
|---|---|---:|---:|
| Structure and physicochemical descriptors | 1–12 | 12 | 10 |
| Rules, composite scores and their components | 13–19 | 7 | 3 |
| Alert counts and similarity to reference metabolites | 20–24 | 5 | 4 |
| Conformer geometry and relative energies | 27–32, 35–37 | 9 | 9 |
| Conformer counts, convergence and unspecified stereochemistry | 25–26, 33–34 | 4 | 1 |
| Binding predictions | 38–39 | 2 | 2 |
| Structural confidence outputs | 40–43 | 4 | 4 |
| **Total** | **1–43** | **43** | **33** |

**Interpretation.** Some columns depend on the same information. For example, molecular weight appears directly, inside the Lipinski violation count and in CNS-MPO4. Metabolism contributes to PK and may also affect safety. Selectivity compares several biological responses. Counting each topic as an independent score could count the same evidence repeatedly.

**Limit.** Membership says nothing about accuracy, independence or completeness. [One DRD2 row](001-interpretability.md) had all six biological values missing. An unmeasured endpoint remains unknown even if related descriptors are present.

## The same measurement can change roles

A value can be an input, context, a reference outcome or a decision constraint depending on what is known when the comparison is made. Confidence in an upstream model can also describe evidence quality. These roles can be recorded without assigning weights.

```mermaid
flowchart TD
    Q["What is the decision?"] --> O{"Is this the outcome to predict?"}
    O -->|Yes| R["Reserve the test observation for evaluation"]
    O -->|No| T{"Known at decision time?"}
    T -->|No| U["Record the gap or revise the claim"]
    T -->|Yes| C{"What does it describe?"}
    C -->|Conditions| K["Define the context"]
    C -->|Evidence| I["Consider as an input with provenance"]
    C -->|Requirement| G["Assess feasibility or a constraint"]
    K --> V["Check relevance and overlap"]
    I --> V
    G --> V
    V --> D["Document the scope of the comparison"]
    U --> D
    R --> E["Evaluate against independent evidence"]
    D --> E
```

| Question about peak concentration | Possible role | What would go wrong? |
|---|---|---|
| Predict the peak for a new product | The observed peak is the reference outcome. | Supplying that observation to the predictor would reveal the answer. |
| Predict a later response with exposure already measured | The earlier peak may be an input if available at the time and relevant to that response. | A peak measured only later would leak future information. |
| Assess a previously justified exposure requirement | An independently defined limit may be a constraint. | Treating a lower peak as universally better would introduce an unagreed preference. |

The [FDA development sequence](https://www.fda.gov/patients/learn-about-drug-and-device-approvals/drug-development-process) spans discovery, preclinical research, clinical research, review and post-market monitoring. That sequence helps locate when evidence becomes available. A late outcome such as withdrawal may be studied retrospectively. It cannot serve as a known input to an earlier discovery decision about that same case.

## Implications for the open paths

A ranking needs comparable alternatives. A meaningful gap needs a defined scale. A probability needs a defined event and population. Each can be considered under A, B or C. The scientific domains alone determine none of these choices.

**Open question.** If the active molecule stays fixed and only the formulation changes, should the intended comparison stay the same, change with the product or produce two separate assessments? The answer depends on the decision. No feature, layer, weighting rule, endpoint or experiment was selected.
