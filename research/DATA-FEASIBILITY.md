# Original review brief | Data feasibility

**2026-12-12 · Historical brief for stage 001.** See the [current coverage design](stages/002-data-coverage.md). The [completed documentation review](reviews/001-data-feasibility.md) addresses this [original proposal](https://github.com/omidiz/molecule/blob/373ed72df07d9a886ec8c7c8bf79f1c3b205d45f/research/DATA-FEASIBILITY.md). The questions and stopping point below are retained for context. No source or run has been selected.

[Session handoff](RESUME.md) · [Scientific synthesis](reviews/001-synthesis.md) · [Scope](reviews/001-scientific-scope.md) · [Decision log](DECISIONS.md)

## Question

Which parts of the nine possible claims could be assessed with independent, comparable and lawfully usable evidence, and which remain uncertain until a small audit on Kaggle?

The first pass uses source documentation, data dictionaries, release notes, license pages and published validation studies. Record the date checked, release or version and direct source URL. Avoid downloading data files or weights, querying records in bulk, running feature extraction or executing a notebook. Distinguish documented capabilities from verified coverage. A catalog size cannot establish a usable intersection.

## Questions carried over from the previous discussion

1. Which sources cover each of the thirteen scientific areas? What does each record represent?
2. Which properties can be computed from a specified molecular representation and under what assumptions?
3. Which properties require independent measurements, and in what experimental or use context?
4. Which quantities are predictions or proxies? What are their inputs, validation limits and dependencies on the outcome?
5. Which sources can be linked without losing distinctions among forms, targets, assays, systems, products or times?
6. Which evidence would support each of A1 through C3? What missing information prevents an assessment?
7. What limitations apply to quality, licensing, redistribution, access, computational cost and Kaggle resources?

## Coverage to investigate

Use the [thirteen-area comparison](reviews/001-scientific-scope.md) as a checklist. These headings describe potentially relevant evidence. They are neither required layers nor a target feature list.

| Area | Distinction to check in documentation |
|---|---|
| Chemistry | Parent structure versus the actual salt, charge state and stereochemistry reported |
| Physics | Computed conformer descriptors versus measurements under defined conditions |
| Biology | Target-specific observations versus predicted binding or structural confidence |
| Pharmacodynamics | Response direction, magnitude, system, conditions and observation time |
| Pharmacokinetics | Exposure at the relevant site and time, population, route and formulation |
| Toxicology | Defined adverse endpoint, exposure, duration and population versus a historical flag |
| Selectivity | Matched observations for intended and alternative targets versus absent records |
| Metabolism | Measured fate or clearance versus similarity to known metabolites |
| Drug–drug interactions | Identities of both agents, timing, conditions and measured consequence |
| Formulation | Release profile and product identity versus the shared active ingredient |
| Stability | Substance, product and storage conditions versus metabolic or conformational stability |
| Synthesizability | Route evidence and resource assumptions versus an accessibility estimate |
| Manufacturability | Process, scale, reproducibility and quality evidence versus small-sample feasibility |

## Nine questions for the evidence map

| Desirability | Ranking | Magnitude | Probability |
|---|---|---|---|
| A · Binding | **A1** Can matched measurements order two candidates, including within a binary class? | **A2** Are differences meaningful on the same measurement scale with known units and uncertainty? | **A3** Is a defined binding event observed in an appropriate population for calibration? |
| B · Functional response | **B1** Can a response closer to the desired effect be identified in a matched system? | **B2** Can the size of the response difference be assessed under comparable conditions? | **B3** Is a specified response event observed within a stated window? |
| C · Effect, exposure and safety | **C1** Are linked outcomes and justified priorities available to evaluate a choice? | **C2** Is a gap interpretable on an independently justified value scale? | **C3** Can the joint event be observed for the same use, population and time horizon? |

For each cell, describe the evidence needed, plausible sources, documented limitations and the smallest unanswered question. Separate a missing reference outcome from poor predictive performance. Leave unknowns explicit. No evidence ranking should be interpreted as a choice of scientific priority.

## Originally proposed deliverables

The [English review](reviews/001-data-feasibility.md) follows the scope below.

- **Source inventory.** Record the provider, release, URL, unit of observation, measured or computed fields, units, assay conditions, reported coverage and missingness. Distinguish observations, descriptors, predictions, context, evidence quality and constraints.
- **Access and cost.** Link the applicable terms for each source and version. Check access conditions, attribution, permitted uses and whether raw data or derived outputs may be shared on GitHub. Mark unresolved terms as unknown. Record published sizes and estimated storage, runtime and hardware needs with assumptions. Leave estimates open when the documentation is insufficient.
- **Linkage diagram.** Show candidate identifiers at the structure, target, assay, system, use and product levels. Identify one-to-many joins, lost context, repeated observations, potential selection bias and records that cannot safely be matched. Show which overlaps still need measurement.
- **Nine-cell assessment.** Use the table above. For each cell, identify what is available at prediction time, an independent reference, sources of leakage, a possible simple comparison and what could falsify the claim. Document what would count as a new molecule, scaffold, target or setting.
- **Interpretation.** State what documentation supports, what remains unverified, what would require Kaggle and what evidence would change the assessment. Update the [stage](stages/001-desirability.md), [index](README.md) and [review history](DECISIONS.md) without recording a final choice. Summarize findings in Persian for discussion.

## Boundary before computation

If documentation leaves a critical overlap unknown, describe a possible Kaggle check and the compact evidence it would return. Examples include counts of unique identifiers, exact and ambiguous matches, comparable endpoints, missing combinations and exclusions with reasons. Mention what result would change the interpretation. Do not infer intersections by multiplying unrelated coverage rates.

Stop after the documentation review. A later study, if chosen after discussion, can use the [stage template](stages/TEMPLATE.md) and [Kaggle workflow](KAGGLE.md). Only then would the project need a versioned script, command, input versions, resource estimate and return-file checks. No stage transition is implied.
