# Stage 002 | Empirical data feasibility and coverage analysis

**Opened 2026-12-12 · Active · 002.1 source assessment and audit design**

[Research home](../README.md) · [Transition decision](../DECISIONS.md#t-01) · [Stage 001](001-desirability.md) · [Source assessment](../reviews/002-source-assessment.md) · [Kaggle workflow](../KAGGLE.md)

## Question

How many independent observations could support each proposed claim after checking identity, context, measurement quality, timing and permitted use? Where does apparent coverage disappear, and why?

[Stage 001](../reviews/001-synthesis.md) distinguished nine claims. The [documentation review](../reviews/001-data-feasibility.md) found potential references across thirteen scientific areas. A large catalog can still yield few comparable cases. We will distinguish the availability of a field, the presence of a value and its suitability for an independent comparison.

**Scope.** The owner approved the stage transition and design work. All nine paths remain open. No source, target, application, feature, score, threshold or model has been chosen. This stage concerns evidence coverage. It excludes training, scoring, model weights and expensive feature extraction. No Kaggle run has been defined or requested.

## Work within this stage

| Part | Question | Deliverable and status |
|---|---|---|
| 002.1 · Sources | Which bounded input could answer a meaningful question under its access terms? | [Initial comparison and proposed input checks](../reviews/002-source-assessment.md). Exact input and scope await discussion. |
| 002.2 · Inventory | What is one record, and how many distinct entities and observations are present? | Planned counts by release, form, parent, target, system, assay, study and product where applicable. |
| 002.3 · Overlap | Which observations can actually be linked? | Planned match counts with explicit denominators, ambiguity and exclusions. |
| 002.4 · Quality | How many matches retain comparable conditions and independent provenance? | Planned attrition by reason, replicate disagreement, missingness and selection checks. |
| 002.5 · Interpretation | Which claims have potentially usable references and which remain uncertain? | Planned evidence table for A1–C3, limitations, costs and questions for discussion. |

These are questions within 002. A returned report does not advance the stage.

## How to measure coverage

```mermaid
flowchart TD
    A["Define an eligible population and unit"] --> B["Count records and distinct entities"]
    B --> C["Resolve form, target, system or product"]
    C --> D["Match endpoint, conditions and time"]
    D --> E["Trace original evidence and repeated records"]
    E --> F["Report usable and unresolved cases by claim"]
    C --> G["Track ambiguous and missing links"]
    D --> H["Track incompatible or unspecified conditions"]
    E --> I["Track duplicates and unknown provenance"]
    G --> F
    H --> F
    I --> F
    F --> J["Interpret together before deciding"]
```

1. **Declare the denominator first.** For each question state the source release, sampling rule, unit, intended comparison and information cutoff. For a directional join count eligible left-side units, including those with no right-side record. Report the reverse direction separately. Use the union only for an explicitly symmetric question. Report counts alongside percentages. An empty denominator has an undefined rate.
2. **Preserve identity.** Keep submitted form and standardized parent distinct. Count exact, parent-only, ambiguous and unmatched identities separately. A verified identity can have several assay records. Count those records and the matched entity separately. Record join multiplicity before aggregation.
3. **Check comparability.** Retain endpoint type, unit, relation, protocol, system, conditions and window. Distinguish exact values, bounds, failed reads, measured negatives and absent records. Record missing metadata separately from known conflicts. Do not mix a calculated descriptor, a model prediction and an experimental reference.
4. **Check independence.** Trace source documents, original experiments, replicated measurements, imported records and reuse of V1 observations. Separate test outcomes from information available at the proposed decision time. Count distinct source groups alongside pairs. Report untraceable overlap as unknown.
5. **Account for losses.** Within each fixed unit, reconcile the starting count with retained cases and mutually exclusive first reasons for exclusion or deferral. Preserve additional overlapping flags separately. Compare the retained and original populations by source, time and chemical family where available. Document every change of unit.

### What would the audit need to return?

| Claim | Evidence to count after matching | What counts alone cannot settle |
|---|---|---|
| **A1** · Binding order | Independent same-protocol pairs with resolvable orders, including pairs sharing a binary label | Generalization to another target |
| **A2** · Binding gap | Same-quantity measurements with compatible units, bounds and repeat uncertainty | Biological meaning of a proposed score interval |
| **A3** · Binding event | Eligible tested cases with ascertainable events, negatives and uncertain classifications | Calibration in a future population |
| **B1** · Functional order | Matched systems with known response direction, concentration, controls and time | Which response the application values |
| **B2** · Functional gap | Comparable response scales with control and repeat information | Justification of the desired response level |
| **B3** · Functional event | All eligible attempts with known windows, valid outcomes and failed reads separated | Event frequencies outside the sampled setting |
| **C1** · Choice | Comparable uses with linked effect, exposure and harm evidence | Priorities when outcomes conflict |
| **C2** · Value gap | Linked profiles with independent value anchors documented | Whether the anchors apply to another population |
| **C3** · Joint event | Same-case observations or directly reported joint counts with common denominator and follow-up | Joint occurrence from separate marginal rates |

Report an unexamined claim as **not assessed**. A measured zero requires a defined eligible population and a completed check. If a necessary field is unavailable, state which inference remains blocked. Never require complete data in all thirteen areas for a claim that needs only a subset.

## Future Kaggle work

Before a run, record the agreed question, release, rights for notebook processing and compact reporting, input scope, expected cost, script revision, command and resource limits here. Use the [Kaggle guide](../KAGGLE.md). No V1 command runs this audit.

Proposed compact returns under `results/v2/002/<run-id>/` are a run manifest, an aggregate coverage table, an exclusions table and a short interpretation note. Exact files depend on the input agreement. Include code revision, options, source versions, processed and failed counts, elapsed time, memory, storage and completion status. Keep raw records, sensitive identifiers and secrets off GitHub.

Check that all expected inputs and tables are present, counts reconcile, joins preserve the declared unit and every reported rate has a denominator. Identify both the executed code commit and the separate result commit. Preserve partial attempts and causes. An interrupted scan cannot establish that an endpoint is absent.

## Evidence and interpretation

**Prior observation.** The [two V1 exports](../reviews/001-unit-of-analysis.md) illustrate how coverage changes with the question. The [source assessment](../reviews/002-source-assessment.md) uses their published counts to check the proposed reporting logic. No new empirical coverage has been measured.

**What could change our view?** If many identity matches vanish after protocol matching, the next discussion should focus on what makes measurements comparable. If evidence concentrates in one source, discuss whether it can support the intended transfer claim. If a directly observed joint outcome exists, reconsider C3 for that setting. An unavailable reference leaves a claim untested.

**Pending discussion.** Which limited question and input should the first audit address? No stage after 002 has been chosen.
