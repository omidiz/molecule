# Resume MolCompat V2 in Codex

**Handoff dated 2026-12-13 · [omidiz/molecule](https://github.com/omidiz/molecule) · branch `main`**

[Copy the start prompt](#prompt-for-a-new-codex-session) · [Current status](README.md) · [Data feasibility findings](reviews/001-data-feasibility.md)

## Resume point

The owner wants to continue this research across sessions. Speak Persian (Farsi) in the conversation. Write all repository content in English, including diagrams, code comments, generated reports and commit messages.

The owner approved [T-01](DECISIONS.md#t-01) after discussing the [synthesis](reviews/001-synthesis.md) and [data feasibility review](reviews/001-data-feasibility.md). **Stage 001 closed with a provisional conclusion. Stage 002 is active.** The [previous handoff](https://github.com/omidiz/molecule/blob/4903d09040f6467b89827885c953460fe363d941/research/RESUME.md) records the position before that decision.

After the [source assessment](reviews/002-source-assessment.md), the owner approved [T-02](DECISIONS.md#t-02). The [first ChEMBL 37 audit](CHEMBL-AUDIT.md) is prepared for four CPU workers on Kaggle. The [pre-selection handoff](https://github.com/omidiz/molecule/blob/194fc1105f9c8d62dd0c7971fd3f32e73f48c973/research/RESUME.md) preserves the prior question. No real results had returned at this checkpoint. Check `results/v2/002/` and the latest commits before suggesting any execution. The choice of ChEMBL for coverage leaves the training dataset, target, application, scoring method and all nine claims open.

The owner's screenshot subsequently showed a download in progress at `b9a3bc5`. A later [live progress](CHEMBL-AUDIT.md#live-progress) log showed an attempt stopping at release validation after extraction. See [version check recovery](CHEMBL-AUDIT.md#version-check-recovery) before suggesting a retry. Preserve the Kaggle session and verified archive if available. The [parallel transfer assessment](CHEMBL-AUDIT.md#parallel-download-assessment) used metadata only. Download concurrency remains one.

On a later visit, check the latest `main` head and [research status](README.md) for changes since this snapshot. Read [AGENTS.md](../AGENTS.md), the [active stage](stages/002-data-coverage.md) and [decision log](DECISIONS.md). Follow later recorded decisions and the owner's current instructions if they supersede this snapshot. The [V1 archive](../HANDOFF.md) contains historical manuscript tasks. Preserve its code, results and history.

## Research question and original motivation

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

The owner initially considered one weighted geometric mean per scientific layer followed by another across layers, or one direct weighted geometric mean over individual features. Both remain hypotheses. With complete positive inputs, identical transformations and matching effective weights, they agree. [Changing how missing weights are reassigned](reviews/001-weight-example.svg) can change the order without new evidence. A meaningful comparison would isolate which assumption changes. The owner wants reversible choices, one question at a time, with interpretation before moving on.

## Evidence and decisions to carry forward

| Record | What it preserves |
|---|---|
| [000 · Scope and prior evidence](stages/000-scope.md) and [V1 inventory](V1-EVIDENCE.md) | Each step 6 run recorded 43 columns and each final fit used 33. Two biological outputs predict binding, four describe structural confidence. The earlier features do not directly measure the joint outcome in C. |
| [001 · What does a higher score mean?](stages/001-desirability.md) and [synthesis](reviews/001-synthesis.md) | The synthesis of twelve reviews, worked examples, conditional arguments, limitations, untested hypotheses and what evidence could change the interpretation. The [research index](README.md#where-to-continue) links every review. |
| [Context](reviews/001-context.md), [unit of analysis](reviews/001-unit-of-analysis.md) and [ground truth](reviews/001-ground-truth.md) | Step 5 contains 2,000 structure–target rows for 1,959 distinct SMILES. Only 41 structures occur in both exports. Nine have different labels. Missing rows remain unknown. A shared binary label cannot determine the order of binding strengths. |
| [Transfer](reviews/001-generalization.md), [uncertainty](reviews/001-uncertainty.md) and [interpretability](reviews/001-interpretability.md) | V1 fitted tasks separately. Step 6 selected from step 5 pools. Performance intervals do not give uncertainty for a molecule pair. A reconstructed score near 0.983 omitted the entire biology layer. Distinguish the final fit from held-out predictions. |
| [Scientific scope](reviews/001-scientific-scope.md) and [architecture](ARCHITECTURE.md) | Structure, target, biological system, use and product can define different assessments. Several may be linked. The scientific areas overlap. They do not dictate software layers. |
| [Decisions](DECISIONS.md) and [Kaggle workflow](KAGGLE.md) | Working agreements, open options, run provenance, failure handling and the distinction between code and result commits. No final scientific decision was recorded at handoff. |

All three meanings of desirability have equal standing. A is binding, B is the desired functional response, and C is effect under achievable exposure and acceptable risk. Each can be considered as a rank, a meaningful difference or a probability of a defined event. More available binding data gives A no priority. A fixed global ordering, a shared context-aware function, adaptation with local labels and separate fits remain distinct possibilities.

## Practical workflow

- Use Codex for documentation review, script changes, small offline checks and interpretation of compact reports. Use GitHub to record evidence, assumptions, diagrams, decisions and their revisions.
- Use the owner's GitHub-connected Kaggle notebook for dataset and model downloads, preparation, feature extraction, fitting, benchmarks and expensive work. The notebook reads versioned scripts and sends compact results back to GitHub. Verify both the executed code revision and the result commit before interpreting a run.
- Keep the [two Kaggle cells](MolCompat-V2.ipynb) fixed under [W-06](DECISIONS.md#notebook-agreement--2026-12-13). Update [scripts/kaggle_v2.py](../scripts/kaggle_v2.py) and its called scripts for agreed work. See the [retry procedure](KAGGLE.md#fixed-v2-notebook) before repeating a computation. Existing `kaggle_run.py` commands belong to V1. Keep credentials, raw datasets and model weights out of commits.
- After each review, separate observations, implications, limitations and unresolved choices. Update the [research index](README.md), stage record and [decision log](DECISIONS.md) where applicable. Keep this snapshot dated and link a replacement if the resume point changes.

## Prompt for a new Codex session

The [previous prompt](https://github.com/omidiz/molecule/blob/4903d09040f6467b89827885c953460fe363d941/research/RESUME.md#prompt-for-a-new-codex-session) covered discussion of the completed documentation review.

```text
Continue MolCompat V2 in omidiz/molecule on the latest main branch. Speak Persian with me and use English for everything on GitHub. Check for newer decisions first. Read AGENTS.md, research/README.md, research/RESUME.md, research/DECISIONS.md, research/stages/002-data-coverage.md, research/reviews/002-source-assessment.md and research/KAGGLE.md. Review the stage 001 conclusion, synthesis and data feasibility findings.

If T-02 remains current, read research/CHEMBL-AUDIT.md and check for returned stage 002 results. Verify the input, executed revision, result commit, completion status, all eight files and count reconciliation. Interpret overlap and losses in Persian before deciding anything further. If no results have returned, check for a pending or failed push before repeating an audit. Keep A1 through C3 open and preserve V1. Keep all data downloads and real runs on Kaggle.
```
