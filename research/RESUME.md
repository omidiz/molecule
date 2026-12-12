# Resume MolCompat V2 in Codex

**Handoff dated 2026-12-12 · [omidiz/molecule](https://github.com/omidiz/molecule) · branch `main`**

[Copy the start prompt](#prompt-for-a-new-codex-session) · [Current status](README.md) · [Proposed data feasibility review](DATA-FEASIBILITY.md)

## Resume point

The owner wants to continue this research across sessions. Speak Persian (Farsi) in the conversation. Write all repository content in English, including diagrams, code comments, generated reports and commit messages.

The [stage 001 synthesis](https://github.com/omidiz/molecule/blob/ee8e4995f9abcc9e4bdcb273f48526fc656f26e3/research/reviews/001-synthesis.md) was completed at [ee8e499](https://github.com/omidiz/molecule/commit/ee8e4995f9abcc9e4bdcb273f48526fc656f26e3). **Stage 001 is still open.** No V2 dataset, biological target, application, scoring architecture, final feature set, weights, threshold, metric, split or experiment was selected. Stage 002 has not started. No V2 Kaggle run was requested or is pending.

The most recent proposal is a **documentation-only data feasibility review**. It would map evidence sources for the thirteen scientific areas to the nine possible claims, before choosing a first study. The [review brief](DATA-FEASIBILITY.md) preserves the questions, proposed deliverables and stopping point. This handoff records the proposal. The review itself has not been performed.

On a later visit, check the latest `main` head and [research status](README.md) for changes since this snapshot. Read [AGENTS.md](../AGENTS.md), the [active stage](stages/001-desirability.md) and [decision log](DECISIONS.md). Follow later recorded decisions and the owner's current instructions if they supersede this snapshot. The [V1 archive](../HANDOFF.md) contains historical manuscript tasks. Preserve its code, results and history.

## Research question and original motivation

> Can we design an interpretable, generalizable mathematical function that uses physical, chemical, biological and pharmacokinetic properties to measure how desirable a molecule is for a specific biological application?

The owner initially considered one weighted geometric mean per scientific layer followed by another across layers, or one direct weighted geometric mean over individual features. Both remain hypotheses. With complete positive inputs, identical transformations and matching effective weights, they agree. [Changing how missing weights are reassigned](reviews/001-weight-example.svg) can change the order without new evidence. A meaningful comparison would isolate which assumption changes. The owner wants reversible choices, one question at a time, with interpretation before moving on.

## Evidence and decisions to carry forward

| Record | What it preserves |
|---|---|
| [000 · Scope and prior evidence](stages/000-scope.md) and [V1 inventory](V1-EVIDENCE.md) | Each step 6 run recorded 43 columns and each final fit used 33. Two biological outputs predict binding, four describe structural confidence. The earlier features do not directly measure the joint outcome in C. |
| [001 · What does a higher score mean?](stages/001-desirability.md) and [synthesis](reviews/001-synthesis.md) | Twelve reviews, worked examples, conditional arguments, limitations, untested hypotheses and what evidence could change the interpretation. The [research index](README.md#where-to-continue) links every review. |
| [Context](reviews/001-context.md), [unit of analysis](reviews/001-unit-of-analysis.md) and [ground truth](reviews/001-ground-truth.md) | Step 5 contains 2,000 structure–target rows for 1,959 distinct SMILES. Only 41 structures occur in both exports. Nine have different labels. Missing rows remain unknown. A shared binary label cannot determine the order of binding strengths. |
| [Transfer](reviews/001-generalization.md), [uncertainty](reviews/001-uncertainty.md) and [interpretability](reviews/001-interpretability.md) | V1 fitted tasks separately. Step 6 selected from step 5 pools. Performance intervals do not give uncertainty for a molecule pair. A reconstructed score near 0.983 omitted the entire biology layer. Distinguish the final fit from held-out predictions. |
| [Scientific scope](reviews/001-scientific-scope.md) and [architecture](ARCHITECTURE.md) | Structure, target, biological system, use and product can define different assessments. Several may be linked. The scientific areas overlap. They do not dictate software layers. |
| [Decisions](DECISIONS.md) and [Kaggle workflow](KAGGLE.md) | Working agreements, open options, run provenance, failure handling and the distinction between code and result commits. No final scientific decision was recorded at handoff. |

All three meanings of desirability have equal standing. A is binding, B is the desired functional response, and C is effect under achievable exposure and acceptable risk. Each can be considered as a rank, a meaningful difference or a probability of a defined event. More available binding data gives A no priority. A fixed global ordering, a shared context-aware function, adaptation with local labels and separate fits remain distinct possibilities.

## Practical workflow

- Use Codex for documentation review, script changes, small offline checks and interpretation of compact reports. Use GitHub to record evidence, assumptions, diagrams, decisions and their revisions.
- Use the owner's GitHub-connected Kaggle notebook for dataset and model downloads, preparation, feature extraction, fitting, benchmarks and expensive work. The notebook reads versioned scripts and sends compact results back to GitHub. Verify both the executed code revision and the result commit before interpreting a run.
- Existing commands, including `--stage all`, belong to V1. No V2 run command exists at this checkpoint. Keep credentials, raw datasets and model weights out of commits.
- After each review, separate observations, implications, limitations and unresolved choices. Update the [research index](README.md), stage record and [decision log](DECISIONS.md) where applicable. Keep this snapshot dated and link a replacement if the resume point changes.

## Prompt for a new Codex session

Copy the text below to request the proposed review. The prompt authorizes that review when sent. Its presence in the repository does not initiate any work.

```text
Continue MolCompat V2 in omidiz/molecule on the latest main branch. Speak Persian with me and use English for everything on GitHub. Read AGENTS.md, research/README.md, research/RESUME.md, the active stage and research/DECISIONS.md. Review research/reviews/001-synthesis.md and research/DATA-FEASIBILITY.md. Check for newer decisions first.

If the handoff is current, proceed with the proposed documentation-only data feasibility review within open stage 001. Use primary sources to map the 13 areas and all 9 claims. Document evidence, identifiers and linkage limits, access and licensing, quality, leakage, cost and unknowns. Save the English review and update the status and decision history on main. Verify the commit and explain the findings in Persian.

Do not download datasets or weights, run models, choose a dataset or formula, close 001 or open 002. Keep heavy work on Kaggle. Stop after interpreting the review so we can decide together.
```
