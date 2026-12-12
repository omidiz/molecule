# Resume MolCompat V2 in Codex

**Handoff dated 2026-12-12 · [omidiz/molecule](https://github.com/omidiz/molecule) · branch `main`**

[Copy the start prompt](#prompt-for-a-new-codex-session) · [Current status](README.md) · [Data feasibility findings](reviews/001-data-feasibility.md)

## Resume point

The owner wants to continue this research across sessions. Speak Persian (Farsi) in the conversation. Write all repository content in English, including diagrams, code comments, generated reports and commit messages.

The [stage 001 synthesis](https://github.com/omidiz/molecule/blob/ee8e4995f9abcc9e4bdcb273f48526fc656f26e3/research/reviews/001-synthesis.md) was completed at [ee8e499](https://github.com/omidiz/molecule/commit/ee8e4995f9abcc9e4bdcb273f48526fc656f26e3). **Stage 001 is still open.** No V2 dataset, biological target, application, scoring architecture, final feature set, weights, threshold, metric, split or experiment was selected. Stage 002 has not started. No V2 Kaggle run was requested or is pending.

The [data feasibility review](reviews/001-data-feasibility.md) is complete. It addresses the [brief](DATA-FEASIBILITY.md) in the [previous handoff](https://github.com/omidiz/molecule/blob/373ed72df07d9a886ec8c7c8bf79f1c3b205d45f/research/RESUME.md). The source map identifies possible reference observations. Coverage after matching, independence, release-specific reuse conditions and actual costs remain partly unknown. Separate outcome rates leave a joint event unresolved. **Resume with discussion of the findings.** No audit or other computation is queued.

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

This prompt resumes the discussion. The [previous prompt](https://github.com/omidiz/molecule/blob/373ed72df07d9a886ec8c7c8bf79f1c3b205d45f/research/RESUME.md#prompt-for-a-new-codex-session) requested the completed review.

```text
Continue MolCompat V2 in omidiz/molecule on the latest main branch. Speak Persian with me and use English for everything on GitHub. Check for newer decisions first. Read AGENTS.md, research/README.md, research/RESUME.md, research/DECISIONS.md, research/ARCHITECTURE.md, stages 000 and 001, research/KAGGLE.md and research/V1-EVIDENCE.md. Review the stage 001 synthesis, research/DATA-FEASIBILITY.md and research/reviews/001-data-feasibility.md with the supporting reviews.

If this handoff is current, discuss the data feasibility findings with me. Explain what is documented, what is inferred and what remains unknown across A1 through C3. Keep all paths open. Stop for our discussion before choosing a direction, changing the stage or initiating any audit. Do not download datasets or weights or run models. Keep computational work on Kaggle.
```
