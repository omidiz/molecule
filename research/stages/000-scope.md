# Stage 000 | Defining the question and reviewing prior evidence

**Started** 2026-12-12 · **Work type** Review of existing documentation and output specifications

[Current status](../README.md) · [Decision log](../DECISIONS.md) · [Evidence and sources](../V1-EVIDENCE.md)

## Review question

Before choosing a method, which parts of the [research question](../README.md) can we examine with existing results, and where do we need more information?

## What we reviewed

Using the [recorded repository revision](https://github.com/omidiz/molecule/tree/1695d0473fea43c73a35a630cf8ac81695bbcea0), we compared the input columns with the features in the two saved step 6 formulas. This review required no dataset downloads, Kaggle execution, training or recomputation.

| Observation | Initial interpretation | Limitation |
|---|---|---|
| Each run recorded 43 input columns and included 33 features in its final formula. | Extraction did not guarantee inclusion in the model. | Counts establish neither quality, independence nor importance. |
| Two biological outputs concern predicted binding and four concern structural confidence. | We can ask how they relate to the binding label for that target. | They do not establish effect type, tissue exposure or overall safety. |
| For each target, 90 samples came from the top of a low-cost ranking and 30 were random controls. | These samples can illustrate how the method behaves in this subset. | Performance cannot be transferred directly to the whole collection or another target. |
| In the [earlier comparison](../../results/fingerprint_baselines/summary.md), the fingerprint and logistic regression model had the higher point estimate on all five tasks. | A simple model may be a useful future reference. | For both ClinTox tasks the difference interval included zero. This comparison did not directly evaluate the three-part model on the step 6 subset. |

## Implications for the new research track

The earlier reports addressed several specific questions. Combining separate results on approval, toxicity and binding does not by itself define an independent reference for desirability in an application. A good ranking for the same target may inform a binding decision. A functional decision needs additional evidence.

## Discussion before choosing a direction

- Which real choice should the score help us make?
- What information is available at decision time, and which later observation could reveal whether the choice was correct?
- If the current evidence is insufficient, which uncertainty matters most? Could a review of existing sources or data resolve it?

We may revisit the application, assess a source or design a small experiment. Priority and sequence remain open. No option has been selected as the next task.

## Decision status

The [decision log](../DECISIONS.md) records our working agreements. In [stage 001](001-desirability.md) we examined what a higher score could mean. The scientific definition remains open.
