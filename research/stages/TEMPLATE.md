# Stage record template

Copy this file under a descriptive name once a question has been selected. Remove irrelevant sections. A short review may need only a question, links to evidence, interpretation and a decision.

[Current status](../README.md) · [Decision log](../DECISIONS.md) · [Kaggle guide](../KAGGLE.md)

## Title and context

- ID, date and current status
- Link to the decision or observation that prompted the question
- Specific question and why it matters
- What this stage excludes

## Before the review

- Application, unit of analysis and decision time when relevant
- Information available then and the anticipated independent observation
- Sources, versions, limitations and potential reuse of existing results
- Comparable methods and what success, failure or ambiguity would mean here
- What evidence could change our current interpretation?

## Only for a computational run

Add the actual command when the script is ready. Keep secrets and raw data out of this record.

| Item | Run details |
|---|---|
| Script path, branch and code commit | |
| Notebook command, input versions and effective options | |
| Estimated time and resources if needed | |
| Expected files and completeness checks | |
| Run ID, status and result commit link | |
| Failures, causes or link to a previous attempt | |

Add a new entry for each retry to preserve the earlier record.

## Evidence and observations

- Link to the exact file, table or source
- Scope, units, counts, coverage and missing cases as applicable
- Actual observations, including negative or inconclusive results
- Deviations from the original plan and when they occurred

## Interpretation

- Which claim is consistent with the evidence?
- Which alternative explanation remains plausible?
- What cannot be generalized, and why?
- Which uncertainty matters for the next decision?

## Decision after discussion

Keep the status as “awaiting interpretation” or “awaiting decision” until appropriate. After discussion, enter the choice, rationale, alternatives and conditions for reconsideration in the decision log. Link it here and update the current status. State explicitly if no next step has been chosen.
