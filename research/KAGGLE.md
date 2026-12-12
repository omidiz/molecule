# Running a stage on Kaggle and returning results to GitHub

[Current status](README.md) · [Architecture](ARCHITECTURE.md) · [Stage record](stages/TEMPLATE.md)

**Starting V2 requires no command.** The current scripts belong to V1. Each future experiment will have a command in its stage record once the question is selected and the script is ready. There is currently no `--stage v2` option.

## Responsibilities

```mermaid
sequenceDiagram
    participant R as Researcher
    participant G as GitHub
    participant K as Kaggle
    R->>G: Record the question and update the script
    K->>G: Request the chosen branch and revision
    G-->>K: Return the stage script and configuration
    K->>K: Retrieve inputs and run computations
    alt Complete output
        K->>G: Push report and compact results
    else Failure or incomplete output
        K->>G: Return status and usable results if possible
    end
    R->>G: Check revision, status and expected outputs
    G-->>R: Return recorded evidence
    R->>G: Document interpretation and decision after review
```

| Environment | Responsibility |
|---|---|
| Development and discussion | Read code and small reports, edit scripts, run lightweight offline checks, interpret results and document limitations |
| GitHub | Preserve script history, stage descriptions, permitted outputs and links between decisions and evidence |
| Kaggle notebook | Retrieve code, prepare the environment, download datasets and weights, process data, run computations, evaluate, report and push outputs |

Keep reproducible logic in the versioned script. The notebook calls that script. A commit alone does not establish that the notebook ran.

## Before a real run

1. Open the stage record from [current status](README.md). Evidence reviews alone need no notebook run. If a run is needed, read its scope, expected outputs and criteria for detecting incomplete execution.
2. In the repository connected to the notebook, check the branch, local changes and commit ID with these read-only commands.

   ```bash
   git branch --show-current
   git status --short
   git rev-parse HEAD
   ```

3. Match the branch and revision to the experiment record. Preserve any unpushed results first. For automatic pushes, check out the intended branch. The current script pushes to the active branch, which may differ from `main`.
4. Run only the command specified for the question. In the current version, `--stage all` runs legacy steps 4, 5 and 6. It does not start V2. A small smoke test provides no evidence of scientific performance.

## Traceable outputs

A possible location for compact outputs is `results/v2/<stage-id>/<run-id>/`. The stage record and script will specify the exact convention. This path has yet to be created. Existing scripts continue to write to their original locations.

| Information needed for interpretation | Suggested location or format |
|---|---|
| Question and run IDs, executed code commit, input versions, effective options and time | Small report such as `run.json` or a link to an existing report |
| Complete, partial, cancelled or failed status and reasons for missing items | Same run report with expected, processed, dropped and failed counts as applicable |
| Observations, comparisons, units and limitations | Readable summary such as `summary.md` and a compact table if needed |
| GitHub result commit ID | Link in the stage record after the push |

The code commit identifies what Kaggle ran. The result commit records its outputs. Keeping both links allows attribution even when the branch advances during execution. Link repeated attempts and explain why a retry was needed.

Exclude large raw datasets, weights, large caches, full logs and secrets from public outputs. For external data, record only permitted provenance and version information. Consult the [repository file rules](../.gitignore) and [compact artifact guide](../artifacts/README.md).

## Current V1 tools

- The [runner](../scripts/kaggle_run.py) coordinates environment checks, stage invocation, compact export, reporting and pushing. Available options are `step4`, `step5`, `step6`, `baselines`, `migrate` and `all`. Run `baselines` and `migrate` separately. Both are excluded from `all`.
- In the runner, `--dry-run` checks and displays the plan. The `--smoke` option runs a small test with pushing and compact exports disabled. Use `--no-push` to disable pushing and `--no-export` to disable compact exports.
- The [push utility](../scripts/kaggle_push_results.py) checks permitted changes under `results/` and `artifacts/` by default. These directories may contain changes left over from another run. Use `--dry-run` to inspect the list. In the standalone utility, `--no-artifacts` limits the scope to results.
- By default, the utility skips files larger than `25 MiB` with a warning and applies a `100 MiB` aggregate limit. A successful push alone cannot confirm completeness.
- Provide write access through `GITHUB_TOKEN` in Kaggle Secrets or the runtime environment. Keep the token value out of code, repository URLs, commands, reports and notebook output.
- A [recorded V1 example](../results/kaggle_runs/20261211T094211Z_baselines.json) includes the code revision, time and stage status. The return code in that file refers to stage execution. The push happens after file creation.

## When results return

| Current runner status | What to check |
|---|---|
| 0, normal exit | Confirm the commit, report, counts and required files on GitHub. Check whether any options disabled pushing. |
| 1, stage failure | Partial outputs may have been pushed. Record the cause and the usable portion separately. |
| 2, setup error | Determine whether execution began or stopped during setup. This status gives no scientific result. |
| 3, push error | If outputs remain on Kaggle, inspect Git first. Avoid repeating costly computations solely because the push failed. |

For recovery, first run `git status --short --branch` and `git log -1 --oneline` in the same notebook directory. If changes remain uncommitted, preview the eligible files with this command.

```bash
python scripts/kaggle_push_results.py --dry-run
```

After checking the list, use the same tool without the preview option if needed. If a local commit exists and the push failed, the preview may be empty. Inspect that commit and branch divergence before resolving the push problem. Avoid force-rewriting history.

Finally, record the evidence link, observations, interpretation, remaining unknowns and decision after discussion. The push script has no role in selecting the next stage.
