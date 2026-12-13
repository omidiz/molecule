# Running a stage on Kaggle and returning results to GitHub

[Current status](README.md) · [Architecture](ARCHITECTURE.md) · [Stage record](stages/TEMPLATE.md)

**V2 uses two fixed cells.** Import [MolCompat-V2.ipynb](MolCompat-V2.ipynb) once. Run the same cells in order after each approved script change. Keep the experiment, inputs, resource choices, author identity and publication logic in [scripts/kaggle_v2.py](../scripts/kaggle_v2.py) and the scripts it calls. The current [ChEMBL 37 context audit](CONTEXT-AUDIT.md#execution-and-checks) uses four CPU workers. Existing `kaggle_run.py` commands remain V1 only.

## Fixed V2 notebook

Enable Internet and attach `GITHUB_TOKEN` in Kaggle Secrets with repository contents read and write access. The public checkout does not require the token. Never copy a token into a cell. Keep existing V1 work in its original checkout.

1. Cell 1 clones the public `main` branch to `/kaggle/working/molcompat-v2` or updates it by fast-forward. Stop if the update fails. Preserve pending results and inspect divergence before proceeding.
2. Cell 2 streams the current job's log. For a new audit the script checks the checkout and secret, previews resources, runs the synthetic test, executes the audit, validates the report and publishes only the eight files for this run. The author and committer use the repository owner's GitHub noreply identity for this commit only. The final confirmation compares every local report with the fetched remote and prints a link.

Read [live phase progress, speed, ETA and job CPU/RAM](CHEMBL-AUDIT.md#live-progress) in the existing cell 2 log. Wait until the current run finishes before updating the checkout. Updates do not change a running Python process.

If publication alone fails, keep the same session and retry cell 2 after addressing the error. A single completed `context37-` audit in the checkout is reused, including one already returned to GitHub. A pending local commit is retried only when it contains exactly the expected files and directly follows remote `main`. Multiple complete attempts or divergent history require inspection. An interrupted scan requires a fresh attempt. No completed report survives notebook storage loss unless saved or pushed.

For a different approved job, change the repository entry point and its tests, including the result path or run prefix as appropriate. Do not edit the two cells. A successful publication never starts another experiment.

## ChEMBL 37 download recovery

If cell 2 stops in `chembl_input.fetch` with a refused HTTPS connection, keep the current session when possible. Check that Kaggle Internet is on. After a script update, run cell 1 and then cell 2 without editing either cell. Once the checkout is current, use cell 2 alone to retry a transfer. GitHub access for the checkout and publication is still required.

- The normal download path checks the local archive and any completed partial file first. On a transient failure, the downloader prints the attempt, error class or HTTP status, and saved byte count. There are up to seven attempts. The six default waits are 5, 10, 20, 40, 60 and 60 seconds, in addition to connection and transfer time. The old four-attempt schedule waited a total of seven seconds.
- A valid range response resumes the partial file. A full HTTP 200 response restarts from byte zero. A malformed range stops the transfer. The final SHA-256 must match the pinned release digest. A new Kaggle session can lose the temporary cache.
- If the host remains unreachable and you already have the official archive in Kaggle, use **Add Input** to attach one intact `chembl_37_sqlite.tar.gz` at the root of a dataset. The launcher checks `/kaggle/input/<dataset>/` and `/kaggle/input/datasets/<owner>/<dataset>/`. An exact filename match takes precedence over the download path. Multiple matches stop selection. A wrong digest stops before extraction. No expanded database is selected automatically. Remove the attachment to return to the download path.
- If the error persists, preserve the attempt lines and the final error above the notebook's generic exception. Never include a token. Only a verified GitHub return establishes that publication succeeded.

See the [failed attempt record](CONTEXT-AUDIT.md#download-interruption) and [release digest](CHEMBL-AUDIT.md#costs-and-execution).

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

The [first verified return](../results/v2/002/chembl37-20261213T063753855770Z/) uses `results/v2/<stage-id>/<run-id>/`. Read the [verification and interpretation](reviews/002-chembl37-results.md) without rerunning the job. Under [T-03](DECISIONS.md#t-03) the launcher calls `audit_chembl.py --context --jobs 4`. It ignores the earlier `chembl37-` folder and checks the audit ID, expected files and checksums for `context37-` before publication. V1 scripts retain their original locations.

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
