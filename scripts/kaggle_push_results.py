#!/usr/bin/env python
"""Commit and push ``results/`` and the compact tracked cache ``artifacts/`` from a Kaggle
notebook back to the current branch on GitHub.

    python scripts/kaggle_push_results.py              # commit + push results/ and artifacts/
    python scripts/kaggle_push_results.py --dry-run    # show what would be committed

(``scripts/kaggle_run.py`` calls this after every stage; run it by hand only to push what an
earlier run left behind.)

Authentication: ``GITHUB_TOKEN`` from the environment (in Kaggle, add it under Add-ons > Secrets
and attach the secret to the notebook; the ``kaggle_secrets`` client is used if the variable is
unset). The token is handed to git through its environment as an HTTP header, so it is never in a
command line, never in ``.git/config``, never printed, and every message this script prints is
scrubbed of it. A token fine-grained to this repository with "Contents: read and write" is
enough.

Safety rules (a violation aborts BEFORE anything is committed):
  * only paths under ``results/`` and ``artifacts/`` are committed (other staged or modified
    files are left alone);
  * only lightweight formats: results json, csv, md, png, svg, txt, pdf, tex; artifacts json,
    jsonl, csv, tsv, md and gzipped tables; nothing .gitignore excludes is ever added;
  * a file above the per-file limit (25 MB by default) is SKIPPED with a warning and everything
    else is still pushed; the total of what is pushed has its own limit;
  * no file may contain the token, and secret-looking names (kaggle.json, .env, *token*, *secret*)
    are refused;
  * pushes the CURRENT branch only, never forces; on a rejection it fetches, rebases the one
    results commit on top of the new remote commits, and tries again (it gives up on a conflict).
"""

import argparse
import base64
import os
import re
import subprocess
import sys
from collections.abc import Iterable, Mapping
from datetime import UTC, datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RESULT_SUFFIXES = frozenset({".json", ".csv", ".md", ".png", ".svg", ".txt", ".pdf", ".tex"})
ARTIFACT_SUFFIXES = frozenset({".json", ".jsonl", ".csv", ".tsv", ".md"})
ARTIFACT_GZIPPED = (".csv.gz", ".tsv.gz", ".json.gz", ".jsonl.gz")
MAX_FILE_BYTES = 25 * 1024 * 1024
MAX_TOTAL_BYTES = 100 * 1024 * 1024
SECRET_PARTS = ("token", "secret")
SECRET_NAMES = frozenset({"kaggle.json", ".env"})
MAX_ATTEMPTS = 3


class PushError(RuntimeError):
    """Something prevented a safe push; the message is already scrubbed of secrets."""


# --- secrets ---------------------------------------------------------------------------------


def get_token(environ: Mapping[str, str] | None = None) -> str | None:
    """``GITHUB_TOKEN`` from the environment, else from Kaggle Secrets; ``None`` if neither."""
    env = os.environ if environ is None else environ
    token = env.get("GITHUB_TOKEN", "").strip()
    if token:
        return token
    try:
        from kaggle_secrets import UserSecretsClient  # type: ignore[import-not-found]
    except ImportError:
        return None
    try:
        return (UserSecretsClient().get_secret("GITHUB_TOKEN") or "").strip() or None
    except Exception:  # any failure means "no token"; the error text is not worth leaking
        return None


def token_forms(token: str | None) -> list[str]:
    """Every string under which the token could leak (itself and its base64 header form)."""
    if not token:
        return []
    return [token, base64.b64encode(f"x-access-token:{token}".encode()).decode()]


def redact(text: str, secrets: Iterable[str] = ()) -> str:
    """Remove the secrets and any ``user:password@`` part of a URL from ``text``."""
    for secret in secrets:
        if secret:
            text = text.replace(secret, "***")
    return re.sub(r"(https?://)[^/@\s]+@", r"\1***@", text)


def auth_env(token: str, environ: Mapping[str, str] | None = None) -> dict[str, str]:
    """Environment entries that make git send the token to github.com over HTTPS (no argv, no
    config file). They are APPENDED after any ``GIT_CONFIG_*`` entries already in ``environ``
    (default: the process environment), so existing settings such as proxies survive."""
    env = os.environ if environ is None else environ
    try:
        index = int(env.get("GIT_CONFIG_COUNT", "0") or 0)
    except ValueError:
        index = 0
    header = base64.b64encode(f"x-access-token:{token}".encode()).decode()
    return {
        "GIT_CONFIG_COUNT": str(index + 1),
        f"GIT_CONFIG_KEY_{index}": "http.https://github.com/.extraheader",
        f"GIT_CONFIG_VALUE_{index}": f"AUTHORIZATION: basic {header}",
    }


# --- git -------------------------------------------------------------------------------------


def git(
    repo: Path,
    *args: str,
    env: Mapping[str, str] | None = None,
    secrets: Iterable[str] = (),
    check: bool = True,
) -> subprocess.CompletedProcess:
    done = subprocess.run(
        ["git", *args],
        cwd=repo,
        capture_output=True,
        text=True,
        env={**os.environ, "GIT_TERMINAL_PROMPT": "0", **(env or {})},
    )
    if check and done.returncode != 0:
        detail = (done.stderr or done.stdout).strip()
        raise PushError(redact(f"git {args[0]} failed (exit {done.returncode}): {detail}", secrets))
    return done


# --- checks ----------------------------------------------------------------------------------


def format_problem(rel: str, artifacts: str | None) -> str | None:
    """Why ``rel`` is not a lightweight file of its folder (None if it is)."""
    name = rel.rsplit("/", 1)[-1].lower()
    suffix = Path(name).suffix
    if artifacts is not None and rel.startswith(artifacts.rstrip("/") + "/"):
        if suffix in ARTIFACT_SUFFIXES or name.endswith(ARTIFACT_GZIPPED):
            return None
        return f"{rel}: not a compact artifact format {sorted(ARTIFACT_SUFFIXES)} / .csv.gz"
    if suffix in RESULT_SUFFIXES:
        return None
    return f"{rel}: not a lightweight results format {sorted(RESULT_SUFFIXES)}"


def check_files(
    repo: Path,
    files: list[str],
    *,
    max_file_bytes: int,
    max_total_bytes: int,
    token: str | None,
    artifacts: str | None = "artifacts",
) -> tuple[list[str], dict[str, str], int]:
    """Check ``files``. Returns ``(kept, skipped, total_bytes)``: files above ``max_file_bytes``
    are skipped (with the reason); anything else unsafe raises PushError listing every offender."""
    problems: list[str] = []
    kept: list[str] = []
    skipped: dict[str, str] = {}
    total = 0
    forms = [f.encode() for f in token_forms(token)]
    for rel in files:
        path = repo / rel
        name = path.name.lower()
        if (problem := format_problem(rel, artifacts)) is not None:
            problems.append(problem)
            continue
        if name in SECRET_NAMES or any(part in name for part in SECRET_PARTS):
            problems.append(f"{rel}: the name looks like a secret")
            continue
        size = path.stat().st_size
        if size > max_file_bytes:
            skipped[rel] = f"{size / 1e6:.1f} MB exceeds the {max_file_bytes / 1e6:.1f} MB limit"
            continue
        if forms and any(form in path.read_bytes() for form in forms):
            problems.append(f"{rel}: contains the GitHub token")
            continue
        total += size
        kept.append(rel)
    if total > max_total_bytes:
        problems.append(f"total {total / 1e6:.1f} MB exceeds {max_total_bytes / 1e6:.1f} MB")
    if problems:
        raise PushError("refusing to commit:\n  " + "\n  ".join(problems))
    return kept, skipped, total


def check_identity(repo: Path, environ: Mapping[str, str]) -> None:
    def present(env_key: str, config_key: str) -> bool:
        if environ.get(env_key):
            return True
        return bool(git(repo, "config", "--get", config_key, check=False).stdout.strip())

    if not (present("GIT_AUTHOR_NAME", "user.name") and present("GIT_AUTHOR_EMAIL", "user.email")):
        raise PushError(
            "no git author: set GIT_AUTHOR_NAME / GIT_AUTHOR_EMAIL (and the GIT_COMMITTER_* pair), "
            "run `git config user.name` / `user.email`, or pass --author-name / --author-email"
        )


# --- the push --------------------------------------------------------------------------------


def push_results(
    repo: str | Path = REPO,
    results: str = "results",
    *,
    artifacts: str | None = "artifacts",
    message: str | None = None,
    remote: str = "origin",
    max_file_bytes: int = MAX_FILE_BYTES,
    max_total_bytes: int = MAX_TOTAL_BYTES,
    dry_run: bool = False,
    environ: Mapping[str, str] | None = None,
    author: tuple[str, str] | None = None,
    log=print,
) -> dict:
    """Commit and push ``results`` and ``artifacts`` (a folder that is absent is skipped; ``None``
    leaves ``artifacts`` out); returns what happened. Raises ``PushError`` if unsafe."""
    env = dict(os.environ if environ is None else environ)
    repo = Path(repo).resolve()
    top = Path(git(repo, "rev-parse", "--show-toplevel").stdout.strip()).resolve()
    paths = [d for d in (results, artifacts) if d is not None and (top / d).is_dir()]
    if not paths:
        raise PushError(f"{results}/ does not exist in {top.name}: nothing to push")
    repo = top

    branch = git(repo, "symbolic-ref", "--quiet", "--short", "HEAD", check=False).stdout.strip()
    if not branch:
        raise PushError("HEAD is detached: check out the branch you want to push to")

    url = git(repo, "remote", "get-url", remote).stdout.strip()
    token = get_token(env)
    secrets = token_forms(token)
    push_env: dict[str, str] = {}
    if url.startswith("https://"):
        if re.match(r"https://[^/@]+@", url):
            log(
                f"warning: the {remote!r} URL embeds credentials; run "
                f"`git remote set-url {remote} https://github.com/OWNER/REPO.git`"
            )
        if not token:
            raise PushError(
                "GITHUB_TOKEN is not set: in Kaggle add it under Add-ons > Secrets and attach "
                "it to the notebook (or export GITHUB_TOKEN)"
            )
        push_env = auth_env(token, env)
    elif url.startswith(("git@", "ssh://")):
        raise PushError(f"the {remote!r} remote uses SSH, which Kaggle has no keys for: use https")

    listed = git(
        repo, "ls-files", "--others", "--modified", "--exclude-standard", "-z", "--", *paths
    ).stdout
    changed = sorted({p for p in listed.split("\0") if p})
    deleted = [p for p in changed if not (repo / p).exists()]
    files = [p for p in changed if (repo / p).is_file()]
    if not changed:
        log(f"nothing to commit: {' and '.join(p + '/' for p in paths)} unchanged")
        return {"branch": branch, "committed": False, "pushed": False, "files": []}
    kept, skipped, total = check_files(
        repo,
        files,
        max_file_bytes=max_file_bytes,
        max_total_bytes=max_total_bytes,
        token=token,
        artifacts=artifacts,
    )
    for rel, reason in skipped.items():
        log(f"warning: skipped {rel}: {reason}")
    selected = [*kept, *deleted]
    if not selected:
        log("nothing to commit: every changed file was skipped")
        return {
            "branch": branch,
            "committed": False,
            "pushed": False,
            "files": [],
            "skipped": skipped,
        }
    labels = sorted(
        {Path(f).parts[1] for f in kept if f.startswith(f"{results}/") and len(Path(f).parts) > 2}
    )
    if artifacts is not None and any(f.startswith(f"{artifacts}/") for f in kept):
        labels.append(artifacts)
    message = message or (
        f"results: {', '.join(labels) or results} ({datetime.now(UTC):%Y-%m-%d %H:%M} UTC)"
    )
    log(f"{len(kept)} file(s), {total / 1e3:.0f} kB -> branch {branch!r} of {remote!r}")
    for rel in kept:
        log(f"  {rel}")
    if dry_run:
        log("dry run: nothing committed")
        return {
            "branch": branch,
            "committed": False,
            "pushed": False,
            "files": kept,
            "skipped": skipped,
        }

    # The commit (and a rebase, which commits too) needs an identity but never the token, so
    # that no git hook can see it; only fetch and push get the authentication environment.
    commit_env: dict[str, str] = {}
    if author is not None:
        name, email = author
        commit_env = {
            "GIT_AUTHOR_NAME": name,
            "GIT_AUTHOR_EMAIL": email,
            "GIT_COMMITTER_NAME": name,
            "GIT_COMMITTER_EMAIL": email,
        }
    check_identity(repo, {**env, **commit_env})
    git(repo, "add", "-A", "--", *selected, env=commit_env)
    git(repo, "commit", "-m", message, "--", *selected, env=commit_env)

    refspec = f"HEAD:refs/heads/{branch}"
    for attempt in range(1, MAX_ATTEMPTS + 1):
        done = git(repo, "push", remote, refspec, env=push_env, secrets=secrets, check=False)
        if done.returncode == 0:
            break
        stderr = redact(done.stderr, secrets)
        rejected = any(w in stderr for w in ("rejected", "non-fast-forward", "fetch first"))
        if not rejected or attempt == MAX_ATTEMPTS:
            raise PushError(f"git push failed (exit {done.returncode}): {stderr.strip()}")
        log(f"push rejected (remote has new commits); rebasing, attempt {attempt + 1}")
        git(repo, "fetch", remote, branch, env=push_env, secrets=secrets)
        rebase = git(
            repo, "-c", "rebase.autoStash=true", "rebase", "FETCH_HEAD", env=commit_env, check=False
        )
        if rebase.returncode != 0:
            git(repo, "rebase", "--abort", check=False)
            raise PushError(
                "could not rebase the results commit onto the remote branch (conflict); "
                "resolve it by hand"
            )
    commit = git(repo, "rev-parse", "--short", "HEAD").stdout.strip()
    log(f"pushed {commit} to {branch}")
    return {
        "branch": branch,
        "committed": True,
        "pushed": True,
        "commit": commit,
        "files": kept,
        "skipped": skipped,
    }


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--repo", default=str(REPO), help="repository (default: this one)")
    p.add_argument("--results", default="results", help="directory to push (default: results)")
    p.add_argument(
        "--artifacts",
        default="artifacts",
        help="compact tracked cache to push (default: artifacts)",
    )
    p.add_argument("--no-artifacts", action="store_true", help="push results/ only")
    p.add_argument("--message", help="commit message (default: lists the experiments)")
    p.add_argument("--remote", default="origin")
    p.add_argument(
        "--max-file-mb",
        type=float,
        default=MAX_FILE_BYTES / 1e6 * 1.048576,
        help="skip larger files",
    )
    p.add_argument("--max-total-mb", type=float, default=MAX_TOTAL_BYTES / 1e6 * 1.048576)
    p.add_argument("--author-name")
    p.add_argument("--author-email")
    p.add_argument("--dry-run", action="store_true", help="list what would be committed")
    args = p.parse_args(argv)
    if bool(args.author_name) != bool(args.author_email):
        p.error("--author-name and --author-email go together")
    author = (args.author_name, args.author_email) if args.author_name else None
    try:
        push_results(
            args.repo,
            args.results,
            artifacts=None if args.no_artifacts else args.artifacts,
            message=args.message,
            remote=args.remote,
            max_file_bytes=int(args.max_file_mb * 1e6),
            max_total_bytes=int(args.max_total_mb * 1e6),
            dry_run=args.dry_run,
            author=author,
        )
    except PushError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
