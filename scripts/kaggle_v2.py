"""Stable Kaggle entry point. Change the approved job here, not in the notebook."""

import argparse
import hashlib
import json
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

import kaggle_push_results as publish
from v2.audit_progress import Progress
from v2.chembl_input import ARCHIVE

ROOT = Path(__file__).resolve().parents[1]
ORIGIN = "https://github.com/omidiz/molecule.git"
AUTHOR = ("omidiz", "343078013+omidiz@users.noreply.github.com")
RESULTS = Path("results/v2/002")
PREFIX = "context37-"
AUDIT = ["scripts/v2/audit_chembl.py", "--context", "--jobs", "4"]
INPUT = Path("/kaggle/input")
REPORTS = {
    "assay_coverage.csv",
    "provenance.csv",
    "metadata.csv",
    "sources.csv",
    "relations.csv",
    "context.csv",
    "summary.md",
}


def source_args():
    """Only accept the named release archive. The audit verifies the pinned SHA-256."""
    archives = [
        path
        for pattern in (f"*/{ARCHIVE}", f"datasets/*/*/{ARCHIVE}")
        for path in INPUT.glob(pattern)
        if path.is_file()
    ]
    if len(archives) > 1:
        raise ValueError(f"Multiple copies of {ARCHIVE} attached. Keep one Kaggle input.")
    if archives:
        print(f"Using attached {ARCHIVE} subject to SHA-256 verification.", flush=True)
        return ["--archive", str(archives[0])]
    return ["--download"]


def git(*args, token=None):
    env = publish.auth_env(token) if token else {}
    return publish.git(ROOT, *args, env=env, secrets=publish.token_forms(token)).stdout.strip()


def audit(*args):
    subprocess.run([sys.executable, "-u", *AUDIT, *args], cwd=ROOT, check=True)


def validate(folder):
    directory = ROOT / folder
    if directory.is_symlink() or any(
        p.is_symlink() or not p.is_file() for p in directory.iterdir()
    ):
        raise ValueError("Unexpected links or subdirectories in report")
    files = {p.name for p in directory.iterdir()}
    info = json.loads((directory / "run.json").read_text(encoding="utf-8"))
    if (
        files != REPORTS | {"run.json"}
        or info.get("audit") != "context37"
        or info["status"] != "complete"
        or info["synthetic"] is not False
        or info["run_id"] != folder.name
        or not info["code_commit"]
        or info["branch"] != "main"
        or set(info["outputs"]) != REPORTS
    ):
        raise ValueError("Incomplete or unexpected report")
    for name, digest in info["outputs"].items():
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch for {name}")
    print(f"Code {info['code_commit']} | Mean worker cores {info['average_worker_cores']:.2f}")
    return {(folder / name).as_posix() for name in files}


def completed():
    # A previous notebook or a failed push can leave a completed audit on disk.
    found = []
    for path in (ROOT / RESULTS).glob(f"{PREFIX}*/run.json"):
        if json.loads(path.read_text(encoding="utf-8"))["status"] == "complete":
            found.append(path.parent.relative_to(ROOT))
    if len(found) > 1:
        raise ValueError("Multiple completed audits. Review them before continuing.")
    return found[0] if found else None


def verify_remote(folder, files):
    git("fetch", "origin", "main")
    ref = "FETCH_HEAD"
    remote = set(git("ls-tree", "-r", "--name-only", ref, "--", folder.as_posix()).splitlines())
    if remote != files or any(
        git("rev-parse", f"{ref}:{path}") != git("hash-object", "--", path) for path in files
    ):
        raise ValueError("Remote files differ from the eight local reports")
    commit = git("log", "-1", "--format=%H", ref, "--", folder.as_posix())
    print("RESULTS VERIFIED ON GITHUB")
    print(f"https://github.com/omidiz/molecule/tree/{commit}/{folder.as_posix()}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true")
    mode.add_argument("--smoke", action="store_true")
    args = parser.parse_args(argv)
    if args.dry_run:
        audit(*source_args(), "--dry-run")
        return
    if args.smoke:
        audit("--smoke")
        return
    if (
        git("branch", "--show-current") != "main"
        or git("remote", "get-url", "origin") != ORIGIN
        or git("remote", "get-url", "--push", "--all", "origin") != ORIGIN
        or git("status", "--porcelain", "--", "scripts")
    ):
        raise ValueError("Use the clean scripts on omidiz/molecule main")
    git("fetch", "origin", "main")
    head = git("rev-parse", "HEAD")
    upstream = git("rev-parse", "FETCH_HEAD")
    folder = completed()
    if folder is None and head != upstream:
        raise ValueError("Local and remote main differ. Run cell 1 and inspect pending commits.")
    token = publish.get_token()
    if not token:
        raise ValueError("Attach GITHUB_TOKEN in Kaggle Secrets before running")
    if folder is None:
        print(f"Running ChEMBL 37 audit at {head}", flush=True)
        source = source_args()
        audit(*source, "--dry-run")
        audit("--smoke")
        folder = RESULTS / (PREFIX + datetime.now(UTC).strftime("%Y%m%dT%H%M%S%fZ"))
        audit(*source, "--run-id", folder.name)
    else:
        print(f"Reusing completed audit {folder}. No new scan.")
    with Progress() as progress:
        progress.begin("Validate reports")
        files = validate(folder)
        progress.begin("Publish or confirm existing reports")
        send(folder, files, head, upstream, token)
        progress.begin("Verify eight files on GitHub")
        verify_remote(folder, files)


def send(folder, files, head, upstream, token):
    if head != upstream:
        # Retry only a single results commit on top of current main.
        if (
            git("rev-list", "--parents", "-1", "HEAD").split() != [head, upstream]
            or set(git("diff", "--name-only", upstream, head).splitlines()) != files
            or git("status", "--porcelain", "--", folder.as_posix())
        ):
            raise ValueError("Inspect local history before retrying. No changes were pushed.")
        git("push", "origin", "HEAD:refs/heads/main", token=token)
    elif not git("ls-files", "--", folder.as_posix()):
        publish.push_results(
            ROOT,
            results=folder.as_posix(),
            artifacts=None,
            author=AUTHOR,
            environ={"GITHUB_TOKEN": token},
            message=f"results: ChEMBL 37 context audit {folder.name}",
        )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, publish.PushError, subprocess.CalledProcessError) as exc:
        sys.exit(f"V2 stopped: {exc}")
