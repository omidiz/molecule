"""Exercise the fixed notebook entry point against a private local Git remote."""

import hashlib
import json
import subprocess
from pathlib import Path

import pytest


def git(repo, *args):
    return subprocess.check_output(["git", *args], cwd=repo, text=True).strip()


@pytest.fixture
def job(tmp_path, monkeypatch):
    root = Path(__file__).resolve().parents[1]
    monkeypatch.syspath_prepend(str(root / "scripts"))
    import kaggle_v2 as runner

    remote = tmp_path / "remote.git"
    local = tmp_path / "checkout"
    git(tmp_path, "init", "--bare", "-b", "main", str(remote))
    git(tmp_path, "clone", str(remote), str(local))
    (local / ".gitignore").write_bytes((root / ".gitignore").read_bytes())
    git(local, "add", ".gitignore")
    git(local, "-c", "user.name=Test", "-c", "user.email=t@example.org", "commit", "-m", "init")
    git(local, "push", "origin", "main")
    for key in ("GIT_AUTHOR_NAME", "GIT_AUTHOR_EMAIL", "GIT_COMMITTER_NAME", "GIT_COMMITTER_EMAIL"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", str(tmp_path / "absent"))
    monkeypatch.setenv("GITHUB_TOKEN", "offline-test-credential")
    monkeypatch.setattr(runner, "ROOT", local)
    monkeypatch.setattr(runner, "ORIGIN", str(remote))
    calls = []

    def fixture(*args):
        calls.append(args)
        if "--run-id" not in args:
            return
        folder = local / runner.RESULTS / args[-1]
        folder.mkdir(parents=True)
        for name in runner.REPORTS:
            (folder / name).write_bytes(b"fixture")
        info = {
            "status": "complete",
            "audit": "context37",
            "branch": "main",
            "run_id": folder.name,
            "synthetic": False,
            "code_commit": git(local, "rev-parse", "HEAD"),
            "average_worker_cores": 2.5,
            "outputs": {n: hashlib.sha256(b"fixture").hexdigest() for n in runner.REPORTS},
        }
        (folder / "run.json").write_text(json.dumps(info))

    monkeypatch.setattr(runner, "audit", fixture)
    return runner, calls, remote


def test_publish_without_git_identity_and_reuse(job, capsys):
    runner, calls, remote = job
    runner.main([])
    assert calls[:2] == [("--download", "--dry-run"), ("--smoke",)]
    assert calls[2][:-1] == ("--download", "--run-id")
    assert runner.AUDIT[-2:] == ["--jobs", "4"]
    assert git(remote, "log", "-1", "--format=%an %ae") == " ".join(runner.AUTHOR)
    assert len(git(remote, "ls-tree", "-r", "--name-only", "main", "results").splitlines()) == 8
    runner.main([])
    assert len(calls) == 3 and git(remote, "rev-list", "--count", "main") == "2"
    output = capsys.readouterr().out
    assert output.count("RESULTS VERIFIED ON GITHUB") == 2
    assert "offline-test-credential" not in output


def test_retry_committed_reports_after_rejected_push(job):
    runner, calls, remote = job
    git(remote, "config", "receive.denyCurrentBranch", "refuse")
    git(remote, "config", "core.bare", "false")
    with pytest.raises(runner.publish.PushError):
        runner.main([])
    assert git(runner.ROOT, "rev-list", "--count", "main") == "2"
    git(remote, "config", "core.bare", "true")
    runner.main([])
    assert git(remote, "rev-parse", "main") == git(runner.ROOT, "rev-parse", "main")
    assert len(calls) == 3


def test_retry_before_commit_and_reject_corruption(job, monkeypatch):
    runner, calls, remote = job
    with monkeypatch.context() as patch:

        def fail(*args, **kwargs):
            raise runner.publish.PushError("offline")

        patch.setattr(runner.publish, "push_results", fail)
        with pytest.raises(runner.publish.PushError):
            runner.main([])
    path = runner.ROOT / runner.completed() / "summary.md"
    path.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="Checksum"):
        runner.main([])
    path.write_bytes(b"fixture")
    runner.main([])
    assert len(calls) == 3 and git(remote, "rev-list", "--count", "main") == "2"


def test_no_download_without_secret_or_on_wrong_branch(job, monkeypatch):
    runner, calls, _ = job
    monkeypatch.setattr(runner.publish, "get_token", lambda: None)
    runner.main(["--dry-run"])
    runner.main(["--smoke"])
    with pytest.raises(ValueError, match="GITHUB_TOKEN"):
        runner.main([])
    git(runner.ROOT, "checkout", "-b", "different")
    with pytest.raises(ValueError, match="main"):
        runner.main([])
    assert calls == [("--download", "--dry-run"), ("--smoke",)]


def test_fixed_cells_clone_then_pick_up_updated_script(job, tmp_path, capsys):
    runner, _, remote = job
    notebook = Path(__file__).resolve().parents[1] / "research/MolCompat-V2.ipynb"
    cells = json.loads(notebook.read_text(encoding="utf-8"))["cells"]
    assert len(cells) == 2
    setup, execute = ("".join(cell["source"]) for cell in cells)
    assert "GITHUB_TOKEN" not in setup + execute
    setup = setup.replace("/kaggle/working/molcompat-v2", (tmp_path / "nb").as_posix())
    setup = setup.replace("https://github.com/omidiz/molecule.git", remote.as_posix())
    script = runner.ROOT / "scripts/kaggle_v2.py"
    script.parent.mkdir()
    scope = {}
    for version in ("first", "updated"):
        script.write_text(f"print('{version}')\n")
        git(runner.ROOT, "add", "scripts")
        git(
            runner.ROOT,
            "-c",
            "user.name=Test",
            "-c",
            "user.email=t@example.org",
            "commit",
            "-m",
            version,
        )
        git(runner.ROOT, "push", "origin", "main")
        exec(setup, scope)
        exec(execute, scope)
        assert capsys.readouterr().out.strip() == version


def test_first_return_cannot_satisfy_context_job(job):
    runner, calls, _ = job
    old = runner.ROOT / runner.RESULTS / "chembl37-first"
    old.mkdir(parents=True)
    (old / "run.json").write_text('{"status":"complete"}')
    assert runner.completed() is None
    runner.main([])
    assert "--context" in runner.AUDIT
    assert calls[-1][-1].startswith("context37-")
    assert runner.completed().name == calls[-1][-1]


@pytest.mark.parametrize("mount", ["my-archive", "datasets/owner/my-archive"])
def test_attached_release_in_preview_and_job(job, tmp_path, monkeypatch, mount):
    runner, calls, _ = job
    root = tmp_path / "input"
    monkeypatch.setattr(runner, "INPUT", root)
    archive = root / mount / "chembl_37_sqlite.tar.gz"
    archive.parent.mkdir(parents=True)
    (archive.parent / "chembl_37.db").touch()
    runner.main(["--dry-run"])
    assert calls.pop() == ("--download", "--dry-run")
    archive.touch()
    runner.main([])
    assert calls[0] == ("--archive", str(archive), "--dry-run")
    assert calls[2][:3] == ("--archive", str(archive), "--run-id")
    second = root / "other" / archive.name
    second.parent.mkdir()
    second.touch()
    with pytest.raises(ValueError, match="Multiple"):
        runner.main(["--dry-run"])
