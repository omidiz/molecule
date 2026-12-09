import importlib.util
import subprocess
import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TOKEN = "ghp_SENTINEL_token_0123456789"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


push = load_script("kaggle_push_results")


def sh(cwd, *args):
    done = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, check=True)
    return done.stdout.strip()


@pytest.fixture
def env(monkeypatch):
    for key in ("GITHUB_TOKEN",):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv("GIT_AUTHOR_NAME", "Test User")
    monkeypatch.setenv("GIT_AUTHOR_EMAIL", "test@example.com")
    monkeypatch.setenv("GIT_COMMITTER_NAME", "Test User")
    monkeypatch.setenv("GIT_COMMITTER_EMAIL", "test@example.com")


@pytest.fixture
def repos(tmp_path, env):
    """A bare 'GitHub' remote and a working clone on branch ``work`` with the project's
    .gitignore, so the real ignore rules decide what is committable."""
    remote = tmp_path / "remote.git"
    sh(tmp_path, "init", "--bare", "-q", str(remote))
    work = tmp_path / "work"
    sh(tmp_path, "clone", "-q", str(remote), str(work))
    sh(work, "checkout", "-q", "-b", "work")
    (work / ".gitignore").write_text((ROOT / ".gitignore").read_text())
    (work / "src.py").write_text("x = 1\n")
    sh(work, "add", "-A")
    sh(work, "commit", "-q", "-m", "init")
    sh(work, "push", "-q", "origin", "work")
    return remote, work


def write(work, rel, text="{}\n"):
    path = work / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def remote_files(remote, ref="work"):
    return set(sh(remote, "ls-tree", "-r", "--name-only", ref).splitlines())


# --- the happy path --------------------------------------------------------------------------


def test_pushes_only_results_to_the_current_branch(repos, capsys):
    remote, work = repos
    write(work, "results/exp/benchmark.json")
    write(work, "results/exp/report.md", "# hi\n")
    write(work, "src.py", "x = 2\n")  # an unrelated change must stay out
    write(work, "other.txt", "staged but not results\n")
    sh(work, "add", "other.txt")
    out = push.push_results(work, message="add results")
    assert out["pushed"] and out["branch"] == "work"
    assert remote_files(remote) == {
        ".gitignore",
        "src.py",
        "results/exp/benchmark.json",
        "results/exp/report.md",
    }
    assert sh(remote, "show", "work:src.py") == "x = 1"  # the remote copy is the old one
    assert sh(remote, "log", "-1", "--format=%s", "work") == "add results"
    assert "other.txt" in sh(work, "status", "--porcelain")  # left staged, untouched
    assert "pushed" in capsys.readouterr().out


def test_default_message_names_the_experiments_and_has_no_attribution(repos):
    remote, work = repos
    write(work, "results/step4_benchmark/a.json")
    push.push_results(work)
    message = sh(remote, "log", "-1", "--format=%B", "work")
    assert message.startswith("results: step4_benchmark (")
    assert not any(w in message.lower() for w in ("claude", "co-authored", "generated"))


def test_nothing_to_commit_is_not_an_error(repos, capsys):
    _, work = repos
    (work / "results").mkdir()
    out = push.push_results(work)
    assert out == {"branch": "work", "committed": False, "pushed": False, "files": []}
    write(work, "results/big.pt", "weights")  # ignored by the project's rules
    assert push.push_results(work)["committed"] is False


def test_dry_run_lists_files_and_commits_nothing(repos):
    remote, work = repos
    write(work, "results/exp/a.json")
    before = sh(work, "rev-parse", "HEAD")
    out = push.push_results(work, dry_run=True)
    assert out["files"] == ["results/exp/a.json"] and not out["committed"]
    assert sh(work, "rev-parse", "HEAD") == before
    assert "results/exp/a.json" not in remote_files(remote)


def test_a_rejected_push_is_rebased_and_retried_without_force(repos, tmp_path):
    remote, work = repos
    other = tmp_path / "other"
    sh(tmp_path, "clone", "-q", "-b", "work", str(remote), str(other))
    write(other, "src.py", "x = 99\n")
    sh(other, "commit", "-q", "-am", "someone else pushed first")
    sh(other, "push", "-q", "origin", "work")
    write(work, "results/exp/a.json")
    out = push.push_results(work, log=lambda *_: None)
    assert out["pushed"]
    assert sh(remote, "show", "work:src.py") == "x = 99"  # their commit survived
    assert "results/exp/a.json" in remote_files(remote)
    assert sh(remote, "log", "--format=%s", "work").splitlines()[1] == ("someone else pushed first")


def test_a_conflicting_rebase_is_aborted_and_reported(repos, tmp_path):
    remote, work = repos
    other = tmp_path / "other"
    sh(tmp_path, "clone", "-q", "-b", "work", str(remote), str(other))
    write(other, "results/exp/a.json", '{"theirs": 1}\n')
    sh(other, "add", "-A")
    sh(other, "commit", "-q", "-m", "their results")
    sh(other, "push", "-q", "origin", "work")
    write(work, "results/exp/a.json", '{"ours": 1}\n')
    with pytest.raises(push.PushError, match="conflict"):
        push.push_results(work, log=lambda *_: None)
    assert sh(work, "status", "--porcelain", "--untracked-files=no") == ""  # no rebase left open
    assert "theirs" in sh(remote, "show", "work:results/exp/a.json")  # remote untouched


# --- refusals --------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "rel, text, kwargs, message",
    [
        ("results/e/model.bin", "x", {}, "not a lightweight results format"),
        ("results/e/archive.zip", "x", {}, "not a lightweight results format"),
        ("artifacts/cache/rdkit_strain/weights.pt", "x", {}, "not a compact artifact format"),
        ("artifacts/snapshots/kaggle.json", "{}", {}, "looks like a secret"),
        ("results/e/token_list.csv", "a,b\n", {}, "looks like a secret"),
    ],
)
def test_unsafe_files_abort_before_anything_is_committed(repos, rel, text, kwargs, message):
    remote, work = repos
    write(work, "results/e/ok.json")
    write(work, rel, text)
    before = sh(work, "rev-parse", "HEAD")
    # a .gitignore rule may already keep the file out; then there is nothing unsafe to refuse
    ignored = subprocess.run(["git", "check-ignore", "-q", rel], cwd=work).returncode == 0
    if ignored:
        assert push.push_results(work, log=lambda *_: None)["pushed"]
        assert rel not in remote_files(remote)
        return
    with pytest.raises(push.PushError, match=message):
        push.push_results(work, **kwargs)
    assert sh(work, "rev-parse", "HEAD") == before and "results/e/ok.json" not in remote_files(
        remote
    )


def test_a_file_that_contains_the_token_is_refused(repos, monkeypatch):
    _, work = repos
    monkeypatch.setenv("GITHUB_TOKEN", TOKEN)
    write(work, "results/e/log.txt", f"curl -H 'Authorization: {TOKEN}'\n")
    with pytest.raises(push.PushError, match="contains the GitHub token") as caught:
        push.push_results(work)
    assert TOKEN not in str(caught.value)
    encoded = push.token_forms(TOKEN)[1]
    write(work, "results/e/log.txt", f"header {encoded}\n")
    with pytest.raises(push.PushError, match="contains the GitHub token"):
        push.push_results(work)


@pytest.mark.parametrize(
    "rel, ok",
    [
        ("results/paper/table.tex", True),
        ("results/paper/fig.pdf", True),
        ("results/e/model.bin", False),
        ("artifacts/cache/mace/shards/shard_a/p@1/part-1.jsonl", True),
        ("artifacts/cache/mace/shards/shard_a/p@1/part-1.parquet", False),
        ("artifacts/snapshots/clintox.csv.gz", True),
        ("artifacts/cache/mace/weights.pt", False),
        ("artifacts/snapshots/x.tex", False),
    ],
)
def test_format_rules_per_folder(rel, ok):
    assert (push.format_problem(rel, "artifacts") is None) is ok


def test_an_oversize_file_is_skipped_with_a_warning_and_the_rest_is_pushed(repos):
    # Until the owner asked for it the old rule aborted the whole push on one big file; now a file
    # above the per-file limit is left out (loudly) so one huge shard cannot block the results.
    remote, work = repos
    write(work, "results/e/ok.json")
    write(work, "results/e/big.json", "x" * 2000)
    write(work, "artifacts/cache/rdkit_strain/shards/shard_a/p@1/part-0.jsonl", "y" * 2000)
    lines: list[str] = []
    out = push.push_results(work, max_file_bytes=1000, log=lines.append)
    assert out["pushed"]
    on_remote = remote_files(remote)
    assert "results/e/ok.json" in on_remote
    assert "results/e/big.json" not in on_remote
    assert not any(f.startswith("artifacts/") for f in on_remote)
    assert set(out["skipped"]) == {
        "results/e/big.json",
        "artifacts/cache/rdkit_strain/shards/shard_a/p@1/part-0.jsonl",
    }
    warnings = [line for line in lines if line.startswith("warning: skipped")]
    assert len(warnings) == 2 and all("exceeds" in w for w in warnings)


def test_when_every_changed_file_is_oversize_nothing_is_committed(repos):
    remote, work = repos
    write(work, "results/e/big.json", "x" * 2000)
    before = sh(work, "rev-parse", "HEAD")
    out = push.push_results(work, max_file_bytes=1000, log=lambda *_: None)
    assert not out["committed"] and not out["pushed"]
    assert sh(work, "rev-parse", "HEAD") == before


def test_results_and_the_compact_cache_are_pushed_together(repos):
    remote, work = repos
    write(work, "results/e/benchmark.json")
    shard = "artifacts/cache/mace/shards/shard_step4/prov@abc/part-1.jsonl"
    write(work, shard, '{"key": "CCO", "features": {"mace.energy": 1.0}}\n')
    write(work, "artifacts/snapshots/clintox.csv", "smiles,CT_TOX\nCCO,0\n")
    write(work, "artifacts/cache/mace/shards/shard_step4/prov@abc/manifest.json")
    out = push.push_results(work, log=lambda *_: None)
    assert out["pushed"]
    on_remote = remote_files(remote)
    assert {"results/e/benchmark.json", shard, "artifacts/snapshots/clintox.csv"} <= on_remote
    assert sh(remote, "log", "-1", "--format=%s", "work").endswith("UTC)")
    assert "artifacts" in sh(remote, "log", "-1", "--format=%s", "work")


def test_artifacts_can_be_left_out(repos):
    remote, work = repos
    write(work, "results/e/a.json")
    write(work, "artifacts/snapshots/clintox.csv", "smiles\nCCO\n")
    out = push.push_results(work, artifacts=None, log=lambda *_: None)
    assert out["pushed"]
    assert remote_files(remote) >= {"results/e/a.json"}
    assert "artifacts/snapshots/clintox.csv" not in remote_files(remote)


def test_a_deleted_tracked_file_is_pushed_as_a_deletion(repos):
    remote, work = repos
    write(work, "results/e/a.json")
    write(work, "results/e/b.json")
    push.push_results(work, log=lambda *_: None)
    (work / "results/e/b.json").unlink()
    out = push.push_results(work, log=lambda *_: None)
    assert out["pushed"]
    assert "results/e/b.json" not in remote_files(remote)


def test_the_total_size_is_limited(repos):
    _, work = repos
    for i in range(3):
        write(work, f"results/e/{i}.json", "x" * 400)
    with pytest.raises(push.PushError, match="total .* exceeds"):
        push.push_results(work, max_total_bytes=1000)


def test_a_detached_head_is_refused(repos):
    _, work = repos
    sh(work, "checkout", "-q", "--detach")
    write(work, "results/e/a.json")
    with pytest.raises(push.PushError, match="detached"):
        push.push_results(work)


def test_a_missing_results_directory_is_refused(repos):
    _, work = repos
    with pytest.raises(push.PushError, match="does not exist"):
        push.push_results(work)


def test_commits_need_an_identity_and_say_how_to_set_one(repos, monkeypatch):
    _, work = repos
    for key in ("GIT_AUTHOR_NAME", "GIT_AUTHOR_EMAIL", "GIT_COMMITTER_NAME", "GIT_COMMITTER_EMAIL"):
        monkeypatch.delenv(key)
    monkeypatch.setenv("HOME", str(work))  # no global git config
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", str(work / "nonexistent"))
    monkeypatch.setenv("GIT_CONFIG_SYSTEM", str(work / "nonexistent"))
    write(work, "results/e/a.json")
    with pytest.raises(push.PushError, match="no git author"):
        push.push_results(work)
    out = push.push_results(work, author=("Kaggle Runner", "runner@example.com"))
    assert out["pushed"]
    assert sh(work, "log", "-1", "--format=%an <%ae>") == "Kaggle Runner <runner@example.com>"


# --- the token -------------------------------------------------------------------------------


def https_remote(work):
    sh(work, "remote", "set-url", "origin", "https://github.com/example/repo.git")


def test_an_https_remote_needs_the_token_and_the_message_says_where_to_put_it(repos):
    _, work = repos
    https_remote(work)
    write(work, "results/e/a.json")
    with pytest.raises(push.PushError, match="GITHUB_TOKEN is not set.*Secrets"):
        push.push_results(work)


def test_ssh_remotes_are_refused_with_the_reason(repos):
    _, work = repos
    sh(work, "remote", "set-url", "origin", "ssh://git@git.example.org/example/repo.git")
    write(work, "results/e/a.json")
    with pytest.raises(push.PushError, match="SSH"):
        push.push_results(work)


def test_the_token_comes_from_the_environment_or_kaggle_secrets(monkeypatch):
    assert push.get_token({"GITHUB_TOKEN": f"  {TOKEN}\n"}) == TOKEN
    monkeypatch.delenv("GITHUB_TOKEN", raising=False)
    monkeypatch.delitem(sys.modules, "kaggle_secrets", raising=False)
    assert push.get_token({}) is None

    class Client:
        def get_secret(self, label):
            assert label == "GITHUB_TOKEN"
            return TOKEN

    module = types.ModuleType("kaggle_secrets")
    module.UserSecretsClient = Client
    monkeypatch.setitem(sys.modules, "kaggle_secrets", module)
    assert push.get_token({}) == TOKEN

    class Broken:
        def get_secret(self, label):
            raise RuntimeError(f"secret {TOKEN} is not attached")

    module.UserSecretsClient = Broken
    assert push.get_token({}) is None


def test_auth_is_appended_to_git_config_the_environment_already_has():
    """Regression: the entries used to start at index 0, silently replacing settings (proxies,
    URL rewrites) that the environment passes to git the same way."""
    existing = {"GIT_CONFIG_COUNT": "3", "GIT_CONFIG_KEY_0": "a", "GIT_CONFIG_VALUE_0": "b"}
    env = push.auth_env(TOKEN, existing)
    assert env["GIT_CONFIG_COUNT"] == "4"
    assert set(env) == {"GIT_CONFIG_COUNT", "GIT_CONFIG_KEY_3", "GIT_CONFIG_VALUE_3"}
    assert push.auth_env(TOKEN, {"GIT_CONFIG_COUNT": "junk"})["GIT_CONFIG_COUNT"] == "1"


def test_auth_goes_through_git_environment_never_the_command_line_or_config(
    repos, monkeypatch, capsys
):
    remote, work = repos
    monkeypatch.setenv("GITHUB_TOKEN", TOKEN)
    calls = []
    real = subprocess.run

    def spy(cmd, *args, **kwargs):
        calls.append((cmd, kwargs.get("env") or {}))
        return real(cmd, *args, **kwargs)

    monkeypatch.setattr(push.subprocess, "run", spy)
    write(work, "results/e/a.json")
    assert push.push_results(work)["pushed"]  # file remote: auth is skipped, none needed
    assert all(TOKEN not in " ".join(cmd) for cmd, _ in calls)
    env = push.auth_env(TOKEN, {})
    assert env["GIT_CONFIG_KEY_0"] == "http.https://github.com/.extraheader"
    assert TOKEN not in env["GIT_CONFIG_VALUE_0"]  # only its base64 form is in the header
    assert push.token_forms(TOKEN)[1] in env["GIT_CONFIG_VALUE_0"]
    out = capsys.readouterr()
    assert TOKEN not in out.out + out.err
    assert TOKEN not in (work / ".git" / "config").read_text()


def test_https_pushes_hand_git_the_header_only_for_fetch_and_push(repos, monkeypatch):
    _, work = repos
    https_remote(work)
    monkeypatch.setenv("GITHUB_TOKEN", TOKEN)
    seen = {}
    real = subprocess.run

    def fake(cmd, *args, **kwargs):
        env = kwargs.get("env") or {}
        header = push.token_forms(TOKEN)[1]
        carries = any(header in v for k, v in env.items() if k.startswith("GIT_CONFIG_VALUE_"))
        seen.setdefault(cmd[1], []).append(carries)
        if cmd[1] == "push":
            return subprocess.CompletedProcess(cmd, 0, "", "")
        return real(cmd, *args, **kwargs)

    monkeypatch.setattr(push.subprocess, "run", fake)
    write(work, "results/e/a.json")
    push.push_results(work, log=lambda *_: None)
    assert seen["push"] == [True]  # the push authenticates
    assert not any(seen["commit"]) and not any(seen["add"])  # commit hooks never see the token


def test_redaction_removes_the_token_its_header_form_and_url_credentials():
    secrets = push.token_forms(TOKEN)
    text = (
        f"fatal: {TOKEN} bad; header {secrets[1]}; "
        f"remote https://x-access-token:{TOKEN}@github.com/o/r.git"
    )
    clean = push.redact(text, secrets)
    assert TOKEN not in clean and secrets[1] not in clean
    assert "https://***@github.com/o/r.git" in clean
    assert push.redact("https://user:pw@host/x") == "https://***@host/x"


def test_git_errors_are_scrubbed_of_the_token(repos, monkeypatch):
    _, work = repos
    with pytest.raises(push.PushError) as caught:
        push.git(work, "config", "--get-regexp", "[", secrets=[TOKEN])
    assert TOKEN not in str(caught.value)
    err = push.redact(f"fatal: unable to access 'https://x:{TOKEN}@github.com/o/r/'", [TOKEN])
    assert TOKEN not in err


def test_embedded_credentials_in_the_remote_url_produce_a_warning_without_the_url(
    repos, monkeypatch
):
    _, work = repos
    sh(work, "remote", "set-url", "origin", f"https://x-access-token:{TOKEN}@github.com/o/r.git")
    monkeypatch.setenv("GITHUB_TOKEN", TOKEN)
    messages = []
    write(work, "results/e/a.json")
    with pytest.raises(push.PushError):  # no network: the push fails, after the warning
        push.push_results(work, log=messages.append, dry_run=False)
    text = "\n".join(messages)
    assert "embeds credentials" in text and TOKEN not in text


def test_cli_exit_codes_and_scrubbed_errors(repos, capsys, monkeypatch):
    _, work = repos
    assert push.main(["--repo", str(work), "--dry-run"]) == 1  # no results/ yet
    assert capsys.readouterr().err.startswith("error:")
    write(work, "results/e/a.json")
    assert push.main(["--repo", str(work), "--dry-run"]) == 0
    with pytest.raises(SystemExit) as caught:  # argparse rejects a lone --author-name
        push.main(["--repo", str(work), "--author-name", "only name"])
    assert caught.value.code == 2
