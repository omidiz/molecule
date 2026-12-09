import subprocess
import sys
from pathlib import Path

import pytest

from molcompat.backends.biology import boltz_env as be


def fake_run(calls, *, fail_on=None, create_exe=True):
    """A ``subprocess.run`` stand-in: ``python -m venv`` makes the directory, ``pip install``
    drops the executable in it."""

    def run(cmd, **kwargs):
        calls.append(list(cmd))
        if fail_on and fail_on in cmd:
            return subprocess.CompletedProcess(cmd, 1, "", "ERROR: boom\nlast line\n")
        if "venv" in cmd:
            Path(cmd[-1], "bin").mkdir(parents=True)
        elif "install" in cmd and create_exe:
            exe = Path(cmd[0]).parent / "boltz"
            exe.write_text("#!/bin/sh\n")
            exe.chmod(0o755)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    return run


def test_a_missing_venv_is_created_and_boltz_is_installed_with_the_venvs_own_pip(tmp_path):
    calls: list[list[str]] = []
    venv = tmp_path / "boltz_venv"
    messages: list[str] = []
    command = be.ensure_boltz_env(venv, run=fake_run(calls), emit=messages.append)
    assert command == str(venv / "bin" / "boltz") and Path(command).is_file()
    create, install = calls
    assert create == [sys.executable, "-m", "venv", str(venv)]
    # the install runs the VENV's python, never the notebook's
    assert install[0] == str(venv / "bin" / "python") and install[1:] == [
        "-m",
        "pip",
        "install",
        "-q",
        "boltz",
    ]
    assert sys.executable not in install
    assert any("creating" in m for m in messages) and any("installed" in m for m in messages)


def test_an_existing_venv_is_reused_without_running_anything(tmp_path):
    venv = tmp_path / "v"
    (venv / "bin").mkdir(parents=True)
    (venv / "bin" / "boltz").write_text("#!/bin/sh\n")
    calls: list[list[str]] = []
    assert be.ensure_boltz_env(venv, run=fake_run(calls), emit=lambda m: None) == str(
        venv / "bin" / "boltz"
    )
    assert calls == []


def test_the_running_environment_is_never_used_for_boltz(tmp_path):
    with pytest.raises(be.BoltzEnvError, match="environment this notebook runs in"):
        be.ensure_boltz_env(sys.prefix, run=fake_run([]), emit=lambda m: None)
    assert be.is_current_environment(sys.prefix) and not be.is_current_environment(tmp_path)


@pytest.mark.parametrize(
    "fail_on, message", [("venv", "could not create"), ("install", "pip install")]
)
def test_failures_name_the_step_and_show_the_end_of_the_log(tmp_path, fail_on, message):
    with pytest.raises(be.BoltzEnvError, match=message) as caught:
        be.ensure_boltz_env(tmp_path / "v", run=fake_run([], fail_on=fail_on), emit=lambda m: None)
    assert "last line" in str(caught.value)


def test_an_install_that_leaves_no_executable_is_an_error(tmp_path):
    with pytest.raises(be.BoltzEnvError, match="does not exist"):
        be.ensure_boltz_env(tmp_path / "v", run=fake_run([], create_exe=False), emit=lambda m: None)


# --- which command to use -----------------------------------------------------------------------


def resolve(**kwargs):
    kwargs.setdefault("emit", lambda m: None)
    return be.resolve_boltz_command(**kwargs)


def test_an_explicit_command_wins_and_is_not_second_guessed():
    assert resolve(
        command="python /tmp/fake_boltz.py", auto_venv=True, which=lambda n: "/x/boltz"
    ) == ("python /tmp/fake_boltz.py")


def test_a_venv_is_created_on_request_and_auto_uses_the_default_location():
    seen = []

    def ensure(venv, emit):
        seen.append(Path(venv))
        return f"{venv}/bin/boltz"

    assert resolve(venv="/tmp/mine", ensure=ensure, which=lambda n: None) == "/tmp/mine/bin/boltz"
    assert (
        resolve(auto_venv=True, ensure=ensure, which=lambda n: None)
        == f"{be.DEFAULT_VENV}/bin/boltz"
    )
    assert seen == [Path("/tmp/mine"), be.DEFAULT_VENV]


def test_a_boltz_on_path_is_used_only_if_it_is_outside_the_notebook_environment(tmp_path):
    other = tmp_path / "elsewhere" / "boltz"
    assert resolve(which=lambda n: str(other)) == str(other)
    own = Path(sys.executable).resolve().parent / "boltz"
    with pytest.raises(be.BoltzEnvError, match="notebook's own environment"):
        resolve(which=lambda n: str(own))


def test_without_any_boltz_the_error_says_how_to_get_one():
    with pytest.raises(be.BoltzEnvError, match="--boltz-cmd") as caught:
        resolve(which=lambda n: None)
    assert "--boltz-venv" in str(caught.value) and "--auto-venv" in str(caught.value)
