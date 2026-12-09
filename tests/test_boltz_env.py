import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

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
    command = be.ensure_boltz_env(venv, version=(3, 12), run=fake_run(calls), emit=messages.append)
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
    assert be.ensure_boltz_env(
        venv, version=(3, 13), run=fake_run(calls), emit=lambda m: None
    ) == str(venv / "bin" / "boltz")
    assert calls == []


def test_the_running_environment_is_never_used_for_boltz(tmp_path):
    with pytest.raises(be.BoltzEnvError, match="environment this notebook runs in"):
        be.ensure_boltz_env(sys.prefix, version=(3, 12), run=fake_run([]), emit=lambda m: None)
    assert be.is_current_environment(sys.prefix) and not be.is_current_environment(tmp_path)


@pytest.mark.parametrize(
    "fail_on, message", [("venv", "could not create"), ("install", "pip install")]
)
def test_failures_name_the_step_and_show_the_end_of_the_log(tmp_path, fail_on, message):
    with pytest.raises(be.BoltzEnvError, match=message) as caught:
        be.ensure_boltz_env(
            tmp_path / "v",
            version=(3, 12),
            run=fake_run([], fail_on=fail_on),
            emit=lambda m: None,
        )
    assert "last line" in str(caught.value)


def test_an_install_that_leaves_no_executable_is_an_error(tmp_path):
    with pytest.raises(be.BoltzEnvError, match="does not exist"):
        be.ensure_boltz_env(
            tmp_path / "v",
            version=(3, 12),
            run=fake_run([], create_exe=False),
            emit=lambda m: None,
        )


# --- Python 3.13 (Kaggle): boltz needs <3.13, so the venv is built on 3.12 with uv ---------------


@pytest.mark.parametrize(
    ("version", "supported"),
    [((3, 9), False), ((3, 10), True), ((3, 11), True), ((3, 12), True), ((3, 13), False)],
)
def test_boltz_installs_on_python_3_10_to_3_12_only(version, supported):
    assert be.python_supported(version) is supported
    assert be.python_supported() is (sys.version_info[:2] in {(3, 10), (3, 11), (3, 12)})


def uv_run(calls, *, fail=(), uv_on_path=False):
    """``subprocess.run`` for the uv route: ``uv venv`` makes the directory, ``uv pip install``
    drops the executable into the venv named by ``--python``; ``fail`` lists commands to fail."""

    def run(cmd, **kwargs):
        calls.append(list(cmd))
        text = " ".join(map(str, cmd))
        if any(marker in text for marker in fail):
            return subprocess.CompletedProcess(cmd, 1, "", f"ERROR: {text[-40:]}\nlast line\n")
        if "venv" in cmd:
            venv = Path(cmd[-1])
            (venv / "bin").mkdir(parents=True)
            (venv / "pyvenv.cfg").write_text("version = 3.12\n")
        elif "pip" in cmd and "install" in cmd and "uv" not in cmd[-1:]:
            python = Path(cmd[cmd.index("--python") + 1])
            exe = python.parent / "boltz"
            exe.write_text("#!/bin/sh\n")
            exe.chmod(0o755)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    return run


def test_on_python_3_13_uv_builds_a_3_12_venv_and_installs_boltz_with_the_cuda_extra(tmp_path):
    calls: list[list[str]] = []
    venv = tmp_path / "boltz_venv"
    messages: list[str] = []
    command = be.ensure_boltz_env(
        venv, version=(3, 13), run=uv_run(calls), which=lambda n: None, emit=messages.append
    )
    assert command == str(venv / "bin" / "boltz") and Path(command).is_file()
    install_uv, create, install = calls
    assert install_uv == [sys.executable, "-m", "pip", "install", "-q", "uv"]
    assert create == [sys.executable, "-m", "uv", "venv", "--python", "3.12", str(venv)]
    assert install == [
        sys.executable,
        "-m",
        "uv",
        "pip",
        "install",
        "--python",
        str(venv / "bin" / "python"),
        "-q",
        "boltz[cuda]",
    ]
    assert not any(c[:3] == [sys.executable, "-m", "venv"] for c in calls)  # never `python -m venv`
    assert any("uv, on Python 3.12" in m for m in messages)


def test_an_installed_uv_is_used_as_it_is_and_pip_is_not_asked_for_it(tmp_path):
    calls: list[list[str]] = []
    be.ensure_boltz_env(
        tmp_path / "v",
        version=(3, 13),
        run=uv_run(calls),
        which=lambda n: "/opt/bin/uv" if n == "uv" else None,
        emit=lambda m: None,
    )
    assert calls[0][:4] == ["/opt/bin/uv", "venv", "--python", "3.12"]
    assert all("pip install -q uv" not in " ".join(c) for c in calls)


def test_the_cuda_extra_falls_back_to_plain_boltz(tmp_path):
    calls: list[list[str]] = []
    messages: list[str] = []
    command = be.ensure_boltz_env(
        tmp_path / "v",
        version=(3, 13),
        run=uv_run(calls, fail=("boltz[cuda]",)),
        which=lambda n: None,
        emit=messages.append,
    )
    installs = [c[-1] for c in calls if "pip" in c and "--python" in c]
    assert installs == ["boltz[cuda]", "boltz"] and Path(command).is_file()
    assert any("trying the next" in m for m in messages)


def test_when_neither_install_works_both_errors_are_shown(tmp_path):
    with pytest.raises(be.BoltzEnvError, match="could not install boltz") as caught:
        be.ensure_boltz_env(
            tmp_path / "v",
            version=(3, 13),
            run=uv_run([], fail=("install --python",)),
            which=lambda n: None,
            emit=lambda m: None,
        )
    text = str(caught.value)
    assert "boltz[cuda]" in text and "`uv pip install boltz` failed" in text and "last line" in text


@pytest.mark.parametrize(
    ("fail", "message"),
    [("pip install -q uv", "pip install uv"), ("venv --python", "uv venv --python 3.12")],
)
def test_uv_failures_name_the_step(tmp_path, fail, message):
    with pytest.raises(be.BoltzEnvError, match=message) as caught:
        be.ensure_boltz_env(
            tmp_path / "v",
            version=(3, 13),
            run=uv_run([], fail=(fail,)),
            which=lambda n: None,
            emit=lambda m: None,
        )
    assert "last line" in str(caught.value)


def test_a_half_built_venv_is_replaced_but_a_foreign_directory_never_is(tmp_path):
    half = tmp_path / "half"
    (half / "bin").mkdir(parents=True)
    (half / "pyvenv.cfg").write_text("home = /usr/bin\n")  # a venv whose install died
    (half / "leftover").write_text("x")
    calls: list[list[str]] = []
    command = be.ensure_boltz_env(
        half, version=(3, 13), run=uv_run(calls), which=lambda n: "uv", emit=lambda m: None
    )
    assert Path(command).is_file() and not (half / "leftover").exists()

    foreign = tmp_path / "data"
    foreign.mkdir()
    (foreign / "precious.csv").write_text("x")
    with pytest.raises(be.BoltzEnvError, match="not a virtualenv"):
        be.ensure_boltz_env(
            foreign, version=(3, 13), run=uv_run([]), which=lambda n: "uv", emit=lambda m: None
        )
    assert (foreign / "precious.csv").exists()


def test_a_python_older_than_3_10_also_goes_through_uv(tmp_path):
    calls: list[list[str]] = []
    be.ensure_boltz_env(
        tmp_path / "v", version=(3, 9), run=uv_run(calls), which=lambda n: "uv", emit=lambda m: None
    )
    assert calls[0][:2] == ["uv", "venv"]


def test_the_default_follows_the_running_interpreter(tmp_path, monkeypatch):
    """Without ``version=`` the interpreter decides: a 3.13 runs uv, a 3.12 runs pip."""
    for info, first in (((3, 13, 16), "uv"), ((3, 12, 3), "venv")):
        # a stand-in for the module's own `sys`, so no global interpreter state is touched
        stand_in = SimpleNamespace(
            version_info=info + ("final", 0),
            executable=sys.executable,
            prefix=sys.prefix,
            base_prefix=sys.base_prefix,
        )
        monkeypatch.setattr(be, "sys", stand_in)
        calls: list[list[str]] = []
        be.ensure_boltz_env(
            tmp_path / f"v{info[1]}",
            run=uv_run(calls) if first == "uv" else fake_run(calls),
            which=lambda n: "uv",
            emit=lambda m: None,
        )
        assert first in calls[0]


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
