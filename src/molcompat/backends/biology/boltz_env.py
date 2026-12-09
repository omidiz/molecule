"""An isolated virtualenv for Boltz-2, so that ``boltz`` never touches the notebook's packages.

Boltz pins ``numpy<2``, ``scipy==1.13.1`` and ``pytorch-lightning==2.5.0`` (checked against boltz
2.0.3), while the rest of molcompat runs on whatever numpy / scipy / torch / mace-torch the
Kaggle image ships. ``pip install boltz`` into the notebook would downgrade them under a running
session. ``ensure_boltz_env`` therefore creates (once) a venv of its own, installs ``boltz``
there with THAT venv's pip, and returns the path of its ``boltz`` executable for
``Boltz2Backend(command=...)``. The main environment is never modified, and a venv directory
that IS the running environment is refused.
"""

import os
import shutil
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

DEFAULT_VENV = Path("/tmp/boltz_venv")  # noqa: S108  (a throwaway notebook location)
PACKAGE = "boltz"


class BoltzEnvError(RuntimeError):
    """The isolated Boltz environment could not be created or found."""


def venv_executable(venv: str | Path, name: str = PACKAGE) -> Path:
    """Where ``name`` lives inside the venv ``venv`` (``bin/`` or ``Scripts/``)."""
    venv = Path(venv)
    if os.name == "nt":  # pragma: no cover  (Kaggle is Linux)
        return venv / "Scripts" / f"{name}.exe"
    return venv / "bin" / name


def is_current_environment(venv: str | Path) -> bool:
    """Whether ``venv`` is the environment this interpreter runs in."""
    candidates = {Path(sys.prefix).resolve(), Path(sys.base_prefix).resolve()}
    return Path(venv).resolve() in candidates


def _tail(done: subprocess.CompletedProcess, lines: int = 15) -> str:
    text = (done.stderr or "") + (done.stdout or "")
    return "\n".join(text.strip().splitlines()[-lines:])


def ensure_boltz_env(
    venv: str | Path = DEFAULT_VENV,
    *,
    package: str = PACKAGE,
    python: str = sys.executable,
    run: Callable[..., subprocess.CompletedProcess] = subprocess.run,
    emit: Callable[[str], None] = print,
) -> str:
    """The ``boltz`` executable of an isolated venv at ``venv``, creating it if needed.

    Idempotent: an existing venv that already has the executable is reused as it is. The install
    runs ``<venv>/bin/python -m pip install <package>``, so only that venv changes.
    """
    venv = Path(venv)
    if is_current_environment(venv):
        raise BoltzEnvError(
            f"{venv} is the environment this notebook runs in: boltz's numpy<2 / scipy pins "
            "would break it. Use a separate directory (default: /tmp/boltz_venv)."
        )
    exe = venv_executable(venv)
    if exe.is_file():
        emit(f"boltz: reusing the isolated environment at {venv}")
        return str(exe)
    emit(f"boltz: creating an isolated environment at {venv} (this takes a few minutes) ...")
    done = run([python, "-m", "venv", str(venv)], capture_output=True, text=True)
    if done.returncode != 0:
        raise BoltzEnvError(f"could not create the venv {venv}:\n{_tail(done)}")
    inner_python = venv_executable(venv, "python")
    done = run(
        [str(inner_python), "-m", "pip", "install", "-q", package],
        capture_output=True,
        text=True,
    )
    if done.returncode != 0:
        raise BoltzEnvError(f"`pip install {package}` failed in {venv}:\n{_tail(done)}")
    if not exe.is_file():
        raise BoltzEnvError(f"installed {package} but {exe} does not exist")
    emit(f"boltz: installed into {venv}")
    return str(exe)


def resolve_boltz_command(
    command: str | None = None,
    *,
    venv: str | Path | None = None,
    auto_venv: bool = False,
    which: Callable[[str], str | None] = shutil.which,
    ensure: Callable[..., str] = ensure_boltz_env,
    emit: Callable[[str], None] = print,
) -> str:
    """The ``boltz`` command to hand to the backend, in order of preference:

    1. ``command`` exactly as given (an explicit choice is never second-guessed);
    2. an isolated venv: ``venv`` when given, or the default one when ``auto_venv``;
    3. a ``boltz`` on PATH, but only if it is NOT in the running interpreter's own environment.

    Raises ``BoltzEnvError`` with the way out when none applies.
    """
    if command:
        return command
    if venv is not None or auto_venv:
        return ensure(venv if venv is not None else DEFAULT_VENV, emit=emit)
    found = which(PACKAGE)
    if found:
        if Path(found).resolve().parent == Path(sys.executable).resolve().parent:
            raise BoltzEnvError(
                f"`boltz` at {found} lives in the notebook's own environment, where its numpy<2 "
                "pin conflicts with numpy>=2 and mace-torch. Pass --boltz-cmd /path/to/boltz of "
                "an isolated venv, or --boltz-venv DIR to create one."
            )
        return found
    raise BoltzEnvError(
        "no Boltz-2 executable: pass --boltz-cmd /path/to/boltz (a separate virtualenv), or "
        "--boltz-venv DIR / --auto-venv to create an isolated one (needs Internet)."
    )
