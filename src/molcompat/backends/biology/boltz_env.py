"""An isolated virtualenv for Boltz-2, so that ``boltz`` never touches the notebook's packages.

Boltz pins ``numpy<2``, ``scipy==1.13.1`` and ``pytorch-lightning==2.5.0`` (checked against boltz
2.0.3), while the rest of molcompat runs on whatever numpy / scipy / torch / mace-torch the
Kaggle image ships. ``pip install boltz`` into the notebook would downgrade them under a running
session. ``ensure_boltz_env`` therefore creates (once) a venv of its own, installs ``boltz``
there with THAT venv's pip, and returns the path of its ``boltz`` executable for
``Boltz2Backend(command=...)``. The main environment is never modified, and a venv directory
that IS the running environment is refused.

Python version: ``boltz`` declares ``Requires-Python: >=3.10,<3.13`` (PyPI metadata of 2.x), while
Kaggle's image runs Python 3.13, where ``python -m venv`` + ``pip install boltz`` fails at once.
``ensure_boltz_env`` therefore uses the running interpreter only when it is 3.10-3.12; otherwise it
installs ``uv`` (``pip install -q uv``: one small package, nothing that Kaggle pins), lets
``uv venv --python 3.12`` build the venv on a Python 3.12 (uv fetches one when the machine has
none) and installs ``boltz[cuda]`` (the cuequivariance kernels for Ampere and newer; plain
``boltz`` when that fails) with ``uv pip install --python <venv>/bin/python``.
"""

import os
import shutil
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

DEFAULT_VENV = Path("/tmp/boltz_venv")  # noqa: S108  (a throwaway notebook location)
PACKAGE = "boltz"
#: ``Requires-Python: >=3.10,<3.13`` of boltz 2.x (the interpreter versions it installs on).
SUPPORTED_PYTHON = ((3, 10), (3, 12))
#: The Python the uv-built venv uses when the running interpreter is not in that range.
UV_PYTHON = "3.12"
#: Install candidates, in order: with the CUDA kernels extra (cuequivariance, Ampere+), then plain.
UV_PACKAGES = (f"{PACKAGE}[cuda]", PACKAGE)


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


def python_supported(version: tuple[int, int] | None = None) -> bool:
    """Whether boltz installs on Python ``version`` (default: this interpreter's)."""
    major_minor = tuple(version) if version is not None else tuple(sys.version_info[:2])
    low, high = SUPPORTED_PYTHON
    return low <= major_minor[:2] <= high


def ensure_uv(
    *,
    python: str = sys.executable,
    run: Callable[..., subprocess.CompletedProcess] = subprocess.run,
    which: Callable[[str], str | None] = shutil.which,
    emit: Callable[[str], None] = print,
) -> list[str]:
    """The command that runs ``uv``: the one on PATH, else ``python -m uv`` after
    ``pip install -q uv`` (a standalone tool: it adds one package and changes no other)."""
    found = which("uv")
    if found:
        return [found]
    emit("boltz: installing uv (to build a Python 3.12 environment) ...")
    done = run([python, "-m", "pip", "install", "-q", "uv"], capture_output=True, text=True)
    if done.returncode != 0:
        raise BoltzEnvError(f"`pip install uv` failed:\n{_tail(done)}")
    return [python, "-m", "uv"]


def _clear_half_built(venv: Path) -> None:
    """A previous attempt that died before installing boltz leaves a venv without the executable;
    remove exactly that (a directory with ``pyvenv.cfg``), never anything else."""
    if not venv.exists():
        return
    if not (venv / "pyvenv.cfg").is_file():
        raise BoltzEnvError(
            f"{venv} exists and is not a virtualenv: pick another directory (--boltz-venv)."
        )
    shutil.rmtree(venv)


def _create_with_pip(venv: Path, *, package: str, python: str, run, emit) -> None:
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


def _create_with_uv(venv: Path, *, python: str, run, which, emit, packages) -> None:
    uv = ensure_uv(python=python, run=run, which=which, emit=emit)
    done = run([*uv, "venv", "--python", UV_PYTHON, str(venv)], capture_output=True, text=True)
    if done.returncode != 0:
        raise BoltzEnvError(
            f"`uv venv --python {UV_PYTHON}` failed for {venv} (uv downloads a Python "
            f"{UV_PYTHON} when the machine has none, so it needs Internet):\n{_tail(done)}"
        )
    inner_python = venv_executable(venv, "python")
    errors = []
    for package in packages:
        done = run(
            [*uv, "pip", "install", "--python", str(inner_python), "-q", package],
            capture_output=True,
            text=True,
        )
        if done.returncode == 0:
            emit(f"boltz: installed {package}")
            return
        errors.append(f"`uv pip install {package}` failed:\n{_tail(done)}")
        emit(
            f"boltz: {errors[-1].splitlines()[0]}"
            + (" (trying the next)" if package != packages[-1] else "")
        )
    raise BoltzEnvError(f"could not install boltz in {venv}:\n" + "\n".join(errors))


def ensure_boltz_env(
    venv: str | Path = DEFAULT_VENV,
    *,
    package: str = PACKAGE,
    python: str = sys.executable,
    version: tuple[int, int] | None = None,
    run: Callable[..., subprocess.CompletedProcess] = subprocess.run,
    which: Callable[[str], str | None] = shutil.which,
    emit: Callable[[str], None] = print,
) -> str:
    """The ``boltz`` executable of an isolated venv at ``venv``, creating it if needed.

    Idempotent: an existing venv that already has the executable is reused as it is. Only that
    venv changes. On Python 3.10-3.12 (``version``: this interpreter's) the install runs
    ``<venv>/bin/python -m pip install <package>``; on anything else (Kaggle's Python 3.13) the
    venv is built on a Python 3.12 with ``uv`` (see the module docstring).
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
    use_pip = python_supported(version)
    how = "this interpreter" if use_pip else f"uv, on Python {UV_PYTHON}"
    emit(f"boltz: creating an isolated environment at {venv} with {how} (a few minutes) ...")
    _clear_half_built(venv)
    if use_pip:
        _create_with_pip(venv, package=package, python=python, run=run, emit=emit)
    else:
        packages = UV_PACKAGES if package == PACKAGE else (package,)
        _create_with_uv(venv, python=python, run=run, which=which, emit=emit, packages=packages)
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
