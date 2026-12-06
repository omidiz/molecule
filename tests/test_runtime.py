import json
import random
from pathlib import Path

import numpy as np
import pytest

from molcompat import __version__, runtime
from molcompat.cli import main


def test_set_seed_is_reproducible():
    rng = runtime.set_seed(123)
    first = (random.random(), np.random.rand(), rng.random())
    rng = runtime.set_seed(123)
    second = (random.random(), np.random.rand(), rng.random())
    assert first == second


@pytest.mark.parametrize("bad", [-1, 1.5, "7", None])
def test_set_seed_rejects_bad_values(bad):
    with pytest.raises(ValueError):
        runtime.set_seed(bad)


def test_paths_default_to_cwd_off_kaggle(monkeypatch, tmp_path):
    monkeypatch.delenv("KAGGLE_KERNEL_RUN_TYPE", raising=False)
    monkeypatch.delenv(runtime.DATA_DIR_ENV, raising=False)
    monkeypatch.delenv(runtime.OUTPUT_DIR_ENV, raising=False)
    monkeypatch.delenv(runtime.CACHE_DIR_ENV, raising=False)
    monkeypatch.setattr(runtime, "KAGGLE_WORKING", tmp_path / "no-such-dir")
    monkeypatch.chdir(tmp_path)
    assert not runtime.is_kaggle()
    assert runtime.data_dir() == tmp_path / "data"
    assert runtime.output_dir() == tmp_path / "outputs"
    assert runtime.cache_dir() == tmp_path / "data" / "raw"


def test_paths_on_kaggle(monkeypatch):
    monkeypatch.setenv("KAGGLE_KERNEL_RUN_TYPE", "Interactive")
    monkeypatch.delenv(runtime.DATA_DIR_ENV, raising=False)
    monkeypatch.delenv(runtime.OUTPUT_DIR_ENV, raising=False)
    monkeypatch.delenv(runtime.CACHE_DIR_ENV, raising=False)
    assert runtime.is_kaggle()
    assert runtime.data_dir() == Path("/kaggle/input")
    assert runtime.output_dir() == Path("/kaggle/working")
    assert runtime.cache_dir() == Path("/kaggle/working/cache")  # /kaggle/input is read-only


def test_env_vars_override_paths(monkeypatch, tmp_path):
    monkeypatch.setenv(runtime.DATA_DIR_ENV, str(tmp_path / "d"))
    monkeypatch.setenv(runtime.OUTPUT_DIR_ENV, str(tmp_path / "o"))
    monkeypatch.setenv(runtime.CACHE_DIR_ENV, str(tmp_path / "c"))
    assert runtime.data_dir() == tmp_path / "d"
    assert runtime.output_dir() == tmp_path / "o"
    assert runtime.cache_dir() == tmp_path / "c"


def test_cli_env_prints_json(capsys):
    assert main(["env"]) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["molcompat"] == __version__
    expected = {"python", "on_kaggle", "data_dir", "output_dir", "cache_dir", "rdkit", "torch"}
    assert expected <= set(info)


def test_cli_version(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert __version__ in capsys.readouterr().out
