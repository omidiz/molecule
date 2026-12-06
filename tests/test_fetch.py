import hashlib
import json

import pytest

from molcompat.data import fetch as F
from molcompat.data.fetch import ChecksumError, RemoteFile, fetch, locate, search_dirs, sha256_of

PAYLOAD = b"smiles,label\nCCO,1\n"
SHA = hashlib.sha256(PAYLOAD).hexdigest()


@pytest.fixture
def dirs(tmp_path, monkeypatch):
    cache, data = tmp_path / "cache", tmp_path / "data"
    cache.mkdir()
    data.mkdir()
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(cache))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(data))
    monkeypatch.delenv("KAGGLE_KERNEL_RUN_TYPE", raising=False)
    return cache, data


@pytest.fixture
def remote(tmp_path):
    source = tmp_path / "upstream" / "raw.csv"
    source.parent.mkdir()
    source.write_bytes(PAYLOAD)
    return RemoteFile("raw.csv", source.as_uri(), SHA), source


def test_locate_searches_cache_data_and_kaggle_style_subfolders(dirs):
    cache, data = dirs
    assert locate("raw.csv") is None
    (data / "some-kaggle-dataset").mkdir()
    nested = data / "some-kaggle-dataset" / "raw.csv"  # /kaggle/input/<dataset>/<file>
    nested.write_bytes(b"x")
    assert locate("raw.csv") == nested
    (data / "raw.csv").write_bytes(b"x")
    assert locate("raw.csv") == data / "raw.csv"
    (cache / "raw.csv").write_bytes(b"x")
    assert locate("raw.csv") == cache / "raw.csv"  # the cache wins
    assert search_dirs()[:2] == [cache, data]


def test_fetch_downloads_once_then_reuses_the_cache(dirs, remote):
    cache, _ = dirs
    rf, source = remote
    path = fetch(rf)
    assert path == cache / "raw.csv" and path.read_bytes() == PAYLOAD
    source.unlink()  # upstream gone: a second fetch must not need the network
    assert fetch(rf) == path
    assert not list(cache.glob("*.part"))


def test_fetch_prefers_an_existing_local_copy(dirs, remote):
    cache, data = dirs
    rf, source = remote
    (data / "raw.csv").write_bytes(PAYLOAD)
    source.unlink()
    assert fetch(rf) == data / "raw.csv"  # e.g. an attached Kaggle Dataset; no download
    assert not (cache / "raw.csv").exists()


def test_checksum_mismatch_on_download_raises_and_cleans_up(dirs, remote):
    cache, _ = dirs
    rf, _ = remote
    with pytest.raises(ChecksumError, match="expected"):
        fetch(RemoteFile(rf.filename, rf.url, sha256="0" * 64))
    assert not (cache / "raw.csv").exists()  # a bad file must not be found next time


def test_checksum_mismatch_on_existing_file_keeps_it(dirs, remote):
    _, data = dirs
    rf, _ = remote
    (data / "raw.csv").write_bytes(b"tampered")
    with pytest.raises(ChecksumError):
        fetch(rf)
    assert (data / "raw.csv").read_bytes() == b"tampered"  # we never delete user files
    assert fetch(rf, verify=False) == data / "raw.csv"


def test_unpinned_files_are_not_verified(dirs, remote):
    rf, _ = remote
    assert fetch(RemoteFile(rf.filename, rf.url, sha256=None)).read_bytes() == PAYLOAD


def test_offline_download_gives_actionable_error(dirs, tmp_path):
    cache, data = dirs
    with pytest.raises(RuntimeError, match=r"Offline\?.*Kaggle"):
        fetch(RemoteFile("raw.csv", (tmp_path / "missing.csv").as_uri()))
    assert not list(cache.iterdir())  # no partial file left behind
    assert str(data) in str(
        pytest.raises(RuntimeError, fetch, RemoteFile("r", "file:///nope")).value
    )


def test_sha256_of_matches_hashlib(tmp_path):
    p = tmp_path / "f"
    p.write_bytes(PAYLOAD)
    assert sha256_of(p) == SHA


# --- ChEMBL snapshot (API faked) ------------------------------------------------------------


def fake_chembl(monkeypatch, *, total=3, urls=None):
    def molecule(chembl_id, smiles, **extra):
        structures = {"canonical_smiles": smiles, "molfile": "ignored"} if smiles else None
        return {
            "molecule_chembl_id": chembl_id,
            "pref_name": chembl_id.title(),
            "max_phase": "4.0",
            "first_approval": 1990,
            "withdrawn_flag": False,
            "natural_product": 0,
            "molecule_structures": structures,
            "cross_references": ["dropped"],
            **extra,
        }

    pages = {
        "offset=0": {
            "page_meta": {"total_count": total, "next": "/chembl/api/data/molecule.json?offset=2"},
            "molecules": [molecule("CHEMBL10", "CCO"), molecule("CHEMBL2", "CCN")],
        },
        "offset=2": {
            "page_meta": {"total_count": total, "next": None},
            "molecules": [molecule("CHEMBL1", None)],
        },
    }

    def get_json(url, timeout):
        if urls is not None:
            urls.append(url)
        if url.endswith("status.json"):
            return {"chembl_db_version": "ChEMBL_99"}
        return pages["offset=2" if "offset=2" in url else "offset=0"]

    monkeypatch.setattr(F, "_get_json", get_json)


def test_chembl_snapshot_paginates_sorts_and_reduces(tmp_path, monkeypatch):
    urls: list[str] = []
    fake_chembl(monkeypatch, urls=urls)
    path = F.fetch_chembl_approved(tmp_path / "snap.json", page_size=2)
    payload = json.loads(path.read_text())
    assert payload["chembl_db_version"] == "ChEMBL_99"
    assert [m["molecule_chembl_id"] for m in payload["molecules"]] == [
        "CHEMBL1",
        "CHEMBL2",
        "CHEMBL10",
    ]
    assert payload["molecules"][0]["canonical_smiles"] is None  # structure-less entries are kept
    assert set(payload["molecules"][1]) == {
        "molecule_chembl_id", "pref_name", "max_phase", "first_approval",
        "withdrawn_flag", "natural_product", "canonical_smiles",
    }  # fmt: skip
    query = next(u for u in urls if "molecule.json?max_phase" in u)
    assert "max_phase=4" in query and "limit=2" in query and "Small+molecule" in query
    assert not list(tmp_path.glob("*.part"))


def test_chembl_snapshot_detects_truncated_results(tmp_path, monkeypatch):
    fake_chembl(monkeypatch, total=99)
    with pytest.raises(RuntimeError, match="expected 99"):
        F.fetch_chembl_approved(tmp_path / "snap.json")
    assert not (tmp_path / "snap.json").exists()
