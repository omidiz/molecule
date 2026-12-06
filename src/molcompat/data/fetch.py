"""Locate-or-download raw files, with checksums. Stdlib only (works behind Kaggle's proxy)."""

import hashlib
import json
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from molcompat.runtime import cache_dir, data_dir

USER_AGENT = "molcompat-data-fetch"
CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"


class ChecksumError(RuntimeError):
    """A raw file does not match its pinned SHA-256."""


@dataclass(frozen=True)
class RemoteFile:
    """A raw file: where it comes from and (optionally) the SHA-256 it must have."""

    filename: str
    url: str
    sha256: str | None = None


def sha256_of(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def search_dirs() -> list[Path]:
    """Where raw files may already be: the cache, the data dir, and the data dir's sub-folders
    (on Kaggle each attached dataset is a sub-folder of /kaggle/input)."""
    roots = [cache_dir(), data_dir()]
    try:
        roots.extend(sorted(p for p in data_dir().iterdir() if p.is_dir()))
    except OSError:
        pass
    unique: list[Path] = []
    for root in roots:
        if root not in unique:
            unique.append(root)
    return unique


def locate(filename: str) -> Path | None:
    """First existing ``<search dir>/<filename>``, or None."""
    for root in search_dirs():
        candidate = root / filename
        if candidate.is_file():
            return candidate
    return None


def _check(path: Path, expected: str | None) -> None:
    if expected is not None and (actual := sha256_of(path)) != expected:
        raise ChecksumError(
            f"{path} has sha256 {actual}, expected {expected}. The file is corrupted or the "
            "upstream data changed; delete it to re-download, or update the pinned checksum."
        )


def _offline_hint(what: str, exc: Exception) -> RuntimeError:
    return RuntimeError(
        f"could not download {what}: {exc}. Offline? Put the file in {data_dir()} (on Kaggle: "
        f"attach it as a Dataset) or in {cache_dir()}, or enable Internet access."
    )


def download(url: str, dest: Path, *, timeout: float = 120) -> Path:
    """Download ``url`` to ``dest`` atomically (via a ``.part`` file)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response, part.open("wb") as out:
            for block in iter(lambda: response.read(1 << 20), b""):
                out.write(block)
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        part.unlink(missing_ok=True)
        raise _offline_hint(url, exc) from exc
    part.replace(dest)
    return dest


def fetch(remote: RemoteFile, *, verify: bool = True) -> Path:
    """Return a local copy of ``remote``: an existing one if found, else download to the cache."""
    path = locate(remote.filename)
    downloaded = path is None
    if path is None:
        path = download(remote.url, cache_dir() / remote.filename)
    if verify:
        try:
            _check(path, remote.sha256)
        except ChecksumError:
            if downloaded:
                path.unlink(missing_ok=True)  # never leave a bad file where `locate` finds it
            raise
    return path


# --- ChEMBL approved drugs ------------------------------------------------------------------

CHEMBL_APPROVED_FILE = "chembl_approved_small_molecules.json"
_CHEMBL_FIELDS = (
    "molecule_chembl_id,pref_name,max_phase,first_approval,withdrawn_flag,natural_product,"
    "molecule_structures"
)


def _get_json(url: str, timeout: float) -> dict:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return json.load(response)
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise _offline_hint(url, exc) from exc


def _chembl_sort_key(record: dict) -> tuple[int, str]:
    chembl_id = record["molecule_chembl_id"]
    digits = chembl_id.removeprefix("CHEMBL")
    return (int(digits) if digits.isdigit() else 1 << 62, chembl_id)


def fetch_chembl_approved(dest: str | Path, *, page_size: int = 1000, timeout: float = 120) -> Path:
    """Snapshot ChEMBL's approved (max_phase = 4) small molecules into a compact JSON file.

    The file keeps only the fields the loader uses, sorted by ChEMBL id (deterministic), and
    records the ChEMBL release. ChEMBL is updated regularly, so keep the snapshot (e.g. as a
    Kaggle Dataset) if you need exactly reproducible results.
    """
    dest = Path(dest)
    version = _get_json(f"{CHEMBL_API}/status.json", timeout).get("chembl_db_version", "unknown")
    query = urllib.parse.urlencode(
        {"max_phase": 4, "molecule_type": "Small molecule", "only": _CHEMBL_FIELDS}, safe=","
    )
    url: str | None = f"{CHEMBL_API}/molecule.json?{query}&limit={page_size}&offset=0"
    molecules: list[dict] = []
    expected = None
    while url:
        page = _get_json(url, timeout)
        expected = page["page_meta"]["total_count"]
        for m in page["molecules"]:
            structures = m.get("molecule_structures") or {}
            molecules.append(
                {
                    "molecule_chembl_id": m["molecule_chembl_id"],
                    "pref_name": m.get("pref_name"),
                    "max_phase": m.get("max_phase"),
                    "first_approval": m.get("first_approval"),
                    "withdrawn_flag": m.get("withdrawn_flag"),
                    "natural_product": m.get("natural_product"),
                    "canonical_smiles": structures.get("canonical_smiles"),
                }
            )
        nxt = page["page_meta"].get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
    if expected is not None and len(molecules) != expected:
        raise RuntimeError(f"ChEMBL returned {len(molecules)} molecules, expected {expected}")
    molecules.sort(key=_chembl_sort_key)
    payload = {
        "chembl_db_version": version,
        "query": "max_phase=4, molecule_type=Small molecule",
        "molecules": molecules,
    }
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    part.write_text(json.dumps(payload, indent=0, sort_keys=True))
    part.replace(dest)
    return dest
