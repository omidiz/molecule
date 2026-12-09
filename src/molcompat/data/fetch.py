"""Locate-or-download raw files, with checksums. Stdlib only (works behind Kaggle's proxy)."""

import hashlib
import http.client
import json
import logging
import random
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import TypeVar

from molcompat.runtime import attached_roots, cache_dir, data_dir

USER_AGENT = "molcompat-data-fetch"
CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"

log = logging.getLogger(__name__)
T = TypeVar("T")

#: Network failures that are worth another try: a server hiccup (any 5xx), rate limiting (429),
#: a request that timed out (408/425) and every connection-level error. Anything else (404,
#: 403, a missing local file) will fail the same way again and is raised at once.
TRANSIENT_STATUS = frozenset({408, 425, 429})
RETRIES = 5  # retries after the first attempt
BACKOFF_BASE = 2.0  # seconds; the wait before retry k is about BACKOFF_BASE * 2**k, jittered
BACKOFF_MAX = 60.0
#: A persistent server-error storm (ChEMBL answering HTTP 500 for minutes) outlasts the per-request
#: retries above, so a paginated listing retries a failed page in OUTER rounds with a much longer
#: wait (about OUTER_BACKOFF_BASE * 2**k seconds, capped), asking for smaller pages as it goes.
OUTER_RETRIES = 6
OUTER_BACKOFF_BASE = 30.0
OUTER_BACKOFF_MAX = 600.0
MIN_PAGE_SIZE = 50
_sleep: Callable[[float], None] = time.sleep  # replaced in tests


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


#: Where, inside an attached input, a run's dataset snapshots may sit: its root (a Dataset made of
#: the files), ``cache/`` (another notebook's ``/kaggle/working/cache``, where the loaders wrote
#: their downloads) and the layouts of this repository's own ``artifacts/``.
MOUNT_SNAPSHOT_SUBDIRS = ("", "cache", "snapshots", "artifacts/snapshots")


def search_dirs() -> list[Path]:
    """Where raw files may already be: the cache, the data dir, and every attached input
    (``molcompat.runtime.attached_roots``: ``/kaggle/input/<slug>/``, a Dataset at
    ``/kaggle/input/datasets/<user>/<slug>/``, another notebook's output at
    ``/kaggle/input/notebooks/<user>/<slug>/``, ``$MOLCOMPAT_ATTACHED_CACHES``) together with the
    folders of each where snapshots sit (``MOUNT_SNAPSHOT_SUBDIRS``). Existing folders only."""
    roots = [cache_dir(), data_dir()]
    for mount in attached_roots():
        roots += [mount / sub if sub else mount for sub in MOUNT_SNAPSHOT_SUBDIRS]
    unique: list[Path] = []
    for root in roots:
        if root not in unique and (root in (cache_dir(), data_dir()) or root.is_dir()):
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


def _offline_hint(what: str, exc: Exception, attempts: int = 1) -> RuntimeError:
    tried = f" (after {attempts} attempts)" if attempts > 1 else ""
    return RuntimeError(
        f"could not download {what}{tried}: {exc}. Offline? Put the file in {data_dir()} (on "
        f"Kaggle: attach it as a Dataset) or in {cache_dir()}, or enable Internet access."
    )


def is_transient(exc: BaseException, url: str) -> bool:
    """Whether retrying ``url`` after ``exc`` can succeed (see ``TRANSIENT_STATUS``)."""
    if not url.lower().startswith(("http://", "https://")):
        return False  # file:// and friends: a failure there is not a hiccup
    if isinstance(exc, urllib.error.HTTPError):
        return exc.code >= 500 or exc.code in TRANSIENT_STATUS
    return isinstance(exc, urllib.error.URLError | OSError | http.client.HTTPException)


def _retry_after(exc: BaseException) -> float | None:
    headers = getattr(exc, "headers", None)
    value = headers.get("Retry-After") if headers is not None else None
    try:
        return max(0.0, float(value)) if value is not None else None
    except ValueError:  # an HTTP-date: fall back to the backoff
        return None


def with_retries(
    operation: Callable[[], T],
    url: str,
    *,
    retries: int | None = None,
    base_delay: float | None = None,
    max_delay: float | None = None,
) -> T:
    """Run ``operation`` (one complete request: open AND read), retrying transient failures.

    The wait before retry ``k`` is ``base_delay * 2**k`` seconds, jittered to 50-100% and capped
    at ``max_delay``; a server's ``Retry-After`` replaces it (also capped). After the last retry,
    or at once for a failure that cannot be transient, a ``RuntimeError`` explains how to supply
    the file offline. The jitter comes from a fixed seed, so a run's waits are reproducible.
    """
    retries = RETRIES if retries is None else retries
    base = BACKOFF_BASE if base_delay is None else base_delay
    cap = BACKOFF_MAX if max_delay is None else max_delay
    rng = random.Random(0)
    attempt = 0
    while True:
        try:
            return operation()
        except (urllib.error.URLError, TimeoutError, OSError, http.client.HTTPException) as exc:
            if attempt >= retries or not is_transient(exc, url):
                raise _offline_hint(url, exc, attempt + 1) from exc
            wait = _retry_after(exc)
            if wait is None:
                wait = base * 2**attempt * rng.uniform(0.5, 1.0)
            wait = min(wait, cap)
            log.warning(
                "transient failure fetching %s (%s); retry %d/%d in %.1fs",
                url,
                exc,
                attempt + 1,
                retries,
                wait,
            )
            _sleep(wait)
            attempt += 1


def download(url: str, dest: Path, *, timeout: float = 120, retries: int | None = None) -> Path:
    """Download ``url`` to ``dest`` atomically (via a ``.part`` file), retrying transient errors
    (a retry restarts the file from the beginning)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})

    def attempt() -> None:
        with urllib.request.urlopen(request, timeout=timeout) as response, part.open("wb") as out:
            for block in iter(lambda: response.read(1 << 20), b""):
                out.write(block)

    try:
        with_retries(attempt, url, retries=retries)
    except RuntimeError:
        part.unlink(missing_ok=True)
        raise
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


def get_json(url: str, timeout: float, *, retries: int | None = None) -> dict:
    """GET ``url`` and parse the JSON body; each call retries transient errors on its own, so a
    server error on one page of a paginated listing does not restart the pages before it."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})

    def attempt() -> dict:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return json.load(response)

    return with_retries(attempt, url, retries=retries)


def _read_progress(path: Path, signature: str) -> tuple[list[dict], int | None]:
    """The records an interrupted paginated fetch already holds (``([], None)`` if none, or if
    the file is for another query). A damaged tail is dropped; whole pages before it are kept."""
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return [], None
    try:
        header = json.loads(lines[0]) if lines else {}
    except ValueError:
        header = {}
    if header.get("signature") != signature:
        path.unlink(missing_ok=True)
        return [], None
    records: list[dict] = []
    total: int | None = None
    for line in lines[1:]:
        try:
            page = json.loads(line)
        except ValueError:
            break  # a write cut short: the pages before it are good
        if page.get("offset") != len(records):
            break
        records.extend(page["records"])
        total = page.get("total", total)
    return records, total


def fetch_pages(
    get: Callable[[str, float], dict],
    url_for: Callable[[int, int], str],
    items_key: str,
    compact: Callable[[dict], dict],
    *,
    noun: str,
    signature: str,
    page_size: int = 1000,
    timeout: float = 120,
    checkpoint: Path | None = None,
    outer_retries: int | None = None,
    outer_base: float | None = None,
    outer_max: float | None = None,
    min_page_size: int | None = None,
) -> list[dict]:
    """All ``compact``-ed records of an offset-paginated ChEMBL listing, resumable and patient.

    ``url_for(offset, limit)`` builds a page URL (the listing must have a stable order, or
    offsets shift); ``get`` fetches one URL and already retries transient errors by itself.
    When a page still fails after that, the failure is a server storm: the listing waits (longer
    each round, ``outer_base * 2**k`` seconds up to ``outer_max``), halves the page size (down to
    ``min_page_size``; it grows back after three clean pages) and asks for the same offset again,
    up to ``outer_retries`` rounds. Failures that cannot be transient (404, 403) are raised at once.

    With a ``checkpoint`` file every page is appended as it arrives, so a run that dies (or gives
    up) is resumed from the next offset by calling again with the same ``signature`` (the query
    and the ChEMBL release); the file is removed when the listing is complete and checked.
    """
    rounds = OUTER_RETRIES if outer_retries is None else outer_retries
    base = OUTER_BACKOFF_BASE if outer_base is None else outer_base
    cap = OUTER_BACKOFF_MAX if outer_max is None else outer_max
    floor = min(page_size, MIN_PAGE_SIZE if min_page_size is None else min_page_size)
    records: list[dict] = []
    expected: int | None = None
    if checkpoint is not None:
        records, expected = _read_progress(checkpoint, signature)
        if records:
            log.info("resuming %s at offset %d of %s", noun, len(records), expected)
        elif not checkpoint.exists():
            checkpoint.parent.mkdir(parents=True, exist_ok=True)
            checkpoint.write_text(json.dumps({"signature": signature}) + "\n")
    rng = random.Random(0)
    size = page_size
    storms = clean = 0
    finished = expected is not None and len(records) >= expected
    while not finished:
        offset = len(records)
        url = url_for(offset, size)
        try:
            page = get(url, timeout)
        except RuntimeError as exc:
            cause = exc.__cause__
            if cause is None or not is_transient(cause, url) or storms >= rounds:
                kept = f"; {len(records)} {noun} are saved in {checkpoint}" if records else ""
                raise RuntimeError(f"{exc}{kept} (call again to resume)") from exc.__cause__
            storms += 1
            clean = 0
            size = max(floor, size // 2)
            wait = min(base * 2 ** (storms - 1) * rng.uniform(0.5, 1.0), cap)
            log.warning(
                "%s still failing at offset %d after its retries; round %d/%d: waiting %.0fs, "
                "page size now %d",
                noun, offset, storms, rounds, wait, size,
            )  # fmt: skip
            _sleep(wait)
            continue
        storms = 0
        clean += 1
        if clean >= 3 and size < page_size:
            size, clean = min(page_size, size * 2), 0
        expected = page["page_meta"]["total_count"]
        new = [compact(item) for item in page[items_key]]
        if checkpoint is not None and new:
            with checkpoint.open("a") as handle:
                handle.write(
                    json.dumps({"offset": offset, "total": expected, "records": new}) + "\n"
                )
        records.extend(new)
        finished = page["page_meta"].get("next") is None
        if not new and not finished:
            raise RuntimeError(f"ChEMBL returned an empty page at offset {offset} of {expected}")
    if expected is not None and len(records) != expected:
        if checkpoint is not None:
            checkpoint.unlink(missing_ok=True)  # inconsistent: do not resume from it
        raise RuntimeError(f"ChEMBL returned {len(records)} {noun}, expected {expected}")
    if checkpoint is not None:
        checkpoint.unlink(missing_ok=True)
    return records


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
    version = get_json(f"{CHEMBL_API}/status.json", timeout).get("chembl_db_version", "unknown")
    query = urllib.parse.urlencode(
        {
            "max_phase": 4,
            "molecule_type": "Small molecule",
            "order_by": "molecule_chembl_id",  # offsets need a stable order
            "only": _CHEMBL_FIELDS,
        },
        safe=",",
    )

    def compact(m: dict) -> dict:
        structures = m.get("molecule_structures") or {}
        return {
            "molecule_chembl_id": m["molecule_chembl_id"],
            "pref_name": m.get("pref_name"),
            "max_phase": m.get("max_phase"),
            "first_approval": m.get("first_approval"),
            "withdrawn_flag": m.get("withdrawn_flag"),
            "natural_product": m.get("natural_product"),
            "canonical_smiles": structures.get("canonical_smiles"),
        }

    molecules = fetch_pages(
        get_json,
        lambda offset, limit: f"{CHEMBL_API}/molecule.json?{query}&limit={limit}&offset={offset}",
        "molecules",
        compact,
        noun="molecules",
        signature=f"{version}|{query}",
        page_size=page_size,
        timeout=timeout,
        checkpoint=dest.with_name(dest.name + ".progress"),
    )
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
