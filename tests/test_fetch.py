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

    monkeypatch.setattr(F, "get_json", get_json)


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


# --- transient network errors are retried with exponential backoff --------------------------

import email.message  # noqa: E402
import http.client  # noqa: E402
import io  # noqa: E402
import urllib.error  # noqa: E402

URL = "https://example.invalid/data/raw.csv"


class FakeResponse:
    def __init__(self, body: bytes, die_after_first_read: BaseException | None = None):
        self._buffer = io.BytesIO(body)
        self._die = die_after_first_read
        self._reads = 0

    def read(self, size=-1):
        self._reads += 1
        if self._die is not None and self._reads > 1:
            raise self._die
        return self._buffer.read(size)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def http_error(code, retry_after=None):
    headers = email.message.Message()
    if retry_after is not None:
        headers["Retry-After"] = str(retry_after)
    return urllib.error.HTTPError(URL, code, f"status {code}", headers, None)


@pytest.fixture
def scripted(monkeypatch):
    """Replace ``urlopen`` by a script: bytes -> a response, an exception -> raised. Waits are
    recorded instead of slept. Returns ``(calls, sleeps, run)`` with ``run(*steps)`` to arm it."""
    calls: list[str] = []
    sleeps: list[float] = []
    monkeypatch.setattr(F, "_sleep", sleeps.append)

    def arm(*steps):
        queue = iter(steps)

        def urlopen(request, timeout=None):
            calls.append(request.full_url)
            step = next(queue)
            if isinstance(step, BaseException):
                raise step
            return step if isinstance(step, FakeResponse) else FakeResponse(step)

        monkeypatch.setattr(F.urllib.request, "urlopen", urlopen)

    return calls, sleeps, arm


def test_a_server_error_is_retried_until_it_succeeds(dirs, scripted, caplog):
    cache, _ = dirs
    calls, sleeps, arm = scripted
    arm(http_error(500), http_error(503), PAYLOAD)
    with caplog.at_level("WARNING", logger=F.log.name):
        path = fetch(RemoteFile("raw.csv", URL, SHA))
    assert path.read_bytes() == PAYLOAD and len(calls) == 3
    assert len(sleeps) == 2 and not list(cache.glob("*.part"))
    assert "retry 1/5" in caplog.text and "HTTP Error 500" in caplog.text


def test_waits_grow_exponentially_with_jitter_and_stop_at_the_cap(dirs, scripted):
    calls, sleeps, arm = scripted
    arm(*[http_error(502)] * 8, PAYLOAD)
    F.download(URL, dirs[0] / "raw.csv", retries=8)
    ceilings = [min(F.BACKOFF_MAX, F.BACKOFF_BASE * 2**k) for k in range(8)]
    assert len(sleeps) == 8
    assert all(c / 2 <= s <= c for s, c in zip(sleeps, ceilings, strict=True))
    assert sleeps[5] <= F.BACKOFF_MAX and sleeps[7] <= F.BACKOFF_MAX  # capped, not 2**7 * 2


def test_the_waits_are_reproducible(dirs, scripted):
    calls, sleeps, arm = scripted
    for name in ("a.csv", "b.csv"):
        arm(http_error(500), http_error(500), PAYLOAD)
        F.download(URL, dirs[0] / name)
    assert sleeps[:2] == sleeps[2:]


def test_a_client_error_is_not_retried(dirs, scripted):
    calls, sleeps, arm = scripted
    arm(http_error(404), PAYLOAD)
    with pytest.raises(RuntimeError, match="404"):
        fetch(RemoteFile("raw.csv", URL))
    assert len(calls) == 1 and sleeps == []
    assert not list(dirs[0].iterdir())


@pytest.mark.parametrize("code", [408, 425, 429])
def test_timeouts_and_rate_limits_count_as_transient(dirs, scripted, code):
    calls, sleeps, arm = scripted
    arm(http_error(code), PAYLOAD)
    assert F.download(URL, dirs[0] / "raw.csv").read_bytes() == PAYLOAD and len(sleeps) == 1


def test_retry_after_replaces_the_backoff_and_is_capped(dirs, scripted):
    calls, sleeps, arm = scripted
    arm(http_error(429, retry_after=7), http_error(503, retry_after=10_000), PAYLOAD)
    F.download(URL, dirs[0] / "raw.csv")
    assert sleeps == [7.0, F.BACKOFF_MAX]


@pytest.mark.parametrize(
    "failure",
    [
        urllib.error.URLError(ConnectionResetError("reset by peer")),
        TimeoutError("timed out"),
        ConnectionError("broken pipe"),
        http.client.RemoteDisconnected("closed without a response"),
    ],
)
def test_connection_level_errors_are_retried(dirs, scripted, failure):
    calls, sleeps, arm = scripted
    arm(failure, PAYLOAD)
    assert F.download(URL, dirs[0] / "raw.csv").read_bytes() == PAYLOAD and len(calls) == 2


def test_a_download_cut_off_mid_body_restarts_from_the_beginning(dirs, scripted):
    cache, _ = dirs
    calls, sleeps, arm = scripted
    cut = FakeResponse(PAYLOAD * 3, die_after_first_read=http.client.IncompleteRead(b"par"))
    arm(cut, PAYLOAD)
    path = F.download(URL, cache / "raw.csv")
    assert path.read_bytes() == PAYLOAD  # not the partial first attempt plus the second
    assert len(calls) == 2 and not list(cache.glob("*.part"))


def test_it_gives_up_after_the_retries_and_cleans_up(dirs, scripted):
    cache, _ = dirs
    calls, sleeps, arm = scripted
    arm(*[http_error(500)] * 10)
    with pytest.raises(RuntimeError, match=r"after 3 attempts.*Offline\?"):
        F.download(URL, cache / "raw.csv", retries=2)
    assert len(calls) == 3 and len(sleeps) == 2
    assert not list(cache.iterdir())


def test_a_missing_local_file_fails_at_once_without_waiting(dirs, scripted, tmp_path):
    calls, sleeps, arm = scripted
    with pytest.raises(RuntimeError, match=r"Offline\?"):
        F.download((tmp_path / "gone.csv").as_uri(), dirs[0] / "raw.csv")
    assert sleeps == []  # a file:// failure is not a hiccup


def test_transience_classification():
    assert F.is_transient(http_error(500), URL) and F.is_transient(http_error(599), URL)
    assert not F.is_transient(http_error(404), URL) and not F.is_transient(http_error(403), URL)
    assert F.is_transient(TimeoutError(), URL) and not F.is_transient(TimeoutError(), "file:///x")
    assert not F.is_transient(ValueError("bug"), URL)


def test_a_server_error_in_the_middle_of_the_chembl_pagination_does_not_restart_it(
    tmp_path, scripted
):
    calls, sleeps, arm = scripted

    def page(ids, next_url, total=3):
        molecules = [
            {
                "molecule_chembl_id": i,
                "pref_name": i,
                "molecule_structures": {"canonical_smiles": "C"},
            }
            for i in ids
        ]
        meta = {"total_count": total, "next": next_url}
        return json.dumps({"page_meta": meta, "molecules": molecules}).encode()

    arm(
        json.dumps({"chembl_db_version": "ChEMBL_99"}).encode(),
        page(["CHEMBL1", "CHEMBL2"], "/chembl/api/data/molecule.json?offset=2"),
        http_error(500),  # the second page fails once ...
        page(["CHEMBL3"], None),  # ... and is simply requested again
    )
    payload = json.loads(F.fetch_chembl_approved(tmp_path / "snap.json", page_size=2).read_text())
    assert [m["molecule_chembl_id"] for m in payload["molecules"]] == [
        "CHEMBL1",
        "CHEMBL2",
        "CHEMBL3",
    ]
    assert len(calls) == 4 and calls[2] == calls[3] and "offset=2" in calls[2]
    assert len(sleeps) == 1


# --- a persistent server-error storm: outer rounds, smaller pages, a resumable checkpoint ------

PAGES_URL = "https://www.ebi.ac.uk/chembl/api/data/thing.json"


def storm_error():
    """What `get_json` raises once its own retries are used up on HTTP 500."""
    exc = RuntimeError("could not download (after 6 attempts): HTTP Error 500")
    exc.__cause__ = http_error(500)
    return exc


class FakeListing:
    """An offset-paginated listing of ``n`` items whose requests can be scripted to fail."""

    def __init__(self, n=10, failures=()):
        self.n = n
        self.failures = list(failures)  # one entry per request: None (serve) or an exception
        self.requests: list[tuple[int, int]] = []

    def url_for(self, offset, limit):
        return f"{PAGES_URL}?limit={limit}&offset={offset}"

    def get(self, url, timeout):
        query = dict(part.split("=") for part in url.split("?")[1].split("&"))
        offset, limit = int(query["offset"]), int(query["limit"])
        self.requests.append((offset, limit))
        step = self.failures.pop(0) if self.failures else None
        if step is not None:
            raise step
        end = min(self.n, offset + limit)
        return {
            "page_meta": {"total_count": self.n, "next": "more" if end < self.n else None},
            "things": [{"id": i} for i in range(offset, end)],
        }

    def run(self, **kwargs):
        options = {"noun": "things", "signature": "sig", "page_size": 4, "timeout": 1}
        options.update(kwargs)
        return F.fetch_pages(self.get, self.url_for, "things", lambda r: {"id": r["id"]}, **options)


@pytest.fixture
def waits(monkeypatch):
    waited: list[float] = []
    monkeypatch.setattr(F, "_sleep", waited.append)
    return waited


def test_pages_are_collected_in_order_and_the_checkpoint_is_removed(tmp_path, waits):
    listing = FakeListing(10)
    progress = tmp_path / "x.progress"
    records = listing.run(checkpoint=progress)
    assert [r["id"] for r in records] == list(range(10))
    assert listing.requests == [(0, 4), (4, 4), (8, 4)] and waits == []
    assert not progress.exists()


def test_a_storm_waits_in_long_outer_rounds_and_asks_for_smaller_pages(waits):
    listing = FakeListing(10, failures=[None, storm_error(), storm_error(), storm_error()])
    records = listing.run(page_size=8, min_page_size=2, outer_base=30, outer_max=600)
    assert [r["id"] for r in records] == list(range(10))
    # the page at offset 8 failed three times: the size halves each round, and each wait is
    # longer than the last (a jittered 30, 60, 120 seconds), far beyond the per-request retries
    assert [limit for _, limit in listing.requests[1:5]] == [8, 4, 2, 2]
    assert len(waits) == 3 and 15 <= waits[0] <= 30 and waits[1] > waits[0] and waits[2] > waits[1]
    assert max(waits) <= 600


def test_outer_waits_are_capped(waits):
    listing = FakeListing(3, failures=[storm_error()] * 5)
    listing.run(page_size=4, outer_retries=5, outer_base=100, outer_max=150)
    assert len(waits) == 5 and max(waits) <= 150


def test_the_page_size_grows_back_after_clean_pages(waits):
    listing = FakeListing(40, failures=[storm_error()])
    listing.run(page_size=8, min_page_size=2)
    sizes = [limit for _, limit in listing.requests]
    assert sizes[:4] == [8, 4, 4, 4] and sizes[4] == 8  # grown back after three clean pages


def test_a_storm_that_does_not_end_gives_up_and_a_rerun_resumes_at_its_offset(tmp_path, waits):
    progress = tmp_path / "x.progress"
    storm = FakeListing(10, failures=[None, None] + [storm_error()] * 10)
    with pytest.raises(RuntimeError, match=r"8 things are saved .*call again to resume"):
        storm.run(checkpoint=progress, outer_retries=2)
    assert progress.exists() and len(waits) == 2

    calm = FakeListing(10)  # the server recovered: only the missing part is requested
    records = calm.run(checkpoint=progress)
    assert [r["id"] for r in records] == list(range(10))
    assert calm.requests == [(8, 4)] and not progress.exists()


def test_errors_that_cannot_be_transient_are_not_retried(waits):
    bad = RuntimeError("could not download: HTTP Error 404")
    bad.__cause__ = http_error(404)
    with pytest.raises(RuntimeError, match="404"):
        FakeListing(10, failures=[bad]).run()
    assert waits == []
    no_cause = RuntimeError("something else")
    with pytest.raises(RuntimeError, match="something else"):
        FakeListing(10, failures=[no_cause]).run()


def test_a_checkpoint_of_another_query_or_release_is_discarded(tmp_path):
    progress = tmp_path / "x.progress"
    first = FakeListing(10, failures=[None, storm_error()])
    with pytest.raises(RuntimeError):
        first.run(checkpoint=progress, outer_retries=0, signature="ChEMBL_36|query")
    fresh = FakeListing(10)
    fresh.run(checkpoint=progress, signature="ChEMBL_37|query")
    assert fresh.requests[0] == (0, 4)  # started over: the old pages were not trusted


def test_a_damaged_checkpoint_tail_is_ignored(tmp_path):
    progress = tmp_path / "x.progress"
    header = json.dumps({"signature": "sig"})
    page = json.dumps({"offset": 0, "total": 10, "records": [{"id": i} for i in range(4)]})
    progress.write_text(f'{header}\n{page}\n{{"offset": 4, "total": 10, "reco')  # cut mid-write
    listing = FakeListing(10)
    records = listing.run(checkpoint=progress)
    assert [r["id"] for r in records] == list(range(10)) and listing.requests[0] == (4, 4)
    skipped = tmp_path / "y.progress"
    skipped.write_text(f"{header}\n{json.dumps({'offset': 99, 'records': [{'id': 7}]})}\n")
    assert FakeListing(10).run(checkpoint=skipped)[0]["id"] == 0  # a page out of place: dropped


def test_a_short_listing_is_refused_and_its_checkpoint_removed(tmp_path):
    progress = tmp_path / "x.progress"
    listing = FakeListing(10)
    listing.n = 10
    original = listing.get

    def lying_total(url, timeout):
        page = original(url, timeout)
        page["page_meta"]["total_count"] = 99
        return page

    listing.get = lying_total
    with pytest.raises(RuntimeError, match="returned 10 things, expected 99"):
        listing.run(checkpoint=progress)
    assert not progress.exists()


def test_an_empty_page_in_the_middle_is_an_error(waits):
    listing = FakeListing(10)
    original = listing.get

    def empty(url, timeout):
        page = original(url, timeout)
        page["things"] = []
        page["page_meta"]["next"] = "more"
        return page

    listing.get = empty
    with pytest.raises(RuntimeError, match="empty page at offset 0"):
        listing.run()


def test_the_approved_snapshot_survives_a_server_storm_and_resumes(tmp_path, monkeypatch, waits):
    """End to end through `fetch_chembl_approved`: the second page 500s past its per-request
    retries once; the snapshot still completes, with a longer wait and a smaller page."""
    urls: list[str] = []
    fake_chembl(monkeypatch, urls=urls)
    real = F.get_json
    state = {"failed": False}

    def flaky(url, timeout):
        if "offset=2" in url and not state["failed"]:
            state["failed"] = True
            raise storm_error()
        return real(url, timeout)

    monkeypatch.setattr(F, "get_json", flaky)
    path = F.fetch_chembl_approved(tmp_path / "snap.json", page_size=4)
    assert [m["molecule_chembl_id"] for m in json.loads(path.read_text())["molecules"]] == [
        "CHEMBL1",
        "CHEMBL2",
        "CHEMBL10",
    ]
    assert len(waits) == 1 and waits[0] >= 15
    assert not list(tmp_path.glob("*.progress"))
