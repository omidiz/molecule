"""Offline checks for notebook progress, resource accounting and transfer retries."""

import hashlib
import io
import threading
from pathlib import Path

import pytest


@pytest.fixture
def live(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts/v2"))
    import audit_progress

    return audit_progress


def test_resumed_speed_task_estimates_and_unknowns(live):
    mib = 2**20
    line = live.status("Download", "bytes", 100 * mib, 200 * mib, 80 * mib, 5)
    assert "4.00 MiB/s" in line and "50.0%" in line and "ETA 00:00:25" in line
    assert "ETA 00:00:50" in live.status(
        "Download", "bytes", 100 * mib, 200 * mib, 80 * mib, 5, 2 * mib
    )
    stalled = live.status("Download", "bytes", 100 * mib, 200 * mib, 80 * mib, 20, 0)
    assert "0.00 MiB/s" in stalled and "ETA --:--:--" in stalled
    unknown = live.status("Download", "bytes", mib, None, 0, 5)
    assert "%" not in unknown and "ETA --:--:--" in unknown
    scan = live.status("Projection", "shards", 2, 8, 0, 30)
    assert "2/8 shards" in scan and "25.0%" in scan and "00:01:30" in scan
    assert "00:00:00" in live.status("Grouping", "ranges", 8, 8, 0, 3)


def test_linux_worker_cpu_and_memory(live, tmp_path, monkeypatch):
    monkeypatch.setattr(live.os, "sched_getaffinity", lambda _: range(4), raising=False)
    monkeypatch.setattr(
        live.os, "sysconf", lambda key: 100 if key == "SC_CLK_TCK" else 4096, raising=False
    )
    task = tmp_path / "self/task/1"
    task.mkdir(parents=True)
    (task / "children").write_text("42 99")
    (tmp_path / "42").mkdir()
    for pid in ("self", "42"):
        fields = ["0"] * 22
        fields[11], fields[12], fields[19], fields[21] = "90", "10", "77", "262144"
        (tmp_path / pid / "stat").write_text("1 (worker ) name) " + " ".join(fields))
        (tmp_path / pid / "smaps_rollup").write_text("Pss: 524288 kB\n")
    sample = live.snapshot(tmp_path)
    assert live.metrics({("self", "77"): 0}, sample, 2) == "Job CPU 25.0% | RAM 1.00 GiB PSS"
    (tmp_path / "42/smaps_rollup").write_text("unavailable")
    assert live.snapshot(tmp_path)[2] == "RAM 2.00 GiB RSS sum"
    assert live.metrics({}, live.snapshot(tmp_path / "missing"), 0) == "Job CPU n/a | RAM n/a"


def test_heartbeat_during_blocking_work_and_cleanup(live, monkeypatch):
    printed = threading.Event()
    lines = []

    def capture(line, **kwargs):
        lines.append(line)
        if "Job CPU" in line:
            printed.set()

    monkeypatch.setattr(live, "print", capture, raising=False)
    with pytest.raises(ValueError, match="interrupted"), live.Progress(interval=0.01) as progress:
        progress.begin("Download", 10, "bytes")
        assert printed.wait(3)
        raise ValueError("interrupted")
    assert not progress.thread.is_alive()
    assert any("0.00 MiB/s" in line and "RAM" in line and "ETA --:--:--" in line for line in lines)


@pytest.mark.parametrize("resume", [True, False])
def test_range_response_and_full_restart(live, tmp_path, monkeypatch, resume):
    import chembl_input as source

    part = tmp_path / (source.ARCHIVE + ".part")
    part.write_bytes(b"abc")
    response = io.BytesIO(b"def" if resume else b"abcdef")
    response.status = 206 if resume else 200
    response.headers = {"Content-Range": "bytes 3-5/6"} if resume else {"Content-Length": "6"}
    monkeypatch.setattr(source, "urlopen", lambda *a, **kw: response)
    starts = []
    digest = hashlib.sha256(b"abcdef").hexdigest()
    with live.Progress() as progress:
        begin = progress.begin

        def record(*args):
            starts.append(args)
            begin(*args)

        monkeypatch.setattr(progress, "begin", record)
        path, actual = source.fetch(tmp_path, digest, progress)
    assert ("Download", 6, "bytes", 3 if resume else 0) in starts
    assert actual == digest and path.read_bytes() == b"abcdef"


def test_invalid_range_never_appends(live, tmp_path, monkeypatch):
    import chembl_input as source

    part = tmp_path / (source.ARCHIVE + ".part")
    part.write_bytes(b"abc")
    response = io.BytesIO(b"def")
    response.status = 206
    response.headers = {"Content-Range": "bytes 3-5/6", "Content-Length": "4"}
    monkeypatch.setattr(source, "urlopen", lambda *a, **kw: response)
    with (
        pytest.raises(ValueError, match="Inconsistent download range"),
        live.Progress() as progress,
    ):
        source.fetch(tmp_path, "0" * 64, progress)
    assert part.read_bytes() == b"abc"


def test_refused_connection_recovers_after_four_failures(live, tmp_path, monkeypatch, capsys):
    from urllib.error import URLError

    import chembl_input as source

    part = tmp_path / (source.ARCHIVE + ".part")
    part.write_bytes(b"abc")
    offsets, waits = [], []

    def open_later(request, timeout):
        offsets.append(request.get_header("Range"))
        if len(offsets) <= 4:
            raise URLError(ConnectionRefusedError(111, "Connection refused"))
        response = io.BytesIO(b"def")
        response.status = 206
        response.headers = {"Content-Range": "bytes 3-5/6", "Content-Length": "3"}
        return response

    monkeypatch.setattr(source, "urlopen", open_later)
    monkeypatch.setattr(source.time, "sleep", waits.append)
    with live.Progress() as progress:
        path, _ = source.fetch(tmp_path, hashlib.sha256(b"abcdef").hexdigest(), progress)
    assert path.read_bytes() == b"abcdef"
    assert offsets == ["bytes=3-"] * 5 and waits == [5, 10, 20, 40]
    assert "Connection refused" in capsys.readouterr().out


def test_persistent_refusal_preserves_partial(live, tmp_path, monkeypatch):
    from urllib.error import URLError

    import chembl_input as source

    part = tmp_path / (source.ARCHIVE + ".part")
    part.write_bytes(b"abc")
    waits = []

    def refuse(*args, **kwargs):
        raise URLError(ConnectionRefusedError(111, "Connection refused"))

    monkeypatch.setattr(source, "urlopen", refuse)
    monkeypatch.setattr(source.time, "sleep", waits.append)
    with pytest.raises(OSError, match="Kaggle Internet"):
        source.fetch(tmp_path, "0" * 64)
    assert waits == [5, 10, 20, 40, 60, 60]
    assert part.read_bytes() == b"abc" and not (tmp_path / source.ARCHIVE).exists()


def test_permanent_http_error_does_not_retry(live, tmp_path, monkeypatch):
    from urllib.error import HTTPError

    import chembl_input as source

    def missing(*args, **kwargs):
        raise HTTPError(source.BASE, 404, "Missing", {}, None)

    monkeypatch.setattr(source, "urlopen", missing)
    monkeypatch.setattr(source.time, "sleep", lambda _: pytest.fail("unexpected retry"))
    with pytest.raises(OSError, match="HTTP 404"):
        source.fetch(tmp_path, "0" * 64)


def test_throttling_and_midstream_interruption(live, tmp_path, monkeypatch):
    from urllib.error import HTTPError

    import chembl_input as source

    offsets, waits = [], []

    def interrupted(request, timeout):
        offsets.append(request.get_header("Range"))
        if len(offsets) == 1:
            raise HTTPError(source.BASE, 429, "Busy", {"Retry-After": "30"}, None)
        response = io.BytesIO(b"abc" if len(offsets) == 2 else b"def")
        response.status = 200 if len(offsets) == 2 else 206
        response.headers = (
            {"Content-Length": "6"} if response.status == 200 else {"Content-Range": "bytes 3-5/6"}
        )
        return response

    monkeypatch.setattr(source, "urlopen", interrupted)
    monkeypatch.setattr(source.time, "sleep", waits.append)
    path, _ = source.fetch(tmp_path, hashlib.sha256(b"abcdef").hexdigest())
    assert path.read_bytes() == b"abcdef"
    assert offsets == [None, None, "bytes=3-"] and waits == [30, 10]


def test_mounted_archive_requires_pinned_digest(live, tmp_path, monkeypatch):
    from argparse import Namespace

    import chembl_input as source

    archive = tmp_path / source.ARCHIVE
    archive.write_bytes(b"wrong release")
    args = Namespace(download=False, archive=archive, db=None, sha256=None)
    monkeypatch.setattr(source, "urlopen", lambda *a, **kw: pytest.fail("unexpected download"))
    monkeypatch.setattr(source, "unpack", lambda *a: pytest.fail("unexpected extraction"))
    with live.Progress() as progress, pytest.raises(ValueError, match="SHA-256 mismatch"):
        source.prepare(args, tmp_path, tmp_path, progress)
