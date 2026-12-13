"""Acquire a release on Kaggle. Only --download may access the network."""

import hashlib
import http.client
import re
import shutil
import tarfile
import time
from pathlib import Path
from urllib.request import Request, urlopen

BASE = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/"
ARCHIVE = "chembl_37_sqlite.tar.gz"
# EMBL-EBI release directory, checksums.txt (2026-12-13).
ARCHIVE_SHA256 = "33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281"
DATABASE = "chembl_37.db"
BLOCK = 4 * 1024**2
SCRATCH = 6 * 1024**3


def require_space(folder, size):
    free = shutil.disk_usage(folder).free
    if free < size:
        raise OSError(
            f"Need {size / 2**30:.1f} GiB free, found {free / 2**30:.1f}. "
            "Choose --work-dir on a larger disk or attach an expanded --db."
        )


def checksum(path, progress=None):
    with path.open("rb") as stream:
        if progress is None:
            return hashlib.file_digest(stream, "sha256").hexdigest()
        progress.begin("SHA-256 " + path.name, path.stat().st_size, "bytes")
        digest = hashlib.sha256()
        while block := stream.read(BLOCK):
            digest.update(block)
            progress.update(stream.tell())
        return digest.hexdigest()


def fetch(folder, expected, progress=None):
    """Resume a partial transfer only when the server honors the requested offset."""
    archive = folder / ARCHIVE
    part = archive.with_suffix(".gz.part")
    if archive.exists():
        if checksum(archive, progress) != expected:
            raise ValueError("Cached archive SHA-256 mismatch. Choose a fresh work directory.")
        print("Verified cached ChEMBL 37 archive. Skipping download.", flush=True)
        return archive, expected
    if part.exists() and checksum(part, progress) == expected:
        part.replace(archive)
        return archive, expected
    for attempt in range(4):
        offset = part.stat().st_size if part.exists() else 0
        request = Request(BASE + ARCHIVE, headers={"Range": f"bytes={offset}-"} if offset else {})
        if progress:
            progress.begin(f"Connecting to EMBL-EBI (attempt {attempt + 1}/4)")
        try:
            with urlopen(request, timeout=120) as response:
                length = int(response.headers.get("Content-Length", 0))
                total = length or None
                if response.status == 206:
                    match = re.fullmatch(
                        r"bytes (\d+)-(\d+)/(\d+|\*)", response.headers.get("Content-Range", "")
                    )
                    if not match or int(match[1]) != offset or int(match[2]) < offset:
                        raise ValueError("Unexpected download range")
                    size = int(match[2]) - offset + 1
                    total = None if match[3] == "*" else int(match[3])
                    if (length and size != length) or (
                        total is not None and int(match[2]) >= total
                    ):
                        raise ValueError("Inconsistent download range")
                    length = size
                elif response.status == 200:
                    offset = 0
                else:
                    raise ValueError("Unexpected download status")
                if progress:
                    progress.begin("Download", total, "bytes", offset)
                with part.open("ab" if offset else "wb") as stream:
                    written = offset
                    while block := response.read(256 * 1024):
                        stream.write(block)
                        written += len(block)
                        if progress:
                            progress.update(written)
                if (length and written != offset + length) or (total and written != total):
                    raise OSError("Truncated transfer")
            break
        except (OSError, http.client.IncompleteRead):
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    if checksum(part, progress) != expected:
        raise ValueError("Archive SHA-256 mismatch. Choose a fresh work directory.")
    part.replace(archive)
    return archive, expected


def unpack(archive, folder, progress):
    """Copy only the regular DB member into a fresh temporary directory."""
    target = folder / DATABASE
    progress.begin("Reading archive")
    with tarfile.open(archive, mode="r|gz", bufsize=1024**2) as tar:
        for member in tar:
            if member.isfile() and Path(member.name).name == DATABASE:
                require_space(folder, member.size + SCRATCH)
                progress.begin("Extract " + DATABASE, member.size, "bytes")
                with tar.extractfile(member) as source, target.open("xb") as dest:
                    while block := source.read(BLOCK):
                        dest.write(block)
                        progress.update(dest.tell())
                if target.stat().st_size != member.size:
                    raise ValueError("Incomplete SQLite member")
                return target
    raise ValueError(f"No regular {DATABASE} member in archive")


def prepare(args, work, scratch, progress):
    """Report the digest of the supplied file, or the verified upstream archive."""
    if args.download:
        archive = work / ARCHIVE
        partial = work / (ARCHIVE + ".part")
        cached = partial.stat().st_size if partial.exists() else 0
        remaining = 0 if archive.exists() else max(0, 6 * 1024**3 - cached)
        require_space(work, 36 * 1024**3 + remaining)
        path, digest = fetch(work, ARCHIVE_SHA256, progress)
        source = "EBI archive"
    else:
        path = args.db or args.archive
        if not path.is_file():
            raise FileNotFoundError(path)
        digest = checksum(path, progress)
        expected = args.sha256 or (ARCHIVE_SHA256 if args.archive else None)
        if expected and digest != expected:
            raise ValueError("Supplied input SHA-256 mismatch")
        source = "attached SQLite" if args.db else "attached archive"
    database = path if args.db else unpack(path, scratch, progress)
    require_space(scratch, SCRATCH)
    return database, {
        "source": source,
        "sha256": digest,
        "verified_digest": bool(args.download or args.archive or args.sha256),
        "bytes": path.stat().st_size,
        "database_bytes": database.stat().st_size,
    }
