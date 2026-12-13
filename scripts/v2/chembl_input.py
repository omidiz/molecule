"""Acquire a release on Kaggle. Only --download may access the network."""

import hashlib
import http.client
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


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(folder, expected):
    """Resume a partial transfer only when the server honors the requested offset."""
    archive = folder / ARCHIVE
    part = archive.with_suffix(".gz.part")
    if archive.exists():
        if checksum(archive) != expected:
            raise ValueError("Cached archive SHA-256 mismatch. Choose a fresh work directory.")
        return archive, expected
    if part.exists() and checksum(part) == expected:
        part.replace(archive)
        return archive, expected
    for attempt in range(4):
        offset = part.stat().st_size if part.exists() else 0
        request = Request(BASE + ARCHIVE, headers={"Range": f"bytes={offset}-"} if offset else {})
        try:
            with urlopen(request, timeout=120) as response:
                if response.status == 206:
                    if not response.headers.get("Content-Range", "").startswith(f"bytes {offset}-"):
                        raise ValueError("Unexpected download range")
                elif response.status == 200:
                    offset = 0
                else:
                    raise ValueError("Unexpected download status")
                length = int(response.headers.get("Content-Length", 0))
                with part.open("ab" if offset else "wb") as stream:
                    written = offset
                    while block := response.read(BLOCK):
                        stream.write(block)
                        written += len(block)
                        if written // 2**28 != (written - len(block)) // 2**28:
                            print(f"Downloaded {written / 2**30:.2f} GiB", flush=True)
                if length and written != offset + length:
                    raise OSError("Truncated transfer")
            break
        except (OSError, http.client.IncompleteRead):
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    if checksum(part) != expected:
        raise ValueError("Archive SHA-256 mismatch. Choose a fresh work directory.")
    part.replace(archive)
    return archive, expected


def unpack(archive, folder):
    """Copy only the regular DB member into a fresh temporary directory."""
    target = folder / DATABASE
    with tarfile.open(archive, mode="r|gz", bufsize=1024**2) as tar:
        for member in tar:
            if member.isfile() and Path(member.name).name == DATABASE:
                require_space(folder, member.size + SCRATCH)
                print(f"Expanding {DATABASE} ({member.size / 2**30:.1f} GiB)", flush=True)
                with tar.extractfile(member) as source, target.open("xb") as dest:
                    shutil.copyfileobj(source, dest, BLOCK)
                if target.stat().st_size != member.size:
                    raise ValueError("Incomplete SQLite member")
                return target
    raise ValueError(f"No regular {DATABASE} member in archive")


def prepare(args, work, scratch):
    """Report the digest of the supplied file, or the verified upstream archive."""
    if args.download:
        archive = work / ARCHIVE
        partial = work / (ARCHIVE + ".part")
        cached = partial.stat().st_size if partial.exists() else 0
        remaining = 0 if archive.exists() else max(0, 6 * 1024**3 - cached)
        require_space(work, 36 * 1024**3 + remaining)
        path, digest = fetch(work, ARCHIVE_SHA256)
        source = "EBI archive"
    else:
        path = args.db or args.archive
        if not path.is_file():
            raise FileNotFoundError(path)
        print("Computing input SHA-256", flush=True)
        digest = checksum(path)
        expected = args.sha256 or (ARCHIVE_SHA256 if args.archive else None)
        if expected and digest != expected:
            raise ValueError("Supplied input SHA-256 mismatch")
        source = "attached SQLite" if args.db else "attached archive"
    database = path if args.db else unpack(path, scratch)
    require_space(scratch, SCRATCH)
    return database, {
        "source": source,
        "sha256": digest,
        "verified_digest": bool(args.download or args.archive or args.sha256),
        "bytes": path.stat().st_size,
        "database_bytes": database.stat().st_size,
    }
