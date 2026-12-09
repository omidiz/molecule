"""Compact, tracked exports of feature caches and dataset snapshots (the repository as the cache).

Kaggle sessions are throwaway, so what they compute has to come back through git. Feature caches
(``molcompat.backends.cache``) are far too big to commit as they are (MACE alone took hours), but
what they hold is small: one row of scalar features per molecule, per provider. This module
exports exactly that, and nothing else, into ``artifacts/`` in the checkout:

    artifacts/
      cache/<backend>/shards/shard_<step>/<provider>@<fingerprint>/
          manifest.json                    # the provider's identity (copied from the source)
          part-<ns>-<id>.jsonl             # scalar feature rows, at most ``max_file_bytes`` each
      snapshots/<file>                     # dataset snapshots the loaders look for by name

* **Only compact things.** Backends outside ``EXPORT_BACKENDS`` are left out; a record is a map of
  numbers (or a short error string). Model weights, logs and a backend's raw outputs (Boltz-2
  MSAs, CIFs, ...) never reach a feature cache, so they cannot reach git; snapshots are only the
  data families the loaders read (``SNAPSHOT_FAMILIES``: ClinTox, Human-GEM, ChEMBL, UniProt) in a
  plain data format (``SNAPSHOT_SUFFIXES``).
* **Immutable, per step.** An export writes NEW part files labelled with the step and never
  touches an existing file; it only writes the records the tracked cache does not hold yet (so
  re-exporting is a no-op, and ``.git`` grows by the new rows only). A snapshot whose content
  differs from the tracked file of the same name is kept next to it under a content-hash name.
* **Layout = a working cache's.** ``artifacts/cache/<backend>/shards/shard_*`` is what
  ``molcompat.parallel.discover_attached_shards`` looks for, so the tracked cache is read exactly
  like a Kaggle Dataset attached to the notebook: nothing recomputes what it already holds.
* **Size guard.** No written or copied file exceeds ``max_file_bytes`` (25 MB by default):
  oversized snapshots are skipped with a warning, and feature rows are split over several parts.

**Migrating attachments.** What an earlier notebook left in ``/kaggle/working`` shows up in the next
one as ``/kaggle/input/notebooks/<user>/<slug>/`` (``cache/step4``, ``cache/step5``, the
snapshots directly under ``cache/``), a Dataset as ``/kaggle/input/datasets/<user>/<slug>/``.
``attached_cache_dirs`` finds the feature shards of every such attachment and ``export_cache`` /
``export_snapshots`` move what the tracked cache lacks into ``artifacts/`` (rows under the step
label ``attached``), so one run is enough to retire the attachments.

``prepare_workspace`` is what the Kaggle scripts call first: it copies the tracked snapshots into
the writable cache directory (where the dataset loaders find them, so nothing is downloaded that
the repository already holds) and reports the tracked cache shards to read.
"""

import hashlib
import json
import logging
import os
import re
import shutil
import sys
import tempfile
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from molcompat.backends.cache import FeatureCache, Record

log = logging.getLogger(__name__)

ARTIFACTS_DIR = "artifacts"
CACHE_SUBDIR = "cache"
SNAPSHOT_SUBDIR = "snapshots"
MAX_FILE_BYTES = 25 * 1024 * 1024
#: The step label of rows migrated from attached inputs (``shard_attached``).
ATTACHED_STEP = "attached"
#: The dataset snapshot families the loaders read: file-name prefixes (ClinTox, Human-GEM
#: metabolites, ChEMBL approved drugs, ChEMBL activities per target, UniProt records) ...
SNAPSHOT_FAMILIES = ("clintox", "human_gem", "chembl_approved", "chembl_chembl", "uniprot_")
#: ... in a plain data format; partial downloads (``.part``) and dotfiles never match.
SNAPSHOT_SUFFIXES = (".json", ".json.gz", ".csv", ".csv.gz", ".tsv", ".tsv.gz")
#: Backends whose feature rows are small and worth tracking. Anything else in a cache is left out.
EXPORT_BACKENDS = ("rdkit_strain", "mace", "esm2", "boltz2")
MAX_ERROR_CHARS = 500
_STEP = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*\Z")
_Log = Callable[[str], None]


def default_artifacts_dir() -> Path:
    """``artifacts/`` of the checkout this package sits in (the repository root), or the
    directory named by ``MOLCOMPAT_ARTIFACTS_DIR`` (the tests point it at an empty folder, so
    what a Kaggle run has since committed can never change a test)."""
    override = os.environ.get("MOLCOMPAT_ARTIFACTS_DIR")
    if override:
        return Path(override)
    return Path(__file__).resolve().parents[2] / ARTIFACTS_DIR


def tracked_cache_root(artifacts: str | Path) -> Path:
    return Path(artifacts) / CACHE_SUBDIR


def tracked_cache_dirs(artifacts: str | Path) -> list[Path]:
    """Every non-empty ``<backend>/shards/shard_*`` directory of the tracked cache."""
    root = tracked_cache_root(artifacts)
    return sorted(p for p in root.glob("*/shards/shard_*") if p.is_dir() and any(p.iterdir()))


def working_cache_dirs(root: str | Path, *, exclude: Sequence[str | Path] = ()) -> list[Path]:
    """Every ``shards/shard_*`` directory below ``root``, at any depth: the working caches a run
    leaves behind (per-step roots, per-target biology roots, merged readers). ``exclude`` drops
    directories inside it (the tracked cache itself, when ``root`` happens to contain it)."""
    root = Path(root)
    skipped = [Path(e).resolve() for e in exclude]
    found = []
    for path in sorted(root.glob("**/shards/shard_*")):
        resolved = path.resolve()
        if path.is_dir() and not any(resolved.is_relative_to(s) for s in skipped):
            found.append(path)
    return found


def attached_cache_dirs(artifacts: str | Path, *, exclude: Sequence[str | Path] = ()) -> list[Path]:
    """The feature-cache shard directories attached to this machine (``/kaggle/input/datasets/
    <user>/<slug>/``, ``/kaggle/input/notebooks/<user>/<slug>/``, ``$MOLCOMPAT_ATTACHED_CACHES``;
    see ``molcompat.parallel.discover_attached_shards``), without the tracked cache itself and
    anything inside ``exclude`` (the run's own working cache): what a run can migrate into
    ``artifacts/``."""
    from molcompat.parallel import discover_attached_shards

    skipped = [Path(e).resolve() for e in (tracked_cache_root(artifacts), *exclude)]
    return [
        p
        for p in discover_attached_shards()
        if not any(p.resolve().is_relative_to(s) for s in skipped)
    ]


def tracked_snapshot_dir(artifacts: str | Path) -> Path:
    return Path(artifacts) / SNAPSHOT_SUBDIR


# --- feature caches ----------------------------------------------------------------------------


@dataclass
class ExportReport:
    """What an export did: the files written, per provider the rows exported / already tracked,
    and what was left out (and why)."""

    step: str
    written: list[Path] = field(default_factory=list)
    providers: dict[str, dict[str, int]] = field(default_factory=dict)
    skipped: dict[str, str] = field(default_factory=dict)

    @property
    def n_new(self) -> int:
        return sum(p["new"] for p in self.providers.values())

    def to_dict(self) -> dict:
        return {
            "step": self.step,
            "written": [str(p) for p in self.written],
            "providers": self.providers,
            "skipped": self.skipped,
        }


def _check_step(step: str) -> str:
    if not _STEP.match(step):
        raise ValueError(
            f"step label {step!r} must be letters, digits, '.', '_' or '-' (it names a directory)"
        )
    return step


def _row_bytes(molecule: str, target: str, record: Record) -> int:
    body = record.features if record.features is not None else record.error
    return len(json.dumps([molecule, target, body])) + 64


def _compact(record: Record) -> Record:
    if record.error is not None and len(record.error) > MAX_ERROR_CHARS:
        return Record(error=record.error[:MAX_ERROR_CHARS])
    return record


def export_cache(
    sources: Sequence[str | Path],
    artifacts: str | Path,
    *,
    step: str,
    backends: Iterable[str] | None = EXPORT_BACKENDS,
    max_file_bytes: int = MAX_FILE_BYTES,
    dry_run: bool = False,
    emit: _Log = print,
) -> ExportReport:
    """Write the records of the feature caches under ``sources`` that the tracked cache lacks.

    ``sources`` are cache roots (any directory with provider folders below it, as
    ``FeatureCache(read_roots=...)`` understands). New rows go to
    ``<artifacts>/cache/<backend>/shards/shard_<step>/<provider>/part-*.jsonl``, split so that no
    part exceeds ``max_file_bytes``. A cached failure never replaces tracked features. ``backends``
    limits the export (``None``: every provider found). ``dry_run`` only counts: the report says
    what would be written and nothing is.
    """
    step = _check_step(step)
    if max_file_bytes < 1024:
        raise ValueError("max_file_bytes must be at least 1 kB")
    allowed = None if backends is None else set(backends)
    roots = [Path(s) for s in sources]
    artifacts = Path(artifacts)
    tracked_dirs = tracked_cache_dirs(artifacts)
    report = ExportReport(step)
    with tempfile.TemporaryDirectory(prefix="molcompat-export-") as scratch:
        source = FeatureCache(Path(scratch) / "source", read_roots=roots)
        tracked = FeatureCache(Path(scratch) / "tracked", read_roots=tracked_dirs)
        tracked_infos = {p.provider_id: p for p in tracked.providers()}
        writers: dict[str, FeatureCache] = {}
        budget = int(max_file_bytes * 0.8)  # headroom: the estimate is not byte-exact
        for info in source.providers():
            pid = info.provider_id
            if allowed is not None and info.name not in allowed:
                report.skipped[pid] = f"backend {info.name!r} is not exported"
                continue
            known = dict(tracked.items(tracked_infos[pid])) if pid in tracked_infos else {}
            fresh = []
            items = list(source.items(info))
            for key, record in items:
                held = known.get(key)
                if held == record or (held is not None and held.ok and not record.ok):
                    continue  # already tracked, or a failure that must not replace features
                fresh.append((key, _compact(record)))
            report.providers[pid] = {
                "new": len(fresh),
                "tracked": len(known),
                "total": len(items),
            }
            if not fresh or dry_run:
                continue
            directory = artifacts / CACHE_SUBDIR / info.name / "shards" / f"shard_{step}"
            writer = writers.setdefault(
                info.name,
                FeatureCache(directory, read_roots=roots, flush_every=1 << 60),
            )
            size = 0
            for (molecule, target), record in fresh:
                row = _row_bytes(molecule, target, record)
                if size and size + row > budget:
                    report.written += _flush(writer, max_file_bytes, emit)
                    size = 0
                writer.put(info, molecule, target, record)
                size += row
            report.written += _flush(writer, max_file_bytes, emit)
    if dry_run:
        emit(f"would export {report.n_new} feature row(s) under {tracked_cache_root(artifacts)}")
    elif report.written:
        emit(
            f"exported {report.n_new} feature row(s) in {len(report.written)} file(s) "
            f"under {tracked_cache_root(artifacts)} (step {step})"
        )
    else:
        emit("the tracked cache already holds everything: nothing to export")
    return report


def _flush(writer: FeatureCache, max_file_bytes: int, emit: _Log) -> list[Path]:
    kept = []
    for path in writer.flush():
        if path.stat().st_size > max_file_bytes:  # cannot happen with the row estimate; be safe
            path.unlink()
            emit(f"warning: dropped {path.name}: it exceeds {max_file_bytes / 1e6:.0f} MB")
            continue
        kept.append(path)
    return kept


# --- dataset snapshots -------------------------------------------------------------------------


def known_snapshot_names() -> list[str]:
    """The file names the dataset loaders look for (raw ClinTox, the metabolite table, the ChEMBL
    approved snapshot, and each neuro target's activities and UniProt records)."""
    from molcompat.data.datasets import CLINTOX, METABOLITES
    from molcompat.data.fetch import CHEMBL_APPROVED_FILE
    from molcompat.data.neuro import NEURO_TARGETS

    names = [CLINTOX.filename, METABOLITES.filename, CHEMBL_APPROVED_FILE]
    for spec in NEURO_TARGETS.values():
        names += [spec.activities_file, spec.uniprot_file]
    return names


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _variant_name(name: str, digest: str) -> str:
    stem, dot, rest = name.partition(".")
    return f"{stem}.{digest[:8]}{dot}{rest}"


def _copy_atomic(source: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    shutil.copyfile(source, part)
    part.replace(dest)


def _first_existing(sources: Sequence[Path], name: str) -> Path | None:
    for directory in sources:
        candidate = directory / name
        if candidate.is_file():
            return candidate
    return None


@dataclass
class SnapshotReport:
    copied: list[Path] = field(default_factory=list)
    unchanged: list[str] = field(default_factory=list)
    skipped: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "copied": [str(p) for p in self.copied],
            "unchanged": self.unchanged,
            "skipped": self.skipped,
        }


def is_snapshot_file(path: Path) -> bool:
    """A regular file of a snapshot family in a plain data format (``SNAPSHOT_FAMILIES`` /
    ``SNAPSHOT_SUFFIXES``)."""
    name = path.name
    return (
        name.startswith(SNAPSHOT_FAMILIES)
        and name.endswith(SNAPSHOT_SUFFIXES)
        and not name.startswith(".")
        and path.is_file()
    )


def find_snapshots(
    sources: Sequence[str | Path], names: Iterable[str] | None = None
) -> dict[str, Path]:
    """``{file name: path}`` of the dataset snapshots in ``sources`` (the first directory that
    has a name wins). With ``names`` only those exact names are looked up; without, every file of
    a snapshot family (``is_snapshot_file``: ``clintox.csv.gz``, ``human_gem_*``,
    ``chembl_approved*``, ``chembl_chembl217*`` / ``chembl_chembl224*``, ``uniprot_*.json``)."""
    dirs = [Path(s) for s in sources]
    found: dict[str, Path] = {}
    if names is not None:
        for name in names:
            path = _first_existing(dirs, name)
            if path is not None:
                found[name] = path
        return found
    for directory in dirs:
        try:
            candidates = sorted(directory.iterdir())
        except OSError:  # a source that is not a directory (yet)
            continue
        for path in candidates:
            if path.name not in found and is_snapshot_file(path):
                found[path.name] = path
    return found


def export_snapshots(
    sources: Sequence[str | Path],
    artifacts: str | Path,
    *,
    names: Iterable[str] | None = None,
    max_file_bytes: int = MAX_FILE_BYTES,
    dry_run: bool = False,
    emit: _Log = print,
) -> SnapshotReport:
    """Copy the dataset snapshots found under ``sources`` into ``<artifacts>/snapshots``.

    Without ``names`` every file of a snapshot family is considered (``find_snapshots``); with
    them, only those exact names. An identical tracked file is left alone; a different one is kept
    and the new content is written beside it as ``<stem>.<sha8><suffix>`` (tracked files are never
    overwritten). A file above ``max_file_bytes`` is skipped with a warning. ``dry_run`` reports
    what would be copied and copies nothing.
    """
    dest = tracked_snapshot_dir(artifacts)
    report = SnapshotReport()
    tracked = dest.resolve()
    for name, found in find_snapshots(sources, names).items():
        if found.resolve().parent == tracked:
            continue  # the tracked copy itself
        size = found.stat().st_size
        if size > max_file_bytes:
            report.skipped[name] = f"{size / 1e6:.1f} MB exceeds {max_file_bytes / 1e6:.1f} MB"
            emit(f"warning: snapshot {name} skipped: {report.skipped[name]}")
            continue
        target = dest / name
        if not target.exists():
            if not dry_run:
                _copy_atomic(found, target)
            report.copied.append(target)
            continue
        digest = _sha256(found)
        if _sha256(target) == digest:
            report.unchanged.append(name)
            continue
        variant = dest / _variant_name(name, digest)
        if variant.exists():
            report.unchanged.append(variant.name)
            continue
        if not dry_run:
            _copy_atomic(found, variant)
        report.copied.append(variant)
        emit(f"note: {name} differs from the tracked copy; kept both ({variant.name})")
    return report


def stage_snapshots(
    sources: Sequence[str | Path],
    dest: str | Path,
    *,
    names: Iterable[str] | None = None,
) -> list[Path]:
    """Copy the snapshots under ``sources`` that ``dest`` lacks into ``dest`` (the writable cache
    directory the dataset loaders search). An existing file is never replaced. Returns the files
    copied."""
    dirs = [Path(s) for s in sources]
    dest = Path(dest)
    staged = []
    for name in list(names) if names is not None else known_snapshot_names():
        if (dest / name).exists():
            continue
        found = _first_existing(dirs, name)
        if found is not None:
            _copy_atomic(found, dest / name)
            staged.append(dest / name)
    return staged


# --- the workspace ------------------------------------------------------------------------------


@dataclass
class Workspace:
    """What ``prepare_workspace`` found: the tracked cache to read, and the snapshots staged."""

    artifacts: Path
    cache_shards: list[Path]  # tracked ``<backend>/shards/shard_*`` directories (read-only)
    staged: list[Path]  # snapshot files copied into the cache directory

    @property
    def attached(self) -> list[Path]:
        """Roots to hand to ``plan_with_warmup(extra_attached=...)``."""
        root = tracked_cache_root(self.artifacts)
        return [root] if self.cache_shards else []

    def to_dict(self) -> dict:
        return {
            "artifacts": str(self.artifacts),
            "tracked_cache_shards": [str(p) for p in self.cache_shards],
            "staged_snapshots": [str(p) for p in self.staged],
        }


def snapshot_sources(artifacts: str | Path) -> list[Path]:
    """Where dataset snapshots may already be: the tracked ones first, then every place the
    loaders search (the cache and data directories and each attached Kaggle dataset)."""
    from molcompat.data.fetch import search_dirs

    return [tracked_snapshot_dir(artifacts), *search_dirs()]


def prepare_workspace(
    artifacts: str | Path | None = None,
    *,
    dest: str | Path | None = None,
    stage: bool = True,
    emit: _Log = print,
) -> Workspace:
    """Make the repository's tracked cache usable before anything is loaded or computed.

    Copies every known dataset snapshot that the writable cache directory (``dest``, default
    ``molcompat.runtime.cache_dir()``) lacks from the tracked snapshots or an attached dataset, so
    the loaders find it instead of downloading it again, and lists the tracked feature-cache
    shards. Writes nothing when ``stage`` is false.
    """
    from molcompat.runtime import cache_dir

    artifacts = Path(artifacts) if artifacts is not None else default_artifacts_dir()
    target = Path(dest) if dest is not None else cache_dir()
    staged = stage_snapshots(snapshot_sources(artifacts), target) if stage else []
    shards = tracked_cache_dirs(artifacts)
    if staged:
        emit(
            f"staged {len(staged)} dataset snapshot(s) into {target}: "
            + ", ".join(p.name for p in staged)
        )
    if shards:
        where = artifacts / CACHE_SUBDIR
        emit(f"tracked feature cache: {len(shards)} shard directorie(s) under {where}")
    return Workspace(artifacts, shards, staged)


# --- what every Kaggle runner does first --------------------------------------------------------


def live_logs() -> None:
    """Make this process's output (and its children's) appear live in a Kaggle notebook.

    Notebook cells show a script's output only as it is flushed; a block-buffered pipe hides a
    long run until it ends. ``PYTHONUNBUFFERED`` is inherited by every worker process and the
    streams of this one are switched to line buffering.
    """
    os.environ["PYTHONUNBUFFERED"] = "1"
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(line_buffering=True)
            except (OSError, ValueError):  # a closed or exotic stream: nothing to do
                pass


def add_workspace_arguments(parser) -> None:
    """The two options every runner shares (``--artifacts``, ``--no-repo-cache``)."""
    parser.add_argument(
        "--artifacts",
        default=str(default_artifacts_dir()),
        metavar="DIR",
        help="the tracked compact cache of the checkout, read before anything is computed "
        "(default: artifacts/)",
    )
    parser.add_argument(
        "--no-repo-cache",
        action="store_true",
        help="ignore the tracked cache and snapshots (compute and download everything)",
    )


def setup_runner(args, *, emit: _Log | None = None) -> Workspace:
    """Live logs, then the tracked cache: what a runner calls before it loads or computes.

    Copies the tracked / attached dataset snapshots into the writable cache directory (so the
    loaders find them and nothing is downloaded twice) unless ``--no-repo-cache`` is given. A dry
    run stages too: it has to load the datasets to plan, and the loaders write their downloads to
    that same directory.
    """
    live_logs()
    # status lines go to stderr: a dry run prints its plan as JSON on stdout
    emit = emit if emit is not None else lambda message: print(message, file=sys.stderr, flush=True)
    if getattr(args, "no_repo_cache", False):
        return Workspace(Path(args.artifacts), [], [])
    return prepare_workspace(args.artifacts, emit=emit)
