"""On-disk cache of precomputed per-(molecule, target) features.

Layout (one directory per provider = backend name + config fingerprint)::

    <root>/
      mace@3fa9c01b22de/
        manifest.json                  # provider identity, feature names, config, versions
        part-<ns>-<id>.jsonl           # append-only shards; later shards win on duplicate keys
        part-<ns>-<id>.parquet         # (either format; both may be mixed in one directory)

Why shards: precomputing runs on a Kaggle GPU session that may be preempted. Every flush writes
a new, atomically renamed file, so finished work survives and a cache can be grown across
sessions. Several directories can be merged simply by reading them together (``read_roots``),
which is how an earlier run's output, attached to a notebook as a Kaggle Dataset, is reused.

A record is either features (``ok``) or an ``error`` string (a deterministic per-input failure,
cached so it is not retried; see ``precompute --retry-failed``). Keys are
``(molecule_key, target_key)`` with ``""`` for the part a provider's scope does not use.
"""

import atexit
import json
import os
import time
import uuid
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from molcompat.backends.base import ContractViolation, FeatureBackend
from molcompat.backends.keys import KEY_VERSION

SCHEMA_VERSION = 1
MANIFEST_NAME = "manifest.json"
MARKER = "molcompat-feature-cache"
_DISCOVERY_DEPTH = 3  # how far below a root to look for provider directories
SHARD_EXT = (".jsonl", ".parquet")

PARQUET_HINT = "Parquet support needs pyarrow: `pip install pyarrow` (preinstalled on Kaggle)."


@dataclass(frozen=True)
class ProviderInfo:
    """Identity and layout of one cached provider (read from its manifest)."""

    name: str
    fingerprint: str
    layer: str
    scope: str
    feature_names: tuple[str, ...]
    config: dict[str, Any] = field(compare=False, hash=False, default_factory=dict)
    versions: dict[str, str] = field(compare=False, hash=False, default_factory=dict)

    @property
    def provider_id(self) -> str:
        return f"{self.name}@{self.fingerprint}"

    def to_manifest(self) -> dict[str, Any]:
        return {
            "marker": MARKER,
            "schema": SCHEMA_VERSION,
            "key_version": KEY_VERSION,
            "name": self.name,
            "fingerprint": self.fingerprint,
            "layer": self.layer,
            "scope": self.scope,
            "feature_names": list(self.feature_names),
            "config": self.config,
            "versions": self.versions,
        }

    @classmethod
    def from_manifest(cls, data: Mapping[str, Any], where: Path) -> "ProviderInfo":
        if data.get("schema") != SCHEMA_VERSION or data.get("key_version") != KEY_VERSION:
            raise ValueError(
                f"{where}: cache schema/key version {data.get('schema')}/{data.get('key_version')} "
                f"is not supported (this molcompat reads {SCHEMA_VERSION}/{KEY_VERSION})"
            )
        return cls(
            name=data["name"],
            fingerprint=data["fingerprint"],
            layer=data["layer"],
            scope=data["scope"],
            feature_names=tuple(data["feature_names"]),
            config=dict(data.get("config", {})),
            versions=dict(data.get("versions", {})),
        )

    @classmethod
    def of(cls, backend: FeatureBackend) -> "ProviderInfo":
        return cls(
            name=backend.name,
            fingerprint=backend.fingerprint,
            layer=backend.layer,
            scope=backend.scope,
            feature_names=tuple(backend.feature_names),
            # round-trip through JSON so the stored config equals what a manifest read returns
            config=json.loads(json.dumps(backend.config, default=str)),
            versions=dict(backend.versions),
        )


@dataclass(frozen=True)
class Record:
    """Cached result for one key: ``features`` xor ``error``."""

    features: Mapping[str, float] | None = None
    error: str | None = None

    def __post_init__(self) -> None:
        if (self.features is None) == (self.error is None):
            raise ValueError("a Record has exactly one of features / error")

    @property
    def ok(self) -> bool:
        return self.features is not None


Key = tuple[str, str]


class FeatureCache:
    """Read/write access to the feature shards under ``root`` (plus read-only ``read_roots``).

    Writes are buffered and become durable on ``flush()`` (also triggered every ``flush_every``
    records, on leaving a ``with`` block, and at interpreter exit). ``fmt`` is the format of newly
    written shards (``"jsonl"`` needs nothing; ``"parquet"`` needs pyarrow); reading handles both.
    """

    def __init__(
        self,
        root: str | Path,
        *,
        read_roots: Sequence[str | Path] = (),
        fmt: str = "jsonl",
        flush_every: int = 512,
    ):
        if fmt not in ("jsonl", "parquet"):
            raise ValueError(f"fmt must be 'jsonl' or 'parquet', got {fmt!r}")
        if fmt == "parquet":
            _require_pyarrow()
        if flush_every < 1:
            raise ValueError("flush_every must be >= 1")
        self.root = Path(root)
        self.read_roots = tuple(Path(r) for r in read_roots)
        self.fmt = fmt
        self.flush_every = flush_every
        self._dirs: dict[str, list[Path]] | None = None  # provider_id -> directories
        self._infos: dict[str, ProviderInfo] = {}
        self._index: dict[str, dict[Key, Record]] = {}
        self._pending: dict[str, list[tuple[Key, Record]]] = {}
        self._last_ns = 0
        atexit.register(self._flush_at_exit)

    @classmethod
    def default(
        cls, *, extra_read_roots: Sequence[str | Path] = (), **kwargs: Any
    ) -> "FeatureCache":
        """The conventional location: ``<cache_dir>/features``, also reading attached datasets.

        Locally that is ``data/raw/features``; on Kaggle writes go to ``/kaggle/working/cache/
        features`` and every dataset or notebook output under ``/kaggle/input`` is searched for
        providers (``molcompat.parallel.discover_attached_shards``), so an earlier run's output
        attached to the notebook is reused.
        """
        from molcompat.parallel import discover_attached_shards
        from molcompat.runtime import cache_dir, data_dir

        # the input directory, plus the shard folders of every attached Dataset or notebook output
        # (they sit deeper than a root is searched: ``notebooks/<user>/<slug>/cache/step4/...``)
        read_roots = [data_dir(), *discover_attached_shards(), *extra_read_roots]
        return cls(cache_dir() / "features", read_roots=read_roots, **kwargs)

    # ----- discovery -------------------------------------------------------------------------

    def refresh(self) -> None:
        """Forget what was discovered/loaded (call after another process added shards)."""
        self.flush()
        self._dirs = None
        self._infos.clear()
        self._index.clear()

    def _discover(self) -> dict[str, list[Path]]:
        if self._dirs is not None:
            return self._dirs
        dirs: dict[str, list[Path]] = {}
        for base in (self.root, *self.read_roots):
            for manifest in _find_manifests(base):
                try:
                    data = json.loads(manifest.read_text())
                except (OSError, json.JSONDecodeError):
                    continue  # not ours / unreadable: ignore, do not fail discovery
                if not isinstance(data, dict) or data.get("marker") != MARKER:
                    continue
                info = ProviderInfo.from_manifest(data, manifest)
                known = self._infos.get(info.provider_id)
                if known is not None and known.feature_names != info.feature_names:
                    raise ValueError(
                        f"{manifest}: provider {info.provider_id} declares different feature "
                        f"names than another copy of it; refusing to merge"
                    )
                self._infos[info.provider_id] = known or info
                found = dirs.setdefault(info.provider_id, [])
                if manifest.parent not in found:  # the same folder can sit under two roots
                    found.append(manifest.parent)
        self._dirs = dirs
        return dirs

    def providers(self) -> list[ProviderInfo]:
        """Every provider found under the roots, sorted by id."""
        self._discover()
        return [self._infos[pid] for pid in sorted(self._infos)]

    def resolve(self, name: str, fingerprint: str | None = None) -> ProviderInfo:
        """The provider called ``name`` (and, if given, starting with ``fingerprint``).

        Raises ``KeyError`` if there is none and ``ValueError`` if several match: then pass the
        fingerprint, e.g. ``"mace@3fa9c01b22de"`` shows up in ``providers()``.
        """
        matches = [
            p
            for p in self.providers()
            if p.name == name and (fingerprint is None or p.fingerprint.startswith(fingerprint))
        ]
        if not matches:
            known = ", ".join(p.provider_id for p in self.providers()) or "none"
            raise KeyError(
                f"no cached provider {name!r}"
                + (f" with fingerprint {fingerprint!r}" if fingerprint else "")
                + f" under {self.root} (found: {known})"
            )
        if len(matches) > 1:
            options = "; ".join(f"{p.fingerprint}: {p.config}" for p in matches)
            raise ValueError(
                f"{len(matches)} cached configurations of {name!r}; pass a fingerprint ({options})"
            )
        return matches[0]

    def register(self, backend: FeatureBackend) -> ProviderInfo:
        """Make sure ``backend`` has a provider directory under ``root`` (writes its manifest)."""
        backend.check_names()
        info = ProviderInfo.of(backend)
        directory = self.root / info.provider_id
        manifest = directory / MANIFEST_NAME
        if manifest.exists():
            existing = ProviderInfo.from_manifest(json.loads(manifest.read_text()), manifest)
            if existing.feature_names != info.feature_names:
                raise ValueError(
                    f"{manifest}: cached feature names differ from {info.provider_id}'s; the "
                    f"backend changed without its config changing. Use a new cache directory."
                )
        else:
            directory.mkdir(parents=True, exist_ok=True)
            _write_atomic(manifest, json.dumps(info.to_manifest(), indent=2).encode() + b"\n")
        dirs = self._discover()
        if directory not in dirs.setdefault(info.provider_id, []):
            dirs[info.provider_id].append(directory)
        self._infos.setdefault(info.provider_id, info)
        return self._infos[info.provider_id]

    # ----- reading ---------------------------------------------------------------------------

    def _records(self, info: ProviderInfo) -> dict[Key, Record]:
        pid = info.provider_id
        if pid not in self._index:
            shards = [s for d in self._discover().get(pid, []) for s in _shard_files(d)]
            index: dict[Key, Record] = {}
            for shard in sorted(shards, key=lambda p: p.name):  # time-ordered names: later wins
                for key, record in _read_shard(shard, info):
                    index[key] = record
            self._index[pid] = index
        return self._index[pid]

    def get(self, info: ProviderInfo, molecule: str, target: str) -> Record | None:
        return self._records(info).get((molecule, target))

    def __len__(self) -> int:
        return sum(len(self._records(p)) for p in self.providers())

    def count(self, info: ProviderInfo) -> dict[str, int]:
        """``{"ok": n, "failed": m}`` for one provider."""
        records = self._records(info).values()
        ok = sum(r.ok for r in records)
        return {"ok": ok, "failed": len(records) - ok}

    def items(self, info: ProviderInfo) -> Iterator[tuple[Key, Record]]:
        yield from sorted(self._records(info).items())

    # ----- writing ---------------------------------------------------------------------------

    def put(self, info: ProviderInfo, molecule: str, target: str, record: Record) -> None:
        """Buffer ``record``; it is visible to ``get`` immediately and durable after ``flush``."""
        if record.features is not None and set(record.features) != set(info.feature_names):
            raise ContractViolation(
                f"{info.provider_id}: record features {sorted(record.features)} do not match "
                f"the provider's {list(info.feature_names)}"
            )
        self._records(info)[(molecule, target)] = record
        self._pending.setdefault(info.provider_id, []).append(((molecule, target), record))
        if sum(len(v) for v in self._pending.values()) >= self.flush_every:
            self.flush()

    def flush(self) -> list[Path]:
        """Write buffered records as new shards (one per provider). Returns the new files."""
        written: list[Path] = []
        for pid, pending in list(self._pending.items()):
            if not pending:
                continue
            info = self._infos[pid]
            directory = self.root / pid
            directory.mkdir(parents=True, exist_ok=True)
            if not (directory / MANIFEST_NAME).exists():  # provider came from a read-only root
                _write_atomic(
                    directory / MANIFEST_NAME, json.dumps(info.to_manifest(), indent=2).encode()
                )
                self._discover().setdefault(pid, []).append(directory)
            path = directory / f"part-{self._next_stamp():020d}-{uuid.uuid4().hex[:8]}.{self.fmt}"
            _write_shard(path, info, pending, self.fmt)
            written.append(path)
            self._pending[pid] = []
        return written

    def _next_stamp(self) -> int:
        self._last_ns = max(time.time_ns(), self._last_ns + 1)
        return self._last_ns

    def _flush_at_exit(self) -> None:
        try:
            self.flush()
        except Exception as exc:  # never raise from atexit; the user must still hear about it
            print(f"molcompat: could not flush feature cache {self.root}: {exc}")

    def __enter__(self) -> "FeatureCache":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.flush()


# ----- shard IO ------------------------------------------------------------------------------


def _find_manifests(base: Path) -> Iterator[Path]:
    if not base.is_dir():
        return
    base_depth = len(base.parts)
    for current, subdirs, files in os.walk(base):
        depth = len(Path(current).parts) - base_depth
        if MANIFEST_NAME in files:
            yield Path(current) / MANIFEST_NAME
        if depth >= _DISCOVERY_DEPTH:
            subdirs[:] = []
        else:
            subdirs.sort()


def _shard_files(directory: Path) -> list[Path]:
    return [p for p in directory.iterdir() if p.name.startswith("part-") and p.suffix in SHARD_EXT]


def _write_atomic(path: Path, data: bytes) -> None:
    tmp = path.with_name(f".{path.name}.{uuid.uuid4().hex[:8]}.tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _require_pyarrow() -> None:
    try:
        import pyarrow  # noqa: F401
    except ImportError as exc:
        raise ImportError(PARQUET_HINT) from exc


def _write_shard(
    path: Path, info: ProviderInfo, pending: Sequence[tuple[Key, Record]], fmt: str
) -> None:
    if fmt == "jsonl":
        lines = []
        for (molecule, target), record in pending:
            row: dict[str, Any] = {"molecule": molecule, "target": target}
            if record.features is not None:
                row["features"] = {n: float(record.features[n]) for n in info.feature_names}
            else:
                row["error"] = record.error
            lines.append(json.dumps(row, separators=(",", ":")))
        _write_atomic(path, ("\n".join(lines) + "\n").encode())
        return

    _require_pyarrow()
    import pyarrow as pa
    import pyarrow.parquet as pq

    columns: dict[str, list[Any]] = {
        "molecule": [k[0] for k, _ in pending],
        "target": [k[1] for k, _ in pending],
        "error": [r.error for _, r in pending],
    }
    for name in info.feature_names:
        columns[name] = [
            float(r.features[name]) if r.features is not None else float("nan") for _, r in pending
        ]
    tmp = path.with_name(f".{path.name}.{uuid.uuid4().hex[:8]}.tmp")
    pq.write_table(pa.table(columns), tmp)
    os.replace(tmp, path)


def _read_shard(path: Path, info: ProviderInfo) -> Iterator[tuple[Key, Record]]:
    try:
        if path.suffix == ".jsonl":
            yield from _read_jsonl(path, info)
        else:
            yield from _read_parquet(path, info)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        raise ValueError(f"{path}: unreadable cache shard ({exc})") from exc


def _read_jsonl(path: Path, info: ProviderInfo) -> Iterator[tuple[Key, Record]]:
    names = set(info.feature_names)
    with path.open() as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.strip():
                continue
            row = json.loads(line)
            key = (row["molecule"], row["target"])
            if "error" in row:
                yield key, Record(error=str(row["error"]))
                continue
            features = row["features"]
            if set(features) != names:
                raise ValueError(f"line {lineno}: features do not match the manifest")
            yield key, Record(features={n: float(features[n]) for n in info.feature_names})


def _read_parquet(path: Path, info: ProviderInfo) -> Iterator[tuple[Key, Record]]:
    _require_pyarrow()
    import pyarrow.parquet as pq

    table = pq.read_table(path).to_pydict()
    missing = [n for n in ("molecule", "target", "error", *info.feature_names) if n not in table]
    if missing:
        raise ValueError(f"missing columns {missing}")
    for i, (molecule, target, error) in enumerate(
        zip(table["molecule"], table["target"], table["error"], strict=True)
    ):
        key = (molecule, target)
        if error is not None:
            yield key, Record(error=error)
        else:
            yield key, Record(features={n: float(table[n][i]) for n in info.feature_names})
