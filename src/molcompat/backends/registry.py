"""Backend registry: look backends up by name and build them from ``name:key=value`` specs."""

import json
from dataclasses import dataclass
from typing import Any

from molcompat.backends.base import Availability, FeatureBackend
from molcompat.backends.biology.boltz2 import Boltz2Backend
from molcompat.backends.biology.esm2 import Esm2Backend
from molcompat.backends.physics.mace import MaceBackend
from molcompat.backends.physics.rdkit_strain import RDKitStrainBackend

#: Compute backends that ``molcompat features precompute`` can run.
BACKENDS: dict[str, type[FeatureBackend]] = {
    cls.name: cls for cls in (RDKitStrainBackend, MaceBackend, Esm2Backend, Boltz2Backend)
}


@dataclass(frozen=True)
class BackendListing:
    name: str
    layer: str
    scope: str
    availability: Availability


def list_backends() -> list[BackendListing]:
    """Every registered backend with its layer, scope and whether it can run here."""
    return [
        BackendListing(name, cls.layer, cls.scope, cls.availability())
        for name, cls in sorted(BACKENDS.items())
    ]


def parse_spec(spec: str) -> tuple[str, dict[str, Any]]:
    """Split ``"mace:model=medium,dtype=float32"`` into ``("mace", {...})``.

    Values are read as JSON when possible (``true``, ``3``, ``0.5``, ``null``), otherwise kept as
    strings. Commas separate options, so list-valued options are not expressible here.
    """
    name, _, rest = spec.partition(":")
    options: dict[str, Any] = {}
    for part in filter(None, (p.strip() for p in rest.split(","))):
        key, sep, raw = part.partition("=")
        if not sep or not key.strip():
            raise ValueError(f"backend option {part!r} in {spec!r} must look like key=value")
        try:
            options[key.strip()] = json.loads(raw)
        except json.JSONDecodeError:
            options[key.strip()] = raw
    return name.strip(), options


def create_backend(spec: str) -> FeatureBackend:
    """Build a backend from a spec string (see ``parse_spec``)."""
    name, options = parse_spec(spec)
    if name not in BACKENDS:
        raise ValueError(f"unknown backend {name!r}; available: {', '.join(sorted(BACKENDS))}")
    try:
        return BACKENDS[name](**options)
    except TypeError as exc:  # unknown/misspelled option
        raise ValueError(f"bad options for backend {name!r}: {exc}") from exc
