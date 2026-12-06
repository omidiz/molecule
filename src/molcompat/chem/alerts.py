"""Structural alerts (PAINS / Brenk / NIH) via RDKit's built-in filter catalogs."""

from collections.abc import Sequence
from dataclasses import dataclass

from molcompat._optional import RDKIT_HINT

try:
    from rdkit import Chem
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
except ImportError as exc:
    raise ImportError(RDKIT_HINT) from exc

CATALOGS = ("PAINS", "BRENK", "NIH")


@dataclass(frozen=True)
class AlertReport:
    counts: dict[str, int]  # catalog -> number of matched alerts
    matches: dict[str, tuple[str, ...]]  # catalog -> alert descriptions


class AlertScreen:
    """Counts alerts in every catalog; ``veto_catalogs`` decides which ones are hard vetoes.

    PAINS flags assay-interference chemotypes. BRENK and NIH are broad "unwanted functionality"
    lists that also flag many approved drugs (e.g. aspirin's phenol ester), so they default to
    informational features rather than vetoes.
    """

    def __init__(self, veto_catalogs: Sequence[str] = ("PAINS",)):
        unknown = set(veto_catalogs) - set(CATALOGS)
        if unknown:
            raise ValueError(f"unknown catalogs {sorted(unknown)}; choose from {CATALOGS}")
        self.veto_catalogs = tuple(veto_catalogs)
        self._catalogs: dict[str, FilterCatalog] = {}
        for name in CATALOGS:
            params = FilterCatalogParams()
            params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
            self._catalogs[name] = FilterCatalog(params)

    def screen(self, mol: "Chem.Mol") -> AlertReport:
        matches = {
            name: tuple(sorted(e.GetDescription() for e in catalog.GetMatches(mol)))
            for name, catalog in self._catalogs.items()
        }
        return AlertReport({n: len(m) for n, m in matches.items()}, matches)

    def veto_reasons(self, report: AlertReport) -> tuple[str, ...]:
        return tuple(
            f"{catalog}:{description}"
            for catalog in self.veto_catalogs
            for description in report.matches[catalog]
        )
