"""Loaders for public benchmark datasets: approved drugs, clinical failures, metabolites.

Every loader takes an optional local ``path`` (use it offline, e.g. a Kaggle Dataset). Without
one it looks for the raw file in the cache / data directories and downloads it if missing
(see ``molcompat.data.fetch``). Raw files are checksum-verified where upstream is immutable.
Loaders return standardized, de-duplicated `MoleculeDataset`s with a full preprocessing report.
"""

import csv
import gzip
import json
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import IO

from molcompat.chem.standardize import StandardizeConfig
from molcompat.data.fetch import (
    CHEMBL_APPROVED_FILE,
    RemoteFile,
    fetch,
    fetch_chembl_approved,
    locate,
    sha256_of,
)
from molcompat.data.neuro import NEURO_TARGETS, neuro_loader
from molcompat.data.preprocess import MergeFn, RawRow, preprocess
from molcompat.data.records import Label, MoleculeDataset
from molcompat.runtime import cache_dir

# MoleculeNet ClinTox: FDA-approved drugs vs. drugs that failed clinical trials for toxicity.
CLINTOX = RemoteFile(
    filename="clintox.csv.gz",
    url="https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz",
    sha256="7324a84a180ad9068d3847677c85d58e8432e82b3ae6ac95cf0e98b3a58d9697",
)

# Human-GEM v2.1.1 (curated human metabolic network): endogenous human metabolites with SMILES.
# Pinned to a release tag; v2.0.0 and earlier have no SMILES column.
HUMAN_GEM_TAG = "v2.1.1"
METABOLITES = RemoteFile(
    filename=f"human_gem_{HUMAN_GEM_TAG}_metabolites.tsv",
    url=(
        "https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/"
        f"{HUMAN_GEM_TAG}/model/metabolites.tsv"
    ),
    sha256="0b7509a37fe4e92bea3d1cbf2d0e7f87183ecf7bda81173770fa4a1a1ee32a96",
)


def _open_text(path: Path) -> IO[str]:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open("r", newline="")


def _flag(value: str | None) -> int | None:
    return None if value is None or value.strip() == "" else int(float(value))


def _text(value: str | None) -> str | None:
    return None if value is None or value.strip() == "" else value.strip()


# --- parsers: raw file -> RawRow ------------------------------------------------------------


def parse_clintox(path: Path) -> Iterator[RawRow]:
    with _open_text(path) as handle:
        for index, row in enumerate(csv.DictReader(handle)):
            labels: dict[str, Label] = {
                "fda_approved": _flag(row.get("FDA_APPROVED")),
                "ct_tox": _flag(row.get("CT_TOX")),
            }
            yield RawRow(str(index), None, row.get("smiles"), labels)


def parse_chembl_approved(path: Path) -> Iterator[RawRow]:
    payload = json.loads(path.read_text())
    for m in payload["molecules"]:
        labels: dict[str, Label] = {
            "withdrawn": int(bool(m.get("withdrawn_flag"))),
            "first_approval": m.get("first_approval"),
            "natural_product": m.get("natural_product"),
        }
        yield RawRow(
            m["molecule_chembl_id"], _text(m.get("pref_name")), m.get("canonical_smiles"), labels
        )


def parse_human_gem_metabolites(path: Path) -> Iterator[RawRow]:
    """One row per metabolite: Human-GEM lists each metabolite once per compartment."""
    with _open_text(path) as handle:
        rows: dict[str, dict[str, str]] = {}
        for row in csv.DictReader(handle, delimiter="\t"):
            key = row["metsNoComp"]
            if key not in rows or (not rows[key].get("metSmiles") and row.get("metSmiles")):
                rows[key] = row
    for key, row in rows.items():
        labels: dict[str, Label] = {
            "hmdb_id": _text(row.get("metHMDBID")),
            "chebi_id": _text(row.get("metChEBIID")),
            "kegg_id": _text(row.get("metKEGGID")),
        }
        yield RawRow(key, _text(row.get("metBiGGID")), row.get("metSmiles"), labels)


# --- loaders --------------------------------------------------------------------------------


def _build(
    name: str,
    path: Path,
    parser: Callable[[Path], Iterator[RawRow]],
    config: StandardizeConfig | None,
    provenance: dict[str, str],
    merge: dict[str, MergeFn] | None = None,
) -> MoleculeDataset:
    records, report = preprocess(parser(path), name, config, merge)
    provenance = {"raw_file": path.name, "raw_sha256": sha256_of(path), **provenance}
    return MoleculeDataset(name, records, report, provenance)


def load_clintox(
    path: str | Path | None = None, *, config: StandardizeConfig | None = None
) -> MoleculeDataset:
    """ClinTox. Labels: ``fda_approved``, ``ct_tox`` (failed a clinical trial for toxicity)."""
    local = Path(path) if path else fetch(CLINTOX)
    # A salt form that failed a trial (or was approved) must not erase the flag: merge with max.
    flags: dict[str, MergeFn] = {"fda_approved": max, "ct_tox": max}  # type: ignore[dict-item]
    return _build("clintox", local, parse_clintox, config, {"source_url": CLINTOX.url}, merge=flags)


def load_approved_drugs(
    path: str | Path | None = None, *, config: StandardizeConfig | None = None
) -> MoleculeDataset:
    """ChEMBL approved small molecules. Labels: ``withdrawn``, ``first_approval``,
    ``natural_product``. The first call downloads a snapshot (see ``fetch_chembl_approved``)."""
    local = Path(path) if path else locate(CHEMBL_APPROVED_FILE)
    if local is None:
        local = fetch_chembl_approved(cache_dir() / CHEMBL_APPROVED_FILE)
    version = json.loads(local.read_text()).get("chembl_db_version", "unknown")
    # Salts/forms of one parent: flags hold if any form has them; first approval is the earliest.
    policy: dict[str, MergeFn] = {
        "withdrawn": max,
        "natural_product": max,
        "first_approval": min,
    }  # type: ignore[dict-item]
    return _build(
        "approved_drugs",
        local,
        parse_chembl_approved,
        config,
        {"chembl_db_version": version},
        merge=policy,
    )


def load_metabolites(
    path: str | Path | None = None, *, config: StandardizeConfig | None = None
) -> MoleculeDataset:
    """Human metabolites from Human-GEM. Labels: ``hmdb_id``, ``chebi_id``, ``kegg_id``.

    CAVEAT: Human-GEM is a metabolic network, so besides endogenous metabolites it contains some
    xenobiotic/drug metabolism (e.g. diazepam, acetaminophen, metformin). ~4% of the structures
    are also approved drugs; many of those are truly endogenous (dopamine, tyrosine, biotin), so
    they are not removed automatically. Curate (e.g. by HMDB origin) if you need a strictly
    endogenous reference. The usual source, HMDB, sits behind a bot challenge and cannot be
    downloaded by script.
    """
    local = Path(path) if path else fetch(METABOLITES)
    return _build(
        "metabolites",
        local,
        parse_human_gem_metabolites,
        config,
        {"source_url": METABOLITES.url, "human_gem_tag": HUMAN_GEM_TAG},
    )


LOADERS: dict[str, Callable[..., MoleculeDataset]] = {
    "clintox": load_clintox,
    "approved_drugs": load_approved_drugs,
    "metabolites": load_metabolites,
    # Binding data of one CNS target (see molcompat.data.neuro): neuro_drd2, neuro_5ht2a.
    **{f"neuro_{key}": neuro_loader(key) for key in NEURO_TARGETS},
}


def load_dataset(name: str, path: str | Path | None = None, **kwargs) -> MoleculeDataset:
    if name not in LOADERS:
        raise ValueError(f"unknown dataset {name!r}; choose from {sorted(LOADERS)}")
    return LOADERS[name](path, **kwargs)
