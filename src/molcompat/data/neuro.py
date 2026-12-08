"""Target-bound neuroscience benchmark data: ChEMBL binding data for ONE human CNS protein plus
that protein's UniProt sequence and binding-site residues.

Unlike ClinTox or the approved-drug set, these tasks are tied to a `Target`, so the Biology layer
has something to score against: ``Target(sequence=..., pocket_residues=...)`` feeds ESM-2 (the
pocket's conservation proxies) and Boltz-2 (a per-molecule affinity for this target).

Two raw files, each a compact JSON snapshot that is downloaded once and then found again by name
(cache / data dir / any attached Kaggle Dataset), exactly like the other loaders:

* ``chembl_<id>_activities.json``: the ChEMBL activities of one target (binding assays, ``Ki`` /
  ``Kd`` / ``IC50`` with a pChEMBL value), with the ChEMBL release and the UniProt accession(s)
  ChEMBL maps the target to;
* ``uniprot_<accession>.json``: the sequence and the "Binding site" annotation of the UniProt
  entry (the residues that contact a ligand in the deposited structures).

Labels. A molecule is a binder (``active = 1``) when the MEDIAN pChEMBL value of its accepted
measurements is >= ``active_pchembl`` and a non-binder (``0``) when it is below
``inactive_pchembl`` (default: the same value, so there is no grey zone; set it lower to leave
molecules in between unlabelled, which are then counted as dropped). Both thresholds are working
defaults, never validated cut-offs: pChEMBL 6.0 is 1 uM, a common convention.

Every measurement that is not used is counted by reason in ``provenance["activity_summary"]``.
"""

import json
import math
import re
import urllib.parse
from collections import Counter
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path
from statistics import median
from typing import Any

from molcompat.chem.standardize import StandardizeConfig
from molcompat.data.fetch import CHEMBL_API, get_json, locate, sha256_of
from molcompat.data.preprocess import MergeFn, RawRow, preprocess
from molcompat.data.records import MoleculeDataset
from molcompat.runtime import cache_dir
from molcompat.target import CNS_TAG, Target

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"

#: Binding affinities only (``EC50`` is functional potency, not affinity), human target, binding
#: assays (``assay_type=B``). The filters are repeated when parsing a snapshot, so a snapshot
#: made some other way cannot slip other measurements in.
ACTIVITY_TYPES = ("Ki", "Kd", "IC50")
HUMAN = "Homo sapiens"
ACTIVITY_FIELDS = (
    "activity_id,molecule_chembl_id,canonical_smiles,pchembl_value,standard_type,"
    "standard_relation,standard_units,standard_value,assay_chembl_id,assay_type,"
    "target_chembl_id,target_organism,data_validity_comment,potential_duplicate,document_year"
)

#: Working default for "binder": pChEMBL >= 6.0 (<= 1 uM). A convention, not a validated cut-off.
DEFAULT_ACTIVE_PCHEMBL = 6.0

# UniProt accession syntax (https://www.uniprot.org/help/accession_numbers): checked because the
# accession becomes part of a URL and of a file name.
_ACCESSION = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
_CHEMBL_ID = re.compile(r"^CHEMBL[0-9]+$")


@dataclass(frozen=True)
class NeuroTargetSpec:
    """A benchmark target: the task is named ``neuro-<key>``."""

    key: str
    gene: str
    chembl_id: str  # ChEMBL target (a SINGLE PROTEIN target)
    uniprot: str  # accession; checked against ChEMBL's own mapping when fetching
    protein: str

    def __post_init__(self) -> None:
        if not _ACCESSION.match(self.uniprot):
            raise ValueError(f"{self.uniprot!r} is not a UniProt accession")
        if not _CHEMBL_ID.match(self.chembl_id):
            raise ValueError(f"{self.chembl_id!r} is not a ChEMBL id")

    @property
    def activities_file(self) -> str:
        return f"chembl_{self.chembl_id.lower()}_activities.json"

    @property
    def uniprot_file(self) -> str:
        return f"uniprot_{self.uniprot}.json"


NEURO_TARGETS: dict[str, NeuroTargetSpec] = {
    spec.key: spec
    for spec in (
        NeuroTargetSpec("drd2", "DRD2", "CHEMBL217", "P14416", "D(2) dopamine receptor"),
        NeuroTargetSpec("5ht2a", "HTR2A", "CHEMBL224", "P28223", "5-hydroxytryptamine receptor 2A"),
    )
}


def neuro_target_spec(key: str) -> NeuroTargetSpec:
    if key not in NEURO_TARGETS:
        raise ValueError(
            f"unknown neuroscience target {key!r}; choose from {sorted(NEURO_TARGETS)}"
        )
    return NEURO_TARGETS[key]


# --- downloading the snapshots ------------------------------------------------------------------


def _chembl_number(chembl_id: str) -> tuple[int, str]:
    digits = chembl_id.removeprefix("CHEMBL")
    return (int(digits) if digits.isdigit() else 1 << 62, chembl_id)


def _write_json(payload: dict, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    part.write_text(json.dumps(payload, indent=0, sort_keys=True))
    part.replace(dest)
    return dest


def _compact_activity(record: dict) -> dict:
    return {
        "activity_id": record.get("activity_id"),
        "molecule_chembl_id": record["molecule_chembl_id"],
        "smiles": record.get("canonical_smiles"),
        "pchembl": record.get("pchembl_value"),
        "type": record.get("standard_type"),
        "relation": record.get("standard_relation"),
        "units": record.get("standard_units"),
        "value": record.get("standard_value"),
        "assay_chembl_id": record.get("assay_chembl_id"),
        "assay_type": record.get("assay_type"),
        "organism": record.get("target_organism"),
        "validity_comment": record.get("data_validity_comment"),
        "potential_duplicate": record.get("potential_duplicate"),
        "year": record.get("document_year"),
    }


def fetch_chembl_activities(
    spec: NeuroTargetSpec, dest: str | Path, *, page_size: int = 1000, timeout: float = 120
) -> Path:
    """Snapshot the binding activities of ``spec``'s ChEMBL target into a compact JSON file.

    Pages are requested in a fixed order (``activity_id``), each page retries transient errors on
    its own, and the number of records received must equal the count ChEMBL announced. The
    target's UniProt accessions, as ChEMBL maps them, are recorded and must include
    ``spec.uniprot``: a wrong id pair fails here instead of silently pairing a protein with
    another protein's ligands. Records are sorted for a deterministic file; keep the snapshot
    (e.g. as a Kaggle Dataset) if you need exactly reproducible results.
    """
    dest = Path(dest)
    version = get_json(f"{CHEMBL_API}/status.json", timeout).get("chembl_db_version", "unknown")
    info = get_json(f"{CHEMBL_API}/target/{spec.chembl_id}.json", timeout)
    accessions = sorted(
        {c["accession"] for c in info.get("target_components") or [] if c.get("accession")}
    )
    if spec.uniprot not in accessions:
        raise RuntimeError(
            f"ChEMBL maps {spec.chembl_id} to UniProt {accessions or 'nothing'}, "
            f"not {spec.uniprot}: refusing to pair them"
        )
    query = urllib.parse.urlencode(
        {
            "target_chembl_id": spec.chembl_id,
            "pchembl_value__isnull": "false",
            "standard_type__in": ",".join(ACTIVITY_TYPES),
            "assay_type": "B",
            "order_by": "activity_id",
            "only": ACTIVITY_FIELDS,
            "limit": page_size,
            "offset": 0,
        },
        safe=",",
    )
    url: str | None = f"{CHEMBL_API}/activity.json?{query}"
    records: list[dict] = []
    expected = None
    while url:
        page = get_json(url, timeout)
        expected = page["page_meta"]["total_count"]
        records.extend(_compact_activity(r) for r in page["activities"])
        nxt = page["page_meta"].get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
    if expected is not None and len(records) != expected:
        raise RuntimeError(f"ChEMBL returned {len(records)} activities, expected {expected}")
    records.sort(
        key=lambda r: (
            _chembl_number(r["molecule_chembl_id"]),
            str(r["assay_chembl_id"]),
            str(r["type"]),
            str(r["value"]),
            r["activity_id"] or 0,
        )
    )
    return _write_json(
        {
            "chembl_db_version": version,
            "target": {
                "chembl_id": spec.chembl_id,
                "name": info.get("pref_name"),
                "organism": info.get("organism"),
                "type": info.get("target_type"),
                "uniprot_accessions": accessions,
            },
            "query": {
                "standard_type": list(ACTIVITY_TYPES),
                "assay_type": "B",
                "pchembl_value": "not null",
            },
            "activities": records,
        },
        dest,
    )


def _compact_uniprot(raw: dict) -> dict:
    """The parts of a UniProt entry the Target needs (the full JSON is ~100 kB)."""
    sites = []
    for feature in raw.get("features", []):
        if feature.get("type") != "Binding site":
            continue
        where = feature["location"]
        ligand = feature.get("ligand") or {}
        sites.append(
            {
                "start": where["start"]["value"],
                "end": where["end"]["value"],
                "modifiers": [where["start"].get("modifier"), where["end"].get("modifier")],
                "ligand": ligand.get("name"),
                "ligand_id": ligand.get("id"),
                "evidence": sorted(
                    f"{e['source']}:{e['id']}"
                    for e in feature.get("evidences", [])
                    if e.get("source") and e.get("id")
                ),
            }
        )
    genes = raw.get("genes") or [{}]
    audit = raw.get("entryAudit") or {}
    recommended = (raw.get("proteinDescription") or {}).get("recommendedName") or {}
    return {
        "accession": raw["primaryAccession"],
        "entry_name": raw.get("uniProtkbId"),
        "protein": (recommended.get("fullName") or {}).get("value"),
        "gene": (genes[0].get("geneName") or {}).get("value"),
        "organism": (raw.get("organism") or {}).get("scientificName"),
        "taxon_id": (raw.get("organism") or {}).get("taxonId"),
        "entry_version": audit.get("entryVersion"),
        "sequence_version": audit.get("sequenceVersion"),
        "sequence": raw["sequence"]["value"],
        "sequence_length": raw["sequence"]["length"],
        "binding_sites": sites,
    }


def fetch_uniprot_record(spec: NeuroTargetSpec, dest: str | Path, *, timeout: float = 120) -> Path:
    """Snapshot the sequence and binding-site annotation of ``spec.uniprot`` (compact JSON)."""
    record = _compact_uniprot(get_json(f"{UNIPROT_API}/{spec.uniprot}.json", timeout))
    if record["accession"] != spec.uniprot:
        raise RuntimeError(f"UniProt answered {record['accession']} for {spec.uniprot}")
    if len(record["sequence"]) != record["sequence_length"]:
        raise RuntimeError(f"UniProt {spec.uniprot}: sequence length does not match its record")
    return _write_json(record, Path(dest))


# --- activities -> molecules --------------------------------------------------------------------


@dataclass(frozen=True)
class ActivitySummary:
    """What happened to the measurements of one snapshot (``n_records == n_used + dropped``)."""

    n_records: int
    n_used: int
    n_molecules: int
    dropped: dict[str, int]

    def to_dict(self) -> dict:
        return {
            "n_records": self.n_records,
            "n_used": self.n_used,
            "n_molecules": self.n_molecules,
            "dropped": dict(sorted(self.dropped.items())),
        }


def _reject_reason(record: dict) -> str | None:
    """Why a measurement is not used, or None if it is."""
    if not record.get("smiles"):
        return "no structure"
    if record.get("organism") != HUMAN:
        return "target organism is not Homo sapiens"
    if record.get("type") not in ACTIVITY_TYPES:
        return "not a Ki / Kd / IC50 value"
    if record.get("assay_type") not in (None, "B"):
        return "not a binding assay"
    if record.get("relation") != "=":
        return "relation is not '='"
    if record.get("validity_comment"):
        return "has a data validity comment"
    if record.get("potential_duplicate"):
        return "flagged as a potential duplicate"
    try:
        value = float(record.get("pchembl"))  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return "no pChEMBL value"
    return None if math.isfinite(value) else "no pChEMBL value"


def aggregate_activities(snapshot: dict) -> tuple[list[RawRow], ActivitySummary]:
    """One row per ChEMBL molecule: the median pChEMBL of its accepted measurements
    (``pchembl``) and how many there were (``n_measurements``). Rows follow ChEMBL id order."""
    records = snapshot.get("activities")
    if not isinstance(records, list):
        raise ValueError("not a ChEMBL activities snapshot: no 'activities' list")
    dropped: Counter[str] = Counter()
    by_molecule: dict[str, list[float]] = {}
    smiles: dict[str, str] = {}
    for record in records:
        reason = _reject_reason(record)
        if reason is not None:
            dropped[reason] += 1
            continue
        molecule = record["molecule_chembl_id"]
        by_molecule.setdefault(molecule, []).append(float(record["pchembl"]))
        smiles.setdefault(molecule, record["smiles"])
    rows = [
        RawRow(
            molecule,
            None,
            smiles[molecule],
            {"pchembl": float(median(values)), "n_measurements": len(values)},
        )
        for molecule, values in sorted(by_molecule.items(), key=lambda kv: _chembl_number(kv[0]))
    ]
    n_used = sum(len(v) for v in by_molecule.values())
    return rows, ActivitySummary(len(records), n_used, len(rows), dict(dropped))


def _binder_label(pchembl: float, active: float, inactive: float) -> int | None:
    if pchembl >= active:
        return 1
    if pchembl < inactive:
        return 0
    return None  # grey zone


def _resolve(spec: NeuroTargetSpec, filename: str, path: str | Path | None, fetcher) -> Path:
    if path:
        return Path(path)
    found = locate(filename)
    return found if found is not None else fetcher(spec, cache_dir() / filename)


def _read_json(path: Path, what: str) -> dict:
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        raise ValueError(f"{path}: not a readable {what} snapshot: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(f"{path}: not a {what} snapshot (expected a JSON object)")
    return data


def load_neuro_activities(
    key: str,
    path: str | Path | None = None,
    *,
    active_pchembl: float = DEFAULT_ACTIVE_PCHEMBL,
    inactive_pchembl: float | None = None,
    config: StandardizeConfig | None = None,
) -> MoleculeDataset:
    """Molecules with measured binding to the ``key`` target (see the module docstring).

    Labels: ``active`` (1 binder / 0 non-binder / None in the grey zone), ``pchembl`` (median
    over a molecule's measurements; over several ChEMBL ids of one standardized parent, the
    highest), ``n_measurements``. Parent/salt forms that disagree on ``pchembl`` are counted as
    label conflicts.
    """
    spec = neuro_target_spec(key)
    inactive = active_pchembl if inactive_pchembl is None else inactive_pchembl
    if not (math.isfinite(active_pchembl) and math.isfinite(inactive)) or inactive > active_pchembl:
        raise ValueError(
            f"need inactive_pchembl <= active_pchembl, got {inactive} and {active_pchembl}"
        )
    local = _resolve(spec, spec.activities_file, path, fetch_chembl_activities)
    snapshot = _read_json(local, "ChEMBL activities")
    rows, summary = aggregate_activities(snapshot)
    merge: dict[str, MergeFn] = {
        "pchembl": max,  # type: ignore[dict-item]
        "n_measurements": lambda a, b: a + b,  # type: ignore[operator]
    }
    records, report = preprocess(rows, f"neuro_{spec.key}", config, merge)
    labelled = []
    n_grey = 0
    for record in records:
        label = _binder_label(float(record.labels["pchembl"]), active_pchembl, inactive)  # type: ignore[arg-type]
        n_grey += label is None
        labelled.append(replace(record, labels={**record.labels, "active": label}))
    target_info = snapshot.get("target") or {}
    provenance = {
        "raw_file": local.name,
        "raw_sha256": sha256_of(local),
        "chembl_db_version": str(snapshot.get("chembl_db_version", "unknown")),
        "target_chembl_id": str(target_info.get("chembl_id", spec.chembl_id)),
        "uniprot_accessions": ",".join(target_info.get("uniprot_accessions") or ()),
        "active_pchembl": str(active_pchembl),
        "inactive_pchembl": str(inactive),
        "n_grey_zone": str(n_grey),
        "activity_summary": json.dumps(summary.to_dict(), sort_keys=True),
    }
    return MoleculeDataset(f"neuro_{spec.key}", labelled, report, provenance)


# --- the protein --------------------------------------------------------------------------------


def target_from_uniprot(spec: NeuroTargetSpec, record: dict) -> Target:
    """The `Target` of a UniProt snapshot: sequence, binding-site residues, the ``cns`` tag.

    The pocket is the union of UniProt's "Binding site" residues with an exact position. They
    are the residues that contact the ligand in the deposited structures (for DRD2 and 5-HT2A
    the endogenous agonist), a handful of contact residues, not a full pocket definition.
    Residues with an inexact position are skipped and counted in ``metadata``.
    """
    if record.get("accession") != spec.uniprot:
        raise ValueError(f"snapshot is for {record.get('accession')!r}, expected {spec.uniprot}")
    residues: set[int] = set()
    ligands: set[str] = set()
    evidence: set[str] = set()
    inexact = 0
    for site in record.get("binding_sites", []):
        if any(m != "EXACT" for m in site.get("modifiers", ["EXACT", "EXACT"])):
            inexact += 1
            continue
        residues.update(range(int(site["start"]), int(site["end"]) + 1))
        if site.get("ligand"):
            ligands.add(site["ligand"])
        evidence.update(site.get("evidence", ()))
    return Target(
        name=spec.gene,
        identifier=spec.uniprot,
        tags=frozenset({CNS_TAG}),
        sequence=record["sequence"],
        pocket_residues=tuple(sorted(residues)),
        metadata={
            "chembl_target_id": spec.chembl_id,
            "protein": record.get("protein") or spec.protein,
            "organism": record.get("organism"),
            "uniprot_entry_version": record.get("entry_version"),
            "pocket_source": "UniProt 'Binding site' annotation (ligand-contact residues)",
            "pocket_ligands": sorted(ligands),
            "pocket_evidence": sorted(evidence),
            "pocket_sites_skipped_inexact": inexact,
        },
    )


def load_neuro_target(key: str, path: str | Path | None = None) -> Target:
    """The `Target` of the ``key`` benchmark protein (downloads the UniProt record if needed)."""
    spec = neuro_target_spec(key)
    local = _resolve(spec, spec.uniprot_file, path, fetch_uniprot_record)
    return target_from_uniprot(spec, _read_json(local, "UniProt"))


def load_neuro(
    key: str,
    path: str | Path | None = None,
    *,
    target_path: str | Path | None = None,
    **options: Any,
) -> tuple[MoleculeDataset, Target]:
    """Activities and protein of one benchmark target, checked to belong together: the UniProt
    accession of the target must be among those ChEMBL mapped its target to. ``options`` are the
    label thresholds of `load_neuro_activities`."""
    dataset = load_neuro_activities(key, path, **options)
    target = load_neuro_target(key, target_path)
    accessions = [a for a in dataset.provenance.get("uniprot_accessions", "").split(",") if a]
    if accessions and target.identifier not in accessions:
        raise ValueError(
            f"the activities are for UniProt {accessions}, the target record is {target.identifier}"
        )
    return dataset, target


def neuro_loader(key: str):
    """``load_neuro_activities`` for one target, for the dataset registry."""
    return partial(load_neuro_activities, key)
