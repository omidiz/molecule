import csv
import json

import pytest

from molcompat.chem.standardize import StandardizeConfig, standardize
from molcompat.data import (
    LOADERS,
    MoleculeDataset,
    load_approved_drugs,
    load_clintox,
    load_dataset,
    load_metabolites,
)
from molcompat.data.fetch import sha256_of

CLINTOX = "clintox_tiny.csv.gz"
APPROVED = "approved_tiny.json"
METABOLITES = "metabolites_tiny.tsv"


def check_report(ds: MoleculeDataset):
    r = ds.report
    assert r.n_input == r.n_kept + sum(r.dropped.values()), "every input row must be accounted for"
    assert r.n_kept == len(ds)
    assert len({rec.smiles for rec in ds}) == len(ds), "canonical SMILES must be unique"
    for rec in ds:  # kept SMILES are already standardized (fixed point)
        assert standardize(rec.smiles).smiles == rec.smiles


def test_clintox_fixture(fixtures_dir):
    ds = load_clintox(fixtures_dir / CLINTOX)  # gzip'd, like the real file
    check_report(ds)
    assert ds.name == "clintox"
    assert ds.report.to_dict()["dropped"] == {
        "dummy_atoms": 1, "duplicate": 2, "invalid_smiles": 1, "no_carbon": 1, "too_small": 1,
    }  # fmt: skip
    assert ds.report.label_conflicts == {"ct_tox": 2, "fda_approved": 2}
    # Duplicate salt forms with disagreeing labels merge with max: the failure flag survives.
    both = [r for r in ds if r.labels["ct_tox"] == 1 and r.labels["fda_approved"] == 1]
    assert len(both) == 4  # 2 present in the raw file + 2 merged duplicate pairs
    assert set(ds.labels("ct_tox")) <= {0.0, 1.0} and ds.labels("fda_approved").sum() > 0


def test_approved_drugs_fixture(fixtures_dir):
    path = fixtures_dir / APPROVED
    ds = load_approved_drugs(path)
    check_report(ds)
    assert ds.report.dropped == {"duplicate": 2, "empty": 1, "no_carbon": 1}
    assert ds.provenance["chembl_db_version"] == "ChEMBL_37"
    assert ds.provenance["raw_sha256"] == sha256_of(path)
    assert sorted(r.name for r in ds if r.labels["withdrawn"]) == [
        "GATIFLOXACIN", "PHENOBARBITAL", "PHENYLBUTAZONE",
    ]  # fmt: skip
    # first_approval of merged duplicates is the earliest year across the raw forms
    raw = {m["molecule_chembl_id"]: m for m in json.loads(path.read_text())["molecules"]}
    years_by_smiles = {}
    for m in raw.values():
        s = standardize(m["canonical_smiles"] or "")
        if s.ok and m["first_approval"]:
            years_by_smiles.setdefault(s.smiles, []).append(m["first_approval"])
    for rec in ds:
        assert rec.labels["first_approval"] == min(years_by_smiles[rec.smiles])


def test_metabolites_fixture_collapses_compartments(fixtures_dir):
    ds = load_metabolites(fixtures_dir / METABOLITES)
    check_report(ds)
    assert ds.report.n_input == 23  # 59 compartment rows -> 23 metabolites
    assert ds.report.dropped == {"dummy_atoms": 2, "duplicate": 1, "empty": 2}
    assert ds.provenance["human_gem_tag"] == "v2.1.1"
    carveol = next(r for r in ds if r.name == "carveol")
    assert carveol.source_id == "MAM00001"
    assert carveol.labels == {
        "hmdb_id": "HMDB0003450",
        "chebi_id": "CHEBI:15389",
        "kegg_id": "C00964",
    }
    assert any(r.labels["kegg_id"] is None for r in ds)  # missing ids stay None, not ""


def test_loading_is_deterministic(fixtures_dir):
    a, b = load_clintox(fixtures_dir / CLINTOX), load_clintox(fixtures_dir / CLINTOX)
    assert [(r.smiles, r.source_id, dict(r.labels)) for r in a] == [
        (r.smiles, r.source_id, dict(r.labels)) for r in b
    ]


def test_standardize_config_flows_through(fixtures_dir):
    strict = load_clintox(fixtures_dir / CLINTOX, config=StandardizeConfig(max_heavy_atoms=20))
    assert strict.report.dropped.get("too_large", 0) > 0
    assert len(strict) < len(load_clintox(fixtures_dir / CLINTOX))


def test_registry_and_cli_names_agree(fixtures_dir):
    from molcompat.cli import DATASET_NAMES

    assert set(LOADERS) == set(DATASET_NAMES)
    assert len(load_dataset("clintox", fixtures_dir / CLINTOX)) == 23
    with pytest.raises(ValueError, match="unknown dataset"):
        load_dataset("zinc")


def test_dataset_helpers_and_csv_export(fixtures_dir, tmp_path):
    ds = load_metabolites(fixtures_dir / METABOLITES)
    sub = ds.subset([0, 2])
    assert [r.smiles for r in sub] == [ds.records[0].smiles, ds.records[2].smiles]
    assert ds.molecules()[0].smiles == ds.records[0].smiles
    with pytest.raises(ValueError, match="extra column"):
        ds.to_rows({"split": ["train"]})

    path = ds.to_csv(tmp_path / "out" / "m.csv", extra={"split": ["train"] * len(ds)})
    rows = list(csv.DictReader(path.open()))
    assert len(rows) == len(ds)
    assert list(rows[0])[:4] == ["smiles", "source", "source_id", "name"]
    assert {"hmdb_id", "kegg_id", "split"} <= set(rows[0])
    assert any(r["kegg_id"] == "" for r in rows)  # None -> empty cell
