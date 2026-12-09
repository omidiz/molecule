"""Target-bound neuroscience data: ChEMBL activities + UniProt record -> labelled molecules and
a `Target`. Offline: the fixtures are real excerpts (tests/data/README.md); the failure modes of a
measurement are made by editing copies of those real records."""

import copy
import json
import statistics

import numpy as np
import pytest

from molcompat.benchmark.pipeline import TaskOptions, make_table
from molcompat.benchmark.tasks import TASKS, load_task
from molcompat.data import neuro as N
from molcompat.target import Target

pytest.importorskip("rdkit")

N_RECORDS, N_FLAGGED, N_MOLECULES = 97, 7, 66


@pytest.fixture
def activities_path(fixtures_dir):
    return fixtures_dir / "neuro_drd2_activities_tiny.json"


@pytest.fixture
def uniprot_path(fixtures_dir):
    return fixtures_dir / "uniprot_P14416_tiny.json"


@pytest.fixture
def snapshot(activities_path):
    return json.loads(activities_path.read_text())


def write(tmp_path, payload, name="act.json"):
    path = tmp_path / name
    path.write_text(json.dumps(payload))
    return path


def with_record(snapshot, **changes):
    """A copy of ``snapshot`` whose first record has ``changes`` applied."""
    edited = copy.deepcopy(snapshot)
    edited["activities"][0].update(changes)
    return edited


# --- the measurements --------------------------------------------------------------------------


def test_aggregation_takes_the_median_per_molecule_and_counts_every_drop(snapshot):
    rows, summary = N.aggregate_activities(snapshot)
    assert summary.n_records == N_RECORDS == len(snapshot["activities"])
    assert summary.dropped == {"flagged as a potential duplicate": N_FLAGGED}
    assert summary.n_used + sum(summary.dropped.values()) == summary.n_records
    assert summary.n_molecules == len(rows) == N_MOLECULES

    haloperidol = [
        float(r["pchembl"])
        for r in snapshot["activities"]
        if r["molecule_chembl_id"] == "CHEMBL54" and not r["potential_duplicate"]
    ]
    assert len(haloperidol) > 3  # several real, disagreeing measurements (5.19 ... 8.02)
    row = next(r for r in rows if r.source_id == "CHEMBL54")
    assert row.labels["pchembl"] == pytest.approx(statistics.median(haloperidol))
    assert row.labels["n_measurements"] == len(haloperidol)
    ids = [int(r.source_id.removeprefix("CHEMBL")) for r in rows]
    assert ids == sorted(ids)  # deterministic order


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"relation": ">"}, "relation is not '='"),
        ({"organism": "Rattus norvegicus"}, "target organism is not Homo sapiens"),
        ({"type": "EC50"}, "not a Ki / Kd / IC50 value"),
        ({"assay_type": "F"}, "not a binding assay"),
        ({"validity_comment": "Outside typical range"}, "has a data validity comment"),
        ({"potential_duplicate": 1}, "flagged as a potential duplicate"),
        ({"smiles": None}, "no structure"),
        ({"pchembl": None}, "no pChEMBL value"),
        ({"pchembl": "nan"}, "no pChEMBL value"),
        ({"pchembl": "not a number"}, "no pChEMBL value"),
    ],
)
def test_each_unusable_measurement_is_dropped_for_a_named_reason(snapshot, change, reason):
    base = {r["activity_id"] for r in snapshot["activities"]}  # the real record is clean
    assert snapshot["activities"][0]["potential_duplicate"] == 0 and base
    _, summary = N.aggregate_activities(with_record(snapshot, **change))
    assert summary.dropped[reason] >= 1
    assert summary.n_used == sum(1 for _ in snapshot["activities"]) - sum(summary.dropped.values())


def test_a_snapshot_without_activities_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="no 'activities' list"):
        N.aggregate_activities({"molecules": []})
    with pytest.raises(ValueError, match="not a readable ChEMBL activities snapshot"):
        N.load_neuro_activities("drd2", write(tmp_path, {}, "bad.json").with_suffix(".nope"))
    (tmp_path / "list.json").write_text("[]")
    with pytest.raises(ValueError, match="expected a JSON object"):
        N.load_neuro_activities("drd2", tmp_path / "list.json")


# --- the labelled molecules --------------------------------------------------------------------


def test_binders_are_the_molecules_at_or_above_the_cutoff(activities_path):
    data = N.load_neuro_activities("drd2", activities_path)
    pchembl = data.labels("pchembl")
    active = data.labels("active")
    assert len(data) == N_MOLECULES - data.report.dropped.get("duplicate", 0)
    assert np.array_equal(active, (pchembl >= N.DEFAULT_ACTIVE_PCHEMBL).astype(float))
    assert 0 < active.sum() < len(data)  # both classes
    assert data.provenance["active_pchembl"] == data.provenance["inactive_pchembl"] == "6.0"
    assert data.provenance["n_grey_zone"] == "0"
    assert json.loads(data.provenance["activity_summary"])["n_records"] == N_RECORDS
    assert data.provenance["chembl_db_version"] == "ChEMBL_37"
    assert data.provenance["uniprot_accessions"] == "P14416"
    assert len(data.provenance["raw_sha256"]) == 64


def test_a_grey_zone_leaves_molecules_between_the_cutoffs_unlabelled(activities_path):
    data = N.load_neuro_activities(
        "drd2", activities_path, active_pchembl=7.0, inactive_pchembl=5.5
    )
    pchembl, active = data.labels("pchembl"), data.labels("active")
    grey = (pchembl >= 5.5) & (pchembl < 7.0)
    assert grey.sum() > 0 and np.isnan(active[grey]).all()
    assert (active[pchembl >= 7.0] == 1).all() and (active[pchembl < 5.5] == 0).all()
    assert int(data.provenance["n_grey_zone"]) == grey.sum()

    task = load_task(
        "neuro-drd2",
        activities_path,
        target_path=activities_path.with_name("uniprot_P14416_tiny.json"),
        active_pchembl=7.0,
        inactive_pchembl=5.5,
    )
    assert task.notes["n_unlabelled_dropped"] == grey.sum()  # the grey zone is on record
    assert len(task.molecules) == len(data) - grey.sum()


@pytest.mark.parametrize(
    ("active", "inactive"), [(6.0, 7.0), (float("nan"), None), (6.0, float("inf"))]
)
def test_inconsistent_cutoffs_are_rejected(activities_path, active, inactive):
    with pytest.raises(ValueError, match="inactive_pchembl <= active_pchembl"):
        N.load_neuro_activities(
            "drd2", activities_path, active_pchembl=active, inactive_pchembl=inactive
        )


def test_parent_and_salt_forms_merge_and_the_disagreement_is_counted(snapshot, tmp_path):
    """Two ChEMBL ids that standardize to one parent: the most potent value is kept, the
    measurement counts add up, and the label conflict is reported."""
    donor = next(
        r
        for r in snapshot["activities"]
        if r["molecule_chembl_id"] == "CHEMBL59" and not r["potential_duplicate"]
    )
    salt = dict(
        donor,
        molecule_chembl_id="CHEMBL9999999",
        smiles=donor["smiles"] + ".Cl",
        pchembl="8.50",
        activity_id=10**9,
    )
    edited = copy.deepcopy(snapshot)
    edited["activities"].append(salt)
    plain, _ = N.aggregate_activities(snapshot)
    n_plain = next(r for r in plain if r.source_id == "CHEMBL59").labels["n_measurements"]
    data = N.load_neuro_activities("drd2", write(tmp_path, edited))
    dopamine = next(r for r in data.records if r.source_id == "CHEMBL59")
    assert dopamine.labels["pchembl"] == 8.5  # max over the two forms
    assert dopamine.labels["n_measurements"] == n_plain + 1
    assert dopamine.labels["active"] == 1
    assert data.report.dropped["duplicate"] == 1
    assert data.report.label_conflicts["pchembl"] == 1


def test_unknown_target_lists_the_choices():
    with pytest.raises(ValueError, match="unknown neuroscience target 'x'.*5ht2a.*drd2"):
        N.neuro_target_spec("x")


def test_registry_ids_are_well_formed():
    assert {s.key for s in N.NEURO_TARGETS.values()} == {"drd2", "5ht2a"}
    assert N.NEURO_TARGETS["drd2"].activities_file == "chembl_chembl217_activities.json"
    assert N.NEURO_TARGETS["5ht2a"].uniprot_file == "uniprot_P28223.json"
    with pytest.raises(ValueError, match="not a UniProt accession"):
        N.NeuroTargetSpec("x", "X", "CHEMBL1", "../../etc", "x")
    with pytest.raises(ValueError, match="not a ChEMBL id"):
        N.NeuroTargetSpec("x", "X", "chembl1; rm", "P14416", "x")


# --- the protein -------------------------------------------------------------------------------


def test_the_target_is_the_cns_protein_with_its_binding_site(uniprot_path):
    target = N.load_neuro_target("drd2", uniprot_path)
    assert (target.name, target.identifier, target.kind) == ("DRD2", "P14416", "protein")
    assert (
        target.is_cns and len(target.sequence) == 443 and target.sequence.startswith("MDPLNLSWYDDD")
    )
    assert target.pocket_residues == (114, 193, 197, 393)  # UniProt "Binding site" (dopamine)
    meta = target.metadata
    assert meta["pocket_ligands"] == ["dopamine"] and "PDB:8TZQ" in meta["pocket_evidence"]
    assert meta["chembl_target_id"] == "CHEMBL217" and meta["pocket_sites_skipped_inexact"] == 0


def test_the_second_target_has_its_own_sequence_and_pocket(fixtures_dir):
    target = N.load_neuro_target("5ht2a", fixtures_dir / "uniprot_P28223_tiny.json")
    assert target.name == "HTR2A" and len(target.sequence) == 471
    assert target.pocket_residues == (155, 343) and target.metadata["pocket_ligands"] == [
        "serotonin"
    ]
    assert target.key != N.load_neuro_target("drd2", fixtures_dir / "uniprot_P14416_tiny.json").key


def test_a_record_of_another_protein_is_refused(fixtures_dir):
    with pytest.raises(ValueError, match="snapshot is for 'P28223', expected P14416"):
        N.load_neuro_target("drd2", fixtures_dir / "uniprot_P28223_tiny.json")


def test_binding_site_ranges_expand_and_inexact_positions_are_counted(uniprot_path):
    record = json.loads(uniprot_path.read_text())
    sites = record["binding_sites"]
    sites[0].update(start=114, end=116)  # a range
    sites[1].update(modifiers=["EXACT", "UNKNOWN"])  # not a position we can use
    target = N.target_from_uniprot(N.NEURO_TARGETS["drd2"], record)
    assert target.pocket_residues == (114, 115, 116, 197, 393)
    assert target.metadata["pocket_sites_skipped_inexact"] == 1


def test_a_pocket_outside_the_sequence_is_refused_by_the_target(uniprot_path):
    record = json.loads(uniprot_path.read_text())
    record["binding_sites"][0].update(start=444, end=444)
    with pytest.raises(ValueError, match="1-based positions"):
        N.target_from_uniprot(N.NEURO_TARGETS["drd2"], record)


def test_activities_and_protein_must_belong_together(snapshot, tmp_path, uniprot_path):
    edited = copy.deepcopy(snapshot)
    edited["target"]["uniprot_accessions"] = ["P99999"]
    with pytest.raises(ValueError, match=r"activities are for UniProt \['P99999'\]"):
        N.load_neuro("drd2", write(tmp_path, edited), target_path=uniprot_path)
    dataset, target = N.load_neuro(
        "drd2", write(tmp_path, snapshot, "ok.json"), target_path=uniprot_path
    )
    assert isinstance(target, Target) and len(dataset) > 0


# --- downloading (faked network) ---------------------------------------------------------------


def raw_activity(molecule, value, pchembl, activity_id, smiles="CCO", **extra):
    """A record in the shape of ChEMBL's /activity endpoint (see tests/data/README.md)."""
    return {
        "activity_id": activity_id,
        "molecule_chembl_id": molecule,
        "canonical_smiles": smiles,
        "pchembl_value": pchembl,
        "standard_type": "Ki",
        "standard_relation": "=",
        "standard_units": "nM",
        "standard_value": value,
        "assay_chembl_id": "CHEMBL1",
        "assay_type": "B",
        "target_chembl_id": "CHEMBL217",
        "target_organism": "Homo sapiens",
        "data_validity_comment": None,
        "potential_duplicate": 0,
        "document_year": 1998,
        **extra,
    }


def fake_chembl(monkeypatch, *, accessions=("P14416",), total=3, urls=None):
    pages = {
        "offset=0": {
            "page_meta": {"total_count": total, "next": "/chembl/api/data/activity.json?offset=2"},
            "activities": [
                raw_activity("CHEMBL10", "9.0", "8.05", 2, "CCN"),
                raw_activity("CHEMBL2", "100.0", "7.00", 1, "CCC"),
            ],
        },
        "offset=2": {
            "page_meta": {"total_count": total, "next": None},
            "activities": [raw_activity("CHEMBL1", "5000.0", "5.30", 3)],
        },
    }

    def get_json(url, timeout):
        if urls is not None:
            urls.append(url)
        if url.endswith("status.json"):
            return {"chembl_db_version": "ChEMBL_99"}
        if "/target/" in url:
            return {
                "pref_name": "D(2) dopamine receptor",
                "organism": "Homo sapiens",
                "target_type": "SINGLE PROTEIN",
                "target_components": [{"accession": a} for a in accessions],
            }
        return pages["offset=2" if "offset=2" in url else "offset=0"]

    monkeypatch.setattr(N, "get_json", get_json)


def test_activity_snapshot_pages_in_a_fixed_order_and_records_the_provenance(tmp_path, monkeypatch):
    urls: list[str] = []
    fake_chembl(monkeypatch, urls=urls)
    path = N.fetch_chembl_activities(N.NEURO_TARGETS["drd2"], tmp_path / "act.json", page_size=2)
    payload = json.loads(path.read_text())
    assert payload["chembl_db_version"] == "ChEMBL_99"
    assert payload["target"] == {
        "chembl_id": "CHEMBL217",
        "name": "D(2) dopamine receptor",
        "organism": "Homo sapiens",
        "type": "SINGLE PROTEIN",
        "uniprot_accessions": ["P14416"],
    }
    assert [r["molecule_chembl_id"] for r in payload["activities"]] == [
        "CHEMBL1",
        "CHEMBL2",
        "CHEMBL10",
    ]  # numeric order, not alphabetical
    first = payload["activities"][0]
    assert first["smiles"] == "CCO" and first["pchembl"] == "5.30"
    query = next(u for u in urls if "activity.json?" in u)
    for part in ("target_chembl_id=CHEMBL217", "order_by=activity_id", "assay_type=B", "limit=2"):
        assert part in query
    assert "standard_type__in=Ki,Kd,IC50" in query and "pchembl_value__isnull=false" in query
    assert not list(tmp_path.glob("*.part"))
    # and the file is a valid input of the loader's aggregation
    rows, summary = N.aggregate_activities(payload)
    assert summary.n_molecules == 3 and rows[0].labels == {"pchembl": 5.3, "n_measurements": 1}


def test_a_target_mapped_to_another_protein_is_refused(tmp_path, monkeypatch):
    fake_chembl(monkeypatch, accessions=("P28223",))
    with pytest.raises(RuntimeError, match=r"maps CHEMBL217 to UniProt \['P28223'\], not P14416"):
        N.fetch_chembl_activities(N.NEURO_TARGETS["drd2"], tmp_path / "act.json")
    assert not (tmp_path / "act.json").exists()


def test_a_short_listing_is_an_error_not_a_smaller_dataset(tmp_path, monkeypatch):
    fake_chembl(monkeypatch, total=4)  # ChEMBL announced 4, the pages hold 3
    with pytest.raises(RuntimeError, match="returned 3 activities, expected 4"):
        N.fetch_chembl_activities(N.NEURO_TARGETS["drd2"], tmp_path / "act.json")
    assert not (tmp_path / "act.json").exists()


def raw_uniprot(**changes):
    """A UniProt entry in the shape of rest.uniprot.org/uniprotkb/<accession>.json."""
    entry = {
        "primaryAccession": "P14416",
        "uniProtkbId": "DRD2_HUMAN",
        "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
        "proteinDescription": {"recommendedName": {"fullName": {"value": "Dopamine receptor D2"}}},
        "genes": [{"geneName": {"value": "DRD2"}}],
        "entryAudit": {"entryVersion": 7, "sequenceVersion": 2},
        "sequence": {"value": "MDPLNLSWYDDDLERQ", "length": 16},
        "features": [
            {"type": "Chain", "location": {"start": {"value": 1}, "end": {"value": 16}}},
            {
                "type": "Binding site",
                "location": {
                    "start": {"value": 3, "modifier": "EXACT"},
                    "end": {"value": 3, "modifier": "EXACT"},
                },
                "ligand": {"name": "dopamine", "id": "ChEBI:CHEBI:59905"},
                "evidences": [
                    {"evidenceCode": "ECO:0007744", "source": "PDB", "id": "8TZQ"},
                    {"evidenceCode": "ECO:0000269"},
                ],
            },
        ],
        **changes,
    }
    return entry


def test_uniprot_snapshot_keeps_the_sequence_and_the_binding_sites(tmp_path, monkeypatch):
    urls = []
    monkeypatch.setattr(N, "get_json", lambda url, timeout: urls.append(url) or raw_uniprot())
    path = N.fetch_uniprot_record(N.NEURO_TARGETS["drd2"], tmp_path / "up.json")
    assert urls == ["https://rest.uniprot.org/uniprotkb/P14416.json"]
    record = json.loads(path.read_text())
    assert record["sequence"] == "MDPLNLSWYDDDLERQ" and record["gene"] == "DRD2"
    assert record["binding_sites"] == [
        {
            "start": 3,
            "end": 3,
            "modifiers": ["EXACT", "EXACT"],
            "ligand": "dopamine",
            "ligand_id": "ChEBI:CHEBI:59905",
            "evidence": ["PDB:8TZQ"],  # evidence without an id is not a citation
        }
    ]
    target = N.target_from_uniprot(N.NEURO_TARGETS["drd2"], record)
    assert target.pocket_residues == (3,) and target.sequence == "MDPLNLSWYDDDLERQ"


def test_uniprot_answers_are_checked_against_the_request(tmp_path, monkeypatch):
    spec = N.NEURO_TARGETS["drd2"]
    monkeypatch.setattr(N, "get_json", lambda url, timeout: raw_uniprot(primaryAccession="P28223"))
    with pytest.raises(RuntimeError, match="answered P28223 for P14416"):
        N.fetch_uniprot_record(spec, tmp_path / "a.json")
    short = raw_uniprot(sequence={"value": "MDP", "length": 99})
    monkeypatch.setattr(N, "get_json", lambda url, timeout: short)
    with pytest.raises(RuntimeError, match="sequence length does not match"):
        N.fetch_uniprot_record(spec, tmp_path / "b.json")
    assert not list(tmp_path.iterdir())


@pytest.fixture
def dirs(tmp_path, monkeypatch):
    cache, data = tmp_path / "cache", tmp_path / "data"
    cache.mkdir()
    data.mkdir()
    monkeypatch.setenv("MOLCOMPAT_CACHE_DIR", str(cache))
    monkeypatch.setenv("MOLCOMPAT_DATA_DIR", str(data))
    return cache, data


def test_files_are_found_by_name_before_anything_is_downloaded(dirs, fixtures_dir, monkeypatch):
    cache, data = dirs
    attached = data / "my-dataset"  # an attached Kaggle Dataset is a sub-folder of the data dir
    attached.mkdir()
    (attached / "chembl_chembl217_activities.json").write_bytes(
        (fixtures_dir / "neuro_drd2_activities_tiny.json").read_bytes()
    )
    (cache / "uniprot_P14416.json").write_bytes(
        (fixtures_dir / "uniprot_P14416_tiny.json").read_bytes()
    )

    def no_network(url, timeout):
        raise AssertionError(f"unexpected download: {url}")

    monkeypatch.setattr(N, "get_json", no_network)
    task = load_task("neuro-drd2")
    assert task.target is not None and task.target.identifier == "P14416"
    assert task.notes["provenance"]["raw_file"] == "chembl_chembl217_activities.json"


def test_missing_files_are_downloaded_once_into_the_cache(dirs, monkeypatch):
    cache, _ = dirs
    fake_chembl(monkeypatch)
    real = N.get_json

    def routed(url, timeout):
        if url.startswith(N.UNIPROT_API):
            return raw_uniprot()
        return real(url, timeout)

    monkeypatch.setattr(N, "get_json", routed)
    dataset = N.load_neuro_activities("drd2")
    assert (cache / "chembl_chembl217_activities.json").is_file() and len(dataset) == 3
    target = N.load_neuro_target("drd2")
    assert (cache / "uniprot_P14416.json").is_file() and target.pocket_residues == (3,)


# --- tasks, pipeline, CLI ----------------------------------------------------------------------


def test_the_neuro_tasks_carry_their_target_and_say_what_they_are_not(
    activities_path, uniprot_path
):
    assert {"neuro-drd2", "neuro-5ht2a"} <= set(TASKS)
    task = load_task("neuro-drd2", activities_path, target_path=uniprot_path)
    assert task.name == "neuro-drd2" and task.target.name == "DRD2"
    assert task.notes["target"] == {
        "name": "DRD2",
        "identifier": "P14416",
        "key": task.target.key,
        "sequence_length": 443,
        "n_pocket_residues": 4,
        "tags": ["cns"],
    }
    assert task.notes["label"] == "active" and task.notes["positive_value"] == 1
    assert "ONE receptor" in task.caveat and "working default" in task.caveat
    assert "DRD2" in task.description and "pChEMBL" in task.description
    assert set(task.y) == {0.0, 1.0} and len(task.y) == len(task.groups) == len(task.molecules)


def test_other_tasks_have_no_target_and_refuse_target_options(fixtures_dir):
    clintox = fixtures_dir / "clintox_tiny.csv.gz"
    assert load_task("clintox-tox", clintox).target is None
    with pytest.raises(ValueError, match="not target-bound"):
        load_task("clintox-tox", clintox, target_path="x.json")
    with pytest.raises(ValueError, match="not target-bound"):
        load_task("clintox-tox", clintox, active_pchembl=7.0)


def test_task_options_pass_the_neuro_settings_through(activities_path, uniprot_path):
    options = TaskOptions(
        task="neuro-drd2",
        path=str(activities_path),
        target_path=str(uniprot_path),
        active_pchembl=7.0,
        inactive_pchembl=6.0,
        limit=10,
    )
    task = options.load()
    assert len(task.molecules) == 10 and task.target is not None  # --limit keeps the target
    assert task.notes["provenance"]["active_pchembl"] == "7.0" and task.notes["limit"] == 10


def target_aware_layers(make_layer, seen):
    def score(molecule, target):
        seen.append(target)
        return 0.5

    return [make_layer("toy", score, features={"x": 1.0})]


def test_the_feature_table_is_built_against_the_tasks_target(
    activities_path, uniprot_path, make_layer
):
    task = load_task("neuro-drd2", activities_path, target_path=uniprot_path)
    seen: list = []
    table = make_table(task, target_aware_layers(make_layer, seen), None, 0.9)
    assert seen and all(t == task.target for t in seen)
    assert table.notes["target"]["identifier"] == "P14416"
    assert "target_overrides_task" not in table.notes


def test_an_explicit_target_overrides_the_tasks_and_says_so(
    activities_path, uniprot_path, fixtures_dir, make_layer
):
    task = load_task("neuro-drd2", activities_path, target_path=uniprot_path)
    other = N.load_neuro_target("5ht2a", fixtures_dir / "uniprot_P28223_tiny.json")
    seen: list = []
    table = make_table(task, target_aware_layers(make_layer, seen), other, 0.9)
    assert all(t == other for t in seen)
    assert table.notes["target"]["identifier"] == "P28223"
    assert table.notes["target_overrides_task"] == task.target.key


def test_tasks_without_a_target_still_pass_none_to_the_layers(fixtures_dir, make_layer):
    task = load_task("clintox-tox", fixtures_dir / "clintox_tiny.csv.gz")
    seen: list = []
    table = make_table(task, target_aware_layers(make_layer, seen), None, 0.9)
    assert seen and all(t is None for t in seen) and "target" not in table.notes


def test_cli_prepares_the_neuro_dataset(activities_path, tmp_path, capsys):
    from molcompat.cli import main

    code = main(
        ["data", "prepare", "neuro_drd2", "--path", str(activities_path), "--out", str(tmp_path)]
    )
    report = json.loads(capsys.readouterr().out)
    assert code == 0 and report["n_kept"] > 50
    assert report["provenance"]["target_chembl_id"] == "CHEMBL217"
    header = (tmp_path / "neuro_drd2.csv").read_text().splitlines()[0]
    assert "active" in header and "pchembl" in header and "scaffold" in header


def test_cli_trains_on_a_neuro_task_with_its_target_in_the_notes(
    activities_path, uniprot_path, tmp_path, capsys
):
    from molcompat.cli import main

    out = tmp_path / "exp"
    code = main(
        [
            "train", "--task", "neuro-drd2", "--path", str(activities_path),
            "--uniprot-path", str(uniprot_path), "--active-pchembl", "6.5",
            "--methods", "prevalence,qed,logreg", "--folds", "3", "--n-boot", "20",
            "--out", str(out),
        ]
    )  # fmt: skip
    capsys.readouterr()
    assert code == 0
    benchmark = json.loads((out / "benchmark.json").read_text())
    assert benchmark["task"] == "neuro-drd2"
    assert benchmark["notes"]["target"]["identifier"] == "P14416"
    assert benchmark["notes"]["label_source"] == {
        "chembl_db_version": "ChEMBL_37",
        "target_chembl_id": "CHEMBL217",
        "active_pchembl": "6.5",
        "inactive_pchembl": "6.5",
        "n_grey_zone": "0",
    }
    assert "ONE receptor" in (out / "report.md").read_text()


def test_a_seeded_random_sample_bounds_the_pool_and_keeps_both_classes(
    activities_path, uniprot_path
):
    def options(**kw):
        return TaskOptions(
            task="neuro-drd2", path=str(activities_path), target_path=str(uniprot_path), **kw
        )

    full = options().load()
    small = options(sample=30, sample_seed=1).load()
    assert len(small.molecules) == len(small.y) == len(small.groups) == 30
    assert small.notes["sample"] == 30 and small.notes["sample_seed"] == 1
    assert small.target == full.target and set(small.y) == {0.0, 1.0}
    again = options(sample=30, sample_seed=1).load()
    assert [m.smiles for m in again.molecules] == [m.smiles for m in small.molecules]
    other = options(sample=30, sample_seed=2).load()
    assert [m.smiles for m in other.molecules] != [m.smiles for m in small.molecules]
    order = {m.smiles: i for i, m in enumerate(full.molecules)}
    positions = [order[m.smiles] for m in small.molecules]
    assert positions == sorted(positions)  # original order, and labels follow their molecules
    assert all(full.y[order[m.smiles]] == y for m, y in zip(small.molecules, small.y, strict=True))
    assert len(options(sample=10_000).load().molecules) == len(full.molecules)  # nothing to cut
    limited = options(limit=20, sample=15).load()  # the sample is drawn from the limited set
    assert len(limited.molecules) == 15 and limited.notes["limit"] == 20
    with pytest.raises(ValueError, match="sample must be >= 2"):
        options(sample=1).load()


def test_a_sample_with_a_single_class_is_refused(activities_path, uniprot_path):
    one_class = TaskOptions(
        task="neuro-drd2",
        path=str(activities_path),
        target_path=str(uniprot_path),
        active_pchembl=0.5,  # everything is a binder
    )
    with pytest.raises(ValueError, match="only one class"):
        TaskOptions(**{**vars(one_class), "sample": 10}).load()


def test_explicit_molecules_restrict_the_pool_in_pool_order(activities_path, uniprot_path):
    def options(**kw):
        return TaskOptions(
            task="neuro-drd2", path=str(activities_path), target_path=str(uniprot_path), **kw
        )

    full = options().load()
    pos = [i for i, y in enumerate(full.y) if y == 1.0][:5]
    neg = [i for i, y in enumerate(full.y) if y == 0.0][:5]
    chosen = [full.molecules[i].smiles for i in [*neg[::-1], *pos[::-1]]]  # any order
    small = options(molecules=tuple(chosen)).load()
    assert [m.smiles for m in small.molecules] == [
        full.molecules[i].smiles for i in sorted([*pos, *neg])
    ]
    assert small.notes["restricted_to"] == 10 and small.target == full.target
    assert sorted(small.y) == [0.0] * 5 + [1.0] * 5
    with pytest.raises(ValueError, match="not in the task"):
        options(molecules=(chosen[0], "C1CC1C1CC1C1CC1")).load()
    with pytest.raises(ValueError, match="only one class"):
        options(molecules=tuple(full.molecules[i].smiles for i in pos)).load()
