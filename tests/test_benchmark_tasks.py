import numpy as np
import pytest

from molcompat.benchmark.tasks import TASKS, load_csv_task, load_task

pytest.importorskip("rdkit")


@pytest.fixture
def clintox(fixtures_dir):
    return fixtures_dir / "clintox_tiny.csv.gz"


def test_tasks_orient_labels_so_that_one_is_compatible(clintox, fixtures_dir):
    from molcompat.data.datasets import load_approved_drugs, load_clintox

    dataset = load_clintox(clintox)
    tox = load_task("clintox-tox", clintox)
    approved = load_task("clintox-approved", clintox)
    assert np.array_equal(tox.y, 1.0 - dataset.labels("ct_tox"))
    assert np.array_equal(approved.y, dataset.labels("fda_approved"))
    withdrawn = load_task("approved-withdrawn", fixtures_dir / "approved_tiny.json")
    drugs = load_approved_drugs(fixtures_dir / "approved_tiny.json")
    assert np.array_equal(withdrawn.y, 1.0 - drugs.labels("withdrawn"))
    assert withdrawn.y.min() == 0.0  # the fixture does contain withdrawn drugs


def test_task_data_is_aligned_and_documented(clintox):
    task = load_task("clintox-tox", clintox)
    n = len(task.molecules)
    assert len(task.y) == len(task.groups) == n > 10
    assert task.notes["n_unlabelled_dropped"] == 0 and task.notes["label"] == "ct_tox"
    assert task.notes["preprocess"]["n_input"] > task.notes["n_dataset"]  # the drops are on record
    assert task.caveat and task.description


def test_groups_are_the_murcko_scaffolds_of_the_standardized_molecules(clintox):
    from molcompat.data.splits import scaffolds_of

    task = load_task("clintox-approved", clintox)
    assert task.groups == tuple(scaffolds_of([m.smiles for m in task.molecules]))
    assert len(set(task.groups)) < len(task.molecules)  # molecules share scaffolds


def test_unknown_task_lists_the_choices(clintox):
    with pytest.raises(ValueError, match="unknown task 'nope'.*clintox-tox"):
        load_task("nope", clintox)
    assert set(TASKS) == {
        "clintox-tox",
        "clintox-approved",
        "approved-withdrawn",
        "neuro-drd2",
        "neuro-5ht2a",
    }


def write_csv(path, rows, header="smiles,ok\n"):
    path.write_text(header + "".join(f"{s},{v}\n" for s, v in rows))
    return path


def test_csv_task_standardizes_dedupes_and_counts_bad_labels(tmp_path):
    path = write_csv(
        tmp_path / "mine.csv",
        [
            ("CCO", 1),
            ("OCC", 0),  # same molecule as CCO, conflicting label
            ("c1ccccc1O", 1),
            ("CC(=O)Oc1ccccc1C(=O)O", 0),
            ("CCN", "maybe"),  # not a 0/1 label
            ("not a smiles", 1),
        ],
    )
    task = load_csv_task(path, label="ok")
    assert task.name == "csv:mine"
    by_smiles = dict(zip((m.smiles for m in task.molecules), task.y, strict=True))
    assert by_smiles["CCO"] == 0.0  # conflicts resolve to the failure (min) by default
    assert len(task.molecules) == 3  # ethanol, phenol, aspirin; the bad ones are gone
    assert task.notes["bad_labels"] == {"label is not 0/1": 1}
    assert task.notes["n_unlabelled_dropped"] == 1  # CCN: standardized fine, but no label
    assert task.notes["preprocess"]["label_conflicts"] == {"ok": 1}
    assert load_csv_task(path, label="ok", on_conflict="max").y.tolist()[0] == 1.0


def test_csv_task_can_invert_a_bad_outcome_column(tmp_path):
    path = write_csv(tmp_path / "t.csv", [("CCO", 1), ("c1ccccc1O", 0)], "smiles,toxic\n")
    task = load_csv_task(path, label="toxic", invert=True)
    assert dict(zip((m.smiles for m in task.molecules), task.y, strict=True)) == {
        "CCO": 0.0,
        "Oc1ccccc1": 1.0,
    }


def test_csv_task_errors_are_specific(tmp_path):
    path = write_csv(tmp_path / "t.csv", [("CCO", 1)])
    with pytest.raises(ValueError, match="no column 'toxic'"):
        load_csv_task(path, label="toxic")
    with pytest.raises(ValueError, match="no column 'smi'"):
        load_csv_task(path, label="ok", smiles_column="smi")
    with pytest.raises(ValueError, match="on_conflict"):
        load_csv_task(path, label="ok", on_conflict="mean")
    empty = write_csv(tmp_path / "e.csv", [("CCO", "?")])
    with pytest.raises(ValueError, match="no molecule"):
        load_csv_task(empty, label="ok")
