from molcompat.data.preprocess import RawRow, preprocess

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
ASPIRIN_NA = "CC(=O)Oc1ccccc1C(=O)[O-].[Na+]"


def test_merge_policy_for_duplicates():
    rows = [
        RawRow("1", "aspirin", ASPIRIN, {"flag": 0, "year": 1990, "note": "a", "gap": None}),
        RawRow("2", "aspirin sodium", ASPIRIN_NA, {"flag": 1, "year": 1950, "note": "b", "gap": 7}),
    ]
    records, report = preprocess(rows, "t", merge={"flag": max, "year": min})
    assert len(records) == 1 and records[0].source_id == "1" and records[0].name == "aspirin"
    assert dict(records[0].labels) == {"flag": 1, "year": 1950, "note": "a", "gap": 7}
    assert report.dropped == {"duplicate": 1}
    assert report.label_conflicts == {
        "flag": 1,
        "year": 1,
        "note": 1,
    }  # gap was filled, no conflict


def test_equal_duplicate_labels_are_not_conflicts():
    rows = [RawRow("1", None, ASPIRIN, {"y": 1}), RawRow("2", None, ASPIRIN_NA, {"y": 1})]
    _, report = preprocess(rows, "t")
    assert report.label_conflicts == {}


def test_every_row_is_accounted_for_and_order_is_kept():
    rows = [
        RawRow("a", None, "CCO", {}),
        RawRow("b", None, "not_a_smiles", {}),
        RawRow("c", None, None, {}),
        RawRow("d", None, "  ", {}),
        RawRow("e", None, "c1ccccc1", {}),
        RawRow("f", None, "[Na+].[Cl-]", {}),
        RawRow("g", None, "*CC", {}),
        RawRow("h", None, "OCC", {}),  # same molecule as "a"
    ]
    records, report = preprocess(rows, "t")
    assert [r.source_id for r in records] == ["a", "e"]
    assert report.n_input == 8 and report.n_kept == 2
    assert report.dropped == {
        "invalid_smiles": 1, "empty": 2, "no_carbon": 1, "dummy_atoms": 1, "duplicate": 1,
    }  # fmt: skip
    assert report.n_input == report.n_kept + sum(report.dropped.values())


def test_empty_input():
    records, report = preprocess([], "t")
    assert records == [] and report.n_input == 0 and report.dropped == {}
