import json

import pytest

from molcompat import Target
from molcompat.target import load_targets


def test_sequence_is_normalized_and_validated():
    t = Target("p", sequence=" mkta\nyi ")
    assert t.sequence == "MKTAYI"
    for bad in ("MK1", "MK-", "mk*"):
        with pytest.raises(ValueError, match="non amino-acid"):
            Target("p", sequence=bad)
    with pytest.raises(ValueError, match="empty"):
        Target("p", sequence="  ")
    with pytest.raises(ValueError, match="only protein"):
        Target("brain", kind="tissue", sequence="MKT")
    with pytest.raises(TypeError):
        Target("p", sequence=123)


def test_pocket_residues_are_one_based_and_checked():
    t = Target("p", sequence="MKTAYI", pocket_residues=[5, 2, 2])
    assert t.pocket_residues == (2, 5)  # sorted, de-duplicated
    Target("p", sequence="MKTAYI", pocket_residues=(1, 6))  # both ends are valid
    for bad in ((0,), (7,), (-1, 2)):
        with pytest.raises(ValueError, match="1-based"):
            Target("p", sequence="MKTAYI", pocket_residues=bad)
    with pytest.raises(ValueError, match="require a sequence"):
        Target("p", pocket_residues=(1,))
    with pytest.raises(TypeError):
        Target("p", sequence="MKT", pocket_residues="12")


def test_key_is_stable_and_tracks_what_changes_the_features():
    base = Target("DRD2", identifier="P14416", sequence="MKTAYI", pocket_residues=(2, 3))
    assert (
        base.key
        == Target("other name", identifier="P14416", sequence="MKTAYI", pocket_residues=(3, 2)).key
    )  # identifier wins; pocket order is normalized
    assert base.key.startswith("protein:P14416#")
    assert (
        base.key
        != Target("DRD2", identifier="P14416", sequence="MKTAYV", pocket_residues=(2, 3)).key
    )
    assert (
        base.key != Target("DRD2", identifier="P14416", sequence="MKTAYI", pocket_residues=(2,)).key
    )
    # tags and metadata do not affect the key (they do not affect cached features)
    assert (
        base.key
        == Target(
            "DRD2",
            identifier="P14416",
            sequence="MKTAYI",
            pocket_residues=(2, 3),
            tags={"cns"},
            metadata={"x": 1},
        ).key
    )


def test_key_without_sequence_is_plain():
    assert Target("brain", kind="tissue").key == "tissue:brain"
    assert Target("DRD2", identifier="P14416").key == "protein:P14416"


def test_from_dict_rejects_unknown_fields_and_requires_name():
    t = Target.from_dict(
        {"name": "DRD2", "tags": ["cns"], "sequence": "MKT", "pocket_residues": [2]}
    )
    assert t.is_cns and t.pocket_residues == (2,)
    with pytest.raises(ValueError, match="unknown target fields"):
        Target.from_dict({"name": "x", "sequnce": "MKT"})  # typo must not be ignored
    with pytest.raises(ValueError, match="needs a 'name'"):
        Target.from_dict({"kind": "protein"})


def test_load_targets(tmp_path):
    path = tmp_path / "targets.json"
    path.write_text(json.dumps([{"name": "A", "sequence": "MKT"}, {"name": "B", "kind": "tissue"}]))
    assert [t.name for t in load_targets(path)] == ["A", "B"]

    path.write_text(json.dumps([{"name": "A"}, {"name": "A"}]))
    with pytest.raises(ValueError, match="duplicate"):
        load_targets(path)
    for bad in ("[]", '{"name": "A"}'):
        path.write_text(bad)
        with pytest.raises(ValueError, match="non-empty JSON list"):
            load_targets(path)


def test_to_dict_round_trips_through_from_dict_and_a_saved_file(tmp_path):
    from molcompat.target import save_targets

    full = Target(
        "DRD2",
        identifier="P14416",
        tags={"cns", "gpcr"},
        sequence="MKTAYI",
        pocket_residues=(5, 2),
        metadata={"source": "UniProt"},
    )
    bare = Target("brain", kind="tissue")
    assert full.to_dict() == {
        "name": "DRD2",
        "kind": "protein",
        "tags": ["cns", "gpcr"],
        "identifier": "P14416",
        "sequence": "MKTAYI",
        "pocket_residues": [2, 5],
        "metadata": {"source": "UniProt"},
    }
    assert bare.to_dict() == {"name": "brain", "kind": "tissue", "tags": []}
    for target in (full, bare):
        assert Target.from_dict(target.to_dict()) == target
        assert Target.from_dict(target.to_dict()).key == target.key
    path = save_targets([full, bare], tmp_path / "sub" / "targets.json")
    loaded = load_targets(path)
    assert loaded == [full, bare] and loaded[0].metadata == {"source": "UniProt"}
