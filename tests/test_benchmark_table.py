import numpy as np
import pytest

from molcompat import Layer, LayerResult, Molecule
from molcompat.backends.base import CacheMiss
from molcompat.benchmark.table import FeatureTable, build_table, check_coverage


class FeatureLayer(Layer):
    """Features ``f`` (the SMILES length) and, for long SMILES only, ``extra``; rejects 'BAD'."""

    name = "toy"

    def __init__(self, veto: bool = False):
        self.veto = veto

    def score(self, molecule, target=None):
        if molecule.smiles == "BAD":
            raise ValueError(f"cannot score {molecule.smiles!r}: no good")
        features = {"f": float(len(molecule.smiles))}
        if len(molecule.smiles) > 3:
            features["extra"] = 1.0
        return LayerResult(0.5, features, veto=self.veto, veto_reasons=("v",) if self.veto else ())


def table(**kwargs):
    defaults = {
        "names": ("a.x", "a.y", "b.z"),
        "X": np.array([[1.0, np.nan, np.nan], [2.0, 3.0, np.nan], [np.nan, np.nan, np.nan]]),
        "y": np.array([1.0, 0.0, 1.0]),
        "groups": ("g1", "g2", "g1"),
        "n_vetoes": np.zeros(3),
    }
    return FeatureTable(**{**defaults, **kwargs})


def test_layers_and_coverage_come_from_the_columns():
    t = table()
    assert t.layers == ("a", "b")
    assert t.layer_coverage() == pytest.approx({"a": 2 / 3, "b": 0.0})
    assert set(t.columns()) == {"a.x", "a.y", "b.z"}
    assert len(t) == 3


def test_subset_keeps_everything_aligned():
    t = table(smiles=("C", "CC", "CCC"))
    sub = t.subset([2, 0])
    assert sub.groups == ("g1", "g1") and list(sub.y) == [1.0, 1.0]
    assert sub.smiles == ("CCC", "C") and np.isnan(sub.X[0]).all()


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"y": np.array([1.0, 2.0, 0.0])}, "0 or 1"),
        ({"groups": ("g1", "g2")}, "groups"),
        ({"n_vetoes": np.zeros(2)}, "n_vetoes"),
        ({"smiles": ("C",)}, "smiles"),
        ({"names": ("a.x", "a.x", "b.z")}, "unique"),
        ({"X": np.zeros((3, 2))}, r"X must have shape \(3, 3\)"),
    ],
)
def test_inconsistent_tables_are_rejected(kwargs, match):
    with pytest.raises(ValueError, match=match):
        table(**kwargs)


def test_check_coverage_names_the_thin_and_missing_layers():
    t = table()
    check_coverage(t, 0.5, ["a"])
    with pytest.raises(ValueError, match=r"layer 'b' covers 0%"):
        check_coverage(t, 0.5)
    with pytest.raises(ValueError, match="layer 'ghost' has no features"):
        check_coverage(t, 0.1, ["a", "ghost"])
    with pytest.raises(ValueError, match="min_coverage"):
        check_coverage(t, 1.5)


def test_build_table_collects_features_vetoes_and_leaves_gaps_as_nan():
    molecules = [Molecule("C"), Molecule("CCCC"), Molecule("CC")]
    t = build_table([FeatureLayer(veto=True)], molecules, [1, 0, 1], ["g1", "g2", "g1"])
    assert t.names == ("toy.f", "toy.extra")
    assert t.X[:, 0].tolist() == [1.0, 4.0, 2.0]
    assert np.isnan(t.X[0, 1]) and t.X[1, 1] == 1.0
    assert t.n_vetoes.tolist() == [1.0, 1.0, 1.0]
    assert t.smiles == ("C", "CCCC", "CC") and t.notes == {}


class OtherLayer(Layer):
    name = "other"

    def score(self, molecule, target=None):
        if molecule.smiles == "CC":
            raise CacheMiss("other: nothing cached for molecule='CC'")
        return LayerResult(0.5, {"g": 2.0}, veto=True, veto_reasons=("v",))


def test_a_layer_that_cannot_score_a_molecule_leaves_its_columns_empty_not_the_row():
    molecules = [Molecule("C"), Molecule("CC"), Molecule("CCC")]
    layers = [FeatureLayer(veto=True), OtherLayer()]
    t = build_table(layers, molecules, [1, 0, 1], ["a", "b", "c"])
    assert len(t) == 3 and t.names == ("toy.f", "other.g")
    assert t.X[:, 1].tolist()[0] == 2.0 and np.isnan(t.X[1, 1])
    assert t.X[1, 0] == 2.0  # the toy layer still scored the molecule the other layer missed
    assert t.n_vetoes.tolist() == [2.0, 1.0, 2.0]  # one veto per vetoing layer
    assert t.notes["layer_failures"] == {"other": {"not in the feature cache": 1}}
    assert t.layer_coverage() == pytest.approx({"toy": 1.0, "other": 2 / 3})
    assert "unscorable" not in t.notes


def test_molecules_no_layer_can_score_are_dropped_and_counted_not_silently_lost():
    molecules = [Molecule("C"), Molecule("BAD"), Molecule("CCCC"), Molecule("BAD")]
    t = build_table(
        [FeatureLayer()],
        molecules,
        [1, 0, 0, 1],
        ["g1", "g2", "g3", "g4"],
        notes={"dataset": "toy"},
    )
    assert len(t) == 2 and t.groups == ("g1", "g3") and t.y.tolist() == [1.0, 0.0]
    assert t.notes["layer_failures"] == {"toy": {"no good": 2}}
    assert t.notes["unscorable"] == {"no layer could score the molecule": 2}
    assert t.notes["dataset"] == "toy"


def test_nothing_scorable_is_an_error_with_the_reasons():
    with pytest.raises(ValueError, match="no molecule could be scored.*no good"):
        build_table([FeatureLayer()], [Molecule("BAD")], [1], ["g"])


def test_per_input_failures_are_tolerated_but_other_errors_abort():
    class Broken(Layer):
        name = "broken"

        def score(self, molecule, target=None):
            raise RuntimeError("weights missing")

    with pytest.raises(RuntimeError, match="weights missing"):
        build_table([Broken()], [Molecule("C")], [1], ["g"])


def test_inputs_are_validated():
    with pytest.raises(ValueError, match="same length"):
        build_table([FeatureLayer()], [Molecule("C")], [1, 0], ["g"])
    with pytest.raises(ValueError, match="at least one layer"):
        build_table([], [Molecule("C")], [1], ["g"])
    with pytest.raises(ValueError, match="unique"):
        build_table([FeatureLayer(), FeatureLayer()], [Molecule("C")], [1], ["g"])
