"""The two fingerprint baselines: ECFP4 + logistic regression and nearest-active Tanimoto.

Offline, on 192 synthetic molecules (``ecfp_rows``): plumbing and leakage, never results."""

import numpy as np
import pytest

pytest.importorskip("rdkit")
pytest.importorskip("sklearn")

from molcompat.benchmark import fingerprint as fp  # noqa: E402
from molcompat.benchmark.cv import run_cv  # noqa: E402
from molcompat.benchmark.methods import (  # noqa: E402
    DEFAULT_METHODS,
    FINGERPRINT_METHODS,
    Fitted,
    Method,
    build_methods,
)
from molcompat.benchmark.table import FeatureTable  # noqa: E402


def fp_table(rows, idx=None) -> FeatureTable:
    smiles, groups, y = rows
    idx = np.arange(len(smiles)) if idx is None else np.asarray(idx)
    return FeatureTable(
        (),
        np.empty((len(idx), 0)),
        y[idx],
        tuple(groups[i] for i in idx),
        np.zeros(len(idx)),
        tuple(smiles[i] for i in idx),
    )


# --- the fingerprint -------------------------------------------------------------------------


def test_ecfp4_is_a_binary_2048_bit_morgan_radius_2_vector():
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator

    bits = fp.ecfp4(["CCO", "c1ccccc1O"])
    assert bits.shape == (2, 2048) and bits.dtype == np.uint8
    assert set(np.unique(bits)) <= {0, 1}
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    expected = generator.GetFingerprintAsNumPy(Chem.MolFromSmiles("c1ccccc1O"))
    assert np.array_equal(bits[1], expected)
    radius1 = rdFingerprintGenerator.GetMorganGenerator(radius=1, fpSize=2048)
    assert not np.array_equal(
        bits[1], radius1.GetFingerprintAsNumPy(Chem.MolFromSmiles("c1ccccc1O"))
    )


def test_ecfp4_depends_on_the_molecule_not_its_spelling_and_is_deterministic():
    a, b = fp.ecfp4(["OCC"]), fp.ecfp4(["CCO"])
    assert np.array_equal(a, b)
    assert np.array_equal(fp.ecfp4(["CCO", "CCN"]), fp.ecfp4(["CCO", "CCN"]))
    assert not np.array_equal(fp.ecfp4(["CCO"]), fp.ecfp4(["CCN"]))


def test_ecfp4_of_nothing_and_of_a_bad_smiles():
    assert fp.ecfp4([]).shape == (0, 2048)
    with pytest.raises(ValueError, match="cannot parse"):
        fp.ecfp4(["not a molecule ((("])


def test_tanimoto_matrix_values_and_empty_fingerprints():
    a = np.array([[1, 1, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0]], dtype=np.uint8)
    b = np.array([[1, 0, 1, 0], [1, 1, 0, 0], [0, 0, 0, 0]], dtype=np.uint8)
    sim = fp.tanimoto_matrix(a, b)
    assert sim.shape == (3, 3)
    assert sim[0, 0] == pytest.approx(1 / 3)  # {0,1} vs {0,2}: 1 shared of 3 in the union
    assert sim[0, 1] == pytest.approx(1.0)
    assert sim[2, 1] == pytest.approx(0.5)
    assert sim[1, 0] == 0.0 and sim[1, 2] == 0.0 and sim[0, 2] == 0.0  # empty is 0, never NaN
    assert np.isfinite(sim).all()


def test_tanimoto_matrix_agrees_with_rdkit(ecfp_rows):
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    smiles = list(ecfp_rows[0][:25])
    sim = fp.tanimoto_matrix(fp.ecfp4(smiles), fp.ecfp4(smiles))
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    vects = [generator.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]
    for i in (0, 7, 24):
        reference = DataStructs.BulkTanimotoSimilarity(vects[i], vects)
        assert np.allclose(sim[i], reference, atol=1e-6)


# --- tanimoto-nn -----------------------------------------------------------------------------


def split(rows, n_test=48):
    """Train / test by whole scaffolds: the first scaffolds are the test fold."""
    groups = np.array(rows[1])
    test_groups = sorted(set(groups))[:4]
    test = np.where(np.isin(groups, test_groups))[0]
    train = np.setdiff1d(np.arange(len(groups)), test)
    return train, test


def test_tanimoto_nn_scores_by_the_nearest_training_positive(ecfp_rows):
    train_idx, test_idx = split(ecfp_rows)
    train, test = fp_table(ecfp_rows, train_idx), fp_table(ecfp_rows, test_idx)
    predict = fp.TanimotoNNMethod().fit(train, seed=0).predict
    score = predict(test)
    positives = [s for s, y in zip(train.smiles, train.y, strict=True) if y == 1.0]
    expected = fp.tanimoto_matrix(fp.ecfp4(test.smiles), fp.ecfp4(positives)).max(axis=1)
    assert np.allclose(score, expected)
    assert ((score >= 0) & (score <= 1)).all()


def test_tanimoto_nn_reference_is_the_training_positives_only(ecfp_rows):
    train_idx, test_idx = split(ecfp_rows)
    train = fp_table(ecfp_rows, train_idx)
    fitted = fp.TanimotoNNMethod().fit(train, seed=0)
    assert fitted.info["n_reference"] == int(train.y.sum())
    assert fitted.info["n_train"] == len(train)
    assert fitted.info["leave_self_out"] is True
    # a test molecule that is the exact copy of a training NEGATIVE is not rewarded for it: its
    # score is its similarity to the positives, whatever its own (unseen) label
    negative = next(s for s, y in zip(train.smiles, train.y, strict=True) if y == 0.0)
    probe = FeatureTable((), np.empty((1, 0)), np.array([1.0]), ("g",), np.zeros(1), (negative,))
    positives = [s for s, y in zip(train.smiles, train.y, strict=True) if y == 1.0]
    expected = fp.tanimoto_matrix(fp.ecfp4([negative]), fp.ecfp4(positives)).max()
    assert fitted.predict(probe)[0] == pytest.approx(expected)


def test_tanimoto_nn_never_counts_a_molecule_as_its_own_neighbour(ecfp_rows):
    train = fp_table(ecfp_rows)
    predict = fp.TanimotoNNMethod().fit(train, seed=0).predict
    score = predict(train)
    assert (score < 1.0).all()  # 1.0 would be the molecule meeting itself
    positives = [i for i, y in enumerate(train.y) if y == 1.0]
    bits = fp.ecfp4(train.smiles)
    similarity = fp.tanimoto_matrix(bits, bits[positives])
    for k, i in enumerate(positives):
        similarity[i, k] = -1.0
    assert np.allclose(score, similarity.max(axis=1))


def test_tanimoto_nn_a_molecule_with_no_other_reference_is_unscored(ecfp_rows):
    smiles, groups, y = ecfp_rows
    one = int(np.flatnonzero(y == 1.0)[0])
    other = np.flatnonzero(y == 0.0)[:5]
    idx = np.concatenate([[one], other])
    train = fp_table(ecfp_rows, idx)
    predict = fp.TanimotoNNMethod().fit(train, seed=0).predict
    score = predict(train)
    assert np.isnan(score[0])  # the only positive has no other positive to resemble
    assert np.isfinite(score[1:]).all()


def test_tanimoto_nn_needs_a_training_positive(ecfp_rows):
    idx = np.flatnonzero(ecfp_rows[2] == 0.0)[:10]
    with pytest.raises(ValueError, match="no training molecule has the label 1"):
        fp.TanimotoNNMethod().fit(fp_table(ecfp_rows, idx), seed=0)


# --- ecfp4-logreg ----------------------------------------------------------------------------


def test_ecfp4_logreg_learns_the_substituent_across_unseen_scaffolds(ecfp_rows):
    from sklearn.metrics import roc_auc_score

    train_idx, test_idx = split(ecfp_rows)
    train, test = fp_table(ecfp_rows, train_idx), fp_table(ecfp_rows, test_idx)
    fitted = fp.Ecfp4LogisticMethod().fit(train, seed=0)
    prob = fitted.predict(test)
    assert prob.shape == (len(test),) and ((prob > 0) & (prob < 1)).all()
    assert fitted.info["C"] in fp.Ecfp4LogisticMethod().c_grid
    assert set(fitted.info["C_inner_log_loss"]) == {"0.01", "0.1", "1.0", "10.0"}
    assert fitted.info["n_train"] == len(train)
    # the labels carry 15% noise, which caps the AUC: the bar is "clearly above chance", and the
    # same model on shuffled training labels is the control that sits at chance
    assert roc_auc_score(test.y, prob) > 0.7
    shuffled = np.random.default_rng(0).permutation(train.y)
    control = FeatureTable(
        train.names, train.X, shuffled, train.groups, train.n_vetoes, train.smiles
    )
    control_prob = fp.Ecfp4LogisticMethod().fit(control, seed=0).predict(test)
    assert roc_auc_score(test.y, control_prob) < roc_auc_score(test.y, prob) - 0.1


def test_ecfp4_logreg_predictions_do_not_depend_on_the_test_labels(ecfp_rows):
    train_idx, test_idx = split(ecfp_rows)
    train, test = fp_table(ecfp_rows, train_idx), fp_table(ecfp_rows, test_idx)
    fitted = fp.Ecfp4LogisticMethod().fit(train, seed=0)
    flipped = FeatureTable(
        test.names, test.X, 1.0 - test.y, test.groups, test.n_vetoes, test.smiles
    )
    assert np.array_equal(fitted.predict(test), fitted.predict(flipped))


def test_ecfp4_logreg_choice_of_c_uses_the_training_fold_only(ecfp_rows):
    train_idx, test_idx = split(ecfp_rows)
    train = fp_table(ecfp_rows, train_idx)
    a = fp.Ecfp4LogisticMethod().fit(train, seed=0)
    # the same training fold, whatever the test fold holds or looks like, gives the same model
    b = fp.Ecfp4LogisticMethod().fit(fp_table(ecfp_rows, train_idx), seed=0)
    assert a.info["C"] == b.info["C"]
    test = fp_table(ecfp_rows, test_idx)
    assert np.array_equal(a.predict(test), b.predict(test))


def test_a_fingerprint_method_needs_the_smiles():
    table = FeatureTable(
        ("a",), np.ones((4, 1)), np.array([0.0, 1.0, 0.0, 1.0]), ("a",) * 4, np.zeros(4)
    )
    for method in (fp.Ecfp4LogisticMethod(), fp.TanimotoNNMethod()):
        with pytest.raises(ValueError, match="SMILES"):
            method.fit(table, seed=0)


# --- no leakage through the benchmark --------------------------------------------------------


class Probe(Method):
    """Wraps a fingerprint method and records which molecules its fingerprints were computed
    for while it was FITTING and while it was PREDICTING, per fold (in this process)."""

    kind = "probability"

    def __init__(self, inner, log, calls):
        object.__setattr__(self, "inner", inner)
        object.__setattr__(self, "log", log)
        object.__setattr__(self, "calls", calls)
        object.__setattr__(self, "name", inner.name)
        object.__setattr__(self, "kind", inner.kind)

    def fit(self, train, seed):
        self.calls.clear()
        fitted = self.inner.fit(train, seed)
        entry = {
            "train": set(train.smiles),
            "fit_saw": set(self.calls),
            "groups": dict(zip(train.smiles, train.groups, strict=True)),
        }
        self.log.append(entry)

        def predict(table):
            self.calls.clear()
            out = fitted.predict(table)
            entry["test"] = set(table.smiles)
            entry["test_groups"] = set(table.groups)
            return out

        return Fitted(predict, fitted.info)


@pytest.mark.parametrize("name", FINGERPRINT_METHODS)
def test_a_fold_is_fitted_on_training_molecules_and_scaffolds_only(ecfp_rows, monkeypatch, name):
    calls: list[str] = []
    real = fp.ecfp4

    def recorder(smiles):
        calls.extend(smiles)
        return real(smiles)

    monkeypatch.setattr(fp, "ecfp4", recorder)
    log: list = []
    inner = build_methods([name])[0]
    run_cv(fp_table(ecfp_rows), [Probe(inner, log, calls)], n_splits=4, seed=1, n_boot=3, n_jobs=1)
    assert len(log) == 4
    for entry in log:
        assert entry["fit_saw"] <= entry["train"]  # no test molecule was ever fingerprinted to fit
        assert not (entry["fit_saw"] & entry["test"])
        assert not (entry["train"] & entry["test"])
        train_groups = set(entry["groups"].values())
        assert not (train_groups & entry["test_groups"])  # whole scaffolds are held out
    assert set().union(*(e["test"] for e in log)) == set(ecfp_rows[0])


def test_the_tanimoto_reference_never_contains_a_test_molecule(ecfp_rows, monkeypatch):
    seen: list[set[str]] = []
    real = fp.ecfp4

    def recorder(smiles):
        seen.append(set(smiles))
        return real(smiles)

    monkeypatch.setattr(fp, "ecfp4", recorder)
    table = fp_table(ecfp_rows)
    train_idx, test_idx = split(ecfp_rows)
    train, test = fp_table(ecfp_rows, train_idx), fp_table(ecfp_rows, test_idx)
    fp.TanimotoNNMethod().fit(train, seed=0)
    reference = seen[0]  # the one fingerprinting done while fitting
    assert reference <= {s for s, y in zip(train.smiles, train.y, strict=True) if y == 1.0}
    assert not (reference & set(test.smiles))
    assert len(table) == len(ecfp_rows[0])


# --- through the benchmark and the registry --------------------------------------------------


def test_the_registry_knows_the_fingerprint_methods_but_they_are_not_defaults():
    assert FINGERPRINT_METHODS == ("ecfp4-logreg", "tanimoto-nn")
    assert not set(FINGERPRINT_METHODS) & set(DEFAULT_METHODS)
    built = build_methods(list(FINGERPRINT_METHODS))
    assert [m.name for m in built] == list(FINGERPRINT_METHODS)
    assert [m.kind for m in built] == ["probability", "score"]
    with pytest.raises(ValueError):
        build_methods(["ecfp4-nope"])


def test_the_two_methods_run_through_the_nested_benchmark(ecfp_rows):
    result = run_cv(
        fp_table(ecfp_rows),
        build_methods(list(FINGERPRINT_METHODS) + ["prevalence"]),
        task="synthetic",
        n_splits=4,
        seed=0,
        n_boot=20,
        reference="prevalence",
        n_jobs=1,
    )
    logreg, nn = result.methods["ecfp4-logreg"], result.methods["tanimoto-nn"]
    assert logreg.estimate["roc_auc"] > 0.7
    assert 0.0 <= nn.estimate["roc_auc"] <= 1.0
    for r in (logreg, nn):
        for metric in ("brier", "log_loss", "ece"):
            assert np.isfinite(r.estimate[metric])  # the Platt-scaled score has them too
    assert {"ecfp4-logreg", "tanimoto-nn"} <= set(result.paired)
