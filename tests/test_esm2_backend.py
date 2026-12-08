import importlib.util
import math

import numpy as np
import pytest

from molcompat import Molecule, Target
from molcompat.backends import BackendError, BackendUnavailable
from molcompat.backends.biology.esm2 import (
    AMINO_ACIDS,
    Esm2Backend,
    sequence_features,
    window_starts,
    windowed_log_probs,
)

LN20 = math.log(20)


def uniform(length: int) -> np.ndarray:
    return np.full((length, 20), -LN20)


def peaked_at_wild_type(sequence: str, sharpness: float = 50.0) -> np.ndarray:
    logits = np.zeros((len(sequence), 20))
    for i, aa in enumerate(sequence):
        if aa in AMINO_ACIDS:
            logits[i, AMINO_ACIDS.index(aa)] = sharpness
    logits -= np.log(np.exp(logits).sum(axis=1, keepdims=True))
    return logits


# ----- pure feature math -----------------------------------------------------------------------


def test_uniform_model_gives_maximal_entropy_and_chance_logprob():
    f = sequence_features("MKTAYI", uniform(6))
    assert f["esm2_entropy_mean"] == pytest.approx(LN20)
    assert f["esm2_wt_logprob_mean"] == pytest.approx(-LN20)


def test_confident_correct_model_gives_zero_entropy_and_logprob():
    seq = "MKTAYI"
    f = sequence_features(seq, peaked_at_wild_type(seq))
    assert f["esm2_entropy_mean"] == pytest.approx(0, abs=1e-6)
    assert f["esm2_wt_logprob_mean"] == pytest.approx(0, abs=1e-6)


def test_confident_but_wrong_model_is_penalized_in_logprob_not_entropy():
    seq = "AAAA"
    wrong = peaked_at_wild_type("CCCC")  # sure it is cysteine everywhere
    f = sequence_features(seq, wrong)
    assert f["esm2_entropy_mean"] == pytest.approx(0, abs=1e-6)  # confident
    assert f["esm2_wt_logprob_mean"] < -40  # but wrong


def test_pocket_is_one_based_and_separate_from_the_rest():
    seq = "MKTAYIAKQR"
    lp = uniform(10)
    lp[4] = peaked_at_wild_type(seq)[4]  # only residue 5 (1-based) is confidently correct
    f = sequence_features(seq, lp, pocket_residues=(5,))
    assert f["esm2_pocket_entropy_mean"] == pytest.approx(0, abs=1e-6)
    assert f["esm2_pocket_wt_logprob_mean"] == pytest.approx(0, abs=1e-6)
    assert f["esm2_entropy_mean"] == pytest.approx(0.9 * LN20, rel=1e-6)  # 9 of 10 uniform
    assert (f["esm2_has_pocket"], f["esm2_pocket_n"]) == (1.0, 1.0)
    off_by_one = sequence_features(seq, lp, pocket_residues=(4,))
    assert off_by_one["esm2_pocket_entropy_mean"] == pytest.approx(LN20)  # residue 4 is uniform


def test_pocket_mean_covers_exactly_the_pocket_residues():
    seq = "MKTAYIAKQR"
    lp = uniform(10)
    lp[1] = peaked_at_wild_type(seq)[1]
    lp[8] = peaked_at_wild_type(seq)[8]
    f = sequence_features(seq, lp, pocket_residues=(2, 9))
    assert f["esm2_pocket_entropy_mean"] == pytest.approx(0, abs=1e-6)
    f = sequence_features(seq, lp, pocket_residues=(2, 3))
    assert f["esm2_pocket_entropy_mean"] == pytest.approx(LN20 / 2)


def test_without_a_pocket_the_pocket_features_equal_the_global_ones_and_are_flagged():
    seq = "MKTAYI"
    f = sequence_features(seq, uniform(6))
    assert f["esm2_has_pocket"] == 0 and f["esm2_pocket_n"] == 0
    assert f["esm2_pocket_entropy_mean"] == f["esm2_entropy_mean"]
    assert f["esm2_pocket_wt_logprob_mean"] == f["esm2_wt_logprob_mean"]


def test_nonstandard_residues_are_left_out_of_the_wild_type_mean():
    seq = "AXA"
    lp = peaked_at_wild_type("AAA")  # confident about A everywhere
    f = sequence_features(seq, lp)
    assert f["esm2_wt_logprob_mean"] == pytest.approx(0, abs=1e-6)  # X position ignored
    assert f["esm2_entropy_mean"] == pytest.approx(0, abs=1e-6)
    assert f["esm2_length"] == 3


def test_sequences_with_nothing_to_score_are_errors():
    with pytest.raises(BackendError, match="no standard amino acids"):
        sequence_features("XXX", uniform(3))
    with pytest.raises(BackendError, match="pocket residues are all non-standard"):
        sequence_features("AXA", uniform(3), pocket_residues=(2,))


def test_shape_mismatch_is_rejected():
    with pytest.raises(ValueError, match="does not match"):
        sequence_features("MKT", uniform(4))


# ----- windowing -------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "length, window, stride, expected",
    [
        (10, 20, 10, [0]),
        (20, 20, 10, [0]),
        (30, 20, 10, [0, 10]),
        (35, 20, 10, [0, 10, 15]),  # the last window is flush with the end
        (21, 20, 20, [0, 1]),
        (100, 40, 20, [0, 20, 40, 60]),
    ],
)
def test_window_starts_cover_the_sequence(length, window, stride, expected):
    starts = window_starts(length, window, stride)
    assert starts == expected
    covered = set()
    for s in starts:
        covered |= set(range(s, min(s + window, length)))
    assert covered == set(range(length))


def test_windowing_reproduces_a_context_free_model_exactly():
    seq = "".join(AMINO_ACIDS[i % 20] for i in range(95))
    rng = np.random.default_rng(0)
    table = rng.normal(size=(20, 20))  # logits depend only on the residue itself

    def model(chunk: str) -> np.ndarray:
        logits = np.array([table[AMINO_ACIDS.index(aa)] for aa in chunk])
        return logits - np.log(np.exp(logits).sum(axis=1, keepdims=True))

    whole = model(seq)
    windowed = windowed_log_probs(seq, model, window=30, stride=10)
    assert np.allclose(windowed, whole)
    assert np.allclose(np.exp(windowed).sum(axis=1), 1)


def test_overlapping_windows_are_averaged_in_logit_space():
    windows_seen = []

    def model(chunk: str) -> np.ndarray:
        windows_seen.append(chunk)
        # first window: confident about A (logit 3); second window: no opinion (all logits 0)
        return peaked_at_wild_type(chunk, 3.0) if len(windows_seen) == 1 else uniform(len(chunk))

    out = windowed_log_probs("A" * 6, model, window=4, stride=2)  # windows [0:4] and [2:6]
    assert len(windows_seen) == 2
    peaked = 3.0 - np.log(np.exp(3.0) + 19)
    mixed = 1.5 - np.log(np.exp(1.5) + 19)  # mean logit of the two opinions, renormalized
    assert out[0, 0] == pytest.approx(peaked) and out[1, 0] == pytest.approx(peaked)
    assert out[2, 0] == pytest.approx(mixed) and out[3, 0] == pytest.approx(mixed)
    assert out[4, 0] == pytest.approx(-LN20) and out[5, 0] == pytest.approx(-LN20)


def test_windowing_rejects_a_misshapen_model_output():
    with pytest.raises(ValueError, match="returned"):
        windowed_log_probs("MKTAYI", lambda chunk: uniform(len(chunk) + 1), window=10, stride=5)


# ----- the backend -----------------------------------------------------------------------------


@pytest.fixture
def counting_model():
    calls = []

    def model(chunk: str) -> np.ndarray:
        calls.append(chunk)
        return peaked_at_wild_type(chunk, 2.0)

    return model, calls


def test_backend_features_and_memoization(protein, counting_model):
    model, calls = counting_model
    backend = Esm2Backend(log_probs=model)
    first = backend.compute(Molecule("CCO"), protein)
    assert list(first) == list(backend.feature_names)
    assert first["esm2_pocket_n"] == 3 and first["esm2_length"] == 30
    again = backend.compute(Molecule("CCCC"), protein)  # a different molecule, same target
    assert again == first and len(calls) == 1
    first["esm2_length"] = -1  # callers cannot corrupt the memo
    assert backend.compute(None, protein)["esm2_length"] == 30


def test_long_sequences_use_windows(counting_model):
    model, calls = counting_model
    backend = Esm2Backend(log_probs=model, max_window=20, stride=10)
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIMKTAYIAKQRQISF"  # 44 residues
    target = Target("LONG", sequence=seq, pocket_residues=(1, 44))
    features = backend.compute(None, target)
    assert len(calls) == 4 and max(map(len, calls)) == 20
    assert features["esm2_length"] == 44


@pytest.mark.parametrize(
    "target",
    [None, Target("brain", kind="tissue"), Target("no_seq")],
)
def test_targets_without_a_sequence_are_backend_errors(counting_model, target):
    backend = Esm2Backend(log_probs=counting_model[0])
    with pytest.raises(BackendError):
        backend.compute(Molecule("CCO"), target)


def test_metadata_and_fingerprint():
    backend = Esm2Backend(log_probs=lambda c: uniform(len(c)))
    assert (backend.name, backend.layer, backend.scope) == ("esm2", "biology", "target")
    assert not backend.needs_molecule and backend.needs_target
    backend.check_names()
    base = backend.fingerprint
    assert base == Esm2Backend(device="cuda").fingerprint  # device is not part of the numbers
    for change in (
        {"model": "facebook/esm2_t6_8M_UR50D"},
        {"revision": "abc"},
        {"dtype": "float16"},
        {"max_window": 500},
        {"stride": 100},
    ):
        assert base != Esm2Backend(**change).fingerprint


def test_constructor_validation():
    for bad in (
        {"dtype": "int8"},
        {"max_window": 0},
        {"max_window": 2000},
        {"stride": 0},
        {"max_window": 100, "stride": 200},
    ):
        with pytest.raises(ValueError):
            Esm2Backend(**bad)


def test_missing_torch_gives_a_clear_error_on_first_use(monkeypatch, protein):
    real = importlib.util.find_spec
    monkeypatch.setattr(
        importlib.util,
        "find_spec",
        lambda name, *a: None if name in ("torch", "transformers") else real(name, *a),
    )
    backend = Esm2Backend()  # constructing does not load anything
    with pytest.raises(BackendUnavailable, match="torch and transformers"):
        backend.compute(None, protein)
    assert not Esm2Backend.availability().ok


# --- prepare(): fetch the weights once, before parallel workers start --------------------------


@pytest.fixture
def fake_hub(monkeypatch):
    import importlib.machinery
    import sys
    import types

    calls = []
    module = types.ModuleType("huggingface_hub")
    module.__spec__ = importlib.machinery.ModuleSpec("huggingface_hub", None)

    def snapshot_download(**kwargs):
        calls.append(kwargs)
        if kwargs["repo_id"] == "broken/model":
            raise OSError("401 or 5xx")
        return "/hf/cache/esm2"

    module.snapshot_download = snapshot_download
    monkeypatch.setitem(sys.modules, "huggingface_hub", module)
    return calls


def test_prepare_downloads_safetensors_and_tokenizer_files_only(fake_hub):
    backend = Esm2Backend(revision="abc123")
    prepared = backend.prepare()
    assert prepared.ready and "/hf/cache/esm2" in prepared.detail
    (call,) = fake_hub
    assert call["repo_id"] == "facebook/esm2_t33_650M_UR50D" and call["revision"] == "abc123"
    patterns = call["allow_patterns"]
    assert "*.safetensors" in patterns and "*.bin" not in patterns  # no pickles, no duplicates


def test_prepare_skips_the_hub_for_a_local_directory_or_an_injected_function(fake_hub, tmp_path):
    assert Esm2Backend(model=str(tmp_path)).prepare().ready
    assert Esm2Backend(log_probs=lambda sequence: None).prepare().ready
    assert fake_hub == []


def test_prepare_reports_a_failed_download_with_the_offline_remedy(fake_hub):
    with pytest.raises(BackendUnavailable, match="local directory"):
        Esm2Backend(model="broken/model").prepare()
