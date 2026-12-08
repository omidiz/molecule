"""ESM-2 target / pocket features: how conserved and how "expected" the binding site looks.

Per target (``scope="target"``) one forward pass gives, for every residue, a distribution over the
20 amino acids from the ESM-2 protein language model. Two scalar summaries are taken, over the
whole sequence and over the pocket residues given in ``Target.pocket_residues``:

* ``wt_logprob``: log-probability the model assigns to the residue that is actually there
  (higher = more "evolutionarily expected", a proxy for conservation / structural constraint);
* ``entropy`` (nats): uncertainty of the model's distribution at that position (lower = a more
  strongly constrained position).

These are model-derived proxies, not measured conservation. The distributions are restricted to
the 20 standard amino acids (renormalized), a convention of this implementation.

Needs ``torch`` and ``transformers`` for the real model (preinstalled on Kaggle); the feature
math below is plain NumPy and is what the offline tests exercise.
"""

import importlib.metadata
import importlib.util
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import numpy as np

from molcompat.backends.base import (
    Availability,
    BackendError,
    BackendUnavailable,
    FeatureBackend,
    Preparation,
)
from molcompat.molecule import Molecule
from molcompat.target import Target

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_AA_INDEX = {aa: i for i, aa in enumerate(AMINO_ACIDS)}

#: ESM-2 position embeddings cover 1024 tokens: 1022 residues plus <cls> and <eos>.
ESM2_MAX_RESIDUES = 1022
#: Files ``HfEsm2Runner`` reads: safetensors weights (never pickles) plus config and tokenizer.
ESM2_FILE_PATTERNS = ["*.safetensors", "*.json", "*.txt"]

#: ``sequence (<= max window) -> (len(sequence), 20)`` log-probabilities over ``AMINO_ACIDS``.
LogProbFunction = Callable[[str], np.ndarray]


def _log_normalize(x: np.ndarray) -> np.ndarray:
    x = x - x.max(axis=-1, keepdims=True)
    return x - np.log(np.exp(x).sum(axis=-1, keepdims=True))


def window_starts(length: int, window: int, stride: int) -> list[int]:
    """Start offsets of overlapping windows that cover ``length`` residues (last one flush)."""
    if length <= window:
        return [0]
    starts = list(range(0, length - window + 1, stride))
    if starts[-1] + window < length:
        starts.append(length - window)
    return starts


def windowed_log_probs(
    sequence: str, log_probs: LogProbFunction, window: int, stride: int
) -> np.ndarray:
    """Log-probabilities for a sequence of any length by averaging overlapping windows.

    Averaging log-probabilities of windows and renormalizing equals averaging their logits, so
    positions covered by several windows get the mean of the model's opinions. Residues near
    a window edge see less context; the overlap (``stride`` < ``window``) softens that.
    """
    length = len(sequence)
    total = np.zeros((length, len(AMINO_ACIDS)))
    count = np.zeros(length)
    for start in window_starts(length, window, stride):
        chunk = sequence[start : start + window]
        lp = np.asarray(log_probs(chunk), dtype=float)
        if lp.shape != (len(chunk), len(AMINO_ACIDS)):
            raise ValueError(f"log-prob function returned {lp.shape} for {len(chunk)} residues")
        total[start : start + len(chunk)] += lp
        count[start : start + len(chunk)] += 1
    return _log_normalize(total / count[:, None])


def sequence_features(
    sequence: str, log_probs: np.ndarray, pocket_residues: tuple[int, ...] = ()
) -> dict[str, float]:
    """Summaries of per-residue ``log_probs`` (shape ``(len(sequence), 20)``).

    With no pocket the ``pocket_*`` features equal the whole-sequence values and
    ``esm2_has_pocket`` is 0, so tables keep identical columns but you can tell them apart.
    Positions with non-standard letters (X, B, Z, U, O) are left out of the ``wt_logprob`` means.
    """
    lp = np.asarray(log_probs, dtype=float)
    if lp.shape != (len(sequence), len(AMINO_ACIDS)):
        raise ValueError(f"log_probs shape {lp.shape} does not match sequence length")
    entropy = -(np.exp(lp) * lp).sum(axis=1)

    wt_index = np.array([_AA_INDEX.get(aa, -1) for aa in sequence])
    standard = wt_index >= 0
    if not standard.any():
        raise BackendError("the sequence has no standard amino acids")
    wt_logprob = np.full(len(sequence), np.nan)
    wt_logprob[standard] = lp[np.flatnonzero(standard), wt_index[standard]]

    def summarize(mask: np.ndarray) -> tuple[float, float]:
        usable = mask & standard
        if not usable.any():
            raise BackendError("the pocket residues are all non-standard amino acids")
        return float(wt_logprob[usable].mean()), float(entropy[mask].mean())

    everything = np.ones(len(sequence), dtype=bool)
    wt_all, entropy_all = summarize(everything)
    if pocket_residues:
        mask = np.zeros(len(sequence), dtype=bool)
        mask[np.asarray(pocket_residues) - 1] = True  # 1-based -> 0-based
        wt_pocket, entropy_pocket = summarize(mask)
    else:
        wt_pocket, entropy_pocket = wt_all, entropy_all
    return {
        "esm2_length": float(len(sequence)),
        "esm2_has_pocket": float(bool(pocket_residues)),
        "esm2_pocket_n": float(len(pocket_residues)),
        "esm2_wt_logprob_mean": wt_all,
        "esm2_entropy_mean": entropy_all,
        "esm2_pocket_wt_logprob_mean": wt_pocket,
        "esm2_pocket_entropy_mean": entropy_pocket,
    }


class HfEsm2Runner:
    """ESM-2 through Hugging Face ``transformers``; loads safetensors weights only (no pickles).

    Weights come from the Hub (needs Internet) or from a local directory, e.g. an attached
    Kaggle Dataset: pass its path as ``model``.
    """

    def __init__(self, model: str, revision: str | None, device: str | None, dtype: str):
        if (
            importlib.util.find_spec("torch") is None
            or importlib.util.find_spec("transformers") is None
        ):
            raise BackendUnavailable("ESM-2 needs torch and transformers (preinstalled on Kaggle)")
        import torch
        from transformers import AutoTokenizer, EsmForMaskedLM

        self._torch = torch
        self.device = device or ("cuda" if torch.cuda.is_available() else "cpu")
        try:
            self.tokenizer = AutoTokenizer.from_pretrained(model, revision=revision)
            self.model = EsmForMaskedLM.from_pretrained(
                model, revision=revision, use_safetensors=True
            )
        except Exception as exc:
            raise BackendUnavailable(
                f"could not load ESM-2 weights {model!r} (safetensors required): {exc}"
            ) from exc
        self.model.to(device=self.device, dtype=getattr(torch, dtype)).eval()
        self.aa_ids = self.tokenizer.convert_tokens_to_ids(list(AMINO_ACIDS))
        if self.tokenizer.unk_token_id in self.aa_ids:
            raise BackendUnavailable(f"tokenizer of {model!r} lacks some amino-acid tokens")

    def __call__(self, sequence: str) -> np.ndarray:
        torch = self._torch
        encoded = self.tokenizer(sequence, return_tensors="pt").to(self.device)
        with torch.inference_mode():
            logits = self.model(**encoded).logits[0]
        residues = logits[1:-1]  # drop <cls> and <eos>
        if residues.shape[0] != len(sequence):
            raise RuntimeError(f"tokenizer produced {residues.shape[0]} tokens for {len(sequence)}")
        selected = residues[:, self.aa_ids].float()
        return torch.log_softmax(selected, dim=-1).cpu().numpy().astype(float)


class Esm2Backend(FeatureBackend):
    """Target-level ESM-2 features (see the module docstring). Needs ``Target.sequence``.

    Args:
        model: Hugging Face id (default ESM-2 650M) or a local directory with the weights.
        revision: optional Hub revision to pin the weights for reproducibility.
        device: default CUDA when available. Not part of the fingerprint.
        dtype: ``"float32"`` (default) or ``"float16"``/``"bfloat16"`` (GPU, large models).
        max_window / stride: sequences longer than ``max_window`` residues are processed in
            overlapping windows (default window 1022, the model limit; stride half a window).
        log_probs: inject a ``LogProbFunction`` instead of loading the model (tests).
    """

    name = "esm2"
    layer = "biology"
    scope = "target"
    feature_names = (
        "esm2_length",
        "esm2_has_pocket",
        "esm2_pocket_n",
        "esm2_wt_logprob_mean",
        "esm2_entropy_mean",
        "esm2_pocket_wt_logprob_mean",
        "esm2_pocket_entropy_mean",
    )

    def __init__(
        self,
        model: str = "facebook/esm2_t33_650M_UR50D",
        *,
        revision: str | None = None,
        device: str | None = None,
        dtype: str = "float32",
        max_window: int = ESM2_MAX_RESIDUES,
        stride: int | None = None,
        log_probs: LogProbFunction | None = None,
    ):
        if dtype not in ("float32", "float16", "bfloat16"):
            raise ValueError("dtype must be float32, float16 or bfloat16")
        if not 1 <= max_window <= ESM2_MAX_RESIDUES:
            raise ValueError(f"max_window must be in 1..{ESM2_MAX_RESIDUES}")
        stride = max(1, max_window // 2) if stride is None else stride
        if not 1 <= stride <= max_window:
            raise ValueError("stride must be in 1..max_window")
        self.model = model
        self.revision = revision
        self.device = device
        self.dtype = dtype
        self.max_window = max_window
        self.stride = stride
        self._log_probs = log_probs
        self._memo: dict[str, dict[str, float]] = {}

    @property
    def config(self) -> dict[str, Any]:
        return {
            "model": self.model,
            "revision": self.revision,
            "dtype": self.dtype,
            "max_window": self.max_window,
            "stride": self.stride,
        }

    @property
    def versions(self) -> dict[str, str]:
        out = {}
        for dist in ("transformers", "torch"):
            try:
                out[dist] = importlib.metadata.version(dist)
            except importlib.metadata.PackageNotFoundError:
                pass
        return out

    @classmethod
    def availability(cls) -> Availability:
        missing = [m for m in ("torch", "transformers") if importlib.util.find_spec(m) is None]
        if missing:
            return Availability(False, f"missing {', '.join(missing)}")
        return Availability(True, "needs weights: Internet for the Hub or a local model dir")

    def prepare(self) -> Preparation:
        """Download the safetensors weights and tokenizer files into the Hugging Face cache
        without loading the model (workers then read the cache instead of all downloading)."""
        if self._log_probs is not None:
            return Preparation(True, "a log-probability function was injected")
        if Path(self.model).is_dir():
            return Preparation(True, f"local weights {self.model}")
        if importlib.util.find_spec("huggingface_hub") is None:
            raise BackendUnavailable("ESM-2 needs huggingface_hub (installed with transformers)")
        from huggingface_hub import snapshot_download

        try:
            where = snapshot_download(
                repo_id=self.model, revision=self.revision, allow_patterns=ESM2_FILE_PATTERNS
            )
        except Exception as exc:
            raise BackendUnavailable(
                f"could not download ESM-2 weights {self.model!r}: {exc}. Without Internet pass "
                "model= a local directory (e.g. an attached Kaggle Dataset)."
            ) from exc
        return Preparation(True, f"{self.model} downloaded to {where}")

    def _runner(self) -> LogProbFunction:
        if self._log_probs is None:
            self._log_probs = HfEsm2Runner(self.model, self.revision, self.device, self.dtype)
        return self._log_probs

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        self.require_item(molecule, target)
        assert target is not None
        if target.kind != "protein" or target.sequence is None:
            raise BackendError(f"target {target.name!r} needs a protein sequence for ESM-2")
        if target.key not in self._memo:
            log_probs = windowed_log_probs(
                target.sequence, self._runner(), self.max_window, self.stride
            )
            self._memo[target.key] = sequence_features(
                target.sequence, log_probs, target.pocket_residues
            )
        return dict(self._memo[target.key])
