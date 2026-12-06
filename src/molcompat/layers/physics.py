"""Physics layer: 3D energetics from pluggable backends (RDKit anywhere, MACE on a GPU).

The layer does no computing itself. It merges the features of its backends
(``molcompat.backends.physics``), optionally through a ``FeatureCache`` so training and tests
never need a GPU, and derives a transparent baseline score from the conformer strain.

Example::

    cache = FeatureCache("data/features")                       # precomputed on Kaggle
    layer = PhysicsLayer([CacheBackend(cache, "rdkit_strain")])  # offline
    layer = PhysicsLayer([RDKitStrainBackend()], cache=cache)    # compute here, store results
"""

import math
from collections.abc import Sequence

from molcompat.backends.base import FeatureBackend
from molcompat.layers.backend_layer import BackendLayer

#: Placeholder (good_kcal, bad_kcal) anchors of the strain -> score ramp, per feature.
#: ``rdkit_strain_median_kcal``: (0.5, 10.0) sits near the 10th / 90th percentile (0.11 / 11.0
#: kcal/mol) of that feature over a random sample of 397 ChEMBL approved small molecules with the
#: default ``ConformerConfig``. It is a normalization to that benchmark, not a physical threshold,
#: and the anchors are loosely chosen, not fitted. No default is shipped for
#: other features (e.g. MACE has its own energy scale): calibrate and pass ``strain_ramp``.
DEFAULT_STRAIN_RAMPS: dict[str, tuple[float, float]] = {
    "rdkit_strain_median_kcal": (0.5, 10.0),
}


class PhysicsLayer(BackendLayer):
    """Physics layer assembled from feature backends (see ``BackendLayer`` for the arguments).

    Baseline score: linear ramp on the strain feature, 1 at or below ``good`` kcal/mol and 0 at
    or above ``bad`` kcal/mol (``strain_ramp=(good, bad)``). The default feature is
    ``rdkit_strain_median_kcal``; to score on another strain feature (e.g.
    ``mace_strain_median_kcal``) pass ``score_feature`` together with a calibrated
    ``strain_ramp``. Replace the whole baseline with ``score_fn`` once the formula is learned.
    """

    name = "physics"
    default_score_features = ("rdkit_strain_median_kcal",)

    def __init__(
        self,
        backends: Sequence[FeatureBackend],
        *,
        strain_ramp: tuple[float, float] | None = None,
        **kwargs,
    ):
        super().__init__(backends, **kwargs)
        self.strain_ramp: tuple[float, float] | None = None
        if self.score_fn is not None:
            if strain_ramp is not None:
                raise ValueError("strain_ramp is unused with score_fn")
            return
        assert self.score_feature is not None
        ramp = strain_ramp or DEFAULT_STRAIN_RAMPS.get(self.score_feature)
        if ramp is None:
            raise ValueError(
                f"no default strain ramp for {self.score_feature!r}: calibrate it on your data "
                f"and pass strain_ramp=(good_kcal, bad_kcal)"
            )
        good, bad = ramp
        if not (math.isfinite(good) and math.isfinite(bad) and good < bad):
            raise ValueError(f"strain_ramp needs finite good < bad, got {ramp}")
        self.strain_ramp = (float(good), float(bad))

    def baseline_score(self, feature: str, value: float) -> float:
        assert self.strain_ramp is not None
        good, bad = self.strain_ramp
        return 1.0 - min(1.0, max(0.0, (value - good) / (bad - good)))
