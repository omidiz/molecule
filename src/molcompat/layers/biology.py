"""Biology layer: target/pocket evolutionary features and binding affinity from backends.

The layer does no computing itself. It merges the features of its backends
(``molcompat.backends.biology``: ESM-2 target/pocket features, Boltz-2 affinity), optionally
through a ``FeatureCache`` filled by a Kaggle GPU run (``molcompat features precompute``).

A biological ``Target`` is required: biology is meaningless without one. The baseline score is the
Boltz-2 probability that the molecule binds the target.
"""

from molcompat.layers.backend_layer import BackendLayer


class BiologyLayer(BackendLayer):
    """Biology layer assembled from feature backends (see ``BackendLayer`` for the arguments).

    Baseline score: ``boltz2_affinity_probability_binary`` (already in [0, 1]). With only
    target-level backends (e.g. ESM-2) there is nothing molecule-specific to score, so pass
    ``score_fn`` (the learned formula) or add a pair-level backend.
    """

    name = "biology"
    default_score_features = ("boltz2_affinity_probability_binary",)

    def baseline_score(self, feature: str, value: float) -> float:
        if not 0.0 <= value <= 1.0:
            raise ValueError(
                f"{feature}={value:.4g} is not a probability in [0, 1]; "
                f"map it to a score with score_fn"
            )
        return value
