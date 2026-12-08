"""Pluggable feature backends and the offline feature cache behind the Physics/Biology layers.

``import molcompat.backends`` is cheap: RDKit, torch, transformers, MACE and Boltz are imported
only when a backend that needs them is constructed or run.
"""

from molcompat.backends.base import (
    Availability,
    BackendError,
    BackendUnavailable,
    CacheMiss,
    ContractViolation,
    FeatureBackend,
    Preparation,
    validate_features,
)
from molcompat.backends.cache import FeatureCache, ProviderInfo, Record
from molcompat.backends.wrappers import CacheBackend, CachingBackend

__all__ = [
    "Availability",
    "BackendError",
    "BackendUnavailable",
    "CacheBackend",
    "CacheMiss",
    "CachingBackend",
    "ContractViolation",
    "FeatureBackend",
    "FeatureCache",
    "Preparation",
    "ProviderInfo",
    "Record",
    "validate_features",
]
