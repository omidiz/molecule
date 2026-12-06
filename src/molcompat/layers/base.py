"""The contract every scoring layer implements."""

from abc import ABC, abstractmethod
from typing import ClassVar

from molcompat.molecule import Molecule


class Layer(ABC):
    """One layer of the compatibility formula (e.g. physics, chemistry, biology).

    Contract:
      * ``name`` is a unique, stable identifier (it keys results and objective columns).
      * ``score`` returns a finite float in [0, 1]; higher means more compatible.
      * Layers must not import or call each other.
    """

    name: ClassVar[str]

    @abstractmethod
    def score(self, a: Molecule, b: Molecule) -> float:
        """Compatibility of ``a`` with ``b`` under this layer, in [0, 1]."""
