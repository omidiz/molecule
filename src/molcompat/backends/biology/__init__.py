"""Biology backends: ESM-2 target/pocket features and Boltz-2 binding affinity.

Importing this package does not import torch or transformers; they are loaded when a real ESM-2
model is first needed.
"""

from molcompat.backends.biology.boltz2 import Boltz2Backend
from molcompat.backends.biology.esm2 import Esm2Backend

__all__ = ["Boltz2Backend", "Esm2Backend"]
