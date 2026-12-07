"""MICRO-FRACT Tier 2: the molecule-to-microscale bridge.

Closed-form physical laws only. Each law is fitted to replica-averaged Tier 1
outputs and stored, with provenance, in a JSON parameter set that Tier 3 reads.
"""
from . import dielectric, eigenstrain, fracture, mechanics, stats
from .params import ParameterSet

__all__ = ["dielectric", "eigenstrain", "fracture", "mechanics", "stats", "ParameterSet"]
__version__ = "0.1.0"
