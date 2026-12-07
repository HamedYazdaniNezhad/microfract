"""Parameter sets: the only object that crosses from Tier 2 to Tier 3.

Every set carries provenance (which Tier 1 runs, how many replicas, which
code version) so that a Tier 3 prediction can be traced back to molecules.
Calibration data and held-out validation data are recorded separately: a set
that lists fracture data under 'calibrated_on' is rejected, because fracture
data are reserved for blind validation.
"""
from __future__ import annotations

import datetime as _dt
import json
from dataclasses import dataclass, field, asdict

FRACTURE_KEYWORDS = ("fracture", "toughness", "g_ic", "k_ic", "crack")


@dataclass
class ParameterSet:
    material: str                     # e.g. "epoxy LY1564", "PEEK semicrystalline"
    case_id: int                      # 1..9 in the case matrix
    state: str                        # "cured", "alpha=0.5", "melt", ...
    dielectric: dict = field(default_factory=dict)
    eigenstrain: dict = field(default_factory=dict)
    modulus: dict = field(default_factory=dict)
    yield_law: dict = field(default_factory=dict)
    fracture: dict = field(default_factory=dict)
    interface: dict = field(default_factory=dict)
    calibrated_on: list = field(default_factory=list)   # names of non-fracture datasets
    provenance: dict = field(default_factory=dict)      # runs, replicas, versions

    def validate(self):
        bad = [d for d in self.calibrated_on if any(k in d.lower() for k in FRACTURE_KEYWORDS)]
        if bad:
            raise ValueError(f"fracture data must be held out for blind validation: {bad}")
        if not 1 <= self.case_id <= 9:
            raise ValueError("case_id must be 1..9")
        return self

    def save(self, path):
        self.validate()
        d = asdict(self)
        d.setdefault("provenance", {})["saved"] = _dt.datetime.now(_dt.timezone.utc).isoformat()
        with open(path, "w") as fh:
            json.dump(d, fh, indent=2)

    @classmethod
    def load(cls, path):
        with open(path) as fh:
            return cls(**json.load(fh)).validate()
