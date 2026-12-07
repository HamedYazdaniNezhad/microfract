"""Replica statistics: what makes the chain deterministic in the mean.

Only replica means cross from Tier 1 to Tier 2, and only once their confidence
interval is small compared with the effect being measured.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats as _st


@dataclass
class MeanCI:
    mean: float
    half_width: float
    n: int

    @property
    def rel_half_width(self) -> float:
        return abs(self.half_width / self.mean) if self.mean else np.inf


def mean_ci(samples, conf: float = 0.95) -> MeanCI:
    """Student-t confidence interval of the mean of independent replicas."""
    x = np.asarray(samples, float)
    n = x.size
    if n < 2:
        raise ValueError("need at least two replicas")
    hw = _st.t.ppf(0.5 + conf / 2, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return MeanCI(float(x.mean()), float(hw), n)


def paired_difference(field_on, thermal_twin, conf: float = 0.95) -> MeanCI:
    """Field-specific effect: replica-paired (same seed/initial state) differences."""
    a, b = np.asarray(field_on, float), np.asarray(thermal_twin, float)
    if a.shape != b.shape:
        raise ValueError("field-on and thermal-twin replica sets must be paired")
    return mean_ci(a - b, conf)


def is_converged(ci: MeanCI, effect_size: float | None = None, rel_tol: float = 0.10) -> bool:
    """Pass-up rule: CI half-width below rel_tol of the effect (default: of the mean)."""
    ref = abs(effect_size) if effect_size is not None else abs(ci.mean)
    return ci.half_width <= rel_tol * ref


def replicas_needed(samples, effect_size: float, rel_tol: float = 0.10, conf: float = 0.95) -> int:
    """Estimate how many replicas reach the pass-up rule, from a pilot set."""
    s = np.std(np.asarray(samples, float), ddof=1)
    z = _st.norm.ppf(0.5 + conf / 2)
    return int(np.ceil((z * s / (rel_tol * abs(effect_size))) ** 2))
