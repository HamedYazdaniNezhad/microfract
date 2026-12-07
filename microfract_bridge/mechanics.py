"""Temperature- and field-shifted mechanical laws for Tier 3."""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

from .constants import KB


def wlf_log_shift(t_k, t_ref_k, c1=17.44, c2=51.6):
    """log10 a_T from the WLF equation (valid above Tg)."""
    dt = np.asarray(t_k, float) - t_ref_k
    return -c1 * dt / (c2 + dt)


def arrhenius_log_shift(t_k, t_ref_k, ea_j_mol):
    """log10 a_T from an Arrhenius law (glassy state, sub-Tg relaxations)."""
    r = 8.314462618
    return ea_j_mol / (r * np.log(10)) * (1.0 / np.asarray(t_k, float) - 1.0 / t_ref_k)


@dataclass
class ModulusLaw:
    """Glass-to-rubber modulus: E(T) = E_r + (E_g - E_r)/2 * (1 - tanh((T - Tg)/w))."""
    e_glassy_pa: float
    e_rubbery_pa: float
    tg_k: float
    width_k: float = 10.0
    nu: float = 0.35

    def __call__(self, t_k):
        x = (np.asarray(t_k, float) - self.tg_k) / self.width_k
        return self.e_rubbery_pa + 0.5 * (self.e_glassy_pa - self.e_rubbery_pa) * (1 - np.tanh(x))

    def to_dict(self):
        return asdict(self)


@dataclass
class EyringYield:
    """Eyring yield with a field-lowered barrier:
       sigma_y = (kT / V*) * asinh( (rate/rate0) * exp((dH0 - b_E * E^2) / kT) )
    b_E (J m^2/V^2) is fitted from Tier 1 deformation runs with and without field."""
    v_act_m3: float
    dh0_j: float
    rate0_s: float = 1e13
    b_e: float = 0.0

    def __call__(self, t_k, strain_rate_s, e_loc_v_m=0.0):
        kt = KB * np.asarray(t_k, float)
        dh = self.dh0_j - self.b_e * np.asarray(e_loc_v_m, float) ** 2
        return kt / self.v_act_m3 * np.arcsinh(strain_rate_s / self.rate0_s * np.exp(dh / kt))

    def to_dict(self):
        return asdict(self)
