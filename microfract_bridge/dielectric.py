"""Dielectric laws: the microwave heat source.

Convention: eps*(w) = eps' - i eps''. Fields are amplitudes unless noted.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy.optimize import least_squares

from .constants import EPS0, KB


def havriliak_negami(f_hz, delta_eps, tau_s, alpha=1.0, beta=1.0):
    """Complex eps - eps_inf. alpha = beta = 1 gives Debye; beta = 1 Cole-Cole; alpha = 1 Davidson-Cole."""
    iwt = 1j * 2 * np.pi * np.asarray(f_hz, float) * tau_s
    return delta_eps / (1.0 + iwt ** alpha) ** beta


def power_density(f_hz, eps_loss, e_amp_v_m):
    """Time-averaged absorbed power density, W/m^3: p = 0.5 w eps0 eps'' E0^2."""
    return 0.5 * 2 * np.pi * np.asarray(f_hz) * EPS0 * np.asarray(eps_loss) * np.asarray(e_amp_v_m) ** 2


@dataclass
class DielectricLaw:
    """HN relaxation with Arrhenius tau(T) and Curie-like strength delta_eps ~ 1/T."""
    delta_eps_ref: float
    tau_ref_s: float
    t_ref_k: float
    ea_j_mol: float
    alpha: float = 1.0
    beta: float = 1.0
    eps_inf: float = 2.5
    curie: bool = True

    def tau(self, t_k):
        r = 8.314462618
        return self.tau_ref_s * np.exp(self.ea_j_mol / r * (1.0 / np.asarray(t_k) - 1.0 / self.t_ref_k))

    def eps(self, f_hz, t_k):
        de = self.delta_eps_ref * (self.t_ref_k / np.asarray(t_k) if self.curie else 1.0)
        return self.eps_inf + havriliak_negami(f_hz, de, self.tau(t_k), self.alpha, self.beta)

    def loss(self, f_hz, t_k):
        return -np.imag(self.eps(f_hz, t_k))

    def heat_source(self, f_hz, t_k, e_amp_v_m):
        return power_density(f_hz, self.loss(f_hz, t_k), e_amp_v_m)

    def to_dict(self):
        return asdict(self)


def fit_havriliak_negami(f_hz, eps_complex, eps_inf=None, shape="HN"):
    """Fit HN parameters to complex permittivity data (eps' - i eps'').

    shape: 'debye', 'cole-cole', 'davidson-cole' or 'HN'. Returns dict with
    delta_eps, tau_s, alpha, beta, eps_inf.
    """
    f = np.asarray(f_hz, float)
    y = np.asarray(eps_complex, complex)
    fixed_inf = eps_inf is not None

    def unpack(p):
        i = 0
        de, ltau = p[0], p[1]
        i = 2
        a = b = 1.0
        if shape in ("cole-cole", "HN"):
            a = p[i]; i += 1
        if shape in ("davidson-cole", "HN"):
            b = p[i]; i += 1
        einf = eps_inf if fixed_inf else p[i]
        return de, 10 ** ltau, a, b, einf

    def resid(p):
        de, tau, a, b, einf = unpack(p)
        m = einf + havriliak_negami(f, de, tau, a, b)
        return np.r_[(m.real - y.real), (m.imag - y.imag)]

    tau0 = 1.0 / (2 * np.pi * f[np.argmax(-y.imag)])
    p0 = [max(np.ptp(y.real), 1e-3), np.log10(tau0)]
    lo, hi = [0.0, -15.0], [np.inf, 0.0]
    if shape in ("cole-cole", "HN"):
        p0.append(0.9); lo.append(0.05); hi.append(1.0)
    if shape in ("davidson-cole", "HN"):
        p0.append(0.9); lo.append(0.05); hi.append(1.0)
    if not fixed_inf:
        p0.append(float(y.real.min())); lo.append(1.0); hi.append(np.inf)
    sol = least_squares(resid, p0, bounds=(lo, hi))
    de, tau, a, b, einf = unpack(sol.x)
    return {"delta_eps": de, "tau_s": tau, "alpha": a, "beta": b, "eps_inf": einf, "cost": sol.cost}
