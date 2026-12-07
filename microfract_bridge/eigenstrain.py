"""Field-specific eigenstrain: field-on minus thermal-twin strain.

Linear-response symmetry makes the leading field-specific strain quadratic in
the local field (electrostriction-like):

    eps_E,zz = a_par  * E_loc^2      (along the field)
    eps_E,xx = eps_E,yy = a_perp * E_loc^2

a_par and a_perp (m^2/V^2) are fitted to replica-paired differences at
several field amplitudes inside the linear regime. A non-zero intercept is a
warning sign (thermal mismatch between field-on and twin runs).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

from .stats import paired_difference


@dataclass
class FieldEigenstrain:
    a_par: float                 # m^2/V^2
    a_perp: float                # m^2/V^2
    a_par_ci: float = 0.0
    a_perp_ci: float = 0.0

    def tensor(self, e_loc_v_m, direction=(0.0, 0.0, 1.0)):
        """3x3 eigenstrain for a field of magnitude e_loc along `direction`."""
        n = np.asarray(direction, float)
        n = n / np.linalg.norm(n)
        e2 = float(e_loc_v_m) ** 2
        return e2 * (self.a_perp * np.eye(3) + (self.a_par - self.a_perp) * np.outer(n, n))

    def volumetric(self, e_loc_v_m):
        return (self.a_par + 2 * self.a_perp) * np.asarray(e_loc_v_m) ** 2

    def to_dict(self):
        return asdict(self)


def _fit_quadratic(e_amp, diffs, half_widths):
    """Weighted least squares of d = a E^2 + c; returns a, CI(a), c."""
    e2 = np.asarray(e_amp, float) ** 2
    w = 1.0 / np.maximum(np.asarray(half_widths, float), 1e-30) ** 2
    A = np.column_stack([e2, np.ones_like(e2)])
    W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A)
    a, c = cov @ A.T @ W @ np.asarray(diffs, float)
    return float(a), float(np.sqrt(cov[0, 0])), float(c)


def fit_field_eigenstrain(e_amp_v_m, strain_on, strain_twin):
    """Fit a_par, a_perp from replica sets.

    e_amp_v_m   : (k,) field amplitudes used in Tier 1 (V/m, local field)
    strain_on   : (k, n_rep, 3) box strains (xx, yy, zz) for the field-on runs
    strain_twin : (k, n_rep, 3) matching thermal-twin strains
    Field along z. Returns (FieldEigenstrain, intercepts dict).
    """
    on, tw = np.asarray(strain_on, float), np.asarray(strain_twin, float)
    par = [paired_difference(on[i, :, 2], tw[i, :, 2]) for i in range(on.shape[0])]
    perp = [paired_difference(0.5 * (on[i, :, 0] + on[i, :, 1]), 0.5 * (tw[i, :, 0] + tw[i, :, 1]))
            for i in range(on.shape[0])]
    a_par, ci_par, c_par = _fit_quadratic(e_amp_v_m, [p.mean for p in par], [p.half_width for p in par])
    a_perp, ci_perp, c_perp = _fit_quadratic(e_amp_v_m, [p.mean for p in perp], [p.half_width for p in perp])
    return FieldEigenstrain(a_par, a_perp, 1.96 * ci_par, 1.96 * ci_perp), {"par": c_par, "perp": c_perp}
