"""Epoxy dielectric loss versus cure, temperature and frequency, and bounds on field-specific strain.

Davidson-Cole high-frequency form used by Zong et al. (Polymer 2005, doi:10.1016/j.polymer.2005.01.083):
    eps* = eps_inf + d_eps (j w tau)^(-n),  tau = A exp(Ea / RT)
Rows: (cure %, n, eps_inf, d_eps, Ea kJ/mol, A s). The DGEBA/DDS rows are the 2004 data set
whose source must be checked against the 2005 paper before reuse.
"""
from __future__ import annotations

import numpy as np

R = 8.314462618
EPS0, KB, DEBYE = 8.8541878128e-12, 1.380649e-23, 3.33564e-30

ZONG_JEFFAMINE = np.array([  # DGEBA / Jeffamine D-230
    [0, .172, 2.92, 4.68, 69, 8.6e-21], [10, .155, 2.74, 4.81, 80, 2.6e-22], [18, .156, 2.88, 4.42, 99, 8.9e-25],
    [30, .158, 2.96, 4.04, 105, 8.7e-25], [38, .134, 2.83, 4.02, 131, 3.0e-28], [47, .150, 2.74, 3.96, 123, 2.0e-26],
    [63, .114, 2.45, 3.75, 135, 9.8e-27], [82, .112, 2.56, 3.34, 110, 2.2e-21]])
ZONG_DDS = np.array([  # DGEBA / DDS
    [0, .170, 3.29, 5.81, 111, 2.6e-24], [9, .151, 3.33, 5.34, 110, 1.1e-23], [14, .140, 3.30, 5.16, 113, 1.3e-23],
    [22, .133, 3.43, 4.69, 107, 3.3e-22], [37, .112, 3.11, 4.34, 119, 5.4e-23], [42, .099, 2.89, 4.30, 135, 4.4e-24],
    [46, .100, 2.89, 4.12, 135, 7.5e-24], [64, .082, 2.93, 3.31, 133, 3.4e-22], [79, .066, 2.73, 2.83, 121, 4.5e-19]])


def davidson_cole(row, f_hz, t_k):
    """Return (eps', eps'') for one table row."""
    _, n, e_inf, d_eps, ea, a = row
    tau = a * np.exp(ea * 1e3 / (R * np.asarray(t_k, float)))
    e = e_inf + d_eps * (1j * 2 * np.pi * np.asarray(f_hz, float) * tau) ** (-n)
    return e.real, -e.imag


def davidson_cole_loss(table, cure_pct, f_hz, t_k):
    """eps'' at a cure state, interpolating the table row by row in cure (nearest rows)."""
    i = int(np.argmin(np.abs(table[:, 0] - cure_pct)))
    return davidson_cole(table[i], f_hz, t_k)[1]


def field_strain_bounds(e_peak, eps_real, modulus, t_k=300.0, dipole_debye=2.0, bond_dipole_debye=1.0):
    """Upper bounds on non-thermal effects of a field of amplitude e_peak (V/m):
    Maxwell/electrostrictive strain scale, orientational order of a dipole, and field work on a bond in kT."""
    return dict(maxwell_strain=EPS0 * eps_real * e_peak ** 2 / modulus,
                orientational_order=(dipole_debye * DEBYE * e_peak / (KB * t_k)) ** 2 / 15,
                bond_work_kT=bond_dipole_debye * DEBYE * e_peak / (KB * t_k))


def maxwell_garnett(eps_m, eps_p, phi):
    """Effective permittivity of spheres (eps_p) at volume fraction phi in eps_m, and the internal-field factor."""
    beta = (eps_p - eps_m) / (eps_p + 2 * eps_m)
    return eps_m * (1 + 2 * phi * beta) / (1 - phi * beta), 3 * eps_m / (eps_p + 2 * eps_m)


def cte_bounds(alpha_m, alpha_p, k_m, k_p, g_m, phi):
    """Turner and Kerner estimates of a particulate composite's CTE."""
    turner = (alpha_m * k_m * (1 - phi) + alpha_p * k_p * phi) / (k_m * (1 - phi) + k_p * phi)
    kerner = (alpha_m * (1 - phi) + alpha_p * phi
              + (alpha_p - alpha_m) * phi * (1 - phi) * (k_p - k_m) / ((1 - phi) * k_m + phi * k_p + 3 * k_p * k_m / (4 * g_m)))
    return turner, kerner
