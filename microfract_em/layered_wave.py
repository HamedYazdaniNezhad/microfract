"""Normal-incidence plane wave on a layered conductor-dielectric stack (laminate plies).

Exact solution by input-impedance recursion from the back face, then forward
reconstruction of E in thin sublayers (stable for highly conductive plies).
Returns reflectance R, transmittance T, absorbed fraction A (R + T + A = 1) and the
absorbed power per unit volume per unit incident flux q(z) (1/m).
"""
from __future__ import annotations

import numpy as np

EPS0, MU0 = 8.8541878128e-12, 4e-7 * np.pi
ETA0 = np.sqrt(MU0 / EPS0)


def ply_stack(layup, ply_thickness, polarisation, sigma_l, sigma_t):
    """layup: angles 0 or 90 (fibres along x for 0); polarisation 'x' or 'y' (direction of E)."""
    return [(sigma_l if (a == 0) == (polarisation == "x") else sigma_t, ply_thickness) for a in layup]


def solve(layers, f_hz, eps_real=12.0, sub=1e-5):
    w = 2 * np.pi * f_hz
    sl = []
    for sig, d in layers:
        n = max(1, int(np.ceil(d / sub)))
        sl += [(sig, d / n)] * n
    eps = np.array([eps_real - 1j * s / (w * EPS0) for s, _ in sl])
    d = np.array([x for _, x in sl])
    gam = 1j * w * np.sqrt(MU0 * EPS0 * eps)
    gam = np.where(gam.real < 0, -gam, gam)
    eta = np.sqrt(MU0 / (EPS0 * eps))
    zin = np.empty(len(sl), complex)
    zl = ETA0
    for j in range(len(sl) - 1, -1, -1):
        t = np.tanh(gam[j] * d[j])
        zl = eta[j] * (zl + eta[j] * t) / (eta[j] + zl * t)
        zin[j] = zl
    g = (zin[0] - ETA0) / (zin[0] + ETA0)
    e = 1 + g
    q, zc, z = [], [], 0.0
    for j in range(len(sl)):
        h = e / zin[j]
        a = 0.5 * (e + eta[j] * h)
        b = 0.5 * (e - eta[j] * h)
        em = a * np.exp(-gam[j] * d[j] / 2) + b * np.exp(gam[j] * d[j] / 2)
        q.append(0.5 * w * EPS0 * (-eps[j].imag) * abs(em) ** 2)
        zc.append(z + d[j] / 2)
        e = a * np.exp(-gam[j] * d[j]) + b * np.exp(gam[j] * d[j])
        z += d[j]
    q = np.array(q) * 2 * ETA0
    return dict(R=float(abs(g) ** 2), T=float(abs(e) ** 2), A=float(np.sum(q * d)), z=np.array(zc), q=q, dz=d)


def depth_fraction(res, frac=0.9):
    """Depth below the surface that holds `frac` of the absorbed power."""
    cum = np.concatenate([[0], np.cumsum(res["q"] * res["dz"])]) / res["A"]
    zb = np.concatenate([[0], np.cumsum(res["dz"])])
    return float(np.interp(frac, cum, zb))


def skin_depth(sigma, f_hz):
    return 1 / np.sqrt(np.pi * f_hz * MU0 * sigma)
