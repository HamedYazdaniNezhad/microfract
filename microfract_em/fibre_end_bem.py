"""Axisymmetric boundary-element solution for the field at the end of a conducting fibre.

A floating conducting fibre of half-length h in a uniform axial field E0 is, by
antisymmetry, the same problem as a conducting post of height h on a grounded plane.
Unknown: piecewise-constant surface charge on the generatrix. Kernel: potential of a
charged ring (complete elliptic integral K) minus its image in the plane.

Units: eps = 1 and E0 = 1, so the apex surface charge equals the apex field
enhancement factor (FEF) and the dipole is returned in units of eps*a^3*E0.

Verification (tests/test_em.py): hemisphere on plane, FEF = 3 exactly; conducting
hemi-ellipsoid, FEF = e^3 / ((1 - e^2)(artanh e - e)).
"""
from __future__ import annotations

import numpy as np
from scipy.special import ellipkm1, roots_legendre

_GL8, _GL24 = roots_legendre(8), roots_legendre(24)


def ring_kernel(r, z, rp, zp):
    """Potential per unit charge (eps = 1) of a ring at (rp, zp) seen at (r, z), with its image ring."""
    out = 0.0
    for s in (1.0, -1.0):
        dz = z - s * zp
        dp2 = (r + rp) ** 2 + dz ** 2
        p = ((r - rp) ** 2 + dz ** 2) / dp2          # 1 - m
        out = out + s * (2 / np.pi) * ellipkm1(np.maximum(p, 1e-300)) / np.sqrt(dp2) / (4 * np.pi)
    return out


def bem_solve(curve, tnodes):
    """curve(t) -> (r, z, |dx/dt|). Returns panel midpoints (t, r, z) and surface charge sigma."""
    n = len(tnodes) - 1
    tm = 0.5 * (tnodes[:-1] + tnodes[1:])
    rc, zc, _ = curve(tm)
    a = np.zeros((n, n))
    x8, w8 = _GL8
    x24, w24 = _GL24
    for j in range(n):
        t0, t1 = tnodes[j], tnodes[j + 1]
        tt = 0.5 * (t1 - t0) * x8 + 0.5 * (t1 + t0)
        ww = 0.5 * (t1 - t0) * w8
        r_, z_, j_ = curve(tt)
        a[:, j] = (ring_kernel(rc[:, None], zc[:, None], r_[None, :], z_[None, :]) * (2 * np.pi * r_ * j_ * ww)[None, :]).sum(1)
        for i in range(max(0, j - 2), min(n, j + 3)):         # near and self panels
            if i == j:
                val = 0.0
                for a0, b0 in ((tm[i], t0), (tm[i], t1)):        # split at the collocation point, t = a0 + (b0-a0) u^2
                    u = 0.5 * (x24 + 1)
                    tq = a0 + (b0 - a0) * u ** 2
                    wq = abs(b0 - a0) * 2 * u * 0.5 * w24
                    r_, z_, j_ = curve(tq)
                    val += (ring_kernel(rc[i], zc[i], r_, z_) * 2 * np.pi * r_ * j_ * wq).sum()
                a[i, j] = val
            else:
                tt = 0.5 * (t1 - t0) * x24 + 0.5 * (t1 + t0)
                ww = 0.5 * (t1 - t0) * w24
                r_, z_, j_ = curve(tt)
                a[i, j] = (ring_kernel(rc[i], zc[i], r_, z_) * 2 * np.pi * r_ * j_ * ww).sum()
    sigma = np.linalg.solve(a, -zc)                       # conductor at 0, background potential E0 z
    return tm, rc, zc, sigma


def apex_fef(rc, zc, sigma, h):
    """Field enhancement at the apex (0, h): quadratic extrapolation of the 5 panels nearest the apex."""
    d = np.hypot(rc, zc - h)
    k = np.argsort(d)[:5]
    return float(-np.polyval(np.polyfit(d[k], sigma[k], 2), 0.0))


def dipole(curve, tnodes, rc, zc, sigma):
    """Dipole of the whole floating fibre (both halves), units eps*a^3*E0."""
    tm = 0.5 * (tnodes[:-1] + tnodes[1:])
    ds = np.diff(tnodes) * curve(tm)[2]
    return float(-2 * np.sum(zc * sigma * 2 * np.pi * rc * ds))


def hemi_ellipsoid(h, b, n=500):
    """Generatrix of a conducting hemi-ellipsoid (height h, base radius b), panels refined to the apex."""
    def curve(t):
        t = np.asarray(t, float)
        return b * np.cos(t), h * np.sin(t), np.sqrt((b * np.sin(t)) ** 2 + (h * np.cos(t)) ** 2)
    u = np.linspace(0, 1, n + 1)
    return curve, 0.5 * np.pi * np.sin(0.5 * np.pi * u)


def hemi_ellipsoid_exact(h, b):
    """Exact apex FEF of a conducting hemi-ellipsoid on a plane (prolate, h > b)."""
    e = np.sqrt(1 - (b / h) ** 2)
    return e ** 3 / ((1 - e ** 2) * (np.arctanh(e) - e))


def fibre_end(h, a=1.0, ds0=0.02, growth=1.06, dsmax=3.0, ncap=60):
    """Generatrix of a fibre of radius a with a hemispherical end, half-length h (arc-length parameter)."""
    zc0 = h - a

    def curve(s):
        s = np.asarray(s, float)
        th = np.clip((s - zc0) / a, 0, np.pi / 2)
        r = np.where(s <= zc0, a, a * np.cos(th))
        z = np.where(s <= zc0, s, zc0 + a * np.sin(th))
        return r, z, np.ones_like(s)
    side, ds = [zc0], ds0
    while side[-1] > 1e-12:
        side.append(max(side[-1] - ds, 0.0))
        ds = min(ds * growth, dsmax)
    cap = zc0 + a * np.linspace(0, np.pi / 2, ncap + 1)[1:]
    return curve, np.concatenate([np.array(side[::-1]), cap])


def fibre_end_table(aspects=(3, 10, 30, 100, 300, 1000, 3000)):
    """FEF and effective line parameter Lambda(h/a) = 4 pi (h/a)^3 / (3 alpha) for each aspect ratio."""
    rows = []
    for ha in aspects:
        curve, t = fibre_end(float(ha))
        tm, rc, zc, sig = bem_solve(curve, t)
        alpha = dipole(curve, t, rc, zc, sig)
        rows.append((ha, apex_fef(rc, zc, sig, float(ha)), alpha, 4 * np.pi * ha ** 3 / (3 * alpha)))
    return np.array(rows)          # columns: h/a, FEF, alpha, Lambda
