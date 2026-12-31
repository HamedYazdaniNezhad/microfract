"""Microwave field, current and heating of conducting fibres in a polymer.

Quasi-static integral-equation model (fibre length << wavelength). Each straight fibre is cut into
segments carrying a uniform line charge; the potential of all charges plus the applied field drives an
ohmic current along each fibre and through fibre-to-fibre contacts. Phasors use exp(+j w t) and peak
amplitudes; eps* = eps' - j eps''.

Heating is exact for an infinite, uniform resin with constant properties: line sources switched on at
t = 0. Axial conduction in the fibre (fin length about 50 um) is neglected.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import erf

EPS0 = 8.8541878128e-12


@dataclass
class Fibre:
    centre: tuple
    direction: tuple
    length: float
    radius: float = 3.5e-6
    sigma: float = 6.3e4        # S/m, T700S


def discretise(f: Fibre, n: int):
    """Segment edges, mildly graded towards the ends.

    Segments shorter than the radius make the thin-wire equations oscillate, so the number of
    segments is capped and the grading is kept only while the end segment stays longer than 1.5 radii.
    """
    n = min(n, max(9, int(f.length / (2.0 * f.radius))))
    u = np.linspace(0.0, 1.0, n + 1)
    for blend in (0.75, 0.5, 0.25, 0.0):
        s = f.length * ((1 - blend) * u + blend * 0.5 * (1 - np.cos(np.pi * u)) - 0.5)
        if np.diff(s).min() >= 1.5 * f.radius:
            break
    d = np.asarray(f.direction, float)
    d = d / np.linalg.norm(d)
    mid = 0.5 * (s[1:] + s[:-1])
    return s, mid, np.asarray(f.centre, float) + mid[:, None] * d, d


class Network:
    def __init__(self, fibres, n=121, contacts=()):
        """contacts: (fibre_a, fibre_b, conductance_S) joined at the closest pair of segments."""
        self.fibres = list(fibres)
        self.parts = [discretise(f, n) for f in self.fibres]
        self.count = [len(p[1]) for p in self.parts]
        self.start = np.concatenate([[0], np.cumsum(self.count)])
        self.x = np.vstack([p[2] for p in self.parts])
        self.ds = np.concatenate([np.diff(p[0]) for p in self.parts])
        self.dirs = np.vstack([np.repeat(p[3][None], len(p[1]), 0) for p in self.parts])
        self.rad = np.concatenate([np.full(m, f.radius) for m, f in zip(self.count, self.fibres)])
        links, cond, kind = [], [], []
        for k, f in enumerate(self.fibres):
            mid = self.parts[k][1]
            for i in range(self.count[k] - 1):
                links.append((self.start[k] + i, self.start[k] + i + 1))
                cond.append(f.sigma * np.pi * f.radius ** 2 / (mid[i + 1] - mid[i]))
                kind.append(0)
        for a, b, g in contacts:
            pa, pb = self.parts[a][2], self.parts[b][2]
            d = np.linalg.norm(pa[:, None] - pb[None], axis=2)
            i, j = np.unravel_index(np.argmin(d), d.shape)
            links.append((self.start[a] + i, self.start[b] + j))
            cond.append(g)
            kind.append(1)
        self.links, self.cond, self.kind = np.array(links), np.array(cond), np.array(kind)

    def _line_integral(self, pts):
        """Integral of ds/sqrt(r^2 + a^2) over every segment, for every point: (P, N)."""
        rel = pts[:, None, :] - self.x[None, :, :]
        par = np.einsum("pnk,nk->pn", rel, self.dirs)
        perp2 = np.maximum(np.einsum("pnk,pnk->pn", rel, rel) - par ** 2, 0.0)
        rho = np.sqrt(perp2 + self.rad[None, :] ** 2)
        h = 0.5 * self.ds[None, :]
        return np.arcsinh((h - par) / rho) - np.arcsinh((-h - par) / rho)

    def solve(self, e_vec, freq, eps_real, eps_loss):
        e_vec = np.asarray(e_vec, float)
        w = 2 * np.pi * freq
        eps = EPS0 * (eps_real - 1j * eps_loss)
        N = len(self.x)
        P = self._line_integral(self.x) / (4 * np.pi * eps * self.ds[None, :])   # potential per unit charge
        G = np.zeros((N, N))
        i, j = self.links[:, 0], self.links[:, 1]
        np.add.at(G, (i, i), self.cond)
        np.add.at(G, (j, j), self.cond)
        np.add.at(G, (i, j), -self.cond)
        np.add.at(G, (j, i), -self.cond)
        phi_a = -self.x @ e_vec
        # phi = phi_a + P q ; j w q + G phi = 0
        A = 1j * w * np.eye(N) + G @ P
        q = np.linalg.solve(A, -(G @ phi_a))
        phi = phi_a + P @ q
        cur = self.cond * (phi[i] - phi[j])
        p_link = 0.5 * np.abs(cur) ** 2 / self.cond
        p_seg = np.zeros(N)
        np.add.at(p_seg, i, 0.5 * p_link)
        np.add.at(p_seg, j, 0.5 * p_link)
        dipole = (q[:, None] * self.x).sum(axis=0)
        return dict(q=q, phi=phi, current=cur, p_link=p_link, p_seg=p_seg, dipole=dipole,
                    p_contact=p_link[self.kind == 1], w=w, eps=eps)

    def temperature(self, pts, p_seg, k_m=0.20, rho_c=1.2e6, t=None):
        """Temperature rise at points after time t of constant power (t=None: steady state)."""
        pts = np.atleast_2d(pts)
        I = self._line_integral(pts)
        if t is not None:
            alpha = k_m / rho_c
            lt = 2 * np.sqrt(alpha * t)
            gx, gw = np.polynomial.legendre.leggauss(8)
            corr = 0.0
            for g, wg in zip(gx, gw):
                xs = self.x + 0.5 * g * self.ds[:, None] * self.dirs
                r = np.sqrt(((pts[:, None] - xs[None]) ** 2).sum(-1) + self.rad[None] ** 2)
                corr = corr + 0.5 * wg * self.ds[None] * erf(r / lt) / r
            I = I - corr
        return (I * (p_seg / self.ds)[None, :]).sum(axis=1) / (4 * np.pi * k_m)


def surface_points(f: Fibre, s):
    """Points on the fibre surface at axial positions s (measured from the fibre centre)."""
    d = np.asarray(f.direction, float)
    d = d / np.linalg.norm(d)
    t = np.cross(d, [0.0, 0.0, 1.0] if abs(d[2]) < 0.9 else [0.0, 1.0, 0.0])
    t /= np.linalg.norm(t)
    return np.asarray(f.centre, float) + np.atleast_1d(s)[:, None] * d + f.radius * t


def effective_loss(length, freq, eps_real, eps_loss, vol_fraction, orientation=1 / 3, radius=3.5e-6, sigma=6.3e4, n=81):
    """Complex permittivity of a dilute suspension of identical fibres (no fibre-fibre interaction)."""
    f = Fibre((0, 0, 0), (1, 0, 0), length, radius, sigma)
    net = Network([f], n=n)
    r = net.solve([1.0, 0, 0], freq, eps_real, eps_loss)
    number = vol_fraction / (np.pi * radius ** 2 * length)
    return (eps_real - 1j * eps_loss) + orientation * number * r["dipole"][0] / EPS0
