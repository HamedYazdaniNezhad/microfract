"""Thin-wire line model of a conducting fibre in a lossy dielectric matrix.

Per unit length: series Z = 1/(sigma pi a^2) + j w mu0 Lambda / 2pi, shunt
Y = j w 2 pi eps0 eps* / Lambda, with Lambda(h/a) calibrated on the boundary-element
polarisability so that the electrostatic limit is exact. Axial field E0 (peak):

    I(z) = (E0/Z) (1 - cosh(g z)/cosh(g l)),  g = sqrt(Z Y)
    end-charge factor F = tanh(g l)/(g l)   (F -> 1: fully charged, electrostatic)
    Joule power P = 1/2 Re(Z) int |I|^2 dz;  end field = FEF(h/a) |F| E0

Valid while the skin depth exceeds the fibre radius (true below ~100 GHz for PAN fibres).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .fibre_end_bem import fibre_end_table

EPS0, MU0 = 8.8541878128e-12, 4e-7 * np.pi

# Default BEM table (h/a, FEF, alpha, Lambda), as computed by fibre_end_table(); regenerate with refresh_table().
_TABLE = np.array([
    [3, 5.2886, 154.87, 0.73028], [10, 11.796, 2825.2, 1.48263], [30, 27.657, 46971., 2.40779],
    [100, 76.336, 1.17588e6, 3.56226], [300, 201.62, 2.42451e7, 4.66476], [1000, 602.29, 7.11741e8, 5.88527],
    [3000, 1664.5, 1.61611e10, 6.99813]])


def refresh_table():
    global _TABLE
    _TABLE = fibre_end_table()
    return _TABLE


def _loglin(x, xs, ys, log_y=False):
    lx, lxs = np.log(x), np.log(xs)
    y = np.log(ys) if log_y else ys
    s = np.polyfit(lxs[-3:], y[-3:], 1)          # linear extrapolation in ln(h/a) beyond the table
    out = np.where(x > xs[-1], np.polyval(s, lx), np.interp(lx, lxs, y))
    return np.exp(out) if log_y else out


def fef(h_over_a):
    return _loglin(np.asarray(h_over_a, float), _TABLE[:, 0], _TABLE[:, 1], log_y=True)


def line_lambda(h_over_a):
    return _loglin(np.asarray(h_over_a, float), _TABLE[:, 0], _TABLE[:, 3])


@dataclass
class Fibre:
    sigma: float = 1 / 1.6e-5      # T700S, S/m (Toray data sheet resistivity 1.6e-3 ohm cm)
    radius: float = 3.5e-6         # m


def line_model(half_length, f_hz, eps_real, eps_loss, e0=1.0, fibre: Fibre = Fibre(), n=801):
    w = 2 * np.pi * f_hz
    l, a = half_length, fibre.radius
    lam = float(line_lambda(l / a))
    epsc = EPS0 * (eps_real - 1j * eps_loss)
    y = 1j * w * 2 * np.pi * epsc / lam
    z = 1 / (fibre.sigma * np.pi * a ** 2) + 1j * w * MU0 * lam / (2 * np.pi)
    g = np.sqrt(z * y)
    zz = np.linspace(-l, l, n)
    i = (e0 / z) * (1 - np.cosh(g * zz) / np.cosh(g * l))
    p = 0.5 * np.real(z) * np.trapezoid(np.abs(i) ** 2, zz)
    f = np.tanh(g * l) / (g * l)
    q_fibre = p / (np.pi * a ** 2 * 2 * l)
    q_matrix = 0.5 * w * EPS0 * eps_loss * e0 ** 2
    return dict(Lambda=lam, gamma=g, F=float(abs(f)), P_W=float(p), q_fibre=float(q_fibre), q_matrix=float(q_matrix),
                ratio=float(q_fibre / q_matrix), FEF=float(fef(l / a)), E_end=float(fef(l / a) * abs(f) * e0),
                decay_length=float(1 / g.real))


def breakdown_fields(half_length, f_hz, eps_real, eps_loss, e_bd_matrix, e_bd_air=3e6, v_paschen=327.0, fibre: Fibre = Fibre()):
    """Applied peak field at which the end field reaches air / matrix breakdown, and at which the
    voltage across a break between collinear fibres (~ 2 l F E0) reaches the air Paschen minimum."""
    r = line_model(half_length, f_hz, eps_real, eps_loss, 1.0, fibre)
    return dict(air=e_bd_air / r["E_end"], matrix=e_bd_matrix / r["E_end"], paschen=v_paschen / (2 * half_length * r["F"]))


def steady_rise_isolated(p_w, half_length, k_matrix, radius=3.5e-6):
    """Steady centre temperature rise of an isolated fibre carrying total power p_w (uniform line source)."""
    return p_w * np.arcsinh(half_length / radius) / (4 * np.pi * k_matrix * half_length)


def interface_stress_per_kelvin(e_m, nu_m, alpha_m, e_f=15e9, nu_f=0.25, alpha_f=7e-6):
    """Radial interface tension per kelvin of uniform heating, fibre in an infinite matrix, plane strain (Lame)."""
    return ((1 + nu_m) * alpha_m - (1 + nu_f) * alpha_f) / ((1 + nu_m) / e_m + (1 + nu_f) * (1 - 2 * nu_f) / e_f)
