"""1D through-thickness conduction with cure exotherm, oven or microwave heating.

rho c dT/dt = k d2T/dz2 + rho w_r H_r dalpha/dt + q_mw(z)
dalpha/dt = (k1 + A2R k1 alpha^m) (1 - alpha)^n,  k1 = A1 exp(-Ea/RT)   (Kamal-Sourour form)
Faces: convection to air. Oven: air follows the cycle. Microwave: cold air; absorbed profile q(z) per unit
incident flux from layered_wave, switched on while the face is below the cycle temperature.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

R = 8.314462618


def ramp_hold(t, rate_k_per_min=2.0, t0_c=25.0, hold_c=80.0):
    return min(t0_c + rate_k_per_min * t / 60.0, hold_c) + 273.15


@dataclass
class CureLaminate:
    thickness: float
    rho: float = 1550.0
    cp: float = 1100.0
    kz: float = 0.6
    resin_wt: float = 0.31
    h_r: float = 450e3
    ea: float = 60e3
    m: float = 0.5
    n: float = 1.5
    a2r: float = 5.0
    h_conv: float = 25.0
    dz: float = 0.25e-3
    q_profile: np.ndarray | None = field(default=None, repr=False)   # absorbed power per unit flux, both faces, on the grid

    def grid(self):
        n = int(round(self.thickness / self.dz)) + 1
        return np.linspace(0, self.thickness, n)

    def run(self, a1, mode="oven", s_max=3e4, t_end=4 * 3600, dt=1.0, cycle=ramp_hold):
        z = self.grid()
        n, dz = len(z), z[1] - z[0]
        temp, al = np.full(n, 298.15), np.zeros(n)
        r = self.kz / (self.rho * self.cp) * dt / dz ** 2
        bi = self.h_conv * dz / self.kz
        ab = np.zeros((3, n))
        ab[1, :] = 1 + 2 * r
        ab[0, 1:] = -r
        ab[2, :-1] = -r
        ab[1, 0] = ab[1, -1] = 1 + 2 * r * (1 + bi)
        ab[0, 1] = ab[2, -2] = -2 * r
        out = dict(centre_peak_c=-1e9, face_peak_c=-1e9, max_gradient_k=0.0)
        for k in range(int(t_end / dt)):
            t = k * dt
            k1 = a1 * np.exp(-self.ea / (R * temp))
            rate = (k1 + self.a2r * k1 * al ** self.m) * (1 - al) ** self.n
            q = self.rho * self.resin_wt * self.h_r * rate
            if mode == "oven":
                t_air, qs = cycle(t), 0.0
            else:
                t_air = 298.15
                qs = (s_max if temp[0] < cycle(t) else 0.0) * self.q_profile
            rhs = temp + dt * (q + qs) / (self.rho * self.cp)
            rhs[0] += 2 * r * bi * t_air
            rhs[-1] += 2 * r * bi * t_air
            temp = solve_banded((1, 1), ab, rhs)
            al = np.minimum(al + dt * rate, 1.0)
            out["centre_peak_c"] = max(out["centre_peak_c"], temp[n // 2] - 273.15)
            out["face_peak_c"] = max(out["face_peak_c"], temp[0] - 273.15)
            out["max_gradient_k"] = max(out["max_gradient_k"], temp.max() - temp.min())
        out.update(min_cure=float(al.min()), centre_cure=float(al[n // 2]))
        return out


def calibrate_rate(lam: CureLaminate, centre_peak_c, lo=3.0, hi=9.0, dt=2.0):
    """A1 such that the oven-cured laminate's centre peaks at centre_peak_c (one parameter)."""
    lg = brentq(lambda x: lam.run(10 ** x, "oven", dt=dt)["centre_peak_c"] - centre_peak_c, lo, hi, xtol=1e-3)
    return 10 ** lg


def mixture_properties(vf, rho_f=1790.0, rho_r=1300.0, cp_f=752.0, cp_r=1200.0, k_ft=1.5, k_r=0.2):
    """Resin mass fraction, density, room-temperature heat capacity and transverse conductivity at fibre fraction vf."""
    wr = (1 - vf) * rho_r / ((1 - vf) * rho_r + vf * rho_f)
    rho = vf * rho_f + (1 - vf) * rho_r
    cp = wr * cp_r + (1 - wr) * cp_f
    kz = k_r * ((k_ft + k_r) + vf * (k_ft - k_r)) / ((k_ft + k_r) - vf * (k_ft - k_r))
    return wr, rho, cp, kz
