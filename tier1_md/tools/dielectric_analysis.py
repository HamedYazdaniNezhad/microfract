"""MICRO-FRACT Tier 1: dielectric response from MD time series.

Two linear-response routes (valid at real, weak microwave fields) and one
non-equilibrium check:

1. Current route (always valid, also for networks that span the periodic box)
       Re sigma(w) = 1/(3 V kB T) * Int_0^inf <J(0).J(t)> cos(w t) dt
       eps''(w)    = Re sigma(w) / (w eps0)
   with J = sum_i q_i v_i the polarisation current.

2. Dipole route (molecular systems where every molecule is whole)
       eps''(w)        = w/(3 V eps0 kB T) * Int_0^inf <dM(0).dM(t)> cos(w t) dt
       eps'(w) - eps_inf = 1/(3 V eps0 kB T) * [<dM^2> - w Int_0^inf <dM(0).dM(t)> sin(w t) dt]
   with dM = M - <M>. Convention: eps = eps' - i eps''.

3. NEMD lock-in: fit J_z(t) = a sin(w t) + b cos(w t) under E_z = E0 sin(w t).
       eps''_NEMD = a / (V eps0 w E0)        (dissipative, in phase with E)
       eps'_NEMD - eps_inf = b / (V eps0 w E0)  (reactive, in phase with dE/dt)
   Repeat at several E0 inside the linear regime; the absorbed power must scale
   as E0^2 (see `linearity`).

Absorbed power density (time average, amplitude E0):  p = 0.5 w eps0 eps'' E0^2.

Input units are LAMMPS "real": J in e*Angstrom/fs, M in e*Angstrom, volume in
Angstrom^3, time in fs, field in V/Angstrom. Everything returned is SI.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass

import numpy as np

# ---- constants and unit conversions (SI) -----------------------------------
E_CHARGE = 1.602176634e-19          # C
KB = 1.380649e-23                   # J/K
EPS0 = 8.8541878128e-12             # F/m
ANG = 1.0e-10                       # m
FS = 1.0e-15                        # s
J_REAL_TO_SI = E_CHARGE * ANG / FS  # e*A/fs -> C*m/s
M_REAL_TO_SI = E_CHARGE * ANG       # e*A    -> C*m
V_REAL_TO_SI = ANG ** 3             # A^3    -> m^3
EFIELD_REAL_TO_SI = 1.0 / ANG       # V/A    -> V/m
EV_PER_FS_TO_W = E_CHARGE / FS      # eV/fs  -> W


def autocorrelation(x: np.ndarray) -> np.ndarray:
    """Unbiased time-origin-averaged autocorrelation, summed over vector components.

    x : array (n,) or (n, d). Returns C(k) = <x(0).x(k)> for k = 0..n-1.
    Uses zero-padded FFTs (O(n log n)).
    """
    x = np.asarray(x, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    n = x.shape[0]
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(x, n=nfft, axis=0)
    acf = np.fft.irfft(f * np.conj(f), n=nfft, axis=0)[:n].sum(axis=1)
    return acf / (n - np.arange(n))


def _window(n: int, kind: str) -> np.ndarray:
    if kind == "none":
        return np.ones(n)
    if kind == "hann":  # half-Hann: 1 at t=0, 0 at t_max
        return 0.5 * (1.0 + np.cos(np.pi * np.arange(n) / (n - 1)))
    raise ValueError(f"unknown window {kind!r}")


def _cos_sin_transform(c: np.ndarray, dt: float, omegas: np.ndarray):
    """Trapezoid-rule Int_0^tmax c(t) cos(wt) dt and sin transform."""
    t = np.arange(c.size) * dt
    wts = np.full(c.size, dt)
    wts[0] = wts[-1] = 0.5 * dt
    phase = np.outer(omegas, t)
    return (np.cos(phase) * (c * wts)).sum(axis=1), (np.sin(phase) * (c * wts)).sum(axis=1)


@dataclass
class DielectricSpectrum:
    freq_hz: np.ndarray
    eps_loss: np.ndarray                  # eps''
    eps_real_minus_inf: np.ndarray | None  # eps' - eps_inf (dipole route only)
    sigma_real: np.ndarray | None         # S/m (current route only)

    def power_density(self, e0_v_per_m: float) -> np.ndarray:
        """Time-averaged absorbed power density (W/m^3) for field amplitude E0."""
        w = 2 * np.pi * self.freq_hz
        return 0.5 * w * EPS0 * self.eps_loss * e0_v_per_m ** 2


def loss_from_current_acf(c_si, dt_s, volume_m3, temperature_k, freq_hz, window="hann"):
    """eps''(f) from the polarisation-current ACF <J(0).J(t)> given in SI (C^2 m^2 / s^2)."""
    freq_hz = np.atleast_1d(np.asarray(freq_hz, float))
    w = 2 * np.pi * freq_hz
    c = np.asarray(c_si, float) * _window(len(c_si), window)
    cos_t, _ = _cos_sin_transform(c, dt_s, w)
    sigma = cos_t / (3.0 * volume_m3 * KB * temperature_k)
    return DielectricSpectrum(freq_hz, sigma / (w * EPS0), None, sigma)


def loss_from_dipole_acf(c_si, dt_s, volume_m3, temperature_k, freq_hz, window="hann"):
    """eps''(f) and eps'(f)-eps_inf from the dipole fluctuation ACF <dM(0).dM(t)> in SI (C^2 m^2)."""
    freq_hz = np.atleast_1d(np.asarray(freq_hz, float))
    w = 2 * np.pi * freq_hz
    c = np.asarray(c_si, float) * _window(len(c_si), window)
    cos_t, sin_t = _cos_sin_transform(c, dt_s, w)
    pref = 1.0 / (3.0 * volume_m3 * EPS0 * KB * temperature_k)
    return DielectricSpectrum(freq_hz, pref * w * cos_t, pref * (c_si[0] - w * sin_t), None)


def loss_from_current(j_real, dt_fs, volume_a3, temperature_k, freq_hz, tmax_fs=None, window="hann"):
    """Convenience wrapper: J time series in e*A/fs -> spectrum."""
    j = np.asarray(j_real, float) * J_REAL_TO_SI
    c = autocorrelation(j - j.mean(axis=0))
    nmax = c.size if tmax_fs is None else min(c.size, int(round(tmax_fs / dt_fs)) + 1)
    return loss_from_current_acf(c[:nmax], dt_fs * FS, volume_a3 * V_REAL_TO_SI,
                                 temperature_k, freq_hz, window)


def loss_from_dipole(m_real, dt_fs, volume_a3, temperature_k, freq_hz, tmax_fs=None, window="hann"):
    """Convenience wrapper: M time series in e*A -> spectrum."""
    m = np.asarray(m_real, float) * M_REAL_TO_SI
    c = autocorrelation(m - m.mean(axis=0))
    nmax = c.size if tmax_fs is None else min(c.size, int(round(tmax_fs / dt_fs)) + 1)
    return loss_from_dipole_acf(c[:nmax], dt_fs * FS, volume_a3 * V_REAL_TO_SI,
                                temperature_k, freq_hz, window)


@dataclass
class LockIn:
    eps_loss: float
    eps_real_minus_inf: float
    power_density_w_m3: float


def nemd_lockin(t_fs, ez_real, jz_real, volume_a3, e0_real, freq_ghz) -> LockIn:
    """Demodulate the NEMD current against E_z = E0 sin(w t).

    Use an integer number of field periods. Returns eps'' and eps'-eps_inf at
    the drive frequency and the time-averaged absorbed power density.
    """
    t = np.asarray(t_fs, float) * FS
    w = 2 * np.pi * freq_ghz * 1e9
    jz = np.asarray(jz_real, float) * J_REAL_TO_SI
    basis = np.column_stack([np.sin(w * t), np.cos(w * t), np.ones_like(t)])
    (a, b, _), *_ = np.linalg.lstsq(basis, jz, rcond=None)
    v = volume_a3 * V_REAL_TO_SI
    e0 = e0_real * EFIELD_REAL_TO_SI
    p = np.mean(np.asarray(ez_real) * EFIELD_REAL_TO_SI * jz) / v
    return LockIn(a / (v * EPS0 * w * e0), b / (v * EPS0 * w * e0), p)


def linearity(e0_values, powers):
    """Fit p = c * E0^n in log-log space. Linear response requires n close to 2."""
    x, y = np.log(np.asarray(e0_values, float)), np.log(np.asarray(powers, float))
    n, logc = np.polyfit(x, y, 1)
    return n, np.exp(logc)


def _main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--current", help="LAMMPS ave/time file: step Jx Jy Jz [Vol]")
    src.add_argument("--dipole", help="LAMMPS ave/time file: step Mx My Mz")
    ap.add_argument("--dt-out", type=float, required=True, help="time between samples, fs")
    ap.add_argument("--volume", type=float, help="box volume, A^3 (default: last column of --current file)")
    ap.add_argument("--temperature", type=float, required=True)
    ap.add_argument("--tmax", type=float, default=None, help="ACF integration limit, fs")
    ap.add_argument("--freqs-ghz", default="0.915,2.45,5.8")
    args = ap.parse_args()
    freqs = np.array([float(s) for s in args.freqs_ghz.split(",")]) * 1e9
    path = args.current or args.dipole
    data = np.loadtxt(path, comments="#")
    vol = args.volume if args.volume else float(np.mean(data[:, 4]))
    fn = loss_from_current if args.current else loss_from_dipole
    spec = fn(data[:, 1:4], args.dt_out, vol, args.temperature, freqs, args.tmax)
    print("f_GHz      eps''")
    for f, e in zip(freqs / 1e9, spec.eps_loss):
        print(f"{f:8.3f}  {e: .4e}")


if __name__ == "__main__":
    _main()
