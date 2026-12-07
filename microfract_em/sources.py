"""Microwave source envelope (frequencies, powers, fields) with the sources cited in the paper."""
from __future__ import annotations

import numpy as np

Z0 = 376.73
C0 = 2.99792458e8

# ITU Radio Regulations No. 5.150 ISM bands (centre, Hz); 2-18 GHz variable-frequency systems (Ku et al. 2001).
ISM_BANDS = {"915 MHz (Region 2, 902-928 MHz)": 0.915e9, "2.45 GHz (2400-2500 MHz)": 2.45e9, "5.8 GHz (5725-5875 MHz)": 5.8e9}
VFM_RANGE = (2e9, 18e9)

SOURCES = [  # (description, frequency Hz, maximum power W, citation)
    ("domestic inverter oven (Li et al. 2022)", 2.45e9, 440, "Li et al., Sci Rep 12, 7504 (2022)"),
    ("laboratory magnetron generator", 2.455e9, 3000, "MKS AX2530 data"),
    ("solid-state module", 2.45e9, 1000, "RFMW solid-state data"),
    ("combined solid-state system", 2.45e9, 60000, "RFMW solid-state data"),
    ("solid-state system, Region 2 ISM", 0.915e9, 30000, "RFHIC data"),
]

WAVEGUIDES = {0.915e9: ("WR-975", 0.24765, 0.123825), 2.45e9: ("WR-340", 0.08636, 0.04318), 5.8e9: ("WR-159", 0.040386, 0.020193)}


def multimode_cavity_field(power_w, face_area_m2=0.354 * 0.338):
    """Peak field estimate used by Li et al. (2022): S = P / A, E = sqrt(2 S Z0)."""
    return np.sqrt(2 * power_w / face_area_m2 * Z0)


def te10_field(power_w, f_hz, a_m, b_m):
    """Peak transverse field of a TE10 travelling wave carrying power_w."""
    fc = C0 / (2 * a_m)
    zte = Z0 / np.sqrt(1 - (fc / f_hz) ** 2)
    return np.sqrt(4 * power_w * zte / (a_m * b_m))


def absorbed_limit_field(power_w, f_hz, eps_loss, volume_m3=1e-5, cap=3e6):
    """Field if all power is absorbed in volume_m3 by dielectric loss, capped at air breakdown."""
    eps0 = 8.8541878128e-12
    return min(np.sqrt(2 * power_w / volume_m3 / (2 * np.pi * f_hz * eps0 * eps_loss)), cap)
