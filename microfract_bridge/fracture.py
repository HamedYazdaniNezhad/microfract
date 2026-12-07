"""Fracture laws carried from molecules to the microscale."""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

from .constants import KB, NA


def lake_thomas_gamma0(strand_density_m3, bonds_per_strand, bond_length_m, u_eff_j):
    """Lake-Thomas intrinsic fracture energy (J/m^2).

    Gamma0 = nu * (b N^1/2) * N * U: strands crossing a plane per area times the
    energy stored in every bond of a strand at scission. Wang, Panyukov,
    Rubinstein & Craig estimate U_eff ~ 60 kJ/mol for hydrocarbon backbones,
    well below the C-C dissociation energy; prefer U_eff from Tier 1.
    """
    n = np.asarray(bonds_per_strand, float)
    return strand_density_m3 * bond_length_m * np.sqrt(n) * n * u_eff_j


def kj_mol_to_j(u_kj_mol):
    return u_kj_mol * 1e3 / NA


def field_scaled_gamma0(gamma0, u_eff_j, delta_mu_cm=0.0, delta_alpha=0.0, e_loc_v_m=0.0):
    """Lower Gamma0 by the field work done on the scission coordinate:
       dU_E = delta_mu * E + 0.5 * delta_alpha * E^2  (dipole and polarisability
       change between intact and stretched-to-break bond, from DFT/ML in Tier 1).
       Returns Gamma0 * (U_eff - dU_E) / U_eff (clipped at zero)."""
    e = np.asarray(e_loc_v_m, float)
    du = delta_mu_cm * e + 0.5 * delta_alpha * e ** 2
    return gamma0 * np.clip((u_eff_j - du) / u_eff_j, 0.0, None)


def bell_rate(force_n, t_k, k0_s, ea_j, dx_m, delta_mu_cm=0.0, delta_alpha=0.0, e_loc_v_m=0.0):
    """Bond-scission rate with force and local-field terms (electro-mechanochemistry):
       k = k0 exp(-(Ea - F dx - delta_mu E - 0.5 delta_alpha E^2) / kT)."""
    e = np.asarray(e_loc_v_m, float)
    barrier = ea_j - np.asarray(force_n, float) * dx_m - delta_mu_cm * e - 0.5 * delta_alpha * e ** 2
    return k0_s * np.exp(-barrier / (KB * np.asarray(t_k, float)))


def at2_strength(e_pa, gc_j_m2, ell_m):
    """Uniaxial strength of the AT2 phase-field model: sqrt(27 E Gc / (256 l))."""
    return np.sqrt(27.0 * e_pa * gc_j_m2 / (256.0 * ell_m))


def at2_length_for_strength(e_pa, gc_j_m2, sigma_c_pa):
    """Regularisation length that makes the AT2 model reproduce a strength."""
    return 27.0 * e_pa * gc_j_m2 / (256.0 * sigma_c_pa ** 2)


def k_ic(e_pa, gc_j_m2, nu=0.35, plane_strain=True):
    """K_IC = sqrt(E' Gc), E' = E/(1-nu^2) in plane strain."""
    ep = e_pa / (1 - nu ** 2) if plane_strain else e_pa
    return np.sqrt(ep * gc_j_m2)


@dataclass
class BilinearCohesive:
    """Interface traction-separation law (mode I or II), with BK mixed-mode toughness."""
    sigma_max_pa: float
    delta0_m: float
    deltaf_m: float
    g_iic_j_m2: float | None = None
    bk_eta: float = 2.0

    @property
    def g_ic(self):
        return 0.5 * self.sigma_max_pa * self.deltaf_m

    def traction(self, delta_m):
        d = np.asarray(delta_m, float)
        rising = self.sigma_max_pa * d / self.delta0_m
        falling = self.sigma_max_pa * (self.deltaf_m - d) / (self.deltaf_m - self.delta0_m)
        return np.where(d <= self.delta0_m, rising, np.clip(falling, 0.0, None))

    def g_c_mixed(self, mode_mixity):
        """Benzeggagh-Kenane: Gc = GIc + (GIIc - GIc) * B^eta, B = GII/(GI+GII)."""
        g2 = self.g_iic_j_m2 if self.g_iic_j_m2 is not None else self.g_ic
        return self.g_ic + (g2 - self.g_ic) * np.asarray(mode_mixity, float) ** self.bk_eta

    def to_dict(self):
        return asdict(self)
