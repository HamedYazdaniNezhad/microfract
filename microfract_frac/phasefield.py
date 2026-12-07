"""Tier 3: AT2 phase-field fracture with thermal and field-specific eigenstrains.

Free energy (plane strain, per unit thickness):

    psi = g(d) psi_el(eps - eps_T - eps_E) + Gc/(2 l) (d^2 + l^2 |grad d|^2)

* hybrid formulation (Ambati et al. 2015): the displacement problem uses the
  isotropically degraded energy (linear in u); the crack driving force uses
  the tensile part psi+ of an Amor volumetric/deviatoric split, so material
  under compression does not crack;
* irreversibility through the history field H = max_t psi+;
* eigenstrains are full 3D tensors per element (xx, yy, zz, xy); the
  out-of-plane part enters the plane-strain problem as an in-plane
  eigenstrain nu * eps_zz (exact for plane strain);
* staggered solution: u -> H -> d, iterated to convergence at every load step.

Deterministic: identical inputs give identical crack paths.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .fem import assemble, assemble_vector, scalar_laplacian, scalar_mass, solve_dirichlet
from .mesh import Mesh


@dataclass
class Material:
    e_pa: np.ndarray            # (M,) Young's modulus per element
    nu: float
    gc: np.ndarray              # (M,) fracture energy per element, J/m^2
    ell: float                  # regularisation length, m
    eig: np.ndarray = None      # (M, 4) eigenstrain [xx, yy, zz, xy] (tensor shear)
    k_res: float = 1e-6


@dataclass
class StepRecord:
    u_top: float
    force: float                # N per m thickness
    crack_tip_x: float
    iterations: int


@dataclass
class Result:
    steps: list = field(default_factory=list)
    d: np.ndarray | None = None
    u: np.ndarray | None = None

    @property
    def peak_force(self):
        """Peak force, refined by a parabola through the three highest-adjacent samples."""
        f = np.array([s.force for s in self.steps])
        u = np.array([s.u_top for s in self.steps])
        i = int(np.argmax(f))
        if 0 < i < len(f) - 1:
            a, b, c = np.polyfit(u[i - 1:i + 2], f[i - 1:i + 2], 2)
            if a < 0:
                return float(c - b * b / (4 * a))
        return float(f[i])

    def curve(self):
        return np.array([[s.u_top, s.force] for s in self.steps])


class PhaseFieldSolver:
    def __init__(self, mesh: Mesh, mat: Material, precrack_nodes=()):
        self.mesh, self.mat = mesh, mat
        self.n = len(mesh.nodes)
        area, dnx, dny = mesh.gradients()
        self.area = area
        M = len(mesh.tris)
        B = np.zeros((M, 3, 6))
        B[:, 0, 0::2] = dnx
        B[:, 1, 1::2] = dny
        B[:, 2, 0::2] = dny
        B[:, 2, 1::2] = dnx
        self.B = B
        nu = mat.nu
        lam, mu = nu / ((1 + nu) * (1 - 2 * nu)), 1.0 / (2 * (1 + nu))
        self.D1 = np.array([[lam + 2 * mu, lam, 0], [lam, lam + 2 * mu, 0], [0, 0, mu]])  # E = 1
        self.Ke1 = area[:, None, None] * np.einsum("mji,jk,mkl->mil", B, self.D1, B)
        eig = np.zeros((M, 4)) if mat.eig is None else np.asarray(mat.eig, float)
        self.eig = eig
        eff = np.column_stack([eig[:, 0] + nu * eig[:, 2], eig[:, 1] + nu * eig[:, 2], 2 * eig[:, 3]])
        self.fe1 = area[:, None] * np.einsum("mji,jk,mk->mi", B, self.D1, eff)
        self.conn6 = np.empty((M, 6), int)
        self.conn6[:, 0::2] = 2 * mesh.tris
        self.conn6[:, 1::2] = 2 * mesh.tris + 1
        self.Lap = scalar_laplacian(area, dnx, dny, mat.gc * mat.ell)
        self.Mass1 = scalar_mass(area, np.ones(M))
        self.precrack = np.asarray(precrack_nodes, int)
        x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
        self.bottom = np.where(np.isclose(y, 0.0))[0]
        self.top = np.where(np.isclose(y, mesh.ly))[0]
        self.corner = np.where(np.isclose(y, 0.0) & np.isclose(x, 0.0))[0]

    # ---- energies ------------------------------------------------------------
    def psi_plus(self, u):
        eps = np.einsum("mij,mj->mi", self.B, u[self.conn6])           # [exx, eyy, gxy]
        e = np.column_stack([eps[:, 0] - self.eig[:, 0], eps[:, 1] - self.eig[:, 1],
                             -self.eig[:, 2], 0.5 * eps[:, 2] - self.eig[:, 3]])
        nu, E = self.mat.nu, self.mat.e_pa
        K, mu = E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu))
        tr = e[:, 0] + e[:, 1] + e[:, 2]
        dev2 = (e[:, 0] - tr / 3) ** 2 + (e[:, 1] - tr / 3) ** 2 + (e[:, 2] - tr / 3) ** 2 + 2 * e[:, 3] ** 2
        return 0.5 * K * np.clip(tr, 0, None) ** 2 + mu * dev2

    # ---- sub-problems -----------------------------------------------------------
    def _solve_u(self, d, u_top):
        de = d[self.mesh.tris].mean(axis=1)
        s = self.mat.e_pa * ((1 - de) ** 2 + self.mat.k_res)
        K = assemble(self.conn6, s[:, None, None] * self.Ke1, 2 * self.n)
        f = assemble_vector(self.conn6, s[:, None] * self.fe1, 2 * self.n)
        fixed = np.r_[2 * self.bottom + 1, 2 * self.corner, 2 * self.top + 1]
        vals = np.r_[np.zeros(self.bottom.size + self.corner.size), np.full(self.top.size, u_top)]
        u = solve_dirichlet(K, f, fixed, vals)
        force = (K @ u - f)[2 * self.top + 1].sum()
        return u, force

    def _solve_d(self, H):
        mat = self.mat
        ke = self.Lap + (mat.gc / mat.ell + 2 * H)[:, None, None] * self.Mass1
        Kd = assemble(self.mesh.tris, ke, self.n)
        fd = assemble_vector(self.mesh.tris, np.repeat((2 * H * self.area / 3)[:, None], 3, axis=1), self.n)
        return solve_dirichlet(Kd, fd, self.precrack, np.ones(self.precrack.size))

    # ---- driver -------------------------------------------------------------
    def run(self, u_top_values, tol=1e-3, max_iter=60, stop_after_drop=0.15, verbose=False):
        d = np.zeros(self.n)
        d[self.precrack] = 1.0
        H = np.zeros(len(self.mesh.tris))
        res = Result()
        fmax = 0.0
        for ut in u_top_values:
            for it in range(1, max_iter + 1):
                u, force = self._solve_u(d, ut)
                Hn = np.maximum(H, self.psi_plus(u))
                dn = np.clip(self._solve_d(Hn), d, 1.0)          # irreversible, bounded
                change = np.abs(dn - d).max()
                d = dn
                if change < tol:
                    break
            H = Hn
            u, force = self._solve_u(d, ut)
            cracked = self.mesh.nodes[d > 0.95]
            tip = cracked[:, 0].max() if cracked.size else 0.0
            res.steps.append(StepRecord(ut, force, tip, it))
            fmax = max(fmax, force)
            if verbose:
                print(f"u={ut:.3e} F={force:.4e} tip={tip:.3e} it={it}")
            if fmax > 0 and force < stop_after_drop * fmax:
                break
        res.d, res.u = d, u
        return res
