"""Tier 0: quasi-static local electric field around conductive fibres and cracks.

Solves div(eps_r grad(phi)) = 0 in 2D with a uniform applied field E0 along y
(phi = 0 on y = 0, phi = -E0*ly on y = ly, insulating sides). Conductive
regions (carbon fibres) are floating equipotentials: all their nodes share one
unknown, which enforces zero net charge on each conductor. The field is linear
in E0, so one solve at E0 = 1 V/m gives the enhancement map E_loc/E0.

Limitation (by design, flagged for production): fibres are ~7 um, far below
the 12 cm wavelength, so the quasi-static electric problem is appropriate near
a fibre; but induced currents in continuous fibre networks (magnetic heating)
need the full Maxwell solve in FEniCSx or an FDTD code.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse import csr_matrix

from .fem import assemble, scalar_laplacian, solve_dirichlet
from .mesh import Mesh


def electrostatic_field(mesh: Mesh, eps_r: np.ndarray, conductor_elems=(), e0: float = 1.0):
    """Return per-element field vectors (M, 2) in V/m and nodal potential.

    eps_r           : (M,) relative permittivity per element
    conductor_elems : list of boolean masks (M,), one per floating conductor
    """
    n = len(mesh.nodes)
    area, dnx, dny = mesh.gradients()
    K = assemble(mesh.tris, scalar_laplacian(area, dnx, dny, np.asarray(eps_r, float)), n)

    # map nodes -> reduced dofs, merging each conductor's nodes into one dof
    group = -np.ones(n, int)
    for g, mask in enumerate(conductor_elems):
        group[np.unique(mesh.tris[np.asarray(mask)])] = g
    ids = np.empty(n, int)
    free_nodes = np.where(group < 0)[0]
    ids[free_nodes] = np.arange(free_nodes.size)
    for g in range(len(conductor_elems)):
        ids[group == g] = free_nodes.size + g
    nr = free_nodes.size + len(conductor_elems)
    P = csr_matrix((np.ones(n), (np.arange(n), ids)), shape=(n, nr))
    Kr = (P.T @ K @ P).tocsr()

    y = mesh.nodes[:, 1]
    bottom = np.where(np.isclose(y, 0.0) & (group < 0))[0]
    top = np.where(np.isclose(y, mesh.ly) & (group < 0))[0]
    fixed = np.r_[ids[bottom], ids[top]]
    vals = np.r_[np.zeros(bottom.size), -e0 * mesh.ly * np.ones(top.size)]
    phi_r = solve_dirichlet(Kr, np.zeros(nr), fixed, vals)
    phi = P @ phi_r
    pe = phi[mesh.tris]
    ex = -(dnx * pe).sum(axis=1)
    ey = -(dny * pe).sum(axis=1)
    return np.column_stack([ex, ey]), phi
