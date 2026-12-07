"""Steady heat conduction with a microwave heat source.

-div(k grad T) = q, q = 0.5 w eps0 eps'' |E_loc|^2 (field amplitude), with the
outer boundary held at T_b (the macroscopic temperature from the specimen-
scale heating). At microscale steady state, conduction erases most local
contrast: the demo prints how small the local rise is at realistic fields.
"""
from __future__ import annotations

import numpy as np

from .fem import assemble, assemble_vector, scalar_laplacian, solve_dirichlet
from .mesh import Mesh


def steady_temperature(mesh: Mesh, k_w_mk: np.ndarray, q_w_m3: np.ndarray, t_boundary: float):
    n = len(mesh.nodes)
    area, dnx, dny = mesh.gradients()
    K = assemble(mesh.tris, scalar_laplacian(area, dnx, dny, np.asarray(k_w_mk, float)), n)
    f = assemble_vector(mesh.tris, np.repeat((np.asarray(q_w_m3) * area / 3.0)[:, None], 3, axis=1), n)
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    edge = np.where(np.isclose(x, 0) | np.isclose(x, mesh.lx) | np.isclose(y, 0) | np.isclose(y, mesh.ly))[0]
    t_nodes = solve_dirichlet(K, f, edge, np.full(edge.size, t_boundary))
    return t_nodes, t_nodes[mesh.tris].mean(axis=1)
