"""Structured triangular meshes and P1 shape-function gradients."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Mesh:
    nodes: np.ndarray      # (N, 2) coordinates, m
    tris: np.ndarray       # (M, 3) node indices, counter-clockwise
    lx: float
    ly: float

    @property
    def centroids(self):
        return self.nodes[self.tris].mean(axis=1)

    def gradients(self):
        """Area (M,) and shape-function gradients dN/dx, dN/dy, each (M, 3)."""
        p = self.nodes[self.tris]
        x, y = p[..., 0], p[..., 1]
        b = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)
        c = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)
        two_a = x[:, 0] * b[:, 0] + x[:, 1] * b[:, 1] + x[:, 2] * b[:, 2]
        area = 0.5 * two_a
        if np.any(area <= 0):
            raise ValueError("triangles must be counter-clockwise with positive area")
        return area, b / two_a[:, None], c / two_a[:, None]


def rectangle_mesh(lx: float, ly: float, nx: int, ny: int) -> Mesh:
    """Rectangle [0,lx] x [0,ly] split into nx*ny cells, two triangles each (alternating diagonals)."""
    xs, ys = np.linspace(0, lx, nx + 1), np.linspace(0, ly, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    nid = lambda i, j: j * (nx + 1) + i                     # noqa: E731
    tris = []
    for j in range(ny):
        for i in range(nx):
            n0, n1, n2, n3 = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            if (i + j) % 2 == 0:
                tris += [(n0, n1, n2), (n0, n2, n3)]
            else:
                tris += [(n0, n1, n3), (n1, n2, n3)]
    return Mesh(nodes, np.asarray(tris, dtype=int), lx, ly)
