"""Vectorised P1 assembly helpers."""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def assemble(conn: np.ndarray, ke: np.ndarray, n: int):
    """Sum element matrices ke (M, k, k) with connectivity conn (M, k) into an n x n CSR matrix."""
    k = conn.shape[1]
    rows = np.repeat(conn, k, axis=1).ravel()
    cols = np.tile(conn, (1, k)).ravel()
    return coo_matrix((ke.ravel(), (rows, cols)), shape=(n, n)).tocsr()


def assemble_vector(conn: np.ndarray, fe: np.ndarray, n: int):
    out = np.zeros(n)
    np.add.at(out, conn.ravel(), fe.ravel())
    return out


def scalar_laplacian(area, dnx, dny, coef):
    """Element matrices of Int coef grad(N_i).grad(N_j), shape (M, 3, 3)."""
    return (coef * area)[:, None, None] * (dnx[:, :, None] * dnx[:, None, :] + dny[:, :, None] * dny[:, None, :])


def scalar_mass(area, coef):
    """Consistent P1 mass matrices of Int coef N_i N_j, shape (M, 3, 3)."""
    base = (np.ones((3, 3)) + np.eye(3)) / 12.0
    return (coef * area)[:, None, None] * base[None]


def solve_dirichlet(K, f, fixed_idx, fixed_val):
    """Solve K u = f with u[fixed_idx] = fixed_val; returns full u."""
    n = K.shape[0]
    u = np.zeros(n)
    fixed_idx = np.asarray(fixed_idx, int)
    u[fixed_idx] = fixed_val
    free = np.setdiff1d(np.arange(n), fixed_idx, assume_unique=False)
    rhs = f[free] - K[free][:, fixed_idx] @ u[fixed_idx]
    u[free] = spsolve(K[free][:, free].tocsc(), rhs)
    return u
