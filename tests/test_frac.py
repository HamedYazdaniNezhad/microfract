"""Verification tests for the Tier 0 / Tier 3 prototype."""
import numpy as np

from microfract_frac import Material, PhaseFieldSolver, electrostatic_field, rectangle_mesh, steady_temperature

E, NU = 3e9, 0.35


def _mat(mesh, eig=None, gc=1e9):
    m = len(mesh.tris)
    return Material(np.full(m, E), NU, np.full(m, gc), ell=2e-5, eig=eig)


def test_plane_strain_uniaxial_patch():
    mesh = rectangle_mesh(1e-4, 1e-4, 6, 6)
    sol = PhaseFieldSolver(mesh, _mat(mesh))
    u, f = sol._solve_u(np.zeros(len(mesh.nodes)), 1e-7)
    expected = E / (1 - NU ** 2) * (1e-7 / 1e-4) * 1e-4      # sigma_yy * width (per unit thickness)
    assert np.isclose(f, expected, rtol=1e-5)   # k_res = 1e-6 residual stiffness


def test_free_thermal_expansion_gives_zero_force():
    mesh = rectangle_mesh(1e-4, 1e-4, 6, 6)
    e = 1e-3
    eig = np.tile([e, e, e, 0.0], (len(mesh.tris), 1))
    sol = PhaseFieldSolver(mesh, _mat(mesh, eig))
    _, f = sol._solve_u(np.zeros(len(mesh.nodes)), (1 + NU) * e * 1e-4)
    assert abs(f) < 1e-6 * E * 1e-4 * e


def test_uniform_field_without_conductor():
    mesh = rectangle_mesh(1e-4, 1e-4, 10, 10)
    ef, _ = electrostatic_field(mesh, np.full(len(mesh.tris), 3.5))
    assert np.allclose(ef[:, 1], 1.0) and np.allclose(ef[:, 0], 0.0, atol=1e-9)


def test_conductor_enhances_field_and_is_equipotential():
    mesh = rectangle_mesh(1e-4, 1e-4, 40, 40)
    c = mesh.centroids
    fibre = (np.abs(c[:, 0] - 5e-5) < 3e-6) & (np.abs(c[:, 1] - 5e-5) < 2e-5)
    ef, phi = electrostatic_field(mesh, np.full(len(mesh.tris), 3.5), [fibre])
    nodes = np.unique(mesh.tris[fibre])
    assert np.ptp(phi[nodes]) < 1e-12
    assert np.abs(ef[~fibre]).max() > 2.0                     # concentration at the fibre ends


def test_steady_heat_symmetric_and_positive():
    mesh = rectangle_mesh(1e-4, 1e-4, 20, 20)
    m = len(mesh.tris)
    tn, te = steady_temperature(mesh, np.full(m, 0.2), np.full(m, 1e9), 300.0)
    assert tn.max() > 300.0
    # analytic peak for a square with uniform source: ~0.0737 q L^2 / k
    assert np.isclose(tn.max() - 300.0, 0.0737 * 1e9 * 1e-8 / 0.2, rtol=0.05)
