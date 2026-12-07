import numpy as np
import pytest

from microfract_em import (apex_fef, bem_solve, fef, hemi_ellipsoid, hemi_ellipsoid_exact, line_model, ply_stack, solve,
                           depth_fraction, skin_depth, te10_field, multimode_cavity_field, interface_stress_per_kelvin)
from microfract_proc.cure_1d import CureLaminate
from microfract_proc.polymer_dielectric import ZONG_JEFFAMINE, davidson_cole, maxwell_garnett


def test_bem_hemisphere_exact():
    c, t = hemi_ellipsoid(1.0, 1.0, 300)
    _, rc, zc, s = bem_solve(c, t)
    assert apex_fef(rc, zc, s, 1.0) == pytest.approx(3.0, rel=1e-4)


@pytest.mark.parametrize("hb", [10.0, 30.0])
def test_bem_hemi_ellipsoid_exact(hb):
    c, t = hemi_ellipsoid(hb, 1.0, 800)
    _, rc, zc, s = bem_solve(c, t)
    assert apex_fef(rc, zc, s, hb) == pytest.approx(hemi_ellipsoid_exact(hb, 1.0), rel=1e-4)


def test_fibre_end_table_matches_edgcombe_valdre_fit():
    for ha in (10, 100, 1000):
        assert fef(ha) == pytest.approx(1.2 * (ha + 2.15) ** 0.9, rel=0.05)


def test_line_model_electrostatic_limit():
    # short fibre: fully charged (F -> 1) and Joule heating scales as l^5 / l (per volume ~ l^4)
    r1 = line_model(50e-6, 2.45e9, 4.25, 0.0425)
    r2 = line_model(100e-6, 2.45e9, 4.25, 0.0425)
    assert r1["F"] == pytest.approx(1.0, abs=1e-3)
    assert r2["q_fibre"] / r1["q_fibre"] == pytest.approx(16 * (r1["Lambda"] / r2["Lambda"]) ** 2, rel=0.05)


def test_line_model_long_fibre_limit():
    # long resistive fibre: heating per volume -> sigma E0^2 / 2
    r = line_model(50e-3, 2.45e9, 4.25, 0.0425, e0=1e3)
    assert r["q_fibre"] == pytest.approx(0.5 * (1 / 1.6e-5) * 1e6, rel=0.15)


def test_layered_energy_balance_and_skin_depth():
    res = solve(ply_stack([0] * 8, 0.25e-3, "y", 1e4, 73.0), 2.45e9)
    assert res["R"] + res["T"] + res["A"] == pytest.approx(1.0, abs=1e-5)
    assert skin_depth(1e4, 2.45e9) == pytest.approx(1.017e-4, rel=1e-2)
    assert 1.2e-3 < depth_fraction(res) < 1.6e-3


def test_source_fields():
    assert multimode_cavity_field(100) == pytest.approx(793.5, rel=1e-3)          # Li et al. (2022)
    assert te10_field(1e3, 2.45e9, 0.08636, 0.04318) == pytest.approx(2.393e4, rel=1e-3)


def test_dielectric_and_mixing():
    e1, e2 = davidson_cole(ZONG_JEFFAMINE[0], 2.45e9, 353.15)
    assert e2 == pytest.approx(1.097, rel=1e-2)
    eff, fac = maxwell_garnett(4.25, 70.0, 0.0335)
    assert 4.5 < eff < 4.8 and fac == pytest.approx(0.163, rel=0.02)
    assert interface_stress_per_kelvin(3.2e9, 0.35, 75e-6) / 1e6 == pytest.approx(0.20, rel=0.02)


def test_cure_model_runs_and_conserves():
    lam = CureLaminate(6e-3)
    r = lam.run(8.3e4, "oven", t_end=3600 * 4, dt=2.0)
    assert 85 < r["centre_peak_c"] < 97 and r["min_cure"] > 0.9
