"""Tests for the Tier 2 bridge library."""
import numpy as np
import pytest

from microfract_bridge import ParameterSet
from microfract_bridge import dielectric as di
from microfract_bridge import eigenstrain as eg
from microfract_bridge import fracture as fr
from microfract_bridge import mechanics as me
from microfract_bridge import stats as st


def test_hn_reduces_to_debye_and_fit_recovers_parameters():
    f = np.logspace(7, 12, 60)
    true = dict(delta_eps=0.6, tau_s=3e-11, alpha=0.7, beta=0.8, eps_inf=2.9)
    y = true["eps_inf"] + di.havriliak_negami(f, true["delta_eps"], true["tau_s"], true["alpha"], true["beta"])
    fit = di.fit_havriliak_negami(f, y, shape="HN")
    for k in ("delta_eps", "alpha", "beta", "eps_inf"):
        assert np.isclose(fit[k], true[k], rtol=1e-3)
    assert np.isclose(fit["tau_s"], true["tau_s"], rtol=1e-2)
    deb = di.havriliak_negami(1e9, 1.0, 1e-10)
    wt = 2 * np.pi * 1e9 * 1e-10
    assert np.isclose(-deb.imag, wt / (1 + wt ** 2))


def test_power_density_order_of_magnitude():
    # eps'' = 0.1, 2.45 GHz, E_rms = 1e4 V/m  ->  ~1.4 MW/m^3 (amplitude = sqrt(2) * rms)
    p = di.power_density(2.45e9, 0.1, np.sqrt(2) * 1e4)
    assert 1.3e6 < p < 1.45e6


def test_dielectric_law_temperature_shift():
    law = di.DielectricLaw(delta_eps_ref=0.5, tau_ref_s=1e-10, t_ref_k=300, ea_j_mol=50e3)
    assert law.tau(350) < law.tau(300)
    assert law.loss(2.45e9, 300) > 0


def test_paired_difference_and_convergence():
    rng = np.random.default_rng(0)
    twin = rng.normal(1.0, 0.05, 10)
    on = twin + 0.2 + rng.normal(0, 0.01, 10)
    ci = st.paired_difference(on, twin)
    assert abs(ci.mean - 0.2) < 0.02
    assert st.is_converged(ci)
    assert st.replicas_needed(on - twin, effect_size=0.2) <= 10


def test_field_eigenstrain_fit():
    rng = np.random.default_rng(3)
    e = np.array([2e7, 4e7, 6e7])                       # V/m
    a_par, a_perp = 2e-19, -6e-20
    n = 8
    twin = rng.normal(0, 1e-5, size=(3, n, 3))
    on = twin.copy()
    on[:, :, 2] += a_par * e[:, None] ** 2 + rng.normal(0, 1e-6, (3, n))
    on[:, :, :2] += a_perp * e[:, None, None] ** 2 + rng.normal(0, 1e-6, (3, n, 2))
    fit, intercepts = eg.fit_field_eigenstrain(e, on, twin)
    assert np.isclose(fit.a_par, a_par, rtol=0.1)
    assert np.isclose(fit.a_perp, a_perp, rtol=0.2)
    assert abs(intercepts["par"]) < 5e-6
    t = fit.tensor(1e7)
    assert np.isclose(t[2, 2], a_par * 1e14, rtol=0.1)


def test_fracture_laws():
    # Hand check: nu * b * N^1.5 * U. For a tight glassy network (N ~ 10 bonds per
    # strand) the intrinsic energy is well below 1 J/m^2, i.e. orders of magnitude
    # below a measured epoxy G_Ic: plastic dissipation, not bond scission, sets
    # the macroscopic toughness, which is why Tier 3 carries a yield law.
    u = fr.kj_mol_to_j(60.0)
    g0 = fr.lake_thomas_gamma0(1e26, 10, 1.5e-10, u)
    assert np.isclose(g0, 1e26 * 1.5e-10 * 10 ** 1.5 * u)
    assert 0.01 < g0 < 1.0
    assert fr.field_scaled_gamma0(g0, 1e-19, delta_mu_cm=1e-30, e_loc_v_m=1e9) < g0
    k_lo = fr.bell_rate(0.0, 300, 1e13, 2e-19, 1e-10)
    k_hi = fr.bell_rate(1e-9, 300, 1e13, 2e-19, 1e-10)
    assert k_hi > k_lo
    s = fr.at2_strength(3e9, 300.0, 2e-5)
    assert 60e6 < s < 80e6
    assert np.isclose(fr.at2_length_for_strength(3e9, 300.0, s), 2e-5)
    coh = fr.BilinearCohesive(50e6, 1e-8, 1e-5, g_iic_j_m2=600.0)
    assert np.isclose(coh.g_ic, 250.0)
    assert coh.traction(1e-5) == 0.0
    assert np.isclose(coh.g_c_mixed(1.0), 600.0)


def test_mechanics_laws():
    mod = me.ModulusLaw(3e9, 3e7, tg_k=440)
    assert mod(300) > 2.9e9 and mod(500) < 1e8
    y = me.EyringYield(v_act_m3=2e-27, dh0_j=3e-19, b_e=1e-36)
    assert y(300, 1e-3, e_loc_v_m=1e8) < y(300, 1e-3)


def test_parameter_set_rejects_fracture_calibration(tmp_path):
    ps = ParameterSet("epoxy", 1, "cured", calibrated_on=["Zong 2005 dielectric", "Odegard modulus"])
    ps.save(tmp_path / "p.json")
    assert ParameterSet.load(tmp_path / "p.json").material == "epoxy"
    bad = ParameterSet("epoxy", 1, "cured", calibrated_on=["DCB fracture toughness"])
    with pytest.raises(ValueError):
        bad.validate()
