"""Tests for Tier 1 analysis tools, using synthetic data with known answers."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tier1_md" / "tools"))

import dielectric_analysis as da          # noqa: E402
import make_thermal_twin as mtt           # noqa: E402
import network_topology as nt             # noqa: E402

T = 300.0
V_A3 = 50.0 ** 3                          # 125 000 A^3 box
DELTA_EPS = 0.8                           # target Debye strength
TAU_FS = 50_000.0                         # 50 ps relaxation: w*tau ~ 0.77 at 2.45 GHz


def debye(f_hz, tau_s=TAU_FS * da.FS, de=DELTA_EPS):
    wt = 2 * np.pi * f_hz * tau_s
    return de * wt / (1 + wt ** 2), de / (1 + wt ** 2)


def test_autocorrelation_matches_direct_sum():
    rng = np.random.default_rng(1)
    x = rng.normal(size=(500, 3))
    c = da.autocorrelation(x)
    k = 7
    direct = np.mean(np.sum(x[:-k] * x[k:], axis=1))
    assert np.isclose(c[k], direct)
    assert np.isclose(c[0], np.mean(np.sum(x * x, axis=1)))


def test_dipole_route_recovers_debye_from_analytic_acf():
    v = V_A3 * da.V_REAL_TO_SI
    m2 = 3 * v * da.EPS0 * da.KB * T * DELTA_EPS          # <dM^2> for the target strength
    dt = 200.0 * da.FS
    t = np.arange(0, 40 * TAU_FS * da.FS, dt)
    c = m2 * np.exp(-t / (TAU_FS * da.FS))
    f = np.array([0.915e9, 2.45e9, 5.8e9])
    spec = da.loss_from_dipole_acf(c, dt, v, T, f, window="none")
    e2, e1 = debye(f)
    assert np.allclose(spec.eps_loss, e2, rtol=0.02)
    assert np.allclose(spec.eps_real_minus_inf, e1, rtol=0.02)


def test_current_route_recovers_debye_from_analytic_acf():
    # For a Debye dipole ACF, <J(0)J(t)> = -Phi''(t) + 2 <dM^2>/tau * delta(t).
    # Represent the delta by a narrow positive spike of matching area at t=0.
    v = V_A3 * da.V_REAL_TO_SI
    tau = TAU_FS * da.FS
    m2 = 3 * v * da.EPS0 * da.KB * T * DELTA_EPS
    dt = 50.0 * da.FS
    t = np.arange(0, 40 * tau, dt)
    c = -(m2 / tau ** 2) * np.exp(-t / tau)
    c[0] += 2 * (m2 / tau) / dt                             # trapezoid weight 1/2 -> area m2/tau on [0, inf)
    f = np.array([2.45e9, 5.8e9])
    spec = da.loss_from_current_acf(c, dt, v, T, f, window="none")
    assert np.allclose(spec.eps_loss, debye(f)[0], rtol=0.03)


def test_dipole_route_from_stochastic_series():
    # Ornstein-Uhlenbeck dipole with Debye statistics; checks unit handling end to end.
    # Statistical error of eps'' scales roughly as sqrt(2 t_max / t_run): with
    # t_max = 10 tau and a 1 us series it is ~4%. This is also the practical
    # message for production runs: low-frequency loss needs long trajectories.
    from scipy.signal import lfilter
    rng = np.random.default_rng(7)
    dt_fs, n = 500.0, 2_000_000                             # 1 us of samples
    v = V_A3 * da.V_REAL_TO_SI
    m2_si = 3 * v * da.EPS0 * da.KB * T * DELTA_EPS
    sig = np.sqrt(m2_si / 3) / da.M_REAL_TO_SI               # per-component std in e*A
    a = np.exp(-dt_fs / TAU_FS)
    noise = rng.normal(scale=sig * np.sqrt(1 - a * a), size=(n, 3))
    noise[0] = rng.normal(scale=sig, size=3)
    m = lfilter([1.0], [1.0, -a], noise, axis=0)            # exact AR(1) discretisation of OU
    spec = da.loss_from_dipole(m, dt_fs, V_A3, T, [2.45e9], tmax_fs=10 * TAU_FS, window="none")
    assert abs(spec.eps_loss[0] / debye(np.array([2.45e9]))[0][0] - 1) < 0.10


def test_nemd_lockin_recovers_phase_and_power():
    f_ghz, e0 = 2.45, 0.005
    w = 2 * np.pi * f_ghz * 1e9
    t_fs = np.arange(0, 10 * 1e6 / f_ghz, 20.0)
    v_si = V_A3 * da.V_REAL_TO_SI
    eps2, eps1 = 0.05, 1.2
    e0_si = e0 * da.EFIELD_REAL_TO_SI
    jz_si = v_si * da.EPS0 * w * e0_si * (eps2 * np.sin(w * t_fs * da.FS) + eps1 * np.cos(w * t_fs * da.FS))
    jz_real = jz_si / da.J_REAL_TO_SI
    ez = e0 * np.sin(w * t_fs * da.FS)
    res = da.nemd_lockin(t_fs, ez, jz_real, V_A3, e0, f_ghz)
    assert np.isclose(res.eps_loss, eps2, rtol=1e-6)
    assert np.isclose(res.eps_real_minus_inf, eps1, rtol=1e-6)
    assert np.isclose(res.power_density_w_m3, 0.5 * w * da.EPS0 * eps2 * e0_si ** 2, rtol=1e-3)


def test_linearity_slope_two():
    e0 = np.array([0.002, 0.004, 0.008])
    n, _ = da.linearity(e0, 3.0 * e0 ** 2)
    assert np.isclose(n, 2.0)


def test_thermal_twin_schedule_conserves_energy():
    step = np.arange(0, 100_000, 20)
    p = 1e-3 * np.sin(2 * np.pi * step / 40_000) ** 2      # oscillates at 2w for a 80 000-step period
    text = mtt.schedule(step, p, seg_steps=40_000)
    eflux = [float(ln.split()[-1]) for ln in text.splitlines() if ln.startswith("fix twinheat")]
    runs = [int(ln.split()[1]) for ln in text.splitlines() if ln.startswith("run ")]
    injected = sum(e * r for e, r in zip(eflux, runs)) / mtt.EV_TO_KCALMOL
    target = np.sum(p[step < 80_000]) * 20 + np.sum(p[step >= 80_000]) * 20
    assert abs(injected / target - 1) < 0.01


def test_network_topology_on_toy_network(tmp_path):
    # Two 4-functional junctions (type 3) joined by three 2-bond strands, plus one dangling end.
    data = """toy

10 atoms
8 bonds
3 atom types
1 bond types

Masses

1 12.0
2 1.008
3 14.0

Atoms

1 1 3 0.0 0 0 0
2 1 3 0.0 1 0 0
3 1 1 0.0 0 1 0
4 1 1 0.0 0 2 0
5 1 1 0.0 0 3 0
6 1 1 0.0 0 4 0
7 1 1 0.0 0 5 0
8 1 2 0.0 0 6 0
9 1 1 0.0 0 7 0
10 1 2 0.0 0 8 0

Bonds

1 1 1 3
2 1 3 2
3 1 1 4
4 1 4 2
5 1 1 5
6 1 5 2
7 1 1 6
8 1 6 8
"""
    p = tmp_path / "toy.data"
    p.write_text(data)
    topo = nt.analyse(*nt.read_lammps_data(str(p)), crosslink_types=[3], k=1)
    assert topo.heavy_atoms == 8                             # two hydrogens dropped
    assert topo.cycle_rank == 2                              # three parallel strands -> two loops
    assert topo.dangling_ends == 1                           # atom 6 (its H neighbour is dropped)
    assert topo.crosslinks == 2
    assert topo.strand_median == 2.0
