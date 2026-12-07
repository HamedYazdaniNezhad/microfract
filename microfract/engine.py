"""Heavy models exposed to the web explorer through the local server: boundary-element fibre end and
phase-field fracture beside a heated fibre. Both call the same functions that produced the paper."""
from __future__ import annotations

import time

import numpy as np


def bem(h_over_a: float) -> dict:
    """Apex field enhancement, polarisability and line-model shape factor of a fibre with a hemispherical end."""
    from microfract_em.fibre_end_bem import fibre_end, bem_solve, apex_fef, dipole
    ha = float(h_over_a)
    if not 1.5 <= ha <= 2e4:
        raise ValueError("half-length / radius must lie between 1.5 and 20000")
    t0 = time.time()
    curve, t = fibre_end(ha)
    tm, rc, zc, sig = bem_solve(curve, t)
    fef = apex_fef(rc, zc, sig, ha)
    alpha = dipole(curve, t, rc, zc, sig)
    return dict(h_over_a=ha, FEF=fef, alpha=alpha, Lambda=4 * np.pi * ha ** 3 / (3 * alpha), panels=int(len(tm)), seconds=time.time() - t0)


def phasefield(p: dict) -> dict:
    """Unheated reference and heated case for one matrix, as in reproduce/phasefield_interface.py.

    p: E (GPa), nu, al (ue/K), gc (J/m2), tg (C), k (W/m/K), er, dT (K), mode ('fibre' | 'uniform'), nx (cells per side).
    """
    from reproduce.phasefield_interface import build, K_F, T0, E_F, ALF_L, ALF_T
    from microfract_frac import steady_temperature
    from microfract_frac.phasefield import PhaseFieldSolver, Material
    from microfract_bridge.mechanics import ModulusLaw
    nx = int(p.get("nx", 40))
    if not 20 <= nx <= 80:
        raise ValueError("cells per side must lie between 20 and 80")
    E, nu, al, gc = float(p["E"]) * 1e9, float(p["nu"]), float(p["al"]) * 1e-6, float(p["gc"])
    tg, k, dT, mode = float(p["tg"]) + 273.15, float(p["k"]), float(p["dT"]), p.get("mode", "fibre")
    t0 = time.time()
    mesh, fibre, precrack, near_end, ell, a, L = build(nx=nx)
    M = len(mesh.tris)
    ep = E / (1 - nu ** 2)
    u_c = np.sqrt(ep * gc) / (2.83 * np.sqrt(np.pi * a)) * L / ep
    u_vals = np.linspace(0.1 * u_c, 20 * u_c, 200)
    mod = ModulusLaw(e_glassy_pa=E, e_rubbery_pa=E / 100, tg_k=tg, width_k=10.0, nu=nu)
    gcv = np.where(fibre, 1e7, gc)
    out = {}
    for name, d in (("ref", 0.0), ("hot", dT)):
        if d == 0:
            te = np.full(M, T0)
        elif mode == "uniform":
            te = np.full(M, T0 + d)
        else:
            _, te = steady_temperature(mesh, np.where(fibre, K_F, k), np.where(fibre, 1.0, 0.0), T0)
            te = T0 + (te - T0) * d / (te.max() - T0)
        eig = np.zeros((M, 4))
        dd = te - T0
        eig[:, 0] = np.where(fibre, ALF_T * dd, al * dd)
        eig[:, 1] = np.where(fibre, ALF_L * dd, al * dd)
        eig[:, 2] = np.where(fibre, ALF_T * dd, al * dd)
        res = PhaseFieldSolver(mesh, Material(np.where(fibre, E_F, mod(te)), nu, gcv, ell, eig), precrack).run(
            u_vals, tol=2e-3, max_iter=100, stop_after_drop=0.15)
        cv = res.curve()
        out[name] = dict(u=(cv[:, 0] * 1e6).tolist(), F=(cv[:, 1] / 1e3).tolist(), peak=float(res.peak_force),
                         peak_reached=bool(int(np.argmax(cv[:, 1])) < len(cv) - 2), d=np.round(res.d, 4).tolist(), n=nx + 1)
    h = L / nx
    box = dict(x0=(a + 3 * h) / L, x1=(a + 5 * h) / L, y0=(L / 2 + 2 * h) / L, y1=min(1.0, (L / 2 + 2 * h + 80e-6) / L))
    return dict(ref=out["ref"], hot=out["hot"], change_pct=100 * (out["hot"]["peak"] / out["ref"]["peak"] - 1),
                fibre_boxes=[box], seconds=time.time() - t0, nx=nx)
