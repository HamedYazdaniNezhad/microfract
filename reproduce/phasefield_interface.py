"""Phase-field crack growth beside a Joule-heated carbon-fibre end (Fig. 3 of the paper).

0.2 mm plane-strain cell, edge pre-crack to mid-width, 4 um elements, length scale 10 um, displacement
loading to 20x the LEFM estimate. Fibre (8 um x 80 um, axis along the load) ends 8 um above the crack
plane and 16 um ahead of the tip. 3 matrices x 7 cases = 21 runs, about 25 s each.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from microfract_bridge.mechanics import ModulusLaw
from microfract_frac import Material, PhaseFieldSolver, rectangle_mesh, steady_temperature

EPS0 = 8.8541878128e-12
T0 = 298.15
E_F, ALF_L, ALF_T, K_F = 15e9, -0.38e-6, 7e-6, 9.4      # T700S: CTE_L and k from Toray data; transverse E, CTE typical values
MATS = {
    "epoxy LY1564/3487 cured": dict(E=3.2e9, nu=0.35, al=75e-6, k=0.20, gc=270.0, tg=360.15, er=4.25),
    "epoxy in-process (Tg 45 C)": dict(E=3.2e9, nu=0.35, al=75e-6, k=0.20, gc=150.0, tg=318.15, er=4.25),
    "PEEK 450G": dict(E=4.04e9, nu=0.34, al=55e-6, k=0.29, gc=1.0e4, tg=416.15, er=3.18),
}
CASES = {"reference": (0.0, "none", False), "uniform +20 K": (20, "uniform", True), "uniform +50 K": (50, "uniform", True),
         "fibre-heated +20 K": (20, "fibre", True), "fibre-heated +50 K": (50, "fibre", True),
         "fibre-heated +50 K, softening only": (50, "fibre", False), "fibre-heated +50 K + Maxwell bound": (50, "fibre", "maxwell")}


def build(L=2e-4, nx=50):
    mesh = rectangle_mesh(L, L, nx, nx)
    h = L / nx
    c = mesh.centroids
    a = L / 2
    fibre = (c[:, 0] > a + 3 * h) & (c[:, 0] < a + 5 * h) & (c[:, 1] > L / 2 + 2 * h) & (c[:, 1] < L / 2 + 2 * h + 80e-6)
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    precrack = np.where(np.isclose(y, L / 2) & (x <= a + 1e-12))[0]
    near_end = (np.linalg.norm(c - np.array([a + 4 * h, L / 2 + 2 * h]), axis=1) < 5 * h) & ~fibre
    return mesh, fibre, precrack, near_end, 2.5 * h, a, L


def run(out, nx=50):
    out = Path(out)
    mesh, fibre, precrack, near_end, ell, a, L = build(nx=nx)
    M = len(mesh.tris)
    results = {}
    for mn, m in MATS.items():
        ep = m["E"] / (1 - m["nu"] ** 2)
        u_c = np.sqrt(ep * m["gc"]) / (2.83 * np.sqrt(np.pi * a)) * L / ep
        u_vals = np.linspace(0.1 * u_c, 20 * u_c, 200)
        mod = ModulusLaw(e_glassy_pa=m["E"], e_rubbery_pa=m["E"] / 100, tg_k=m["tg"], width_k=10.0, nu=m["nu"])
        gc = np.where(fibre, 1e7, m["gc"])
        maxw = 0.5 * EPS0 * m["er"] * (1.77e7) ** 2 / m["E"]
        for cn, (dT, mode, use_eig) in CASES.items():
            if mode == "none":
                te = np.full(M, T0)
            elif mode == "uniform":
                te = np.full(M, T0 + dT)
            else:
                _, te = steady_temperature(mesh, np.where(fibre, K_F, m["k"]), np.where(fibre, 1.0, 0.0), T0)
                te = T0 + (te - T0) * dT / (te.max() - T0)
            eig = np.zeros((M, 4))
            if use_eig:
                d = te - T0
                eig[:, 0] = np.where(fibre, ALF_T * d, m["al"] * d)
                eig[:, 1] = np.where(fibre, ALF_L * d, m["al"] * d)
                eig[:, 2] = np.where(fibre, ALF_T * d, m["al"] * d)
                if use_eig == "maxwell":
                    eig[near_end, :3] += maxw
            res = PhaseFieldSolver(mesh, Material(np.where(fibre, E_F, mod(te)), m["nu"], gc, ell, eig), precrack).run(
                u_vals, tol=2e-3, max_iter=100, stop_after_drop=0.15)
            cv = res.curve()
            k = int(np.argmax(cv[:, 1]))
            results.setdefault(mn, {})[cn] = dict(peak_force=float(res.peak_force), peak_reached=bool(k < len(cv) - 2), curve=cv.tolist())
            print(f"{mn:28s} {cn:38s} peak {res.peak_force:10.1f} N/m", flush=True)
    (out / "stage3_phasefield.json").write_text(json.dumps(results))
    table = {mn: {cn: 100 * (v["peak_force"] / r["reference"]["peak_force"] - 1) for cn, v in r.items()} for mn, r in results.items()}
    (out / "stage3_phasefield_load_change_pct.json").write_text(json.dumps(table, indent=1))
    return table
