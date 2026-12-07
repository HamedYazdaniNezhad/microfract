"""MICRO-FRACT prototype demo: field -> heat -> eigenstrain -> crack.

Geometry: 0.4 mm x 0.4 mm epoxy cell in plane strain, edge pre-crack to
mid-width, one conductive carbon-fibre segment (10 um wide, 100 um long)
aligned with the field just ahead of the crack tip. Mode-I displacement
loading on the top edge.

Chain
  Tier 0  quasi-static field map E_loc/E0 with the fibre as a floating conductor
  heat    q = 0.5 w eps0 eps'' |E_loc|^2, steady conduction, boundary at the
          macroscopic temperature (T0 + dT_global)
  Tier 3  AT2 phase field with eps_T = alpha (T - T0) and eps_E = a |E_loc|^2

Cases
  reference      T0, no field
  thermal twin   same temperature field as the field-on case, no field strain
  field-on       thermal twin + field-specific eigenstrain of peak magnitude p
                 near the fibre end (swept over sign and size)

What it answers: how large must the field-specific eigenstrain near a fibre
end be before it changes the load at which the crack grows? That threshold
is the quantitative target Tier 1 has to reach (or rule out).

ALL MATERIAL NUMBERS ARE PLACEHOLDERS (typical epoxy values, assumed eps'').
The outputs are verification and sensitivity results, not predictions.

    python -m microfract_frac.demo_field_to_fracture --nx 80 --out examples/demo_output
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from microfract_bridge.dielectric import power_density
from microfract_bridge.mechanics import ModulusLaw
from microfract_frac import Material, PhaseFieldSolver, electrostatic_field, rectangle_mesh, steady_temperature

# ---- placeholder material data (replace with Tier 2 parameter sets) ---------
L = 4e-4                 # cell size, m
T0 = 300.0               # K
DT_GLOBAL = 30.0         # macroscopic heating of the specimen, K (from specimen-scale model)
F_HZ = 2.45e9
E0_REAL = 1.4e4          # applied field amplitude, V/m (order of a 2.45 GHz, ~400 W cavity)
EPS_LOSS = 0.05          # assumed eps'' of cured epoxy at 2.45 GHz (replace with measured/Tier 1)
EPS_R = 3.5              # epoxy relative permittivity
K_TH, K_TH_FIBRE = 0.2, 10.0     # thermal conductivity, W/m/K
ALPHA = 6e-5             # thermal expansion, 1/K
NU = 0.35
GC = 300.0               # J/m^2
MOD = ModulusLaw(e_glassy_pa=3.0e9, e_rubbery_pa=3.0e7, tg_k=440.0, width_k=10.0, nu=NU)
E_FIBRE = 40e9           # isotropic stand-in for a carbon fibre in-plane, Pa
SWEEP = [-2e-3, -1e-3, -5e-4, -2.5e-4, 2.5e-4, 5e-4, 1e-3, 2e-3]


def build(nx):
    mesh = rectangle_mesh(L, L, nx, nx)
    h = L / nx
    c = mesh.centroids
    a = L / 2
    fibre = (c[:, 0] > a + 3 * h) & (c[:, 0] < a + 5 * h) & (c[:, 1] > L / 2 + 2 * h) & (c[:, 1] < L / 2 + 2 * h + 1e-4)
    band = (np.abs(c[:, 1] - L / 2) < h) & (c[:, 0] < a)
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    precrack = np.where(np.isclose(y, L / 2) & (x <= a + 1e-12))[0]
    fibre_end = np.array([a + 4 * h, L / 2 + 2 * h])
    return mesh, h, fibre, band, precrack, fibre_end


def run(nx=80, out="examples/demo_output", quick=False):
    t_start = time.time()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    mesh, h, fibre, band, precrack, fibre_end = build(nx)
    ell = 2.5 * h
    M = len(mesh.tris)
    c = mesh.centroids

    # ---- Tier 0: field map -------------------------------------------------------
    eps_r = np.where(band, 1.0, EPS_R)
    ef, _ = electrostatic_field(mesh, eps_r, [fibre], e0=1.0)
    enh2 = (ef ** 2).sum(axis=1)                     # (|E_loc|/E0)^2
    enh2[fibre] = 0.0
    near_end = (np.linalg.norm(c - fibre_end, axis=1) < 2 * ell) & ~fibre
    enh_ref2 = np.percentile(enh2[near_end], 99)
    enh_max_matrix = float(np.sqrt(enh2[~fibre].max()))

    # ---- heat at a realistic field -----------------------------------------------
    q = np.where(fibre, 0.0, power_density(F_HZ, EPS_LOSS, E0_REAL * np.sqrt(enh2)))
    k_th = np.where(fibre, K_TH_FIBRE, K_TH)
    _, te = steady_temperature(mesh, k_th, q, T0 + DT_GLOBAL)
    dT_local_real = float(te.max() - (T0 + DT_GLOBAL))
    _, te100 = steady_temperature(mesh, k_th, q * 100 ** 2, T0 + DT_GLOBAL)
    dT_local_100x = float(te100.max() - (T0 + DT_GLOBAL))

    # ---- material fields ------------------------------------------------------------
    e_mat = np.where(fibre, E_FIBRE, MOD(te))
    gc = np.where(fibre, 1e6, GC)
    shape = np.minimum(enh2 / enh_ref2, 2.0)        # field-strain shape, capped at fibre corners
    shape[fibre] = 0.0

    def eig_tensor(thermal: bool, p: float):
        eig = np.zeros((M, 4))
        if thermal:
            eth = np.where(fibre, 0.0, ALPHA * (te - T0))
            eig[:, :3] += eth[:, None]
        eig[:, :3] += (p * shape)[:, None]           # isotropic field-specific strain
        return eig

    n_steps = 80 if quick else 120
    u_values = np.linspace(0.6e-6, 16e-6, n_steps)
    cases = {"reference": (False, 0.0), "thermal twin": (True, 0.0)}
    cases.update({f"field p={p:+.1e}": (True, p) for p in (SWEEP[2:6] if quick else SWEEP)})
    results = {}
    for name, (thermal, p) in cases.items():
        e_case = np.where(fibre, E_FIBRE, MOD(np.full(M, T0))) if not thermal else e_mat
        mat = Material(e_case, NU, gc, ell, eig_tensor(thermal, p))
        t0 = time.time()
        res = PhaseFieldSolver(mesh, mat, precrack).run(u_values, tol=2e-3, max_iter=100)
        results[name] = res
        print(f"{name:18s} peak force {res.peak_force:9.2f} N/m   ({time.time() - t0:5.1f} s)")

    f_twin = results["thermal twin"].peak_force
    summary = {
        "mesh": {"nx": nx, "h_m": h, "ell_m": ell},
        "tier0": {"field_enhancement_max_matrix": enh_max_matrix,
                  "field_enhancement_near_fibre_end_p99": float(np.sqrt(enh_ref2))},
        "heat": {"E0_amp_V_per_m": E0_REAL, "eps_loss_assumed": EPS_LOSS,
                 "local_dT_K_at_real_field": dT_local_real, "local_dT_K_at_100x_field": dT_local_100x,
                 "global_dT_K_input": DT_GLOBAL},
        "peak_force_N_per_m": {k: float(v.peak_force) for k, v in results.items()},
        "thermal_twin_vs_reference": float(f_twin / results["reference"].peak_force - 1),
        "field_effect_vs_twin": {k: float(v.peak_force / f_twin - 1) for k, v in results.items()
                                 if k.startswith("field")},
        "note": "Placeholder material data; verification/sensitivity output, not predictions.",
        "runtime_s": time.time() - t_start,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    np.savez_compressed(out / "fields.npz", nodes=mesh.nodes, tris=mesh.tris, enh2=enh2, te=te,
                        **{f"d_{i}": r.d for i, r in enumerate(results.values())},
                        names=np.array(list(results.keys())))
    _plots(out, mesh, fibre, enh2, te, results)
    return summary


def _plots(out, mesh, fibre, enh2, te, results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation

    tri = Triangulation(mesh.nodes[:, 0] * 1e6, mesh.nodes[:, 1] * 1e6, mesh.tris)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Figure 1: Tier 0 field enhancement and local temperature rise
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.6), constrained_layout=True)
    v = np.sqrt(enh2)
    im = ax[0].tripcolor(tri, facecolors=np.log10(np.maximum(v, 1e-3)), cmap="magma", vmin=-0.5, vmax=1.0)
    fig.colorbar(im, ax=ax[0], label="log10 |E_loc| / E0")
    ax[0].set_title("Tier 0: local field, fibre ahead of crack")
    im2 = ax[1].tripcolor(tri, facecolors=(te - te.min()) * 1e3, cmap="inferno")
    fig.colorbar(im2, ax=ax[1], label="local rise above boundary, mK")
    ax[1].set_title("Local heating at a realistic field")
    for a in ax:
        a.set_aspect("equal"); a.set_xlabel("x (um)"); a.set_ylabel("y (um)")
    fig.savefig(out / "fig1_field_and_heat.png", dpi=180)
    plt.close(fig)

    # Figure 2: force-displacement curves
    fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
    show = ["reference", "thermal twin", "field p=+1.0e-03", "field p=-1.0e-03"]
    styles = {"reference": ("#8a8a8a", "--"), "thermal twin": ("#2a6fdb", "-"),
              "field p=+1.0e-03": ("#1a9e5c", "-"), "field p=-1.0e-03": ("#d1495b", "-")}
    for k in show:
        if k in results:
            cdat = results[k].curve()
            col, ls = styles[k]
            ax.plot(cdat[:, 0] * 1e6, cdat[:, 1] / 1e3, ls, color=col, lw=1.6, label=k)
    ax.set_xlabel("top displacement (um)"); ax.set_ylabel("force (kN per m thickness)")
    ax.legend(frameon=False); ax.set_title("Same temperature history; only the field strain differs")
    fig.savefig(out / "fig2_force_displacement.png", dpi=180)
    plt.close(fig)

    # Figure 3: sensitivity of crack-growth load to the field-specific eigenstrain
    pts = sorted((float(k.split("=")[1]), r.peak_force) for k, r in results.items() if k.startswith("field"))
    f_twin = results["thermal twin"].peak_force
    fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
    x = np.array([0.0] + [p for p, _ in pts]); y = np.array([0.0] + [100 * (f / f_twin - 1) for _, f in pts])
    o = np.argsort(x)
    ax.axhline(0, color="#bbbbbb", lw=0.8); ax.axvline(0, color="#bbbbbb", lw=0.8)
    ax.plot(x[o] * 1e3, y[o], "o", color="#2a6fdb", ms=6)
    ax.set_xlabel("peak field-specific eigenstrain near fibre end (x1e-3)")
    ax.set_ylabel("change in crack-growth load vs thermal twin (%)")
    ax.set_title("Field strain near a fibre end vs crack-growth load")
    fig.savefig(out / "fig3_sensitivity.png", dpi=180)
    plt.close(fig)

    # Figure 4: damage maps
    keys = [k for k in ["thermal twin", "field p=+1.0e-03", "field p=-1.0e-03"] if k in results]
    fig, ax = plt.subplots(1, len(keys), figsize=(3.0 * len(keys), 3.0), constrained_layout=True)
    for a, k in zip(np.atleast_1d(ax), keys):
        a.tripcolor(tri, results[k].d, cmap="Greys", vmin=0, vmax=1, shading="gouraud")
        a.tripcolor(tri, facecolors=np.where(fibre, 1.0, np.nan), cmap="Blues", vmin=0, vmax=1.2)
        a.set_aspect("equal"); a.set_title(k); a.set_xticks([]); a.set_yticks([])
    fig.savefig(out / "fig4_damage.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="MICRO-FRACT prototype demo")
    ap.add_argument("--nx", type=int, default=80)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="examples/demo_output")
    args = ap.parse_args()
    print(json.dumps(run(args.nx, args.out, args.quick), indent=2))
