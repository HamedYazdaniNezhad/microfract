"""Reproduce every number and table in the paper (figures: reproduce/make_figures.py).

    python -m reproduce.run_all --out paper_outputs            # stages 1-4 except phase field (~2 min)
    python -m reproduce.run_all --out paper_outputs --phasefield  # adds the 21 phase-field runs (~10 min)

All inputs are published values listed in reproduce/inputs.py with their sources.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from microfract_em import (Fibre, breakdown_fields, depth_fraction, fibre_end_table, hemi_ellipsoid, hemi_ellipsoid_exact,
                           interface_stress_per_kelvin, line_model, ply_stack, solve, te10_field, multimode_cavity_field,
                           absorbed_limit_field, apex_fef, bem_solve)
from microfract_em.sources import WAVEGUIDES
from microfract_proc.cure_1d import CureLaminate, calibrate_rate, mixture_properties
from microfract_proc.polymer_dielectric import (ZONG_DDS, ZONG_JEFFAMINE, cte_bounds, davidson_cole, field_strain_bounds,
                                                maxwell_garnett)
from reproduce import inputs as I


def stage0_sources(out):
    rows = [("oven (Li 2022)", 2.45e9, p, multimode_cavity_field(p)) for p in (100, 440)]
    for f, (name, a, b) in WAVEGUIDES.items():
        rows += [(f"{name} TE10", f, p, te10_field(p, f, a, b)) for p in (1e3, 3e3, 60e3)]
    df = pd.DataFrame(rows, columns=["source", "f_Hz", "P_W", "E_peak_V_per_m"])
    df.to_csv(out / "stage0_fields.csv", index=False)
    return df


def stage1_neat(out):
    rows = []
    for name, m in I.POLYMERS.items():
        for p in (100, 440, 1e3, 3e3, 6e3, 60e3):
            for label, e in (("multimode", multimode_cavity_field(p)), ("absorbed-limit", absorbed_limit_field(p, 2.45e9, m["eps_loss"]))):
                b = field_strain_bounds(e, m["eps_real"], m["E"])
                q = 0.5 * 2 * np.pi * 2.45e9 * 8.8541878128e-12 * m["eps_loss"] * e ** 2
                rows.append(dict(material=name, P_W=p, field_model=label, E=e, heating_K_per_s=q / (m["rho"] * m["cp"]), **b))
    df = pd.DataFrame(rows)
    df.to_csv(out / "stage1_neat_polymer_bounds.csv", index=False)
    fbg = pd.DataFrame(I.FBG_NEAT, columns=["P_W", "dT_C", "measured_ue"])
    fbg["thermal_pred_ue"] = I.CTE_EPOXY * 1e6 * fbg.dT_C
    fbg["ratio"] = fbg.measured_ue / fbg.thermal_pred_ue
    fbg.to_csv(out / "stage1_fbg_neat_epoxy.csv", index=False)
    diel = [dict(system=s, cure=r[0], T_C=t - 273.15, f_GHz=f / 1e9, eps_real=davidson_cole(r, f, t)[0], eps_loss=davidson_cole(r, f, t)[1])
            for s, tab in (("DGEBA/Jeffamine", ZONG_JEFFAMINE), ("DGEBA/DDS", ZONG_DDS)) for r in tab
            for t in (298.15, 323.15, 353.15, 393.15) for f in (0.915e9, 2.45e9, 5.8e9, 18e9)]
    pd.DataFrame(diel).to_csv(out / "stage1_epoxy_dielectric.csv", index=False)
    return df, fbg


def stage2_batio3(out):
    phi = (0.15 / 5850) / (0.15 / 5850 + 0.85 / 1150)
    eps_m = 4.25 * (1 - 0.01j)
    rows = []
    for label, eps_p in (("eps_p 70", 70 * (1 - 0.12j)), ("eps_p 1000", 1000 * (1 - 0.1j))):
        eff, fac = maxwell_garnett(eps_m, eps_p, phi)
        for p, e in (("100 W", multimode_cavity_field(100)), ("440 W", multimode_cavity_field(440)), ("breakdown", 3e6)):
            e_in = abs(fac) * e
            pol = 8.8541878128e-12 * (abs(eps_p) - 1) * e_in
            rows.append(dict(case=label, field=p, internal_field_factor=abs(fac), piezo_amp=190e-12 * e_in,
                             electrostrictive_dc_particle=0.5 * 0.11 * pol ** 2, electrostrictive_dc_composite=phi * 0.5 * 0.11 * pol ** 2,
                             applied_field_for_switching=1e6 / abs(fac), eps_eff=eff.real))
    km, gm = 3.0e9 / (3 * (1 - 0.7)), 3.0e9 / 2.7
    turner, kerner = cte_bounds(I.CTE_EPOXY, 1e-6, km, 100e9, gm, phi)
    fbg = pd.DataFrame(I.FBG_BATIO3, columns=["P_W", "dT_C", "measured_ue"])
    fbg["kerner_ue"], fbg["turner_ue"] = kerner * 1e6 * fbg.dT_C, turner * 1e6 * fbg.dT_C
    pd.DataFrame(rows).to_csv(out / "stage2_batio3_coupling.csv", index=False)
    fbg.to_csv(out / "stage2_fbg_batio3.csv", index=False)
    return phi, turner, kerner


def stage3_fibre(out):
    ver = []
    for hb in (1.0, 10.0, 30.0):
        c, t = hemi_ellipsoid(hb, 1.0, 300 if hb == 1 else 800)
        _, rc, zc, s = bem_solve(c, t)
        ver.append(dict(h_over_b=hb, exact=3.0 if hb == 1 else hemi_ellipsoid_exact(hb, 1.0), bem=apex_fef(rc, zc, s, hb)))
    pd.DataFrame(ver).to_csv(out / "stage3_bem_verification.csv", index=False)
    tab = fibre_end_table()
    pd.DataFrame(tab, columns=["h_over_a", "FEF", "alpha", "Lambda"]).to_csv(out / "stage3_fef_table.csv", index=False)
    rows = []
    for f in (0.915e9, 2.45e9, 5.8e9):
        for name, m in I.MATRICES_EM.items():
            for l in np.logspace(np.log10(10e-6), np.log10(50e-3), 60):
                r = line_model(l, f, m["eps_real"], m["eps_loss"], 1e3)
                rows.append(dict(f_GHz=f / 1e9, matrix=name, half_length_m=l, **{k: v for k, v in r.items() if k != "gamma"}))
    pd.DataFrame(rows).to_csv(out / "stage3_line_model_E0_1kVm.csv", index=False)
    thr = [dict(material=n, half_length_mm=l * 1e3, **breakdown_fields(l, 2.45e9, m["eps_real"], m["eps_loss"], m["E_bd"]))
           for n, m in I.MATRICES_EM.items() if "uncured" not in n for l in np.logspace(np.log10(20e-6), np.log10(50e-3), 60)]
    pd.DataFrame(thr).to_csv(out / "stage3_breakdown_thresholds.csv", index=False)
    stress = {n: interface_stress_per_kelvin(m["E"], m["nu"], m["alpha"]) / 1e6 for n, m in I.POLYMERS.items() if m["alpha"]}
    (out / "stage3_interface_stress_MPa_per_K.json").write_text(json.dumps(stress, indent=1))


def stage4_laminate(out):
    rows, prof = [], {}
    for f in (0.915e9, 2.45e9, 5.8e9):
        for lay_name, lay in (("UD", [0] * 24), ("cross-ply", [0, 90] * 12)):
            for pol in ("x", "y"):
                r = solve(ply_stack(lay, 0.25e-3, pol, I.SIGMA_L, I.SIGMA_T), f)
                rows.append(dict(f_GHz=f / 1e9, layup=lay_name, pol=pol, R=r["R"], T=r["T"], A=r["A"], d90_mm=depth_fraction(r) * 1e3))
    pd.DataFrame(rows).to_csv(out / "stage4_plane_wave.csv", index=False)
    vf_rows = []
    for vf in np.round(np.arange(0.50, 0.7001, 0.02), 3):
        for st in (30.0, I.SIGMA_T, 200.0):
            for pol in ("x", "y"):
                r = solve(ply_stack([0] * 24, 0.25e-3, pol, I.SIGMA_L * vf / I.VF_SIGMA, st), 2.45e9)
                vf_rows.append(dict(Vf=vf, sigma_T=st, pol=pol, R=r["R"], A=r["A"], d90_mm=depth_fraction(r) * 1e3))
    pd.DataFrame(vf_rows).to_csv(out / "stage4_vf_sensitivity.csv", index=False)
    cure = []
    lam6 = CureLaminate(6e-3)
    a1 = calibrate_rate(lam6, I.ESPOSITO_CENTRE_6MM)
    for t_mm in (6, 17, 25):
        lam = CureLaminate(t_mm * 1e-3)
        cure.append(dict(thickness_mm=t_mm, heating="oven", props="nominal", **lam.run(a1, "oven")))
        z = lam.grid()
        rx = solve(ply_stack([0] * int(round(t_mm / 0.25)), 0.25e-3, "x", I.SIGMA_L, I.SIGMA_T), 2.45e9)
        ry = solve(ply_stack([0] * int(round(t_mm / 0.25)), 0.25e-3, "y", I.SIGMA_L, I.SIGMA_T), 2.45e9)
        q1 = np.interp(z, rx["z"], 0.5 * (rx["q"] + ry["q"]))
        lam.q_profile = q1 + q1[::-1]
        cure.append(dict(thickness_mm=t_mm, heating="2.45 GHz", props="nominal", **lam.run(a1, "mw")))
    for vf in (0.55, 0.574, 0.60, 0.65):
        wr, rho, cp, kz = mixture_properties(vf)
        kz *= 0.6 / mixture_properties(0.60)[3]
        a1v = calibrate_rate(CureLaminate(6e-3, rho=rho, cp=cp, kz=kz, resin_wt=wr), I.ESPOSITO_CENTRE_6MM)
        for t_mm in (17, 25):
            lam = CureLaminate(t_mm * 1e-3, rho=rho, cp=cp, kz=kz, resin_wt=wr)
            cure.append(dict(thickness_mm=t_mm, heating="oven", props=f"Vf {vf}", **lam.run(a1v, "oven")))
    pd.DataFrame(cure).to_csv(out / "stage4_thick_laminate_cure.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="paper_outputs")
    ap.add_argument("--phasefield", action="store_true")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for fn in (stage0_sources, stage1_neat, stage2_batio3, stage3_fibre, stage4_laminate):
        print("running", fn.__name__, flush=True)
        fn(out)
    if a.phasefield:
        from reproduce.phasefield_interface import run as run_pf
        run_pf(out)
    print("outputs in", out)


if __name__ == "__main__":
    main()
