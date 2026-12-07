"""Plain-matplotlib versions of the paper's data panels, drawn from the CSV/JSON outputs of run_all.

    python -m reproduce.make_figures --out paper_outputs
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from reproduce import inputs as I


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="paper_outputs")
    o = Path(ap.parse_args().out)
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})

    # Fig 1b: measured FBG strain vs thermal prediction
    n, b = pd.read_csv(o / "stage1_fbg_neat_epoxy.csv"), pd.read_csv(o / "stage2_fbg_batio3.csv")
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    ax[0].plot([0, 2500], [0, 2500], "k--", lw=0.7)
    ax[0].plot(n.thermal_pred_ue, n.measured_ue, "o", label="neat epoxy")
    ax[0].errorbar(b.kerner_ue, b.measured_ue, xerr=[b.kerner_ue - b.turner_ue, 0 * b.kerner_ue], fmt="s", label="BaTiO3-epoxy")
    ax[0].set(xlabel="thermal prediction (ue)", ylabel="measured FBG strain (ue)", title="Fig 1b")
    ax[0].legend(frameon=False)
    # Fig 2a, 2c
    t = pd.read_csv(o / "stage3_fef_table.csv")
    ax[1].loglog(t.h_over_a, t.FEF, "o", label="BEM")
    h = np.logspace(0.5, 3.5, 50)
    ax[1].loglog(h, 1.2 * (h + 2.15) ** 0.9, "-", label="Edgcombe-Valdre fit")
    ax[1].set(xlabel="half-length / radius", ylabel="end-field enhancement", title="Fig 2a")
    ax[1].legend(frameon=False)
    th = pd.read_csv(o / "stage3_breakdown_thresholds.csv")
    for col, ls in (("air", "-"), ("matrix", "--"), ("paschen", ":")):
        d = th[th.material == "epoxy cured"]
        ax[2].loglog(d.half_length_mm, d[col], ls, label=col)
    ax[2].set(xlabel="fibre half-length (mm)", ylabel="applied field (V/m)", title="Fig 2c")
    ax[2].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(o / "fig1b_fig2_panels.png", dpi=300)
    plt.close(fig)

    # Fig 3a (if the phase-field stage was run) and Fig 4
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    pf = o / "stage3_phasefield_load_change_pct.json"
    if pf.exists():
        tab = pd.DataFrame(json.loads(pf.read_text())).drop(index="reference")
        tab.plot.barh(ax=ax[0], legend=True)
        ax[0].axvspan(-2, 2, color="0.9")
        ax[0].set(xlabel="change in crack-growth load (%)", title="Fig 3a")
    w = pd.read_csv(o / "stage4_vf_sensitivity.csv")
    for pol, st in (("x", I.SIGMA_T), ("y", I.SIGMA_T), ("y", 30.0), ("y", 200.0)):
        d = w[(w.pol == pol) & (w.sigma_T == st)]
        ax[1].semilogy(d.Vf * 100, d.d90_mm, label=f"{'along' if pol == 'x' else 'across'} fibres, sigma_T {st:g}")
    ax[1].set(xlabel="mean Vf (%)", ylabel="90 % absorption depth (mm)", title="Fig 4c")
    ax[1].legend(frameon=False, fontsize=6)
    c = pd.read_csv(o / "stage4_thick_laminate_cure.csv")
    for (heat, props), d in c.groupby(["heating", "props"]):
        ax[2].plot(d.thickness_mm, d.centre_peak_c, "o-", label=f"{heat}, {props}")
    ax[2].plot([6, 25], [I.ESPOSITO_CENTRE_6MM, I.ESPOSITO_CENTRE_25MM], "ks", mfc="w", label="Esposito et al.")
    ax[2].set(xlabel="thickness (mm)", ylabel="peak centre temperature (C)", title="Fig 4d")
    ax[2].legend(frameon=False, fontsize=5)
    fig.tight_layout()
    fig.savefig(o / "fig3a_fig4_panels.png", dpi=300)
    plt.close(fig)
    print("figures in", o)


if __name__ == "__main__":
    main()
