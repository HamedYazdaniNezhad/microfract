"""MICRO-FRACT Tier 1: build the thermal-twin heat schedule from a field-on run.

Reads the time series written by in.nemd_field.lmp (column 'Pmeas', energy per
time absorbed by the measured region, eV/fs) and writes a LAMMPS include file
of piecewise-constant `fix heat` segments that inject the same energy into the
same region with no field present.

Default segment length is half a field period: the instantaneous absorbed
power oscillates at twice the drive frequency, so half-period averages equal
the cycle-averaged power exactly while still tracking slow drifts (heating,
changing loss as the material warms).

    python make_thermal_twin.py nemd_r01.dat --fghz 2.45 --dt 1.0 --out twin_schedule_r01.lmp
"""
from __future__ import annotations

import argparse

import numpy as np

EV_TO_KCALMOL = 23.060548  # 1 eV = 23.06 kcal/mol (LAMMPS "real" energy unit)

# column order written by in.nemd_field.lmp
COLS = ["step", "Ez", "Jx", "Jy", "Jz", "Jmeas_z", "Tmeas", "Tbath",
        "Pall", "Pmeas", "Lx", "Ly", "Lz", "Vol"]


def schedule(step: np.ndarray, pmeas_ev_fs: np.ndarray, seg_steps: int, group: str = "meas") -> str:
    """Return LAMMPS commands for the piecewise heat schedule."""
    step = np.asarray(step, int)
    p = np.asarray(pmeas_ev_fs, float)
    start, end = int(step[0]), int(step[-1])
    lines = [f"# thermal-twin schedule: {len(range(start, end, seg_steps))} segments of {seg_steps} steps",
             f"# total injected energy = {p.mean() * (end - start):.6e} eV x dt(fs) (check against field-on run)"]
    for s0 in range(start, end, seg_steps):
        s1 = min(s0 + seg_steps, end)
        mask = (step >= s0) & (step < s1)
        if not mask.any():
            continue
        eflux = float(p[mask].mean()) * EV_TO_KCALMOL      # kcal/mol/fs
        lines += [f"fix twinheat {group} heat 1 {eflux:.8e}",
                  f"run {s1 - s0}",
                  "unfix twinheat"]
    return "\n".join(lines) + "\n"


def _main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("nemd_file")
    ap.add_argument("--fghz", type=float, default=2.45)
    ap.add_argument("--dt", type=float, default=1.0, help="MD timestep, fs")
    ap.add_argument("--seg-frac", type=float, default=0.5, help="segment length as a fraction of the field period")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    d = np.loadtxt(args.nemd_file, comments="#")
    period_steps = 1.0e6 / args.fghz / args.dt
    seg = max(1, int(round(args.seg_frac * period_steps)))
    text = schedule(d[:, COLS.index("step")], d[:, COLS.index("Pmeas")], seg)
    with open(args.out, "w") as fh:
        fh.write(text)
    print(f"wrote {args.out} ({text.count('run ')} segments of {seg} steps)")


if __name__ == "__main__":
    _main()
