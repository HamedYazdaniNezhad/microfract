"""Re-analysis of raw fibre-Bragg-grating (FBG) interrogator logs from microwave-heated beams.

Reproduces the grating section of the article (Fig. 6 and the numbers quoted with it):

* strain and temperature from raw Bragg wavelengths, as in the original work
  (k = 0.78; fibre thermal response 8 microstrain per K, so alpha_delta = 0.78 * 8e-6 /K);
* field switch-on / switch-off times from hinge fits to the hottest temperature grating;
* the strain step at each field edge (hinge-plus-step least squares, edge time scanned +-0.3 s);
* abrupt events (> 60 microstrain between adjacent 50 ms windows, < 0.5 K temperature change),
  classed as a 'split peak' when the raw reading crosses its mid-level >= 6 times within +-0.3 s.

Input: tab-separated interrogator logs with five header lines, then columns
time, T1, T2, T3, S1, S2, S3 (7 columns) or the 10/11-column layout
Ch01Gr01-05, Ch02Gr01-05 (temperature gratings on channel 1, strain gratings on channel 2).
A spreadsheet export can be converted to that layout with ``xlsx_to_array``.

Usage::

    python -m fbg.reanalysis LOG [LOG ...] --exposure 30 [30 ...] --out fbg_out
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.signal import find_peaks

K_STRAIN = 0.78                      # 1 - p_e, effective photo-elastic factor
ALPHA_DELTA = 0.78 * 8e-6            # fibre thermal response, 8 microstrain per K (manufacturer)
FS = 2500.0                          # interrogator sampling rate, Hz


# ----------------------------------------------------------------------------- reading
def read_log(path: str | Path) -> np.ndarray:
    """Return an (n, 7) array: time, T1, T2, T3, S1, S2, S3 (wavelengths in nm)."""
    with open(path) as h:
        lines = [h.readline() for _ in range(7)]
    ncol = len(lines[6].rstrip("\n").split("\t"))
    cols = list(range(7)) if ncol <= 8 else [0, 1, 2, 3, 6, 7, 8]
    return pd.read_csv(path, sep="\t", skiprows=5, header=None, usecols=cols, dtype=float).values


def xlsx_to_array(path: str | Path) -> np.ndarray:
    """Spreadsheet export (time, then wavelength / change pairs for T1-T3, S1-S3)."""
    from openpyxl import load_workbook
    ws = load_workbook(path, read_only=True, data_only=True).worksheets[0]
    rows = [r[:12] for i, r in enumerate(ws.iter_rows(values_only=True)) if i >= 5]
    return np.array([[r[i] if r[i] is not None else np.nan for i in (0, 1, 3, 5, 7, 9, 11)] for r in rows], float)


def to_physical(raw: np.ndarray, base_s: float = 4.0):
    """Time (s), temperature rise (K, 3 gratings) and strain (microstrain, 3 gratings)."""
    t = raw[:, 0] - raw[0, 0]
    W = raw[:, 1:].copy()
    W[(W < 1500) | (W > 1600)] = np.nan
    W = pd.DataFrame(W).interpolate(limit_direction="both").values
    base = np.median(W[: int(base_s * FS)], 0)
    rel = W / base - 1
    dT = rel[:, :3] / ALPHA_DELTA
    eps = (rel[:, 3:] - ALPHA_DELTA * dT) / K_STRAIN * 1e6
    return t, dT, eps


def blocks(x: np.ndarray, n: int) -> np.ndarray:
    m = len(x) // n
    return np.median(x[: m * n].reshape(m, n, *x.shape[1:]), axis=1)


# ----------------------------------------------------------------------------- field edges
def _hinge(t, y, t0s):
    best = None
    for t0 in t0s:
        X = np.c_[np.ones_like(t), t - t0, np.maximum(0, t - t0)]
        c, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = float(np.sum((X @ c - y) ** 2))
        if best is None or r < best[0]:
            best = (r, t0)
    return best[1]


def _step(t, y, t0):
    X = np.c_[np.ones_like(t), t - t0, np.maximum(0, t - t0), (t >= t0).astype(float)]
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ c
    cov = r.var(ddof=4) * np.linalg.inv(X.T @ X)
    return float(c[3]), float(np.sqrt(cov[3, 3]))


def field_edges(t, dT, exposure_s):
    """Switch-on and switch-off times from hinge fits on the hottest temperature grating."""
    t10, T10 = blocks(t, 250), blocks(dT, 250)
    j = int(np.nanargmax(np.nanmax(T10, 0)))
    rate = np.gradient(uniform_filter1d(T10[:, j], 20), t10)
    ta = t10[np.argmax(rate > max(0.05, 0.2 * np.nanmax(rate)))]
    t5, T5 = blocks(t, 50), blocks(dT, 50)
    w = (t5 > ta - 8) & (t5 < ta + 4)
    ton = _hinge(t5[w], T5[w, j], np.arange(ta - 6, ta + 2, 0.02))
    w = (t5 > ton + exposure_s - 6) & (t5 < ton + exposure_s + 6)
    toff = _hinge(t5[w], T5[w, j], np.arange(ton + exposure_s - 4, ton + exposure_s + 4, 0.02))
    return float(ton), float(toff), j


def edge_steps(t, eps, ton, toff):
    t5, E5 = blocks(t, 50), blocks(eps, 50)
    out = []
    for edge, te in (("on", ton), ("off", toff)):
        for c in range(3):
            w = (t5 > te - 3) & (t5 < te + 3)
            d, se = _step(t5[w], E5[w, c], te)
            scan = []
            for dt0 in np.arange(-0.3, 0.301, 0.02):
                w2 = (t5 > te + dt0 - 3) & (t5 < te + dt0 + 3)
                scan.append(abs(_step(t5[w2], E5[w2, c], te + dt0)[0]))
            out.append(dict(edge=edge, t_edge=te, grating=c + 1, step_ue=d, se_ue=se, max_abs_step_scan_ue=max(scan)))
    return out


# ----------------------------------------------------------------------------- events
def events(t, dT, eps, ton=None, toff=None, jump_ue=60.0, dT_max=0.5, w=125):
    ef = median_filter(eps, size=(21, 1))
    Tf = median_filter(dT, size=(21, 1))
    cs = np.vstack([np.zeros((1, 3)), np.cumsum(ef, 0)])
    cT = np.vstack([np.zeros((1, 3)), np.cumsum(Tf, 0)])
    n = len(ef)
    ii = np.arange(w, n - w)
    out = []
    for c in range(3):
        J = (cs[ii + w, c] - cs[ii, c]) / w - (cs[ii, c] - cs[ii - w, c]) / w
        JT = (cT[ii + w, c] - cT[ii, c]) / w - (cT[ii, c] - cT[ii - w, c]) / w
        pk, _ = find_peaks(np.abs(J), height=jump_ue, distance=int(0.5 * FS))
        for p in pk:
            if abs(JT[p]) > dT_max:
                continue
            k = ii[p]
            a, b = max(k - 750, 0), min(k + 750, n)
            pre = np.median(ef[max(k - 750, 0): k - 125, c])
            post = np.median(ef[k + 125: k + 750, c])
            seg = median_filter(eps[a:b, c], 5) - 0.5 * (pre + post)
            cross = int(np.sum(np.diff(np.sign(seg)) != 0))
            on = None if ton is None else bool(ton <= t[k] <= toff + 2)
            out.append(dict(grating=c + 1, t=float(t[k]), jump_ue=float(post - pre), crossings=cross,
                            signature="split peak" if cross >= 6 else "single step",
                            dT_local_K=float(np.median(Tf[max(k - 125, 0): k + 125, c])), during_field=on))
    return out


# ----------------------------------------------------------------------------- field estimate
def field_from_heating(rate_K_s, rho=1331.0, cp=1085.0, eps2=(0.04, 0.2), f=2.45e9):
    """RMS field (V/m) from an initial heating rate, neglecting losses: rho cp dT/dt = w eps0 eps'' E^2."""
    we0 = 2 * np.pi * f * 8.854e-12
    return {e: float(np.sqrt(rho * cp * rate_K_s / (we0 * e))) for e in eps2}


def run(logs, exposures, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    allsteps, allev, summ = [], [], {}
    for log, dur in zip(logs, exposures):
        raw = xlsx_to_array(log) if str(log).endswith(".xlsx") else read_log(log)
        t, dT, eps = to_physical(raw)
        ton, toff, j = field_edges(t, dT, dur)
        st = edge_steps(t, eps, ton, toff)
        ev = events(t, dT, eps, ton, toff)
        name = Path(log).name
        for r in st:
            r["run"] = name
        for r in ev:
            r["run"] = name
        allsteps += st
        allev += ev
        summ[name] = dict(field_on_s=ton, field_off_s=toff, hottest_grating=j + 1, n_events=len(ev),
                          n_split_peak=sum(e["signature"] == "split peak" for e in ev))
    pd.DataFrame(allsteps).to_csv(out / "field_edge_steps.csv", index=False)
    pd.DataFrame(allev).to_csv(out / "events.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summ, indent=2))
    return summ


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("logs", nargs="+")
    ap.add_argument("--exposure", nargs="+", type=float, required=True, help="exposure time of each run, s")
    ap.add_argument("--out", default="fbg_out")
    a = ap.parse_args(argv)
    if len(a.exposure) != len(a.logs):
        ap.error("give one --exposure per log")
    print(json.dumps(run(a.logs, a.exposure, a.out), indent=2))


if __name__ == "__main__":
    main()
