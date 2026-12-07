"""Synthetic checks of the grating re-analysis: known field edges, a known step and a split-peak episode."""
import numpy as np

from fbg.reanalysis import (ALPHA_DELTA, FS, K_STRAIN, edge_steps, events, field_edges,
                            field_from_heating, to_physical)


def _synthetic(step_ue=0.0, split=False, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(0, 80, 1 / FS)
    ton, toff = 10.0, 40.0
    q = np.array([0.6, 0.4, 0.9])                                    # K/s at the three gratings
    dT = np.clip(t[:, None] - ton, 0, toff - ton) * q
    dT = dT - np.clip(t[:, None] - toff, 0, None) * 0.02             # slow cooling
    eps = 60.0 * dT                                                  # microstrain, CTE 60
    eps[:, 0] += step_ue * ((t >= ton) & (t < toff))                 # field-following strain on grating 1
    lam0 = np.array([1537.0, 1534.0, 1532.0, 1537.0, 1534.0, 1532.0])
    T_rel = ALPHA_DELTA * dT
    S_rel = K_STRAIN * eps * 1e-6 + ALPHA_DELTA * dT
    W = lam0 * (1 + np.c_[T_rel, S_rel]) + rng.normal(0, 2e-4, (len(t), 6))
    if split:                                                        # grating 2 flips 1 nm down for 2 s
        m = (t > 25) & (t < 27)
        flip = m & (rng.random(len(t)) < 0.5)
        W[flip, 4] -= 1.0
    return np.c_[t, W], ton, toff


def test_edges_and_no_step():
    raw, ton, toff = _synthetic()
    t, dT, eps = to_physical(raw)
    a, b, _ = field_edges(t, dT, 30.0)
    assert abs(a - ton) < 0.1 and abs(b - toff) < 0.1
    st = edge_steps(t, eps, a, b)
    assert max(abs(r["step_ue"]) for r in st) < 3.0


def test_step_recovered():
    raw, ton, toff = _synthetic(step_ue=25.0)
    t, dT, eps = to_physical(raw)
    a, b, _ = field_edges(t, dT, 30.0)
    st = {(r["edge"], r["grating"]): r["step_ue"] for r in edge_steps(t, eps, a, b)}
    assert abs(st[("on", 1)] - 25.0) < 4.0 and abs(st[("off", 1)] + 25.0) < 4.0


def test_split_peak_classified():
    raw, ton, toff = _synthetic(split=True)
    t, dT, eps = to_physical(raw)
    ev = [e for e in events(t, dT, eps) if e["grating"] == 2 and 24 < e["t"] < 28]
    assert ev and all(e["signature"] == "split peak" for e in ev)


def test_field_from_heating():
    E = field_from_heating(1.6)
    assert 9e3 < E[0.2] < 1e4 and 2.0e4 < E[0.04] < 2.2e4
