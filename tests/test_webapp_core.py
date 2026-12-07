"""The web explorer's JavaScript core (microfract/webapp/core.js) must reproduce the Python package.

Runs core.js under Node.js and compares every ported function with its Python original.
Skipped when Node.js is not installed.
"""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from microfract_em.sources import multimode_cavity_field, te10_field, absorbed_limit_field
from microfract_em.fibre_line import line_model, breakdown_fields, fef, line_lambda, interface_stress_per_kelvin, steady_rise_isolated
from microfract_em.layered_wave import solve, ply_stack, depth_fraction
from microfract_proc.polymer_dielectric import (ZONG_JEFFAMINE, davidson_cole, field_strain_bounds, maxwell_garnett, cte_bounds)
from microfract_proc.cure_1d import CureLaminate
from microfract_bridge.mechanics import ModulusLaw

CORE = Path(__file__).resolve().parents[1] / "microfract" / "webapp" / "core.js"
NODE = shutil.which("node")
pytestmark = pytest.mark.skipif(NODE is None, reason="Node.js not installed")

JS = r"""
const M = require(process.argv[2]);
const o = {};
o.cav = M.multimodeCavityField(440);
o.te10 = M.te10Field(1000, 2.45e9, 0.08636, 0.04318);
o.abs = M.absorbedLimitField(3000, 2.45e9, 0.0425);
o.dc = M.davidsonCole(M.ZONG_JEFFAMINE[0], 2.45e9, 353.15);
o.fsb = M.fieldStrainBounds(1664.5, 4.25, 3.2e9);
const C = M.C;
const mg = M.maxwellGarnett(C.cx(4.25, -0.0425), C.cx(70, -8.4), 0.034);
o.mg = [mg.eff.re, mg.eff.im, C.cabs(mg.factor)];
o.cte = M.cteBounds(75e-6, 1e-6, 3.0e9 / 0.9, 100e9, 3.0e9 / 2.7, 0.034);
o.fef = [3, 50, 429, 3000, 8000].map(M.fef);
o.lam = [3, 50, 429, 3000, 8000].map(M.lineLambda);
o.line = [[20e-6, 4.25, 0.0425], [1.5e-3, 4.25, 0.0425], [3e-3, 4.25, 0.0425], [10e-3, 3.18, 0.0036], [5e-3, 6.88, 1.097]].map(
  ([l, e1, e2]) => { const r = M.lineModel(l, 2.45e9, e1, e2); return [r.ratio, r.F, r.E_end, r.decay_length, r.P_W]; });
o.bd = M.breakdownFields(3e-3, 2.45e9, 4.25, 0.0425, 1.77e7);
o.isp = M.interfaceStressPerKelvin(3.2e9, 0.35, 75e-6);
o.rise = M.steadyRiseIsolated(1e-3, 3e-3, 0.2);
o.mod = M.modulusLaw(330, 3.2e9, 3.2e7, 318.15, 10);
o.lw = [["y", 0], ["x", 0], ["x", 1]].map(([pol, cp]) => {
  const lay = Array.from({ length: 24 }, (_, i) => (cp && i % 2 ? 90 : 0));
  const r = M.solveLayers(M.plyStack(lay, 0.25e-3, pol, 1e4, 73), 2.45e9); return [r.R, r.T, r.A, M.depthFraction(r)]; });
const prof = M.microwaveProfile({ thickness: 6e-3 });
const cr = M.cureRun({ thickness: 6e-3 }, 1e6, "oven", { dt: 2 });
const mw = M.cureRun({ thickness: 6e-3 }, 1e6, "mw", { dt: 2, qProfile: prof });
o.cure = [cr.centre_peak_c, cr.face_peak_c, cr.min_cure, mw.centre_peak_c, mw.max_gradient_k, mw.centre_cure];
o.prof = prof;
console.log(JSON.stringify(o));
"""


@pytest.fixture(scope="module")
def js(tmp_path_factory):
    script = tmp_path_factory.mktemp("js") / "check.js"
    script.write_text(JS)
    out = subprocess.run([NODE, str(script), str(CORE)], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def close(a, b, rtol=1e-9):
    np.testing.assert_allclose(np.asarray(a, float), np.asarray(b, float), rtol=rtol)


def test_sources(js):
    close(js["cav"], multimode_cavity_field(440))
    close(js["te10"], te10_field(1000, 2.45e9, 0.08636, 0.04318))
    close(js["abs"], absorbed_limit_field(3000, 2.45e9, 0.0425))


def test_polymer(js):
    close([js["dc"]["epsReal"], js["dc"]["epsLoss"]], davidson_cole(ZONG_JEFFAMINE[0], 2.45e9, 353.15))
    b = field_strain_bounds(1664.5, 4.25, 3.2e9)
    close([js["fsb"][k] for k in ("maxwell_strain", "orientational_order", "bond_work_kT")], [b[k] for k in ("maxwell_strain", "orientational_order", "bond_work_kT")])


def test_batio3(js):
    eff, fac = maxwell_garnett(4.25 - 0.0425j, 70 - 8.4j, 0.034)
    close(js["mg"], [eff.real, eff.imag, abs(fac)])
    t, k = cte_bounds(75e-6, 1e-6, 3.0e9 / 0.9, 100e9, 3.0e9 / 2.7, 0.034)
    close([js["cte"]["turner"], js["cte"]["kerner"]], [t, k])


def test_fibre(js):
    ha = [3, 50, 429, 3000, 8000]
    close(js["fef"], fef(ha)); close(js["lam"], line_lambda(ha))
    cases = [(20e-6, 4.25, 0.0425), (1.5e-3, 4.25, 0.0425), (3e-3, 4.25, 0.0425), (10e-3, 3.18, 0.0036), (5e-3, 6.88, 1.097)]
    for got, (l, e1, e2) in zip(js["line"], cases):
        r = line_model(l, 2.45e9, e1, e2)
        close(got, [r["ratio"], r["F"], r["E_end"], r["decay_length"], r["P_W"]], rtol=1e-8)
    b = breakdown_fields(3e-3, 2.45e9, 4.25, 0.0425, 1.77e7)
    close([js["bd"][k] for k in ("air", "matrix", "paschen")], [b[k] for k in ("air", "matrix", "paschen")], rtol=1e-4)
    close(js["isp"], interface_stress_per_kelvin(3.2e9, 0.35, 75e-6))
    close(js["rise"], steady_rise_isolated(1e-3, 3e-3, 0.2))
    close(js["mod"], ModulusLaw(3.2e9, 3.2e7, 318.15, 10.0)(330))


def test_laminate(js):
    for got, (pol, cp) in zip(js["lw"], [("y", 0), ("x", 0), ("x", 1)]):
        lay = [90 if cp and i % 2 else 0 for i in range(24)]
        r = solve(ply_stack(lay, 0.25e-3, pol, 1e4, 73.0), 2.45e9)
        close(got, [r["R"], r["T"], r["A"], depth_fraction(r)], rtol=1e-7)


def test_cure(js):
    lam = CureLaminate(6e-3)
    z = lam.grid()
    rx = solve(ply_stack([0] * 24, 0.25e-3, "x", 1e4, 73.0), 2.45e9)
    ry = solve(ply_stack([0] * 24, 0.25e-3, "y", 1e4, 73.0), 2.45e9)
    q1 = np.interp(z, rx["z"], 0.5 * (rx["q"] + ry["q"]))
    lam.q_profile = q1 + q1[::-1]
    close(js["prof"], lam.q_profile, rtol=1e-7)
    o = CureLaminate(6e-3).run(1e6, "oven", dt=2)
    m = lam.run(1e6, "mw", dt=2)
    close(js["cure"], [o["centre_peak_c"], o["face_peak_c"], o["min_cure"], m["centre_peak_c"], m["max_gradient_k"], m["centre_cure"]], rtol=1e-6)
