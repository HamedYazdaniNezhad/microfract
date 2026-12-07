/*
 * MICRO-FRACT core: browser/Node implementation of the closed-form and fast numerical models of the
 * MICRO-FRACT Python package (same equations, same default inputs). Each function mirrors the Python
 * function named in its comment; tests/test_webapp_core.py checks them against each other.
 * Licence: Apache-2.0.
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.MF = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  // ------------------------------------------------------------------ constants (CODATA 2018)
  const EPS0 = 8.8541878128e-12, MU0 = 4e-7 * Math.PI, C0 = 2.99792458e8, Z0 = 376.73;
  const ETA0 = Math.sqrt(MU0 / EPS0), KB = 1.380649e-23, DEBYE = 3.33564e-30, RGAS = 8.314462618;

  // ------------------------------------------------------------------ complex numbers
  const cx = (re, im = 0) => ({ re, im });
  const cadd = (a, b) => cx(a.re + b.re, a.im + b.im);
  const csub = (a, b) => cx(a.re - b.re, a.im - b.im);
  const cmul = (a, b) => cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
  const cdiv = (a, b) => { const d = b.re * b.re + b.im * b.im; return cx((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d); };
  const cscale = (a, s) => cx(a.re * s, a.im * s);
  const cabs = (a) => Math.hypot(a.re, a.im);
  const csqrt = (a) => { const r = cabs(a); const re = Math.sqrt((r + a.re) / 2); let im = Math.sqrt(Math.max(0, (r - a.re) / 2)); if (a.im < 0) im = -im; return cx(re, im); };
  const cexp = (a) => { const e = Math.exp(a.re); return cx(e * Math.cos(a.im), e * Math.sin(a.im)); };
  const ccosh = (a) => cscale(cadd(cexp(a), cexp(cscale(a, -1))), 0.5);
  const csinh = (a) => cscale(csub(cexp(a), cexp(cscale(a, -1))), 0.5);
  const ctanh = (a) => {               // stable for large |Re a|
    if (a.re > 20) return cx(1, 0); if (a.re < -20) return cx(-1, 0);
    return cdiv(csinh(a), ccosh(a));
  };
  const C = { cx, cadd, csub, cmul, cdiv, cscale, cabs, csqrt, cexp, ccosh, csinh, ctanh };

  // ------------------------------------------------------------------ helpers
  const linspace = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
  const logspace = (a, b, n) => linspace(a, b, n).map((x) => Math.pow(10, x));
  function interp(x, xs, ys) {        // numpy.interp (xs ascending)
    if (x <= xs[0]) return ys[0];
    if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
    let lo = 0, hi = xs.length - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xs[m] <= x) lo = m; else hi = m; }
    return ys[lo] + (ys[hi] - ys[lo]) * (x - xs[lo]) / (xs[hi] - xs[lo]);
  }
  function polyfit1(x, y) {           // least-squares line, returns [slope, intercept]
    const n = x.length, mx = x.reduce((s, v) => s + v, 0) / n, my = y.reduce((s, v) => s + v, 0) / n;
    let sxy = 0, sxx = 0;
    for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; }
    const s = sxy / sxx; return [s, my - s * mx];
  }
  function trapz(y, x) { let s = 0; for (let i = 1; i < x.length; i++) s += 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1]); return s; }
  function brentq(f, a, b, xtol = 1e-3, maxit = 100) {   // Brent's method, as scipy.optimize.brentq
    let fa = f(a), fb = f(b);
    if (fa * fb > 0) throw new Error("root not bracketed");
    let c = a, fc = fa, d = b - a, e = d;
    for (let it = 0; it < maxit; it++) {
      if (fb * fc > 0) { c = a; fc = fa; d = b - a; e = d; }
      if (Math.abs(fc) < Math.abs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
      const tol = 2 * 2.2e-16 * Math.abs(b) + 0.5 * xtol, m = 0.5 * (c - b);
      if (Math.abs(m) <= tol || fb === 0) return b;
      if (Math.abs(e) >= tol && Math.abs(fa) > Math.abs(fb)) {
        const s = fb / fa; let p, q;
        if (a === c) { p = 2 * m * s; q = 1 - s; }
        else { const qq = fa / fc, r = fb / fc; p = s * (2 * m * qq * (qq - r) - (b - a) * (r - 1)); q = (qq - 1) * (r - 1) * (s - 1); }
        if (p > 0) q = -q; else p = -p;
        if (2 * p < Math.min(3 * m * q - Math.abs(tol * q), Math.abs(e * q))) { e = d; d = p / q; } else { d = m; e = m; }
      } else { d = m; e = m; }
      a = b; fa = fb;
      b += Math.abs(d) > tol ? d : (m > 0 ? tol : -tol);
      fb = f(b);
    }
    return b;
  }

  // ------------------------------------------------------------------ stage 0: sources (microfract_em/sources.py)
  const WAVEGUIDES = { "WR-975 (0.915 GHz)": [0.915e9, 0.24765, 0.123825], "WR-340 (2.45 GHz)": [2.45e9, 0.08636, 0.04318], "WR-159 (5.8 GHz)": [5.8e9, 0.040386, 0.020193] };
  const multimodeCavityField = (P, A = 0.354 * 0.338) => Math.sqrt(2 * P / A * Z0);
  function te10Field(P, f, a, b) {
    const fc = C0 / (2 * a); if (f <= fc) return NaN;
    const zte = Z0 / Math.sqrt(1 - (fc / f) ** 2);
    return Math.sqrt(4 * P * zte / (a * b));
  }
  const absorbedLimitField = (P, f, epsLoss, V = 1e-5, cap = 3e6) => Math.min(Math.sqrt(2 * P / V / (2 * Math.PI * f * EPS0 * epsLoss)), cap);

  // ------------------------------------------------------------------ stage 1: polymers (microfract_proc/polymer_dielectric.py)
  const ZONG_JEFFAMINE = [[0, .172, 2.92, 4.68, 69, 8.6e-21], [10, .155, 2.74, 4.81, 80, 2.6e-22], [18, .156, 2.88, 4.42, 99, 8.9e-25],
    [30, .158, 2.96, 4.04, 105, 8.7e-25], [38, .134, 2.83, 4.02, 131, 3.0e-28], [47, .150, 2.74, 3.96, 123, 2.0e-26],
    [63, .114, 2.45, 3.75, 135, 9.8e-27], [82, .112, 2.56, 3.34, 110, 2.2e-21]];
  const ZONG_DDS = [[0, .170, 3.29, 5.81, 111, 2.6e-24], [9, .151, 3.33, 5.34, 110, 1.1e-23], [14, .140, 3.30, 5.16, 113, 1.3e-23],
    [22, .133, 3.43, 4.69, 107, 3.3e-22], [37, .112, 3.11, 4.34, 119, 5.4e-23], [42, .099, 2.89, 4.30, 135, 4.4e-24],
    [46, .100, 2.89, 4.12, 135, 7.5e-24], [64, .082, 2.93, 3.31, 133, 3.4e-22], [79, .066, 2.73, 2.83, 121, 4.5e-19]];
  function davidsonCole(row, f, T) {   // eps* = eps_inf + d_eps (j w tau)^(-n), tau = A exp(Ea/RT)
    const [, n, einf, deps, ea, A] = row;
    const tau = A * Math.exp(ea * 1e3 / (RGAS * T));
    const x = 2 * Math.PI * f * tau, mag = Math.pow(x, -n);
    return { epsReal: einf + deps * mag * Math.cos(Math.PI * n / 2), epsLoss: deps * mag * Math.sin(Math.PI * n / 2), tau };
  }
  function nearestRow(table, cure) { let best = 0; table.forEach((r, i) => { if (Math.abs(r[0] - cure) < Math.abs(table[best][0] - cure)) best = i; }); return table[best]; }
  function fieldStrainBounds(E, epsReal, Y, T = 300, dipoleD = 2, bondD = 1) {
    return { maxwell_strain: EPS0 * epsReal * E * E / Y, orientational_order: (dipoleD * DEBYE * E / (KB * T)) ** 2 / 15,
      bond_work_kT: bondD * DEBYE * E / (KB * T) };
  }
  const dielectricHeating = (f, epsLoss, Epeak) => 0.5 * 2 * Math.PI * f * EPS0 * epsLoss * Epeak * Epeak;   // W/m^3
  const arrheniusFactor = (EaJmol, T, dT) => Math.exp(EaJmol / RGAS * (1 / T - 1 / (T + dT)));

  // ------------------------------------------------------------------ stage 2: BaTiO3-epoxy (polymer_dielectric.py)
  function maxwellGarnett(epsM, epsP, phi) {   // complex eps_m, eps_p
    const beta = cdiv(csub(epsP, epsM), cadd(epsP, cscale(epsM, 2)));
    const eff = cmul(epsM, cdiv(cadd(cx(1), cscale(beta, 2 * phi)), csub(cx(1), cscale(beta, phi))));
    const factor = cdiv(cscale(epsM, 3), cadd(epsP, cscale(epsM, 2)));
    return { eff, factor, beta };
  }
  function cteBounds(am, ap, km, kp, gm, phi) {
    const turner = (am * km * (1 - phi) + ap * kp * phi) / (km * (1 - phi) + kp * phi);
    const kerner = am * (1 - phi) + ap * phi + (ap - am) * phi * (1 - phi) * (kp - km) / ((1 - phi) * km + phi * kp + 3 * kp * km / (4 * gm));
    return { turner, kerner };
  }
  const volumeFraction = (wt, rhoP, rhoM) => (wt / rhoP) / (wt / rhoP + (1 - wt) / rhoM);

  // ------------------------------------------------------------------ stage 3: fibre (microfract_em/fibre_line.py)
  const BEM_TABLE = [[3, 5.2886, 154.87, 0.73028], [10, 11.796, 2825.2, 1.48263], [30, 27.657, 46971., 2.40779],
    [100, 76.336, 1.17588e6, 3.56226], [300, 201.62, 2.42451e7, 4.66476], [1000, 602.29, 7.11741e8, 5.88527],
    [3000, 1664.5, 1.61611e10, 6.99813]];
  function loglin(x, col, logY) {
    const xs = BEM_TABLE.map((r) => r[0]), ys = BEM_TABLE.map((r) => (logY ? Math.log(r[col]) : r[col]));
    const lxs = xs.map(Math.log), lx = Math.log(x);
    let y;
    if (x > xs[xs.length - 1]) { const [s, c] = polyfit1(lxs.slice(-3), ys.slice(-3)); y = s * lx + c; }
    else y = interp(lx, lxs, ys);
    return logY ? Math.exp(y) : y;
  }
  const fef = (hOverA) => loglin(hOverA, 1, true);
  const lineLambda = (hOverA) => loglin(hOverA, 3, false);
  const FIBRE_T700S = { sigma: 1 / 1.6e-5, radius: 3.5e-6 };
  function lineModel(l, f, epsReal, epsLoss, e0 = 1.0, fibre = FIBRE_T700S, n = 801) {
    const w = 2 * Math.PI * f, a = fibre.radius, lam = lineLambda(l / a);
    const epsc = cx(EPS0 * epsReal, -EPS0 * epsLoss);
    const y = cmul(cx(0, w * 2 * Math.PI / lam), epsc);
    const z = cx(1 / (fibre.sigma * Math.PI * a * a), w * MU0 * lam / (2 * Math.PI));
    const g = csqrt(cmul(z, y));
    const zz = linspace(-l, l, n), coshgl = ccosh(cscale(g, l));
    const I = zz.map((s) => cmul(cdiv(cx(e0), z), csub(cx(1), cdiv(ccosh(cscale(g, s)), coshgl))));
    const P = 0.5 * z.re * trapz(I.map((v) => cabs(v) ** 2), zz);
    const gl = cscale(g, l), F = cabs(cdiv(ctanh(gl), gl));
    const qf = P / (Math.PI * a * a * 2 * l), qm = 0.5 * w * EPS0 * epsLoss * e0 * e0;
    const FEF = fef(l / a);
    // line charge from continuity, q = -(dI/dz)/(j w), central differences as numpy.gradient
    const q = I.map((_, i) => {
      const i0 = Math.max(0, i - 1), i1 = Math.min(n - 1, i + 1);
      const d = cscale(csub(I[i1], I[i0]), 1 / (zz[i1] - zz[i0]));
      return cdiv(cscale(d, -1), cx(0, w));
    });
    return { Lambda: lam, gamma: g, F, P_W: P, q_fibre: qf, q_matrix: qm, ratio: qf / qm, FEF, E_end: FEF * F * e0,
      decay_length: 1 / g.re, z: zz, I, q, Zline: z, Yline: y };
  }
  function breakdownFields(l, f, epsReal, epsLoss, eBdMatrix, eBdAir = 3e6, vPaschen = 327.0, fibre = FIBRE_T700S) {
    const r = lineModel(l, f, epsReal, epsLoss, 1.0, fibre, 201);
    return { air: eBdAir / r.E_end, matrix: eBdMatrix / r.E_end, paschen: vPaschen / (2 * l * r.F) };
  }
  const steadyRiseIsolated = (P, l, kM, a = 3.5e-6) => P * Math.asinh(l / a) / (4 * Math.PI * kM * l);
  const interfaceStressPerKelvin = (Em, num, am, Ef = 15e9, nuf = 0.25, af = 7e-6) =>
    ((1 + num) * am - (1 + nuf) * af) / ((1 + num) / Em + (1 + nuf) * (1 - 2 * nuf) / Ef);
  // closed forms of the paper (equations 1-3)
  const chargingLength = (a, sigma, f, epsReal, lam) => a * Math.sqrt(lam * sigma / (2 * Math.PI * f * EPS0 * epsReal));
  function crossoverLength(a, sigma, f, epsReal, epsLoss) {   // fixed point with Lambda(l*/a)
    let ls = 30e-6;
    for (let i = 0; i < 20; i++) ls = a * Math.pow(15 * lineLambda(ls / a) ** 2 * sigma * epsLoss / (8 * 2 * Math.PI * f * EPS0 * epsReal ** 2), 0.25);
    return ls;
  }
  const breakdownClosedForm = (eBd, a, ld) => 2.2 * eBd * a / ld;
  const skinDepth = (sigma, f) => 1 / Math.sqrt(Math.PI * f * MU0 * sigma);

  // ------------------------------------------------------------------ Tg switch (microfract_bridge/mechanics.py ModulusLaw)
  const modulusLaw = (T, Eg, Er, Tg, w) => Er + 0.5 * (Eg - Er) * (1 - Math.tanh((T - Tg) / w));

  // ------------------------------------------------------------------ stage 4: laminate (microfract_em/layered_wave.py)
  const plyStack = (layup, t, pol, sigL, sigT) => layup.map((ang) => [(ang === 0) === (pol === "x") ? sigL : sigT, t]);
  function solveLayers(layers, f, epsReal = 12.0, sub = 1e-5) {
    const w = 2 * Math.PI * f, sl = [];
    for (const [sig, d] of layers) { const n = Math.max(1, Math.ceil(d / sub - 1e-9)); for (let i = 0; i < n; i++) sl.push([sig, d / n]); }
    const N = sl.length, eps = [], gam = [], eta = [], d = [];
    for (const [sig, dd] of sl) {
      const e = cx(epsReal, -sig / (w * EPS0));
      let g = cmul(cx(0, w), csqrt(cscale(e, MU0 * EPS0)));
      if (g.re < 0) g = cscale(g, -1);
      eps.push(e); gam.push(g); eta.push(csqrt(cdiv(cx(MU0), cscale(e, EPS0)))); d.push(dd);
    }
    const zin = new Array(N); let zl = cx(ETA0);
    for (let j = N - 1; j >= 0; j--) {
      const t = ctanh(cscale(gam[j], d[j]));
      zl = cmul(eta[j], cdiv(cadd(zl, cmul(eta[j], t)), cadd(eta[j], cmul(zl, t))));
      zin[j] = zl;
    }
    const G = cdiv(csub(zin[0], cx(ETA0)), cadd(zin[0], cx(ETA0)));
    let e = cadd(cx(1), G), zpos = 0; const q = [], zc = [];
    for (let j = 0; j < N; j++) {
      const h = cdiv(e, zin[j]);
      const a = cscale(cadd(e, cmul(eta[j], h)), 0.5), b = cscale(csub(e, cmul(eta[j], h)), 0.5);
      const half = cscale(gam[j], d[j] / 2), full = cscale(gam[j], d[j]);
      const em = cadd(cmul(a, cexp(cscale(half, -1))), cmul(b, cexp(half)));
      q.push(0.5 * w * EPS0 * (-eps[j].im) * cabs(em) ** 2 * 2 * ETA0);
      zc.push(zpos + d[j] / 2);
      e = cadd(cmul(a, cexp(cscale(full, -1))), cmul(b, cexp(full)));
      zpos += d[j];
    }
    const A = q.reduce((s, v, i) => s + v * d[i], 0);
    return { R: cabs(G) ** 2, T: cabs(e) ** 2, A, z: zc, q, dz: d };
  }
  function depthFraction(res, frac = 0.9) {
    const cum = [0], zb = [0];
    for (let i = 0; i < res.q.length; i++) { cum.push(cum[i] + res.q[i] * res.dz[i]); zb.push(zb[i] + res.dz[i]); }
    return interp(frac, cum.map((c) => c / res.A), zb);
  }

  // ------------------------------------------------------------------ stage 4: cure (microfract_proc/cure_1d.py)
  const rampHold = (t, rate = 2.0, t0 = 25.0, hold = 80.0) => Math.min(t0 + rate * t / 60, hold) + 273.15;
  const CURE_DEFAULTS = { thickness: 6e-3, rho: 1550, cp: 1100, kz: 0.6, resin_wt: 0.31, h_r: 450e3, ea: 60e3, m: 0.5, n: 1.5,
    a2r: 5.0, h_conv: 25.0, dz: 0.25e-3 };
  function cureGrid(p) { const n = Math.round(p.thickness / p.dz) + 1; return linspace(0, p.thickness, n); }
  function cureRun(pIn, a1, mode = "oven", opts = {}) {
    const p = Object.assign({}, CURE_DEFAULTS, pIn);
    const { sMax = 3e4, tEnd = 4 * 3600, dt = 1.0, qProfile = null, record = 0, rate = 2.0, hold = 80.0 } = opts;
    const cycle = (t) => rampHold(t, rate, 25.0, hold);
    const z = cureGrid(p), n = z.length, dz = z[1] - z[0];
    let temp = new Float64Array(n).fill(298.15); const al = new Float64Array(n);
    const r = p.kz / (p.rho * p.cp) * dt / dz ** 2, bi = p.h_conv * dz / p.kz;
    const lo = new Float64Array(n), di = new Float64Array(n), up = new Float64Array(n);   // tridiagonal
    for (let i = 0; i < n; i++) { di[i] = 1 + 2 * r; lo[i] = -r; up[i] = -r; }
    di[0] = di[n - 1] = 1 + 2 * r * (1 + bi); up[0] = -2 * r; lo[n - 1] = -2 * r;
    const out = { centre_peak_c: -1e9, face_peak_c: -1e9, max_gradient_k: 0, rec: [] };
    const cp_ = new Float64Array(n), dp_ = new Float64Array(n), rhs = new Float64Array(n);
    const steps = Math.floor(tEnd / dt);
    for (let k = 0; k < steps; k++) {
      const t = k * dt;
      let on = false, tAir;
      if (mode === "oven") tAir = cycle(t); else { tAir = 298.15; on = temp[0] < cycle(t); }
      for (let i = 0; i < n; i++) {
        const k1 = a1 * Math.exp(-p.ea / (RGAS * temp[i]));
        const rate = (k1 + p.a2r * k1 * Math.pow(al[i], p.m)) * Math.pow(1 - al[i], p.n);
        const qc = p.rho * p.resin_wt * p.h_r * rate;
        const qs = mode === "oven" ? 0 : (on ? sMax : 0) * qProfile[i];
        rhs[i] = temp[i] + dt * (qc + qs) / (p.rho * p.cp);
        al[i] = Math.min(al[i] + dt * rate, 1.0);            // updated after the rate is used, as in the Python loop
      }
      rhs[0] += 2 * r * bi * tAir; rhs[n - 1] += 2 * r * bi * tAir;
      // Thomas algorithm
      cp_[0] = up[0] / di[0]; dp_[0] = rhs[0] / di[0];
      for (let i = 1; i < n; i++) { const m = di[i] - lo[i] * cp_[i - 1]; cp_[i] = i < n - 1 ? up[i] / m : 0; dp_[i] = (rhs[i] - lo[i] * dp_[i - 1]) / m; }
      temp[n - 1] = dp_[n - 1];
      for (let i = n - 2; i >= 0; i--) temp[i] = dp_[i] - cp_[i] * temp[i + 1];
      const c = n >> 1;
      out.centre_peak_c = Math.max(out.centre_peak_c, temp[c] - 273.15);
      out.face_peak_c = Math.max(out.face_peak_c, temp[0] - 273.15);
      let mx = -1e9, mn = 1e9; for (let i = 0; i < n; i++) { mx = Math.max(mx, temp[i]); mn = Math.min(mn, temp[i]); }
      out.max_gradient_k = Math.max(out.max_gradient_k, mx - mn);
      if (record && k % record === 0) out.rec.push({ t, T: Array.from(temp, (v) => v - 273.15), alpha: Array.from(al), on });
    }
    out.min_cure = Math.min(...al); out.centre_cure = al[n >> 1]; out.z = z;
    return out;
  }
  function calibrateRate(p, centrePeakC, lo = 3.0, hi = 9.0, dt = 2.0, cyc = {}) {
    const lg = brentq((x) => cureRun(p, Math.pow(10, x), "oven", Object.assign({ dt }, cyc)).centre_peak_c - centrePeakC, lo, hi, 1e-3);
    return Math.pow(10, lg);
  }
  function microwaveProfile(p, sigL = 1.0e4, sigT = 73.0, plyT = 0.25e-3, f = 2.45e9) {   // as reproduce/run_all.py
    const z = cureGrid(Object.assign({}, CURE_DEFAULTS, p)), nply = Math.round(p.thickness / plyT);
    const lay = Array(nply).fill(0);
    const rx = solveLayers(plyStack(lay, plyT, "x", sigL, sigT), f), ry = solveLayers(plyStack(lay, plyT, "y", sigL, sigT), f);
    const qm = rx.q.map((v, i) => 0.5 * (v + ry.q[i]));
    const q1 = z.map((s) => interp(s, rx.z, qm));
    return q1.map((v, i) => v + q1[q1.length - 1 - i]);
  }

  // ------------------------------------------------------------------ stage 5: grating conversion (fbg/reanalysis.py, equations 6-7)
  function gratingConvert(relT, relS, alphaDelta = 0.78 * 8e-6, k = 0.78) {
    const dT = relT / alphaDelta; return { dT, strain: (relS - alphaDelta * dT) / k };
  }
  const fieldFromHeatingRate = (rho, c, dTdt, f, epsLoss) => Math.sqrt(rho * c * dTdt / (2 * Math.PI * f * EPS0 * epsLoss));   // r.m.s. field

  return { EPS0, MU0, C0, Z0, ETA0, KB, DEBYE, RGAS, C, linspace, logspace, interp, trapz, brentq,
    WAVEGUIDES, multimodeCavityField, te10Field, absorbedLimitField,
    ZONG_JEFFAMINE, ZONG_DDS, davidsonCole, nearestRow, fieldStrainBounds, dielectricHeating, arrheniusFactor,
    maxwellGarnett, cteBounds, volumeFraction,
    BEM_TABLE, fef, lineLambda, FIBRE_T700S, lineModel, breakdownFields, steadyRiseIsolated, interfaceStressPerKelvin,
    chargingLength, crossoverLength, breakdownClosedForm, skinDepth, modulusLaw,
    plyStack, solveLayers, depthFraction, rampHold, CURE_DEFAULTS, cureGrid, cureRun, calibrateRate, microwaveProfile,
    gratingConvert, fieldFromHeatingRate };
});
