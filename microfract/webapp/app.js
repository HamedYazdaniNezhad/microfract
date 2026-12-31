/*
 * MICRO-FRACT Explorer: user interface. Models live in core.js; this file builds inputs, results,
 * plots and the step-by-step equations for each module. Licence: Apache-2.0.
 */
(function () {
  "use strict";
  const VERSION = "0.6.0";
  const FUNDING = { ref: "EP/R016828/1", url: "https://gtr.ukri.org/projects?ref=EP%2FR016828%2F1" };
  const REPO = "https://github.com/HamedYazdaniNezhad/microfract";
  const DOI = "10.5281/zenodo.25832654";                                             // Zenodo DOI of this release, for example "10.5281/zenodo.1234567"
  const RELEASED = "2026";
  const TITLE = "MICRO-FRACT: deterministic field-to-fracture models for microwave processing of polymer composites";
  const ext = (href, text) => h("a", { href, target: "_blank", rel: "noopener" }, text);
  const SITE = "https://hamedyazdaninezhad.github.io/microfract/";
  const VIDEO = { file: "media/fibres-not-fields.mp4", poster: "media/poster.jpg", mb: 16 };
  let INTRO_PLAYED = false;                                   // autoplay once per visit
  const M = window.MF, DATA = window.MF_DATA || {};
  const { C } = M;
  const SHARED = { E0: M.multimodeCavityField(440) };      // V/m, shared applied field
  let ENGINE = false;

  // ------------------------------------------------------------------ small DOM helpers
  function h(tag, attrs, ...kids) {
    const el = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (k === "class") el.className = v; else if (k === "html") el.innerHTML = v;
      else if (k.startsWith("on")) el.addEventListener(k.slice(2), v); else if (v !== undefined && v !== null) el.setAttribute(k, v);
    }
    for (const c of kids.flat()) if (c !== null && c !== undefined) el.append(c.nodeType ? c : document.createTextNode(c));
    return el;
  }
  const K = (tex, display = false) => {
    if (window.katex) return window.katex.renderToString(tex, { displayMode: display, throwOnError: false, strict: "ignore" });
    return `<code>${tex.replace(/</g, "&lt;")}</code>`;
  };
  function copyDialog(name, text) {          // where the browser blocks downloads (embedded or sandboxed views)
    const ta = h("textarea", { readonly: "", style: "width:100%;height:50vh;font:12px var(--mono);border:1px solid var(--line);border-radius:6px;padding:8px" });
    ta.value = text;
    const msg = h("span", { style: "font-size:13px;color:var(--muted);margin-left:8px" });
    const close = () => ov.remove();
    const copy = h("button", { class: "b primary", onclick: async () => { try { await navigator.clipboard.writeText(text); msg.textContent = "Copied."; } catch (e) { ta.select(); msg.textContent = "Press Ctrl+C (Cmd+C) to copy the selected text."; } } }, "Copy");
    const ov = h("div", { style: "position:fixed;inset:0;background:rgba(15,30,51,.45);z-index:50;display:flex;align-items:center;justify-content:center;padding:16px" },
      h("div", { class: "card", style: "width:min(900px,100%)" }, h("h3", { style: "margin-top:0" }, name), h("p", { class: "lead", style: "margin:0 0 8px" }, "Copy the contents and save them as " + name + "."), ta,
        h("div", { class: "btnrow" }, copy, h("button", { class: "b", onclick: close }, "Close"), msg)));
    ov.addEventListener("click", (e) => { if (e.target === ov) close(); });
    document.body.append(ov);
  }
  function download(name, text, type = "text/plain") {
    let embedded = false; try { embedded = window.self !== window.top; } catch (e) { embedded = true; }
    if (embedded) return copyDialog(name, text);
    const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], { type })); a.download = name;
    document.body.append(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
  }

  // ------------------------------------------------------------------ number formatting
  const SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
  function parts(x, n) {
    const s = x.toExponential(n - 1); const [m, e] = s.split("e");
    return [m.replace(/\.?0+$/, ""), parseInt(e, 10)];
  }
  function fmt(x, n = 4) {
    if (x === null || x === undefined || Number.isNaN(x)) return "—";
    if (!isFinite(x)) return x > 0 ? "∞" : "−∞";
    if (x === 0) return "0";
    const a = Math.abs(x);
    if (a >= 1e-3 && a < 1e5) { let s = Number(x.toPrecision(n)).toString(); return s.replace("-", "−"); }
    const [m, e] = parts(x, n);
    return `${m.replace("-", "−")} × 10${String(e).split("").map((c) => SUP[c]).join("")}`;
  }
  function T(x, n = 4) {               // LaTeX number
    if (x === null || x === undefined || Number.isNaN(x)) return "\\text{n/a}";
    if (!isFinite(x)) return x > 0 ? "\\infty" : "-\\infty";
    if (x === 0) return "0";
    const a = Math.abs(x);
    if (a >= 1e-3 && a < 1e5) return Number(x.toPrecision(n)).toString();
    const [m, e] = parts(x, n);
    return m === "1" ? `10^{${e}}` : (m === "-1" ? `-10^{${e}}` : `${m}\\times10^{${e}}`);
  }
  const Tc = (z, n = 4) => `(${T(z.re, n)} ${z.im < 0 ? "-" : "+"} ${T(Math.abs(z.im), n)}\\,j)`;
  const u = (s) => `\\,\\mathrm{${s}}`;

  // ------------------------------------------------------------------ SVG plotting
  const COLORS = ["#1f5fae", "#c2410c", "#0e7490", "#be185d", "#15803d", "#7c3aed", "#b45309", "#475569"];
  function niceTicks(lo, hi, n = 6) {
    const span = hi - lo; if (!(span > 0)) return [lo];
    const step0 = span / n, mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => span / s <= n) || 10 * mag;
    const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return out;
  }
  function tickLabel(v, log) {
    if (log) { const e = Math.round(Math.log10(v)); return e === 0 ? "1" : (e === 1 ? "10" : `10${String(e).split("").map((c) => SUP[c]).join("")}`); }
    const a = Math.abs(v); if (a !== 0 && (a < 1e-3 || a >= 1e5)) return fmt(v, 2);
    return Number(v.toPrecision(6)).toString().replace("-", "−");
  }
  function plot(cfg) {
    const W = 640, H = 360, ml = 66, mr = 18, mt = 22, mb = 50;
    const pw = W - ml - mr, ph = H - mt - mb;
    const ok = (v, log) => isFinite(v) && (!log || v > 0);
    let xs = [], ys = [];
    for (const s of cfg.series) s.x.forEach((x, i) => { if (ok(x, cfg.xlog) && ok(s.y[i], cfg.ylog)) { xs.push(x); ys.push(s.y[i]); } });
    for (const p of cfg.points || []) if (ok(p.x, cfg.xlog) && ok(p.y, cfg.ylog)) { xs.push(p.x); ys.push(p.y); }
    for (const l of cfg.hlines || []) if (ok(l.y, cfg.ylog) && cfg.hlinesInRange !== false) ys.push(l.y);
    let [x0, x1] = cfg.xlim || [Math.min(...xs), Math.max(...xs)], [y0, y1] = cfg.ylim || [Math.min(...ys), Math.max(...ys)];
    const tr = (v, log) => (log ? Math.log10(v) : v);
    let X0 = tr(x0, cfg.xlog), X1 = tr(x1, cfg.xlog), Y0 = tr(y0, cfg.ylog), Y1 = tr(y1, cfg.ylog);
    if (X1 === X0) { X0 -= 0.5; X1 += 0.5; }
    if (Y1 === Y0) { Y0 -= cfg.ylog ? 0.5 : Math.abs(Y0) * 0.1 + 1; Y1 += cfg.ylog ? 0.5 : Math.abs(Y1) * 0.1 + 1; }
    if (!cfg.ylim) { const pad = (Y1 - Y0) * 0.06; Y0 -= cfg.ylog ? pad : (y0 >= 0 && Y0 - pad < 0 && !cfg.allowNeg ? Y0 : pad); Y1 += pad; }
    if (cfg.ylog && !cfg.ylim) { Y0 = Math.floor(Y0 * 2) / 2; Y1 = Math.ceil(Y1 * 2) / 2; }
    if (cfg.xlog && !cfg.xlim) { X0 = Math.floor(X0); X1 = Math.ceil(X1); }
    const px = (v) => ml + (tr(v, cfg.xlog) - X0) / (X1 - X0) * pw;
    const py = (v) => mt + ph - (tr(v, cfg.ylog) - Y0) / (Y1 - Y0) * ph;
    const NS = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(NS, "svg"); svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    const add = (tag, at, txt) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(at)) e.setAttribute(k, v); if (txt !== undefined) e.textContent = txt; svg.append(e); return e; };
    const id = "c" + Math.random().toString(36).slice(2);
    const defs = add("defs", {}); const cp = document.createElementNS(NS, "clipPath"); cp.setAttribute("id", id);
    const rc = document.createElementNS(NS, "rect"); Object.entries({ x: ml, y: mt, width: pw, height: ph }).forEach(([k, v]) => rc.setAttribute(k, v)); cp.append(rc); defs.append(cp);
    const xt = cfg.xlog ? Array.from({ length: Math.floor(X1) - Math.ceil(X0) + 1 }, (_, i) => Math.pow(10, Math.ceil(X0) + i)) : niceTicks(X0, X1);
    const yt = cfg.ylog ? Array.from({ length: Math.floor(Y1) - Math.ceil(Y0) + 1 }, (_, i) => Math.pow(10, Math.ceil(Y0) + i)) : niceTicks(Y0, Y1);
    const xstep = Math.max(1, Math.ceil(xt.length / 8)), ystep = Math.max(1, Math.ceil(yt.length / 7));
    xt.forEach((v, i) => { const x = px(v); add("line", { x1: x, x2: x, y1: mt, y2: mt + ph, stroke: "#eef1f5" }); if (i % xstep === 0) add("text", { x, y: mt + ph + 17, "text-anchor": "middle", "font-size": 12, fill: "#5b6676" }, tickLabel(v, cfg.xlog)); });
    yt.forEach((v, i) => { const y = py(v); add("line", { x1: ml, x2: ml + pw, y1: y, y2: y, stroke: "#eef1f5" }); if (i % ystep === 0) add("text", { x: ml - 7, y: y + 4, "text-anchor": "end", "font-size": 12, fill: "#5b6676" }, tickLabel(v, cfg.ylog)); });
    add("rect", { x: ml, y: mt, width: pw, height: ph, fill: "none", stroke: "#c9d0da" });
    add("text", { x: ml + pw / 2, y: H - 10, "text-anchor": "middle", "font-size": 13, fill: "#17202e" }, cfg.xlabel || "");
    add("text", { x: 15, y: mt + ph / 2, "text-anchor": "middle", "font-size": 13, fill: "#17202e", transform: `rotate(-90 15 ${mt + ph / 2})` }, cfg.ylabel || "");
    const g = add("g", { "clip-path": `url(#${id})` });
    const line = (pts, color, width, dash) => { const e = document.createElementNS(NS, "path"); e.setAttribute("d", pts); e.setAttribute("fill", "none"); e.setAttribute("stroke", color); e.setAttribute("stroke-width", width); if (dash) e.setAttribute("stroke-dasharray", dash); g.append(e); };
    for (const l of cfg.hlines || []) if (ok(l.y, cfg.ylog)) { line(`M${ml},${py(l.y)}H${ml + pw}`, l.color || "#94a3b8", 1.2, "5 4"); const t = document.createElementNS(NS, "text"); t.setAttribute("x", ml + pw - 4); t.setAttribute("y", py(l.y) - 4); t.setAttribute("text-anchor", "end"); t.setAttribute("font-size", 11); t.setAttribute("fill", l.color || "#64748b"); t.textContent = l.label || ""; g.append(t); }
    for (const l of cfg.vlines || []) if (ok(l.x, cfg.xlog)) { line(`M${px(l.x)},${mt}V${mt + ph}`, l.color || "#94a3b8", 1.2, "5 4"); const t = document.createElementNS(NS, "text"); t.setAttribute("x", px(l.x) + 4); t.setAttribute("y", mt + 12); t.setAttribute("font-size", 11); t.setAttribute("fill", l.color || "#64748b"); t.textContent = l.label || ""; g.append(t); }
    cfg.series.forEach((s, k) => {
      let d = "", pen = false;
      s.x.forEach((x, i) => { const y = s.y[i]; if (ok(x, cfg.xlog) && ok(y, cfg.ylog)) { d += `${pen ? "L" : "M"}${px(x).toFixed(2)},${py(y).toFixed(2)}`; pen = true; } else pen = false; });
      s.color = s.color || COLORS[k % COLORS.length];
      if (s.fill) { const e = document.createElementNS(NS, "path"); e.setAttribute("d", d + `L${px(s.x[s.x.length - 1])},${py(cfg.ylog ? Math.pow(10, Y0) : Math.max(Y0, 0))}L${px(s.x[0])},${py(cfg.ylog ? Math.pow(10, Y0) : Math.max(Y0, 0))}Z`); e.setAttribute("fill", s.color); e.setAttribute("opacity", 0.15); g.append(e); }
      if (s.markers) s.x.forEach((x, i) => { if (ok(x, cfg.xlog) && ok(s.y[i], cfg.ylog)) { const c = document.createElementNS(NS, "circle"); c.setAttribute("cx", px(x)); c.setAttribute("cy", py(s.y[i])); c.setAttribute("r", 3.5); c.setAttribute("fill", s.color); g.append(c); } });
      if (!s.markersOnly) line(d, s.color, s.width || 2, s.dash);
    });
    for (const p of cfg.points || []) if (ok(p.x, cfg.xlog) && ok(p.y, cfg.ylog)) {
      const c = document.createElementNS(NS, "circle"); c.setAttribute("cx", px(p.x)); c.setAttribute("cy", py(p.y)); c.setAttribute("r", 5.5); c.setAttribute("fill", "#fff"); c.setAttribute("stroke", p.color || "#17202e"); c.setAttribute("stroke-width", 2.2); g.append(c);
      if (p.label) { const t = document.createElementNS(NS, "text"); t.setAttribute("x", px(p.x) + 8); t.setAttribute("y", py(p.y) - 8); t.setAttribute("font-size", 11.5); t.setAttribute("fill", p.color || "#17202e"); t.textContent = p.label; g.append(t); }
    }
    const named = cfg.series.filter((s) => s.name);
    if (named.length) {
      const lx = cfg.legendRight ? ml + pw - 8 : ml + 10; let ly = mt + 14;
      for (const s of named) {
        const tw = s.name.length * 6.4;
        const x0 = cfg.legendRight ? lx - tw - 26 : lx;
        add("line", { x1: x0, x2: x0 + 18, y1: ly - 4, y2: ly - 4, stroke: s.color, "stroke-width": 2.5, "stroke-dasharray": s.dash || "" });
        add("text", { x: x0 + 24, y: ly, "font-size": 11.5, fill: "#17202e" }, s.name); ly += 16;
      }
    }
    const box = h("div", { class: "plot" }, cfg.title ? h("div", { class: "pt" }, cfg.title) : null);
    box.append(svg);
    const ro = h("div", { class: "readout" }); box.append(ro);
    const inv = (p, log, A, B, off, len, flip) => { let f = (p - off) / len; if (flip) f = 1 - f; const v = A + f * (B - A); return log ? Math.pow(10, v) : v; };
    svg.addEventListener("mousemove", (ev) => {
      const r = svg.getBoundingClientRect(), sx = (ev.clientX - r.left) * W / r.width, sy = (ev.clientY - r.top) * H / r.height;
      if (sx < ml || sx > ml + pw || sy < mt || sy > mt + ph) { ro.textContent = ""; return; }
      ro.textContent = `x ${fmt(inv(sx, cfg.xlog, X0, X1, ml, pw), 3)}   y ${fmt(inv(sy, cfg.ylog, Y0, Y1, mt, ph, true), 3)}`;
    });
    svg.addEventListener("mouseleave", () => { ro.textContent = ""; });
    const dl = h("span", { class: "dl", title: "Download the plotted data as CSV" }, "CSV");
    dl.addEventListener("click", () => {
      let csv = "";
      cfg.series.forEach((s) => { csv += `# ${s.name || "series"}\n${cfg.xlabel || "x"},${cfg.ylabel || "y"}\n`; s.x.forEach((x, i) => { csv += `${x},${s.y[i]}\n`; }); csv += "\n"; });
      download((cfg.title || "plot").replace(/[^\w]+/g, "_") + ".csv", csv, "text/csv");
    });
    box.append(dl);
    return box;
  }
  function ladder(cfg) {                // horizontal log-scale bars
    const items = cfg.items.filter((i) => i.v > 0);
    const W = 640, rowH = 34, H = 40 + items.length * rowH + 30, ml = 16, mr = 16;
    const lo = Math.floor(Math.log10(Math.min(...items.map((i) => i.v))) - 1), hi = Math.ceil(Math.log10(Math.max(...items.map((i) => i.v))) + 1);
    const px = (v) => ml + (Math.log10(v) - lo) / (hi - lo) * (W - ml - mr);
    const NS = "http://www.w3.org/2000/svg", svg = document.createElementNS(NS, "svg"); svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    const add = (tag, at, txt) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(at)) e.setAttribute(k, v); if (txt !== undefined) e.textContent = txt; svg.append(e); return e; };
    const step = Math.max(1, Math.ceil((hi - lo) / 9));
    for (let e = lo; e <= hi; e += step) { const x = px(Math.pow(10, e)); add("line", { x1: x, x2: x, y1: 24, y2: H - 26, stroke: "#eef1f5" }); add("text", { x, y: H - 10, "text-anchor": "middle", "font-size": 11.5, fill: "#5b6676" }, tickLabel(Math.pow(10, e), true)); }
    items.forEach((it, k) => {
      const y = 30 + k * rowH;
      add("text", { x: ml, y: y + 4, "font-size": 12, fill: "#17202e" }, it.label);
      add("rect", { x: ml, y: y + 9, width: Math.max(1, px(it.v) - ml), height: 11, fill: it.color || COLORS[k % COLORS.length], rx: 2 });
      add("text", { x: Math.min(px(it.v) + 6, W - 90), y: y + 19, "font-size": 11.5, fill: "#17202e", "font-weight": 600 }, `${fmt(it.v, 3)} ${cfg.unit || ""}`);
    });
    const box = h("div", { class: "plot" }, cfg.title ? h("div", { class: "pt" }, cfg.title) : null); box.append(svg);
    return box;
  }
  function heatmap(cfg) {               // values on a regular grid (row-major, y up)
    const W = 420, H = 420, n = cfg.n, NS = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(NS, "svg"); svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    const cs = W / n;
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
      const v = cfg.v[j * n + i], r = document.createElementNS(NS, "rect");
      r.setAttribute("x", i * cs); r.setAttribute("y", H - (j + 1) * cs); r.setAttribute("width", cs + 0.6); r.setAttribute("height", cs + 0.6);
      const c = Math.round(255 * (1 - Math.min(1, Math.max(0, v))));
      r.setAttribute("fill", `rgb(${255 - Math.round(0.7 * (255 - c))},${c},${c})`); svg.append(r);
    }
    for (const b of cfg.boxes || []) { const r = document.createElementNS(NS, "rect"); r.setAttribute("x", b.x0 * W); r.setAttribute("y", H - b.y1 * H); r.setAttribute("width", (b.x1 - b.x0) * W); r.setAttribute("height", (b.y1 - b.y0) * H); r.setAttribute("fill", "#475569"); svg.append(r); }
    const box = h("div", { class: "plot" }, h("div", { class: "pt" }, cfg.title)); box.append(svg);
    return box;
  }

  // ------------------------------------------------------------------ presets
  const POLYMERS = {
    "Cured epoxy (LY1564/3487)": { er: 4.25, el: 0.0425, Y: 3.2, al: 75, rho: 1150, cp: 1200, Ebd: 17.7, k: 0.20, nu: 0.35, Tg: 87 },
    "Uncured epoxy, 80 °C": { er: 6.88, el: 1.097, Y: 0.001, al: 75, rho: 1150, cp: 1800, Ebd: 17.7, k: 0.20, nu: 0.49, Tg: 45 },
    "PEEK 450G": { er: 3.18, el: 0.0036, Y: 4.04, al: 55, rho: 1300, cp: 1340, Ebd: 23, k: 0.29, nu: 0.34, Tg: 143 },
  };
  const SRC = {
    li: "Li et al., Sci. Rep. 12, 7504 (2022)", huntsman: "Huntsman LY1564/3487 data sheet", victrex: "Victrex PEEK 450G data sheet",
    zong: "Zong et al., Polymer (2005), Davidson–Cole parameters", toray: "Toray T700S data sheet", jcs: "J. Compos. Sci. 9, 212 (2025)",
    paper: "this work (MICRO-FRACT)", merz: "Merz, Phys. Rev. 95, 690 (1954)", lesiuk: "Lesiuk et al., Eng. Struct. Technol. (2017)",
    esposito: "Esposito et al., Int. J. Adv. Manuf. Technol. 87, 2213 (2016)", kwak: "Kwak et al., Compos. A 75, 18 (2015)",
  };

  // ------------------------------------------------------------------ module definitions
  const MODS = [];
  const def = (m) => MODS.push(m);
  const num = (k, label, sym, unit, v, extra = {}) => Object.assign({ k, label, sym, unit, v, type: "num" }, extra);
  const sel = (k, label, options, v, extra = {}) => Object.assign({ k, label, options, v, type: "select" }, extra);
  const sep = (label) => ({ type: "sep", label });
  const step = (t, o) => Object.assign({ t }, o);

  // 1. Sources ---------------------------------------------------------------------------------
  def({
    id: "sources", n: 1, group: "Field", title: "Microwave sources and applied field", scale: "10 cm",
    lead: "Peak electric field delivered by a multimode oven, a TE₁₀ waveguide, or the largest field a source could sustain if all its power were absorbed in a small sample (capped at air breakdown).",
    inputs: [num("P", "Source power", "P", "W", 440), num("f", "Frequency", "f", "GHz", 2.45),
      num("A", "Cavity face area (multimode)", "A", "m²", 0.354 * 0.338, { help: "Li et al. (2022): 0.354 × 0.338 m" }),
      sel("wg", "Waveguide (TE₁₀)", Object.keys(M.WAVEGUIDES), "WR-340 (2.45 GHz)"),
      num("V", "Absorbing sample volume", "V", "cm³", 10), num("el", "Sample loss factor", "\\varepsilon''", "–", 0.0425),
      num("Ebd", "Air breakdown field", "E_{bd}", "MV/m", 3)],
    run(v) {
      const f = v.f * 1e9, w = 2 * Math.PI * f, S = v.P / v.A, Ecav = M.multimodeCavityField(v.P, v.A);
      const [, a, b] = M.WAVEGUIDES[v.wg], fc = M.C0 / (2 * a), Zte = f > fc ? M.Z0 / Math.sqrt(1 - (fc / f) ** 2) : NaN;
      const Ete = M.te10Field(v.P, f, a, b), raw = Math.sqrt(2 * v.P / (v.V * 1e-6) / (w * M.EPS0 * v.el)), Eabs = Math.min(raw, v.Ebd * 1e6);
      const Ps = M.logspace(1, 5, 120);
      return {
        cards: [{ k: "Multimode cavity field", v: fmt(Ecav / 1e3), u: "kV/m", hl: true }, { k: "TE₁₀ waveguide field", v: fmt(Ete / 1e3), u: "kV/m" },
          { k: "Absorbed-power limit", v: fmt(Eabs / 1e3), u: "kV/m" }, { k: "Waveguide cut-off", v: fmt(fc / 1e9), u: "GHz", warn: f <= fc }],
        actions: [{ label: "Use cavity field in all modules", fn: () => { SHARED.E0 = Ecav; } }, { label: "Use waveguide field", fn: () => { SHARED.E0 = Ete; } }],
        plots: [plot({ title: "Peak field against source power", xlabel: "power P (W)", ylabel: "peak field E (V/m)", xlog: true, ylog: true,
          series: [{ name: "multimode cavity", x: Ps, y: Ps.map((p) => M.multimodeCavityField(p, v.A)) },
            { name: `TE₁₀, ${v.wg.split(" ")[0]}`, x: Ps, y: Ps.map((p) => M.te10Field(p, f, a, b)) },
            { name: "all power absorbed (capped)", x: Ps, y: Ps.map((p) => Math.min(Math.sqrt(2 * p / (v.V * 1e-6) / (w * M.EPS0 * v.el)), v.Ebd * 1e6)), dash: "6 4" }],
          hlines: [{ y: v.Ebd * 1e6, label: "air breakdown" }, { y: 7.7e3, label: "lowest breakdown field at a fibre end (cured epoxy)", color: "#be185d" }],
          points: [{ x: v.P, y: Ecav }, { x: v.P, y: Ete }] })],
        steps: [
          step("Power flux on the cavity face", { lhs: "S", rhs: "P/A", num: `${T(v.P)}/${T(v.A)}`, res: `${T(S)}${u("W\\,m^{-2}")}`, src: SRC.li }),
          step("Peak field of a plane wave carrying that flux", { lhs: "E_{pk}", rhs: "\\sqrt{2 S Z_0}", num: `\\sqrt{2\\times${T(S)}\\times${T(M.Z0)}}`, res: `${T(Ecav)}${u("V\\,m^{-1}")}` }),
          step("TE₁₀ cut-off frequency of the waveguide", { lhs: "f_c", rhs: "c/(2a)", num: `${T(M.C0)}/(2\\times${T(a)})`, res: `${T(fc / 1e9)}${u("GHz")}` }),
          step("TE₁₀ wave impedance", { lhs: "Z_{TE}", rhs: "Z_0/\\sqrt{1-(f_c/f)^2}", num: `${T(M.Z0)}/\\sqrt{1-(${T(fc / 1e9)}/${T(v.f)})^2}`, res: `${T(Zte)}${u("\\Omega")}` }),
          step("Peak transverse field at the waveguide centre", { lhs: "E_{pk}", rhs: "\\sqrt{4 P Z_{TE}/(ab)}", num: `\\sqrt{4\\times${T(v.P)}\\times${T(Zte)}/(${T(a)}\\times${T(b)})}`, res: `${T(Ete)}${u("V\\,m^{-1}")}` }),
          step("Largest field if all power is absorbed in volume V, capped at air breakdown", { lhs: "E", rhs: "\\min\\!\\left(\\sqrt{\\dfrac{2P}{V\\,\\omega\\varepsilon_0\\varepsilon''}},\\,E_{bd}\\right)", num: `\\min(${T(raw)},\\,${T(v.Ebd * 1e6)})`, res: `${T(Eabs)}${u("V\\,m^{-1}")}` }),
        ],
      };
    },
  });

  // 2. Polymer --------------------------------------------------------------------------------
  def({
    id: "polymer", n: 2, group: "Molecules and polymers", title: "Polymer: heating against field-specific strain", scale: "0.1 nm – 1 cm",
    lead: "Compares the largest field-specific (Maxwell–electrostrictive) strain with the strain of a 1 K rise, the dielectric heating rate, and the field's work on a bond dipole against thermal energy. The Davidson–Cole block gives the loss factor of curing epoxy.",
    presets: { key: "mat", map: POLYMERS, fields: { er: "er", el: "el", Y: "Y", al: "al", rho: "rho", cp: "cp" } },
    inputs: [sel("mat", "Material preset", Object.keys(POLYMERS), "Cured epoxy (LY1564/3487)"),
      num("E0", "Applied peak field", "E_0", "kV/m", null, { shared: true }), num("f", "Frequency", "f", "GHz", 2.45),
      num("er", "Relative permittivity", "\\varepsilon'", "–", 4.25), num("el", "Loss factor", "\\varepsilon''", "–", 0.0425),
      num("Y", "Young's modulus", "Y", "GPa", 3.2), num("al", "Thermal expansion", "\\alpha", "µε/K", 75),
      num("rho", "Density", "\\rho", "kg/m³", 1150), num("cp", "Heat capacity", "c_p", "J/(kg K)", 1200), num("TK", "Temperature", "T", "K", 300),
      sep("Molecular scale"), num("mu1", "Bond dipole", "\\mu_b", "D", 1), num("mu2", "Molecular dipole", "\\mu", "D", 2),
      num("Ea", "Activation energy", "E_a", "kJ/mol", 100), num("dT", "Temperature rise for comparison", "\\Delta T", "K", 10),
      sep("Davidson–Cole loss of curing epoxy"), sel("dcsys", "System", ["DGEBA/Jeffamine D-230", "DGEBA/DDS"], "DGEBA/Jeffamine D-230"),
      num("cure", "Degree of cure (nearest table row)", "", "%", 0), num("Tdc", "Temperature", "", "°C", 80)],
    run(v) {
      const E = v.E0 * 1e3, f = v.f * 1e9, w = 2 * Math.PI * f;
      const b = M.fieldStrainBounds(E, v.er, v.Y * 1e9, v.TK, v.mu2, v.mu1), eth = v.al * 1e-6;
      const q = M.dielectricHeating(f, v.el, E), rate = q / (v.rho * v.cp), rf = Math.exp(b.bond_work_kT), arr = M.arrheniusFactor(v.Ea * 1e3, v.TK, v.dT);
      const tab = v.dcsys.includes("DDS") ? M.ZONG_DDS : M.ZONG_JEFFAMINE, row = M.nearestRow(tab, v.cure), dc = M.davidsonCole(row, f, v.Tdc + 273.15);
      const Es = M.logspace(2, 6.5, 100), fs = M.logspace(8.5, 10.5, 120);
      return {
        cards: [{ k: "Field-specific strain", v: fmt(b.maxwell_strain), u: "" }, { k: "Strain of a 1 K rise", v: fmt(eth), u: "" },
          { k: "1 K strain ÷ field strain", v: fmt(eth / b.maxwell_strain, 3), u: "", hl: true }, { k: "Dielectric heating rate", v: fmt(rate), u: "K/s" },
          { k: "Bond-dipole work", v: fmt(b.bond_work_kT), u: "k_BT" }, { k: "Rate factor from the field", v: `× ${fmt(rf, 6)}`, u: "" },
          { k: `Rate factor for +${fmt(v.dT)} K`, v: `× ${fmt(arr, 3)}`, u: "" }, { k: "Dipole orientational order", v: fmt(b.orientational_order), u: "" },
          { k: `Davidson–Cole ε′, ε″ (cure ${row[0]} %)`, v: `${fmt(dc.epsReal, 3)}, ${fmt(dc.epsLoss, 3)}`, u: "" }],
        actions: [{ label: "Use Davidson–Cole ε′, ε″ above", fn: (set) => set({ er: +dc.epsReal.toPrecision(4), el: +dc.epsLoss.toPrecision(4) }) }],
        plots: [plot({ title: "Field-specific strain against the strain of a 1 K rise", xlabel: "peak field E (V/m)", ylabel: "strain", xlog: true, ylog: true,
          series: [{ name: "ε₀ε′E²/Y (field-specific)", x: Es, y: Es.map((e) => M.EPS0 * v.er * e * e / (v.Y * 1e9)) }],
          hlines: [{ y: eth, label: "1 K thermal strain", color: "#c2410c" }], vlines: [{ x: 3e6, label: "air breakdown" }], points: [{ x: E, y: b.maxwell_strain }] }),
        plot({ title: `Davidson–Cole loss, ${v.dcsys}, cure ${row[0]} %, ${fmt(v.Tdc)} °C`, xlabel: "frequency (Hz)", ylabel: "ε″", xlog: true, ylog: true,
          series: [{ name: "ε″", x: fs, y: fs.map((ff) => M.davidsonCole(row, ff, v.Tdc + 273.15).epsLoss), color: "#c2410c" }], vlines: [{ x: f, label: `${fmt(v.f)} GHz` }] })],
        steps: [
          step("Maxwell–electrostrictive strain scale (upper bound on any field-specific strain)", { lhs: "\\varepsilon_{f}", rhs: "\\varepsilon_0\\varepsilon' E_0^2/Y", num: `${T(M.EPS0)}\\times${T(v.er)}\\times(${T(E)})^2/${T(v.Y * 1e9)}`, res: T(b.maxwell_strain) }),
          step("Strain of a 1 K temperature rise", { lhs: "\\varepsilon_{th}", rhs: "\\alpha\\,\\Delta T", num: `${T(v.al * 1e-6)}\\times1`, res: T(eth), src: SRC.li }),
          step("Dielectric heating per unit volume (peak field)", { lhs: "q", rhs: "\\tfrac12\\,\\omega\\varepsilon_0\\varepsilon''E_0^2", num: `\\tfrac12\\times${T(w)}\\times${T(M.EPS0)}\\times${T(v.el)}\\times(${T(E)})^2`, res: `${T(q)}${u("W\\,m^{-3}")}` }),
          step("Adiabatic heating rate", { lhs: "\\dot T", rhs: "q/(\\rho c_p)", num: `${T(q)}/(${T(v.rho)}\\times${T(v.cp)})`, res: `${T(rate)}${u("K\\,s^{-1}")}` }),
          step("Field work on a bond dipole, in units of thermal energy", { lhs: "W/k_BT", rhs: "\\mu_b E_0/(k_B T)", num: `${T(v.mu1 * M.DEBYE)}\\times${T(E)}/(${T(M.KB)}\\times${T(v.TK)})`, res: T(b.bond_work_kT) }),
          step("Largest change of a reaction rate from that work", { lhs: "k_E/k_0", rhs: "\\exp(W/k_BT)", num: `\\exp(${T(b.bond_work_kT)})`, res: T(rf, 7) }),
          step("Rate change from a temperature rise (Arrhenius)", { lhs: "k_{T+\\Delta T}/k_T", rhs: "\\exp\\!\\left[\\dfrac{E_a}{R}\\left(\\dfrac1T-\\dfrac1{T+\\Delta T}\\right)\\right]", num: `\\exp\\!\\left[\\dfrac{${T(v.Ea * 1e3)}}{${T(M.RGAS)}}\\left(\\dfrac1{${T(v.TK)}}-\\dfrac1{${T(v.TK + v.dT)}}\\right)\\right]`, res: T(arr) }),
          step("Field-induced orientational order of a molecular dipole", { lhs: "\\langle P_2\\rangle", rhs: "(\\mu E_0/k_BT)^2/15", num: `(${T(v.mu2 * M.DEBYE * E / (M.KB * v.TK))})^2/15`, res: T(b.orientational_order) }),
          step("Davidson–Cole permittivity of curing epoxy", { lhs: "\\varepsilon^*", rhs: "\\varepsilon_\\infty+\\Delta\\varepsilon\\,(j\\omega\\tau)^{-n},\\quad \\tau=A\\,e^{E_a/RT}", num: `${T(row[2])}+${T(row[3])}\\,(j\\,${T(w)}\\times${T(dc.tau)})^{-${T(row[1])}}`, res: `${T(dc.epsReal)} - ${T(dc.epsLoss)}\\,j`, src: SRC.zong }),
        ],
      };
    },
  });

  // 3. BaTiO3 ---------------------------------------------------------------------------------
  def({
    id: "batio3", n: 3, group: "Molecules and polymers", title: "BaTiO₃–epoxy: screened field and strain bounds", scale: "200 nm",
    lead: "High-permittivity particles screen the field inside them. The page compares field-driven piezoelectric and electrostrictive strains with the thermal expansion of the composite (Turner and Kerner bounds).",
    inputs: [num("wt", "BaTiO₃ content", "w", "wt%", 15), num("rp", "Particle density", "\\rho_p", "kg/m³", 5850), num("rm", "Matrix density", "\\rho_m", "kg/m³", 1150),
      num("em", "Matrix ε′", "\\varepsilon_m'", "–", 4.25), num("tm", "Matrix tan δ", "\\tan\\delta_m", "–", 0.01),
      num("ep", "Particle ε′ at the frequency", "\\varepsilon_p'", "–", 70), num("tp", "Particle tan δ", "\\tan\\delta_p", "–", 0.12),
      num("E0", "Applied peak field", "E_0", "kV/m", null, { shared: true }), num("Ec", "Coercive field of the particles", "E_c", "MV/m", 1, { help: "Bulk crystals ≈ 0.1 MV/m (Merz 1954); nanoparticles higher" }),
      num("d33", "Piezoelectric coefficient", "d_{33}", "pC/N", 190), num("Q", "Electrostriction coefficient", "Q", "m⁴/C²", 0.11),
      sep("Thermal expansion"), num("am", "Matrix CTE", "\\alpha_m", "µε/K", 75), num("ap", "Particle CTE", "\\alpha_p", "µε/K", 1),
      num("Em", "Matrix modulus", "E_m", "GPa", 3.0), num("num", "Matrix Poisson ratio", "\\nu_m", "–", 0.35), num("Kp", "Particle bulk modulus", "K_p", "GPa", 100)],
    run(v) {
      const phi = M.volumeFraction(v.wt / 100, v.rp, v.rm), epsM = C.cx(v.em, -v.em * v.tm), epsP = C.cx(v.ep, -v.ep * v.tp);
      const mg = M.maxwellGarnett(epsM, epsP, phi), L = C.cabs(mg.factor), E = v.E0 * 1e3, Ein = L * E, Esw = v.Ec * 1e6 / L;
      const piezo = v.d33 * 1e-12 * Ein, piezoC = phi * piezo, Pol = M.EPS0 * (C.cabs(epsP) - 1) * Ein, es = 0.5 * v.Q * Pol * Pol, esC = phi * es;
      const Km = v.Em * 1e9 / (3 * (1 - 2 * v.num)), Gm = v.Em * 1e9 / (2 * (1 + v.num)), cte = M.cteBounds(v.am * 1e-6, v.ap * 1e-6, Km, v.Kp * 1e9, Gm, phi);
      const eps = M.logspace(0.5, 3.5, 100);
      return {
        cards: [{ k: "Particle volume fraction", v: fmt(phi * 100, 3), u: "vol%" }, { k: "Internal-field factor |L|", v: fmt(L, 3), u: "", hl: true },
          { k: "Field inside a particle", v: fmt(Ein), u: "V/m" }, { k: "Applied field to switch domains", v: fmt(Esw / 1e6, 3), u: "MV/m", hl: true },
          { k: "Effective permittivity ε′", v: fmt(mg.eff.re, 4), u: "" }, { k: "Piezo strain, rectified bound × φ", v: fmt(piezoC), u: "" },
          { k: "Electrostrictive strain × φ", v: fmt(esC), u: "" }, { k: "Composite CTE, Turner", v: fmt(cte.turner * 1e6, 3), u: "µε/K" },
          { k: "Composite CTE, Kerner", v: fmt(cte.kerner * 1e6, 3), u: "µε/K" }],
        plots: [ladder({ title: "Field-driven strains against the strain of a 1 K rise", items: [
          { label: "Electrostrictive strain of the composite", v: esC, color: "#0e7490" }, { label: "Piezo strain, rectified upper bound × φ", v: piezoC, color: "#1f5fae" },
          { label: "Thermal strain of 1 K (Turner bound)", v: cte.turner, color: "#c2410c" }, { label: "Thermal strain of 1 K (Kerner bound)", v: cte.kerner, color: "#c2410c" }] }),
        plot({ title: "Internal-field factor against particle permittivity", xlabel: "particle ε′", ylabel: "|L| = E_in / E_0", xlog: true, ylog: true,
          series: [{ name: "3ε_m/(ε_p+2ε_m)", x: eps, y: eps.map((e) => C.cabs(M.maxwellGarnett(epsM, C.cx(e, -e * v.tp), phi).factor)) }], points: [{ x: v.ep, y: L }] })],
        steps: [
          step("Volume fraction from weight fraction", { lhs: "\\varphi", rhs: "\\dfrac{w/\\rho_p}{w/\\rho_p+(1-w)/\\rho_m}", num: `\\dfrac{${T(v.wt / 100)}/${T(v.rp)}}{${T(v.wt / 100)}/${T(v.rp)}+${T(1 - v.wt / 100)}/${T(v.rm)}}`, res: T(phi) }),
          step("Internal-field factor of a dielectric sphere", { lhs: "L", rhs: "\\dfrac{3\\varepsilon_m}{\\varepsilon_p+2\\varepsilon_m}", num: `\\dfrac{3\\times${Tc(epsM)}}{${Tc(epsP)}+2\\times${Tc(epsM)}}`, res: `${Tc(mg.factor)},\\ |L|=${T(L)}` }),
          step("Maxwell–Garnett effective permittivity", { lhs: "\\varepsilon_{eff}", rhs: "\\varepsilon_m\\dfrac{1+2\\varphi\\beta}{1-\\varphi\\beta},\\ \\beta=\\dfrac{\\varepsilon_p-\\varepsilon_m}{\\varepsilon_p+2\\varepsilon_m}", num: `\\beta=${Tc(mg.beta)}`, res: Tc(mg.eff) }),
          step("Field inside a particle and the applied field needed to switch domains", { lhs: "E_{in}=|L|E_0,\\quad E_{0,sw}", rhs: "E_c/|L|", num: `${T(v.Ec * 1e6)}/${T(L)}`, res: `${T(Esw)}${u("V\\,m^{-1}")}`, src: SRC.merz }),
          step("Piezoelectric strain amplitude, rectified and scaled by φ (upper bound)", { lhs: "\\varepsilon_{pz}", rhs: "\\varphi\\, d_{33} E_{in}", num: `${T(phi)}\\times${T(v.d33 * 1e-12)}\\times${T(Ein)}`, res: T(piezoC) }),
          step("Electrostrictive strain of the composite", { lhs: "\\varepsilon_{es}", rhs: "\\varphi\\,\\tfrac12 Q P^2,\\quad P=\\varepsilon_0(|\\varepsilon_p|-1)E_{in}", num: `${T(phi)}\\times\\tfrac12\\times${T(v.Q)}\\times(${T(Pol)})^2`, res: T(esC) }),
          step("Turner bound on the composite CTE", { lhs: "\\alpha_T", rhs: "\\dfrac{\\alpha_m K_m(1-\\varphi)+\\alpha_p K_p\\varphi}{K_m(1-\\varphi)+K_p\\varphi}", num: `K_m=${T(Km)},\\ K_p=${T(v.Kp * 1e9)}`, res: `${T(cte.turner)}${u("K^{-1}")}` }),
          step("Kerner estimate of the composite CTE", { lhs: "\\alpha_K", rhs: "\\bar\\alpha+(\\alpha_p-\\alpha_m)\\varphi(1-\\varphi)\\dfrac{K_p-K_m}{(1-\\varphi)K_m+\\varphi K_p+3K_pK_m/(4G_m)}", num: `G_m=${T(Gm)}`, res: `${T(cte.kerner)}${u("K^{-1}")}` }),
        ],
      };
    },
  });

  // 4. Fibre line model -------------------------------------------------------------------------
  const MATRIX_PRESET = { key: "mat", map: POLYMERS, fields: { er: "er", el: "el", Ebd: "Ebd", k: "k" } };
  def({
    id: "fibre", n: 4, group: "Carbon fibre", title: "Fibre as a lossy antenna: current, heating and breakdown", scale: "7 µm × mm",
    lead: "Thin-wire line model of a conducting fibre in a lossy matrix: current and charge along the fibre, Joule heating compared with matrix heating, end field, and the applied fields at which air, the matrix, or a gap between fibres breaks down.",
    presets: MATRIX_PRESET,
    inputs: [sel("mat", "Matrix preset", Object.keys(POLYMERS), "Cured epoxy (LY1564/3487)"),
      num("l", "Fibre half-length", "l", "mm", 3), num("f", "Frequency", "f", "GHz", 2.45), num("E0", "Applied peak field (along fibre)", "E_0", "kV/m", null, { shared: true }),
      num("sig", "Fibre conductivity", "\\sigma_f", "S/m", 62500, { help: "T700S: 1/(1.6 × 10⁻⁵ Ω m)" }), num("a", "Fibre radius", "a", "µm", 3.5),
      num("er", "Matrix ε′", "\\varepsilon'", "–", 4.25), num("el", "Matrix ε″", "\\varepsilon''", "–", 0.0425), num("k", "Matrix conductivity", "k_m", "W/(m K)", 0.2),
      sep("Breakdown"), num("Ebd", "Matrix breakdown field", "E_{bd,m}", "MV/m", 17.7), num("Eair", "Air breakdown field", "E_{bd,air}", "MV/m", 3),
      num("Vp", "Paschen minimum of air", "V_P", "V", 327)],
    run(v) {
      const l = v.l * 1e-3, f = v.f * 1e9, w = 2 * Math.PI * f, a = v.a * 1e-6, E = v.E0 * 1e3, fib = { sigma: v.sig, radius: a };
      const r = M.lineModel(l, f, v.er, v.el, E, fib), r1 = M.lineModel(l, f, v.er, v.el, 1, fib, 201);
      const thr = { air: v.Eair * 1e6 / r1.E_end, matrix: v.Ebd * 1e6 / r1.E_end, paschen: v.Vp / (2 * l * r1.F) };
      const delta = M.skinDepth(v.sig, f), lamLong = M.lineLambda(10e-3 / a), ld = M.chargingLength(a, v.sig, f, v.er, lamLong);
      const ls = M.crossoverLength(a, v.sig, f, v.er, v.el), E0s = M.breakdownClosedForm(v.Eair * 1e6, a, ld), rise = M.steadyRiseIsolated(r.P_W, l, v.k, a);
      const Imax = Math.max(...r.I.map(C.cabs)), qmax = Math.max(...r.q.map(C.cabs)), zmm = r.z.map((z) => z * 1e3);
      const Ls = M.logspace(Math.log10(20e-6), Math.log10(50e-3), 70), sw = Ls.map((L) => { const x = M.lineModel(L, f, v.er, v.el, 1, fib, 161); return [x.ratio, v.Eair * 1e6 / x.E_end, v.Ebd * 1e6 / x.E_end, v.Vp / (2 * L * x.F)]; });
      const src = [["440 W oven", M.multimodeCavityField(440)], ["1 kW waveguide", M.te10Field(1000, 2.45e9, 0.08636, 0.04318)], ["60 kW waveguide", M.te10Field(60000, 2.45e9, 0.08636, 0.04318)]];
      return {
        cards: [{ k: "Fibre ÷ matrix heating per volume", v: fmt(r.ratio, 3), u: "", hl: true }, { k: "End-charge factor |F|", v: fmt(r.F, 4), u: "" },
          { k: "End field", v: fmt(r.E_end / 1e6, 4), u: "MV/m" }, { k: "Enhancement FEF·|F|", v: fmt(r.FEF * r.F, 4), u: "" },
          { k: "Air breakdown at applied", v: fmt(thr.air / 1e3, 3), u: "kV/m", hl: true }, { k: "Matrix breakdown at applied", v: fmt(thr.matrix / 1e3, 3), u: "kV/m" },
          { k: "Arc across a fibre break at", v: fmt(thr.paschen / 1e3, 3), u: "kV/m" }, { k: "Decay length 1/Re γ", v: fmt(r.decay_length * 1e3, 4), u: "mm" },
          { k: "Joule power per fibre", v: fmt(r.P_W), u: "W" }, { k: "Steady rise, isolated fibre", v: fmt(rise), u: "K" },
          { k: "Skin depth (radius " + fmt(v.a) + " µm)", v: fmt(delta * 1e6, 3), u: "µm", warn: delta < a }],
        plots: [plot({ title: "Along the fibre (amplitudes, normalised)", xlabel: "position z (mm)", ylabel: "normalised amplitude",
          series: [{ name: "|I| current", x: zmm, y: r.I.map((c) => C.cabs(c) / Imax) }, { name: "|q| line charge", x: zmm, y: r.q.map((c) => C.cabs(c) / qmax), dash: "6 4" },
            { name: "Joule heat ∝ |I|²", x: zmm, y: r.I.map((c) => (C.cabs(c) / Imax) ** 2), color: "#c2410c", fill: true }] }),
        plot({ title: "Fibre heating over matrix heating, per unit volume", xlabel: "fibre half-length l (m)", ylabel: "q_fibre / q_matrix", xlog: true, ylog: true,
          series: [{ name: "line model", x: Ls, y: sw.map((s) => s[0]) }], hlines: [{ y: 1, label: "equal heating" }], points: [{ x: l, y: r.ratio }] }),
        plot({ title: "Applied field for breakdown against fibre length", xlabel: "fibre half-length l (m)", ylabel: "applied peak field (V/m)", xlog: true, ylog: true, legendRight: true,
          series: [{ name: "air at the end", x: Ls, y: sw.map((s) => s[1]) }, { name: "matrix at the end", x: Ls, y: sw.map((s) => s[2]) }, { name: "arc across a break (Paschen)", x: Ls, y: sw.map((s) => s[3]) }],
          hlines: src.map(([n, e]) => ({ y: e, label: n })), vlines: [{ x: l, label: "this fibre" }] })],
        steps: [
          step("Skin depth of the fibre; the line model needs δ > a", { lhs: "\\delta", rhs: "1/\\sqrt{\\pi f\\mu_0\\sigma_f}", num: `1/\\sqrt{\\pi\\times${T(f)}\\times${T(M.MU0)}\\times${T(v.sig)}}`, res: `${T(delta * 1e6)}${u("\\mu m")}`, src: SRC.toray }),
          step("Logarithmic shape factor from the boundary-element polarisability", { lhs: "\\Lambda(l/a)", rhs: "\\tfrac{4\\pi}{3}(l/a)^3/\\alpha_{BEM}", num: `l/a=${T(l / a)}`, res: T(r.Lambda) }),
          step("Series impedance and shunt admittance per unit length", { lhs: "Z,\\ Y", rhs: "\\dfrac{1}{\\sigma_f\\pi a^2}+j\\omega\\dfrac{\\mu_0\\Lambda}{2\\pi},\\quad j\\omega\\dfrac{2\\pi\\varepsilon_0\\varepsilon^*}{\\Lambda}", num: `Z=${Tc(r.Zline)}${u("\\Omega\\,m^{-1}")},\\ Y=${Tc(r.Yline)}${u("S\\,m^{-1}")}`, res: "" }),
          step("Propagation constant and current decay length", { lhs: "\\gamma=\\sqrt{ZY},\\quad 1/\\mathrm{Re}\\,\\gamma", rhs: "", num: `\\gamma=${Tc(r.gamma)}${u("m^{-1}")}`, res: `${T(r.decay_length * 1e3)}${u("mm")}` }),
          step("Current along a fibre in an axial field", { lhs: "I(z)", rhs: "\\dfrac{E_0}{Z}\\left[1-\\dfrac{\\cosh\\gamma z}{\\cosh\\gamma l}\\right]", num: `|I(0)|=${T(C.cabs(r.I[(r.I.length - 1) / 2]))}${u("A")}`, res: "" }),
          step("End-charge factor (1 = fully charged)", { lhs: "F", rhs: "\\tanh(\\gamma l)/(\\gamma l)", num: `\\tanh(${Tc(C.cscale(r.gamma, l))})/${Tc(C.cscale(r.gamma, l))}`, res: `|F|=${T(r.F)}` }),
          step("Joule power and heating per unit volume", { lhs: "P,\\ q_f", rhs: "\\tfrac12\\mathrm{Re}(Z)\\int_{-l}^{l}|I|^2dz,\\quad P/(2\\pi a^2 l)", num: `P=${T(r.P_W)}${u("W")}`, res: `q_f=${T(r.q_fibre)}${u("W\\,m^{-3}")}` }),
          step("Matrix dielectric heating and the ratio", { lhs: "q_m=\\tfrac12\\omega\\varepsilon_0\\varepsilon''E_0^2,\\quad q_f/q_m", rhs: "", num: `q_m=${T(r.q_matrix)}${u("W\\,m^{-3}")}`, res: T(r.ratio) }),
          step("End field from the boundary-element enhancement", { lhs: "E_{end}", rhs: "\\mathrm{FEF}(l/a)\\,|F|\\,E_0", num: `${T(r.FEF)}\\times${T(r.F)}\\times${T(E)}`, res: `${T(r.E_end)}${u("V\\,m^{-1}")}` }),
          step("Applied fields for breakdown", { lhs: "E_0^{air},\\ E_0^{m},\\ E_0^{P}", rhs: "\\dfrac{E_{bd,air}}{\\mathrm{FEF}|F|},\\ \\dfrac{E_{bd,m}}{\\mathrm{FEF}|F|},\\ \\dfrac{V_P}{2l|F|}", num: `${T(thr.air)},\\ ${T(thr.matrix)},\\ ${T(thr.paschen)}\\,\\mathrm{V\\,m^{-1}}`, res: "" }),
          step("Closed form (1): charging length, long-fibre Λ", { lhs: "l_d", rhs: "a\\sqrt{\\Lambda\\sigma_f/(\\omega\\varepsilon_0\\varepsilon')}", num: `${T(a)}\\sqrt{${T(lamLong)}\\times${T(v.sig)}/(${T(w)}\\times${T(M.EPS0)}\\times${T(v.er)})}`, res: `${T(ld * 1e3)}${u("mm")}`, src: SRC.paper }),
          step("Closed form (2): Joule-over-dielectric crossover length", { lhs: "l^*", rhs: "a\\left[\\dfrac{15\\Lambda^2\\sigma_f\\varepsilon''}{8\\omega\\varepsilon_0\\varepsilon'^2}\\right]^{1/4}", num: "\\Lambda=\\Lambda(l^*/a)\\ \\text{(fixed point)}", res: `${T(ls * 1e6)}${u("\\mu m")}` }),
          step("Closed form (3): lowest air-breakdown field (fibre half-length near l_d)", { lhs: "E_0^*", rhs: "2.2\\,E_{bd}\\,a/l_d", num: `2.2\\times${T(v.Eair * 1e6)}\\times${T(a)}/${T(ld)}`, res: `${T(E0s)}${u("V\\,m^{-1}")}` }),
          step("Steady temperature rise of an isolated fibre (no neighbours, upper estimate)", { lhs: "\\Delta T", rhs: "\\dfrac{P\\,\\mathrm{asinh}(l/a)}{4\\pi k_m l}", num: `\\dfrac{${T(r.P_W)}\\,\\mathrm{asinh}(${T(l / a)})}{4\\pi\\times${T(v.k)}\\times${T(l)}}`, res: `${T(rise)}${u("K")}` }),
        ],
      };
    },
  });

  // 5. Fibre end (BEM) --------------------------------------------------------------------------
  def({
    id: "fibreend", n: 5, group: "Carbon fibre", title: "Fibre end: field enhancement (boundary elements)", scale: "10 µm",
    lead: "Field enhancement at the rounded end of a floating conducting fibre in a uniform axial field, from the axisymmetric boundary-element solution. The browser interpolates the published table; the local engine solves the boundary-element problem for any aspect ratio.",
    inputs: [num("ha", "Half-length / radius", "h/a", "–", 857), num("E0", "Applied peak field", "E_0", "kV/m", null, { shared: true })],
    run(v) {
      const F = M.fef(v.ha), L = M.lineLambda(v.ha), ev = 1.2 * Math.pow(v.ha + 2.15, 0.9), B = DATA.bem || { h_over_a: [], FEF: [] };
      const hs = M.logspace(0.4, 4, 100);
      return {
        cards: [{ k: "Apex enhancement FEF", v: fmt(F, 4), u: "", hl: true }, { k: "Electrostatic end field", v: fmt(F * v.E0 / 1e3, 4), u: "MV/m" },
          { k: "Shape factor Λ", v: fmt(L, 4), u: "" }, { k: "Edgcombe–Valdrè fit", v: fmt(ev, 4), u: "" }],
        plots: [plot({ title: "Apex field enhancement against aspect ratio", xlabel: "half-length / radius", ylabel: "FEF", xlog: true, ylog: true,
          series: [{ name: "interpolation used by the models", x: hs, y: hs.map(M.fef) }, { name: "boundary elements", x: B.h_over_a, y: B.FEF, markers: true, markersOnly: true, color: "#c2410c" },
            { name: "1.2 (h/a + 2.15)^0.9", x: hs, y: hs.map((x) => 1.2 * Math.pow(x + 2.15, 0.9)), dash: "6 4", color: "#475569" }], points: [{ x: v.ha, y: F }] })],
        engine: { label: "Solve the boundary-element problem for this aspect ratio", path: "api/bem", body: () => ({ h_over_a: v.ha }),
          show: (r) => `Exact solution at h/a = ${fmt(r.h_over_a)}: FEF = ${fmt(r.FEF, 6)}, polarisability α = ${fmt(r.alpha, 6)}, Λ = ${fmt(r.Lambda, 6)} (${r.panels} panels, ${fmt(r.seconds, 2)} s). Interpolated FEF: ${fmt(F, 6)}.` },
        tables: [{ title: "Verification against exact hemi-ellipsoid solutions", head: ["h/b", "exact", "boundary elements", "relative error"],
          rows: (DATA.bem_verification || []).map((r) => [fmt(r.h_over_b), fmt(r.exact, 8), fmt(r.BEM, 8), fmt(r.rel_err, 2)]) }],
        steps: [
          step("Boundary-integral equation for the surface charge (conductor at zero potential, ring kernels with image)", { lhs: "\\sum_j \\sigma_j\\!\\int_{\\Gamma_j}\\! G(\\mathbf r_i,\\mathbf r')\\,2\\pi r'\\,ds'", rhs: "-E_0 z_i", num: "\\text{collocation at panel midpoints}", res: "" }),
          step("Axisymmetric ring kernel", { lhs: "G", rhs: "\\dfrac{1}{4\\pi}\\dfrac{2}{\\pi}\\dfrac{K(m)}{\\sqrt{(r+r')^2+(z-z')^2}}", num: "m=\\dfrac{4rr'}{(r+r')^2+(z-z')^2}", res: "" }),
          step("Apex enhancement (interpolated in log–log between tabulated solutions)", { lhs: "\\mathrm{FEF}(h/a)", rhs: "-\\sigma_{apex}/(\\varepsilon_0E_0)", num: `h/a=${T(v.ha)}`, res: T(F) }),
          step("Line-model shape factor from the polarisability", { lhs: "\\Lambda", rhs: "\\dfrac{4\\pi (h/a)^3}{3\\,\\alpha}", num: `h/a=${T(v.ha)}`, res: T(L) }),
        ],
      };
    },
  });

  // 6. Interface ---------------------------------------------------------------------------------
  def({
    id: "interface", n: 6, group: "Carbon fibre", title: "Fibre–matrix interface: thermal stress against field traction", scale: "1–10 µm",
    lead: "Uniform heating of a fibre and its surroundings loads the interface through the mismatch of expansion (equation 4). Heat spreads over micrometres in about a millisecond, so the neighbourhood of a heated fibre warms almost uniformly.",
    presets: { key: "mat", map: POLYMERS, fields: { Em: "Y", num: "nu", am: "al", k: "k", rho: "rho", cp: "cp", er: "er" } },
    inputs: [sel("mat", "Matrix preset", Object.keys(POLYMERS), "Cured epoxy (LY1564/3487)"),
      num("Em", "Matrix modulus", "E_m", "GPa", 3.2), num("num", "Matrix Poisson ratio", "\\nu_m", "–", 0.35), num("am", "Matrix CTE", "\\alpha_m", "µε/K", 75),
      num("Ef", "Fibre transverse modulus", "E_f", "GPa", 15), num("nuf", "Fibre Poisson ratio", "\\nu_f", "–", 0.25), num("af", "Fibre transverse CTE", "\\alpha_f", "µε/K", 7),
      num("dT", "Temperature rise", "\\Delta T", "K", 10), num("S", "Transverse strength of the composite", "S_T", "MPa", 81),
      sep("Field traction at a fibre end"), num("E0", "Applied peak field", "E_0", "kV/m", null, { shared: true }), num("ef", "End-field enhancement FEF·|F|", "", "–", 390),
      num("er", "Matrix ε′", "\\varepsilon'", "–", 4.25), num("Ebd", "Matrix breakdown field", "E_{bd}", "MV/m", 17.7),
      sep("Heat spreading"), num("k", "Matrix conductivity", "k", "W/(m K)", 0.2), num("rho", "Matrix density", "\\rho", "kg/m³", 1150), num("cp", "Matrix heat capacity", "c_p", "J/(kg K)", 1200),
      num("Ldist", "Distance", "L", "µm", 10)],
    run(v) {
      const s1 = M.interfaceStressPerKelvin(v.Em * 1e9, v.num, v.am * 1e-6, v.Ef * 1e9, v.nuf, v.af * 1e-6), si = s1 * v.dT;
      const Eend = v.ef * v.E0 * 1e3, tr = 0.5 * M.EPS0 * v.er * Eend * Eend, trBd = 0.5 * M.EPS0 * v.er * (v.Ebd * 1e6) ** 2;
      const kap = v.k / (v.rho * v.cp), td = (v.Ldist * 1e-6) ** 2 / kap, rr = M.linspace(1, 10, 120);
      return {
        cards: [{ k: "Interface tension per kelvin", v: fmt(s1 / 1e6, 4), u: "MPa/K", hl: true }, { k: `Interface tension at ${fmt(v.dT)} K`, v: fmt(si / 1e6, 4), u: "MPa" },
          { k: "Rise that reaches the transverse strength", v: fmt(v.S * 1e6 / s1, 3), u: "K" }, { k: "Field traction at the fibre end", v: fmt(tr, 3), u: "Pa" },
          { k: "Tension per kelvin ÷ field traction", v: fmt(s1 / tr, 3), u: "", hl: true }, { k: "Heat-spreading time", v: fmt(td * 1e3, 3), u: "ms" }],
        plots: [plot({ title: `Radial stress outside the fibre at ΔT = ${fmt(v.dT)} K`, xlabel: "r / a", ylabel: "σ_r (MPa)",
          series: [{ name: "σ_r = σ_i (a/r)²", x: rr, y: rr.map((r) => si / 1e6 / (r * r)), color: "#be185d", fill: true }] }),
        ladder({ title: "Stresses at the interface (Pa)", unit: "Pa", items: [{ label: "Field traction at the fibre end, this field", v: tr, color: "#0e7490" },
          { label: "Field traction at matrix breakdown", v: trBd, color: "#0e7490" }, { label: "Thermal mismatch, 1 K", v: s1, color: "#be185d" },
          { label: `Thermal mismatch, ${fmt(v.dT)} K`, v: si, color: "#be185d" }, { label: "Transverse strength", v: v.S * 1e6, color: "#475569" }] })],
        steps: [
          step("Equation (4): interface tension per kelvin, concentric cylinders, plane strain", { lhs: "\\dfrac{\\sigma_i}{\\Delta T}", rhs: "\\dfrac{(1+\\nu_m)\\alpha_m-(1+\\nu_f)\\alpha_f}{(1+\\nu_m)/E_m+(1+\\nu_f)(1-2\\nu_f)/E_f}", num: `\\dfrac{${T(1 + v.num)}\\times${T(v.am * 1e-6)}-${T(1 + v.nuf)}\\times${T(v.af * 1e-6)}}{${T(1 + v.num)}/${T(v.Em * 1e9)}+${T(1 + v.nuf)}\\times${T(1 - 2 * v.nuf)}/${T(v.Ef * 1e9)}}`, res: `${T(s1)}${u("Pa\\,K^{-1}")}`, src: SRC.paper }),
          step("Radial stress in the matrix (Lamé)", { lhs: "\\sigma_r(r)", rhs: "\\sigma_i\\,(a/r)^2,\\quad \\sigma_\\theta=-\\sigma_i(a/r)^2", num: `\\sigma_i=${T(s1)}\\times${T(v.dT)}`, res: `${T(si)}${u("Pa")}` }),
          step("Electrostatic (Maxwell) traction at the fibre end", { lhs: "t_E", rhs: "\\tfrac12\\varepsilon_0\\varepsilon' E_{end}^2,\\quad E_{end}=\\mathrm{FEF}|F|E_0", num: `\\tfrac12\\times${T(M.EPS0)}\\times${T(v.er)}\\times(${T(Eend)})^2`, res: `${T(tr)}${u("Pa")}` }),
          step("Time for heat to spread over a distance L", { lhs: "t", rhs: "L^2/\\kappa,\\quad \\kappa=k/(\\rho c_p)", num: `(${T(v.Ldist * 1e-6)})^2/${T(kap)}`, res: `${T(td)}${u("s")}` }),
        ],
      };
    },
  });

  // 7. Fracture -----------------------------------------------------------------------------------
  def({
    id: "fracture", n: 7, group: "Fracture", title: "Crack growth: the glass-transition switch", scale: "0.2 mm",
    lead: "Fracture near a heated fibre changes when the interface region crosses its glass transition. The fibre heating in the phase-field cases is imposed, not computed from the field: a fibre as short as the one in the 0.2 mm cell would not heat measurably, and in millimetre fibres the ends heat far less than mid-length (see Fibre–resin cracking). The modulus law below is the one used in the phase-field model; the tables and curves are its outputs. With the local engine connected, any matrix and heating case can be run.",
    inputs: [num("Tg", "Glass transition", "T_g", "°C", 45), num("w", "Transition width", "w", "K", 10), num("Eg", "Glassy modulus", "E_g", "GPa", 3.2),
      num("rr", "Rubbery / glassy modulus", "E_r/E_g", "–", 0.01), num("T0", "Starting temperature", "T_0", "°C", 25), num("dT", "Heating", "\\Delta T", "K", 50),
      sel("pfmat", "Phase-field results for", Object.keys(DATA.phasefield ? DATA.phasefield.materials : {}), "epoxy in-process (Tg 45 C)")],
    run(v) {
      const Ehot = M.modulusLaw(v.T0 + v.dT, v.Eg, v.Eg * v.rr, v.Tg, v.w), th = (v.T0 + v.dT - v.Tg) / v.w, Ts = M.linspace(0, 200, 201);
      const pf = DATA.phasefield ? DATA.phasefield.materials[v.pfmat] : null;
      const plots = [plot({ title: "Modulus against temperature", xlabel: "temperature (°C)", ylabel: "E / E_g", ylog: true,
        series: [{ name: "E(T)/E_g", x: Ts, y: Ts.map((t) => M.modulusLaw(t, v.Eg, v.Eg * v.rr, v.Tg, v.w) / v.Eg) }],
        vlines: [{ x: v.Tg, label: "T_g" }, { x: v.T0 + v.dT, label: "heated", color: "#c2410c" }], points: [{ x: v.T0 + v.dT, y: Ehot / v.Eg, color: "#c2410c" }] })];
      const tables = [];
      if (pf) {
        const names = Object.keys(pf);
        plots.push(plot({ title: `Phase-field force–displacement, ${v.pfmat}`, xlabel: "top displacement (µm)", ylabel: "force (kN/m)",
          series: names.map((n, i) => ({ name: n, x: pf[n].u_um, y: pf[n].F_kN_per_m, dash: n === "reference" ? "6 4" : "", color: n === "reference" ? "#475569" : COLORS[i % COLORS.length], width: n === "reference" ? 2.4 : 1.6 })), legendRight: true }));
        tables.push({ title: "Phase-field crack-growth load, change from the unheated reference", head: ["case"].concat(Object.keys(DATA.phasefield.materials)),
          rows: names.map((n) => [n].concat(Object.keys(DATA.phasefield.materials).map((m) => `${fmt(DATA.phasefield.materials[m][n].change_pct, 3)} %${DATA.phasefield.materials[m][n].peak_reached ? "" : " (no peak)"}`))) });
      }
      return {
        cards: [{ k: "Heated temperature", v: fmt(v.T0 + v.dT, 4), u: "°C" }, { k: "Normalised distance from T_g, θ", v: fmt(th, 3), u: "", hl: true },
          { k: "Modulus when heated", v: fmt(Ehot, 3), u: "GPa" }, { k: "Softening 1 − E/E_g", v: fmt(1 - Ehot / v.Eg, 3), u: "", warn: th > 0 }],
        plots, tables,
        engine: { label: "Run a phase-field case (local engine)", form: true },
        steps: [
          step("Glass-to-rubber modulus law used by the fracture model", { lhs: "E(T)", rhs: "E_r+\\tfrac12(E_g-E_r)\\left[1-\\tanh\\dfrac{T-T_g}{w}\\right]", num: `${T(v.Eg * v.rr)}+\\tfrac12(${T(v.Eg)}-${T(v.Eg * v.rr)})\\left[1-\\tanh\\dfrac{${T(v.T0 + v.dT)}-${T(v.Tg)}}{${T(v.w)}}\\right]`, res: `${T(Ehot)}${u("GPa")}` }),
          step("The switch: sign of the normalised distance from T_g", { lhs: "\\theta", rhs: "(T-T_g)/w", num: `(${T(v.T0 + v.dT)}-${T(v.Tg)})/${T(v.w)}`, res: T(th) }),
          step("AT2 phase-field energy minimised at each load step", { lhs: "\\Pi(\\mathbf u,d)", rhs: "\\int_\\Omega (1-d)^2\\psi^+(\\boldsymbol\\varepsilon-\\boldsymbol\\varepsilon^{th})+\\psi^-\\,d\\Omega+\\int_\\Omega G_c\\!\\left(\\dfrac{d^2}{2\\ell}+\\dfrac{\\ell}{2}|\\nabla d|^2\\right)d\\Omega", num: "\\boldsymbol\\varepsilon^{th}=\\alpha\\,\\Delta T\\,\\mathbf I", res: "" }),
        ],
      };
    },
  });

  // 8. Laminate absorption -------------------------------------------------------------------------
  def({
    id: "laminate", n: 8, group: "Laminate", title: "Laminate: reflection, absorption depth", scale: "0.1–25 mm",
    lead: "Exact normal-incidence plane-wave solution through a stack of conducting plies (input-impedance recursion, thin sublayers). Each ply's conductivity depends on whether the field runs along or across its fibres.",
    inputs: [sel("lay", "Layup", ["UD (all 0°)", "Cross-ply 0/90"], "UD (all 0°)"), num("np", "Number of plies", "N", "–", 24), num("t", "Ply thickness", "t", "mm", 0.25),
      sel("pol", "Field direction", ["across 0° fibres (y)", "along 0° fibres (x)"], "across 0° fibres (y)"),
      num("sL", "Conductivity along fibres", "\\sigma_L", "S/m", 1e4, { help: "9,155–10,762 S/m at Vf ≈ 0.61 (J. Compos. Sci. 2025)" }),
      num("sT", "Conductivity across fibres", "\\sigma_T", "S/m", 73, { help: "62–84 S/m measured; set by fibre contacts (band 30–200)" }),
      num("er", "Ply permittivity", "\\varepsilon_r", "–", 12), num("f", "Frequency", "f", "GHz", 2.45)],
    run(v) {
      const f = v.f * 1e9, pol = v.pol.includes("(x)") ? "x" : "y", n = Math.max(1, Math.round(v.np));
      const lay = Array.from({ length: n }, (_, i) => (v.lay.startsWith("Cross") && i % 2 ? 90 : 0));
      const res = M.solveLayers(M.plyStack(lay, v.t * 1e-3, pol, v.sL, v.sT), f, v.er), d90 = M.depthFraction(res, 0.9);
      const dT = M.skinDepth(v.sT, f), dL = M.skinDepth(v.sL, f), cum = []; let s = 0;
      res.q.forEach((q, i) => { s += q * res.dz[i]; cum.push(s / res.A); });
      const zmm = res.z.map((z) => z * 1e3);
      return {
        cards: [{ k: "Reflected", v: fmt(res.R * 100, 4), u: "%" }, { k: "Absorbed", v: fmt(res.A * 100, 4), u: "%" }, { k: "Transmitted", v: fmt(res.T * 100, 3), u: "%" },
          { k: "Depth holding 90 % of absorbed power", v: fmt(d90 * 1e3, 3), u: "mm", hl: true }, { k: "Closed form (ln10/2)·δ_T", v: fmt(Math.log(10) / 2 * dT * 1e3, 3), u: "mm" },
          { k: "Skin depth across / along", v: `${fmt(dT * 1e3, 3)} / ${fmt(dL * 1e3, 3)}`, u: "mm" }],
        plots: [plot({ title: "Absorbed power per unit volume per unit incident flux", xlabel: "depth (mm)", ylabel: "q (1/m)", ylog: true,
          series: [{ name: "q(z)", x: zmm, y: res.q, color: "#c2410c", fill: true }], vlines: [{ x: d90 * 1e3, label: "90 %" }] }),
        plot({ title: "Cumulative absorbed fraction", xlabel: "depth (mm)", ylabel: "fraction of absorbed power", series: [{ name: "", x: zmm, y: cum }], hlines: [{ y: 0.9, label: "90 %" }] })],
        sweep: { label: "Frequency sweep 0.9–18 GHz (both field directions)", run: () => {
          const fs = M.logspace(Math.log10(0.9e9), Math.log10(18e9), 22);
          const d = (p) => fs.map((ff) => M.depthFraction(M.solveLayers(M.plyStack(lay, v.t * 1e-3, p, v.sL, v.sT), ff, v.er), 0.9) * 1e3);
          return plot({ title: "Depth holding 90 % of the absorbed power", xlabel: "frequency (Hz)", ylabel: "depth (mm)", xlog: true, ylog: true,
            series: [{ name: "field across 0° fibres", x: fs, y: d("y"), markers: true }, { name: "field along 0° fibres", x: fs, y: d("x"), markers: true }], vlines: [{ x: f, label: "this f" }] });
        } },
        steps: [
          step("Complex permittivity of a ply for the field direction", { lhs: "\\varepsilon^*", rhs: "\\varepsilon_r - j\\,\\sigma/(\\omega\\varepsilon_0)", num: `\\sigma\\in\\{\\sigma_L=${T(v.sL)},\\ \\sigma_T=${T(v.sT)}\\}`, res: "" }),
          step("Propagation constant and wave impedance of each sublayer", { lhs: "\\gamma,\\ \\eta", rhs: "j\\omega\\sqrt{\\mu_0\\varepsilon_0\\varepsilon^*},\\quad \\sqrt{\\mu_0/(\\varepsilon_0\\varepsilon^*)}", num: `\\text{sublayers of }10\\,\\mu\\text{m}`, res: "" }),
          step("Input impedance from the back face (air behind)", { lhs: "Z_{in,j}", rhs: "\\eta_j\\dfrac{Z_{in,j+1}+\\eta_j\\tanh\\gamma_jd_j}{\\eta_j+Z_{in,j+1}\\tanh\\gamma_jd_j},\\quad Z_{in,N+1}=\\eta_0", num: "", res: "" }),
          step("Reflection and energy balance", { lhs: "\\Gamma", rhs: "\\dfrac{Z_{in,1}-\\eta_0}{Z_{in,1}+\\eta_0},\\quad R=|\\Gamma|^2,\\ R+T+A=1", num: `R=${T(res.R)},\\ T=${T(res.T)},\\ A=${T(res.A)}`, res: "" }),
          step("Absorbed power density per unit incident flux", { lhs: "q(z)", rhs: "\\tfrac12\\omega\\varepsilon_0\\varepsilon''|E(z)|^2\\,\\cdot 2\\eta_0\\quad[\\mathrm{m^{-1}}]", num: "", res: "" }),
          step("Closed form: 90 % depth from the skin depth across fibres", { lhs: "d_{90}", rhs: "\\tfrac{\\ln 10}{2}\\,\\delta_T,\\quad \\delta_T=1/\\sqrt{\\pi f\\mu_0\\sigma_T}", num: `\\tfrac{\\ln10}{2}\\times${T(dT)}`, res: `${T(Math.log(10) / 2 * dT * 1e3)}${u("mm")}`, src: SRC.kwak }),
        ],
      };
    },
  });

  // 9. Cure -------------------------------------------------------------------------------------------
  def({
    id: "cure", n: 9, group: "Laminate", title: "Laminate heating and cure through the thickness", scale: "mm – cm",
    lead: "One-dimensional conduction with cure exotherm (Kamal–Sourour kinetics) and convection at both faces, under an oven cycle or microwave heating that is switched on while the face is below the cycle temperature. Absorbed power comes from the layered-wave solution of module 8.",
    live: false, runLabel: "Run the cure simulation",
    inputs: [sel("mode", "Heating", ["oven", "microwave (2.45 GHz)"], "oven"), num("L", "Thickness", "L", "mm", 25), num("rate", "Ramp rate", "", "K/min", 2), num("hold", "Hold temperature", "", "°C", 80),
      num("hours", "Duration", "", "h", 4), num("dt", "Time step", "\\Delta t", "s", 1),
      sep("Material"), num("rho", "Density", "\\rho", "kg/m³", 1550), num("cp", "Heat capacity", "c_p", "J/(kg K)", 1100), num("kz", "Through-thickness conductivity", "k_z", "W/(m K)", 0.6),
      num("wr", "Resin weight fraction", "w_r", "–", 0.31), num("Hr", "Reaction enthalpy", "H_r", "kJ/kg", 450), num("Ea", "Activation energy", "E_a", "kJ/mol", 60),
      num("m", "Autocatalytic exponent", "m", "–", 0.5), num("n", "Reaction order", "n", "–", 1.5), num("a2r", "A₂/A₁", "", "–", 5), num("A1", "Pre-exponential factor", "A_1", "1/s", 82832.6, { help: "Calibrated so that a 6 mm oven cure peaks at 91 °C at the centre (Esposito et al. 2016)" }),
      num("hc", "Face convection coefficient", "h", "W/(m² K)", 25),
      sep("Microwave"), num("smax", "Incident flux when on", "S_{max}", "W/m²", 3e4), num("sL", "Ply conductivity along", "\\sigma_L", "S/m", 1e4), num("sT", "Ply conductivity across", "\\sigma_T", "S/m", 73)],
    run(v) {
      const p = { thickness: v.L * 1e-3, rho: v.rho, cp: v.cp, kz: v.kz, resin_wt: v.wr, h_r: v.Hr * 1e3, ea: v.Ea * 1e3, m: v.m, n: v.n, a2r: v.a2r, h_conv: v.hc };
      const mw = v.mode.startsWith("micro"), qp = mw ? M.microwaveProfile(p, v.sL, v.sT) : null;
      const out = M.cureRun(p, v.A1, mw ? "mw" : "oven", { dt: v.dt, tEnd: v.hours * 3600, qProfile: qp, sMax: v.smax, record: Math.max(1, Math.round(60 / v.dt)), rate: v.rate, hold: v.hold });
      const tm = out.rec.map((r) => r.t / 60), c = out.z.length >> 1, zmm = out.z.map((z) => z * 1e3), kap = v.kz / (v.rho * v.cp);
      const pick = [0.1, 0.25, 0.4, 0.6, 0.9].map((fr) => out.rec[Math.min(out.rec.length - 1, Math.round(fr * (out.rec.length - 1)))]);
      return {
        cards: [{ k: "Centre peak", v: fmt(out.centre_peak_c, 4), u: "°C", hl: true }, { k: "Face peak", v: fmt(out.face_peak_c, 4), u: "°C" },
          { k: "Largest through-thickness difference", v: fmt(out.max_gradient_k, 3), u: "K" }, { k: "Lowest degree of cure", v: fmt(out.min_cure, 4), u: "" },
          { k: "Centre degree of cure", v: fmt(out.centre_cure, 4), u: "" }, { k: "Conduction time (L/2)²/κ", v: fmt((v.L * 1e-3 / 2) ** 2 / kap, 3), u: "s" }],
        actions: [{ label: "Calibrate A₁: 6 mm oven cure peaks at 91 °C", fn: (set) => { const a1 = M.calibrateRate(Object.assign({}, p, { thickness: 6e-3 }), 91.0, 3, 9, 2, { rate: v.rate, hold: v.hold }); set({ A1: +a1.toPrecision(6) }); } }],
        plots: [plot({ title: "Temperature against time", xlabel: "time (min)", ylabel: "temperature (°C)",
          series: [{ name: "centre", x: tm, y: out.rec.map((r) => r.T[c]), color: "#c2410c" }, { name: "face", x: tm, y: out.rec.map((r) => r.T[0]), color: "#1f5fae" },
            { name: mw ? "control set point" : "oven air", x: tm, y: out.rec.map((r) => M.rampHold(r.t, v.rate, 25, v.hold) - 273.15), dash: "6 4", color: "#475569" }] }),
        plot({ title: "Temperature through the thickness", xlabel: "depth (mm)", ylabel: "temperature (°C)",
          series: pick.map((r) => ({ name: `${fmt(r.t / 60, 3)} min`, x: zmm, y: r.T })) }),
        plot({ title: "Degree of cure", xlabel: "time (min)", ylabel: "α", series: [{ name: "centre", x: tm, y: out.rec.map((r) => r.alpha[c]), color: "#c2410c" }, { name: "face", x: tm, y: out.rec.map((r) => r.alpha[0]), color: "#1f5fae" }] })],
        steps: [
          step("Heat balance through the thickness", { lhs: "\\rho c_p\\dfrac{\\partial T}{\\partial t}", rhs: "k_z\\dfrac{\\partial^2T}{\\partial z^2}+\\rho\\,w_r H_r\\dfrac{d\\alpha}{dt}+q_{mw}(z)", num: "", res: "" }),
          step("Cure kinetics (Kamal–Sourour)", { lhs: "\\dfrac{d\\alpha}{dt}", rhs: "(k_1+A_2k_1\\alpha^m)(1-\\alpha)^n,\\quad k_1=A_1e^{-E_a/RT}", num: `A_1=${T(v.A1)},\\ E_a=${T(v.Ea * 1e3)},\\ m=${T(v.m)},\\ n=${T(v.n)}`, res: "" }),
          step("Faces: convection to air (implicit, Biot number per cell)", { lhs: "-k_z\\,\\partial T/\\partial n", rhs: "h\\,(T-T_{air})", num: `\\mathrm{Bi}=h\\Delta z/k_z=${T(v.hc * 0.25e-3 / v.kz)}`, res: "" }),
          step("Microwave source, switched on while the face is below the cycle", { lhs: "q_{mw}(z)", rhs: "S_{max}\\,[q_1(z)+q_1(L-z)]\\ \\text{if}\\ T_{face}<T_{cycle}(t)", num: `S_{max}=${T(v.smax)}${u("W\\,m^{-2}")}`, res: "" }),
          step("Conduction time scale of the core", { lhs: "t_c", rhs: "(L/2)^2/\\kappa", num: `(${T(v.L * 1e-3 / 2)})^2/${T(kap)}`, res: `${T((v.L * 1e-3 / 2) ** 2 / kap)}${u("s")}`, src: SRC.esposito }),
        ],
      };
    },
  });

  // 10. Gratings --------------------------------------------------------------------------------------
  def({
    id: "grating", n: 10, group: "Measurement", title: "Fibre-Bragg-grating conversion and field from heating rate", scale: "grating, 10 mm",
    lead: "Equation 6 converts grating wavelengths to temperature and strain; equation 7 infers the field from the heating rate. The field from equation 7 is the r.m.s. value; the peak field is √2 larger.",
    inputs: [num("lT0", "Temperature grating, reference", "\\lambda_{T,0}", "nm", 1531.0), num("lT", "Temperature grating, now", "\\lambda_T", "nm", 1531.15),
      num("lS0", "Strain grating, reference", "\\lambda_{S,0}", "nm", 1534.0), num("lS", "Strain grating, now", "\\lambda_S", "nm", 1535.0),
      num("ad", "Thermo-optic coefficient", "\\alpha_\\delta", "1/K", 6.24e-6), num("kk", "Strain sensitivity", "k", "–", 0.78),
      sep("Field from the heating rate (equation 7)"), num("rate", "Heating rate", "\\dot T", "K/s", 1.4), num("rho", "Beam density", "\\rho", "kg/m³", 1331), num("c", "Beam heat capacity", "c", "J/(kg K)", 1085),
      num("f", "Frequency", "f", "GHz", 2.45), num("el", "Loss factor", "\\varepsilon''", "–", 0.2), num("L", "Internal-field factor of particles", "|L|", "–", 0.157), num("Ec", "Coercive field", "E_c", "MV/m", 0.1),
      sep("Adhesive bond"), num("aa", "Adhesive CTE", "\\alpha_a", "µε/K", 90), num("ac", "Composite CTE", "\\alpha_c", "µε/K", 60), num("dT", "Temperature rise", "\\Delta T", "K", 13)],
    run(v) {
      const rT = (v.lT - v.lT0) / v.lT0, rS = (v.lS - v.lS0) / v.lS0, g = M.gratingConvert(rT, rS, v.ad, v.kk);
      const Erms = M.fieldFromHeatingRate(v.rho, v.c, v.rate, v.f * 1e9, v.el), Epk = Math.SQRT2 * Erms, Ein = v.L * Epk, mm = (v.aa - v.ac) * 1e-6 * v.dT;
      return {
        cards: [{ k: "Temperature change", v: fmt(g.dT, 4), u: "K" }, { k: "Mechanical strain", v: fmt(g.strain * 1e6, 4), u: "µε", hl: true },
          { k: "Field, r.m.s. (equation 7)", v: fmt(Erms / 1e3, 3), u: "kV/m" }, { k: "Field, peak", v: fmt(Epk / 1e3, 3), u: "kV/m" },
          { k: "Peak field inside a particle", v: fmt(Ein / 1e3, 3), u: "kV/m" }, { k: "Coercive ÷ particle field", v: fmt(v.Ec * 1e6 / Ein, 3), u: "", hl: true },
          { k: "Adhesive–composite mismatch", v: fmt(mm * 1e6, 4), u: "µε" }],
        steps: [
          step("Relative wavelength shifts", { lhs: "\\dfrac{\\Delta\\lambda}{\\lambda}", rhs: "\\dfrac{\\lambda-\\lambda_0}{\\lambda_0}", num: `${T(rT)},\\ ${T(rS)}`, res: "" }),
          step("Equation (6): temperature from the unbonded grating", { lhs: "\\Delta T", rhs: "\\dfrac{\\Delta\\lambda_T/\\lambda_T}{\\alpha_\\delta}", num: `${T(rT)}/${T(v.ad)}`, res: `${T(g.dT)}${u("K")}` }),
          step("Equation (6): mechanical strain from the bonded grating", { lhs: "\\varepsilon", rhs: "\\dfrac{\\Delta\\lambda_S/\\lambda_S-\\alpha_\\delta\\Delta T}{k}", num: `(${T(rS)}-${T(v.ad)}\\times${T(g.dT)})/${T(v.kk)}`, res: T(g.strain) }),
          step("Equation (7): r.m.s. field from the adiabatic heating rate", { lhs: "E_{rms}", rhs: "\\sqrt{\\dfrac{\\rho c\\,\\dot T}{\\omega\\varepsilon_0\\varepsilon''}}", num: `\\sqrt{\\dfrac{${T(v.rho)}\\times${T(v.c)}\\times${T(v.rate)}}{${T(2 * Math.PI * v.f * 1e9)}\\times${T(M.EPS0)}\\times${T(v.el)}}}`, res: `${T(Erms)}${u("V\\,m^{-1}")},\\quad E_{pk}=\\sqrt2E_{rms}=${T(Epk)}` }),
          step("Mismatch strain built in the adhesive bond", { lhs: "\\varepsilon_{mis}", rhs: "(\\alpha_a-\\alpha_c)\\,\\Delta T", num: `(${T(v.aa)}-${T(v.ac)})\\times10^{-6}\\times${T(v.dT)}`, res: T(mm) }),
        ],
      };
    },
  });

  // ------------------------------------------------------------------ overview: video and worked example
  function openWith(id, vals, run) {          // open a module with given inputs (and run it)
    const m = MODS.find((x) => x.id === id);
    STATE[id] = { v: Object.assign(defaults(m), vals), autorun: !!run, sharedSeen: SHARED.E0 };   // keep a field given in vals
    if (location.hash === "#" + id) go(id); else location.hash = id;
  }
  // ------------------------------------------------------------------ citation
  const doiUrl = () => (DOI ? "https://doi.org/" + DOI : REPO);
  const CITE = {
    software: () => `Yazdani Nezhad, H. (${RELEASED}). ${TITLE} (version ${VERSION}) [Software]. ${DOI ? "Zenodo. " : ""}${doiUrl()}`,
    article: () => "Yazdani Nezhad, H. et al. Fibres, not fields, turn microwaves into fracture in polymer composites. Manuscript under review (2026).",
    bibtex: () => ["@software{microfract,", "  author    = {Yazdani Nezhad, Hamed},", `  title     = {${TITLE}},`, `  year      = {${RELEASED}},`, `  version   = {${VERSION}},`,
      ...(DOI ? ["  publisher = {Zenodo},", `  doi       = {${DOI}},`] : []), `  url       = {${doiUrl()}}`, "}"].join("\n"),
  };
  function copyBtn(text, label = "Copy") {
    const b = h("button", { class: "b", onclick: async () => {
      try { await navigator.clipboard.writeText(text()); b.textContent = "Copied"; setTimeout(() => { b.textContent = label; }, 1500); } catch (e) { copyDialog("citation.txt", text()); } } }, label);
    return b;
  }
  function citeBlock(id) {
    const item = (kicker, text) => h("div", { class: "citeitem" }, h("div", { class: "k" }, kicker), h("div", { class: "citetext" }, text()), h("div", { class: "btnrow" }, copyBtn(text)));
    return h("section", { id, class: "cite" },
      h("h2", {}, "How to cite"),
      h("p", {}, "Please cite the software for the models, the code and this page, and the article for the published results.",
        DOI ? ` The DOI is permanent and points to the archived copy of version ${VERSION}.` : null),
      DOI ? h("p", {}, h("a", { class: "doi", href: doiUrl(), target: "_blank", rel: "noopener" }, h("span", {}, "DOI"), DOI)) : null,
      item("Software", CITE.software), item("Article", CITE.article),
      h("details", { class: "steps-box" }, h("summary", {}, "BibTeX entry for the software"), h("pre", { class: "bib" }, CITE.bibtex()), h("div", { class: "btnrow" }, copyBtn(CITE.bibtex))));
  }
  // ------------------------------------------------------------------ worked research: fibre-resin cracking
  function crackTiles() {
    return h("div", { class: "results rh-tiles" }, [
      ["65 K / 8 K", "Temperature rise at mid-length and at the end of one 3 mm fibre (2.45 GHz, 11 kV/m)"],
      ["10.7 kV/m", "Field that brings the mid-length interface of a 3 mm fibre to the glass transition; 81 kV/m at 1 mm, 2.8 kV/m at 10 mm"],
      ["86–88 °C", "The interface across the fibres gives way under a held 27 MPa, half the strength at 25 °C"],
      ["−42 %, then × 9", "Resin strain energy first falls as the resin softens, then rises as the interface opens"],
    ].map(([v, k], i) => h("div", { class: "res" + (i === 2 ? " hl" : "") }, h("div", { class: "v" }, v), h("div", { class: "k" }, k))));
  }
  function crackScrubber() {
    const C = window.CRACKING || {}, F = C.frames || [], meta = C.meta || [];
    if (!F.length) return h("div", {});
    let i = Math.max(0, meta.findIndex((m) => m.T === 88)), timer = null;
    const pct = (x) => (x * 100).toFixed(0) + " %", LABEL = "▶ Play 25 → 100 °C";
    const img = h("img", { class: "scr-img", alt: "Resin strain-energy density and interface state in a fibre cross-section and at a fibre end, at the temperature set by the slider" });
    const Tlab = h("span", { class: "scr-T" }), slider = h("input", { type: "range", min: 0, max: F.length - 1, step: 1, "aria-label": "Temperature step" });
    const out = { rve: h("span", {}), end: h("span", {}) };
    const show = (k) => {
      i = k; img.src = F[k]; slider.value = k; const m = meta[k]; Tlab.textContent = m.T + " °C";
      for (const key of ["rve", "end"]) out[key].textContent = `${pct(m[key].soft)} past peak strength · ${pct(m[key].open)} open · resin strain energy × ${m[key].energy >= 10 ? m[key].energy.toFixed(0) : m[key].energy.toFixed(2)}`;
    };
    const stop = () => { if (timer) { clearInterval(timer); timer = null; play.textContent = LABEL; } };
    const play = h("button", { class: "b primary", onclick: () => {
      if (timer) return stop();
      show(0); play.textContent = "■ Stop";
      timer = setInterval(() => { if (!img.isConnected || i >= F.length - 1) return stop(); show(i + 1); }, 450); } }, LABEL);
    slider.addEventListener("input", () => { stop(); show(+slider.value); });
    show(i);
    return h("figure", { class: "card scr" }, img,
      h("div", { class: "scr-ctl" }, play, h("label", { class: "scr-sl" }, h("span", {}, "Temperature"), slider), Tlab),
      h("div", { class: "scr-read" }, h("div", {}, h("b", {}, "Across the fibres: "), out.rve), h("div", {}, h("b", {}, "Fibre end: "), out.end)),
      h("figcaption", { class: "note" }, "Drag the slider or press Play. The stress is held while the temperature rises. Colour: elastic strain-energy density in the resin. ",
        h("span", { class: "key kw" }), " interface past its peak strength; ", h("span", { class: "key kr" }), " interface fully open; grey: fibres. The resin is elastic and each cell is at one temperature."));
  }
  function crackChecks() {
    const row = (cls, tag, text) => h("li", {}, h("span", { class: "chip " + cls }, tag), h("span", {}, text));
    return h("ul", { class: "checks" },
      row("ok", "Verified", "Fibre current against boundary elements (within 1 % from length/diameter 100), power balance (0.04 %), and peak stress within 1 % between meshes and 6 % between fibre arrangements."),
      row("ok", "Compared", "Loss-tangent peaks of short fibres against measurement (Breiss 2020): 17.9 against 15 GHz at 3 mm and 8.0 against 8 GHz at 6 mm, with one fibre conductivity fitted to the 6 mm peak."),
      row("no", "Not reproduced", "The 12 mm loss-tangent peak, and the strength lost by laminates after oven irradiation (Nguyen 2012): the model has no resin decomposition, arcing or delamination."),
      row("open", "Not yet measured", "Debonding under a held load in a microwave field. This is the experiment the model calls for."));
  }
  function researchHighlight() {
    const stepc = (n, title, text, extra) => h("div", { class: "rh-step" }, h("h3", {}, h("span", { class: "wxn" }, n), title), h("p", {}, text), extra || null);
    return h("section", { id: "research", class: "wx rh" },
      h("div", { class: "kicker" }, "Worked research"),
      h("h2", {}, "Where and when a microwave-heated carbon fibre cracks its resin"),
      h("p", {}, "A study built on the models of this page. It follows one question from the applied field to an open crack between fibre and epoxy, and states what has been checked and what has not."),
      crackTiles(), crackScrubber(),
      h("div", { class: "rh-steps" },
        stepc(1, "The field heats the fibre, unevenly", "The induced current is largest at mid-length and zero at the ends. A 3 mm fibre is 65 K warmer at mid-length and 8 K at its ends. A fibre shorter than about 0.1 mm does not heat measurably. The fast line model of module 4 gives one value for the same fibre, 45 K.",
          h("div", { class: "btnrow" }, h("button", { class: "b", onclick: () => openWith("fibre", { l: 1.5, E0: 11 }) }, "Open module 4 with this fibre"))),
        stepc(2, "The resin softens at the interface", "At its glass transition (87 °C here) the epoxy in the model falls from 3 GPa to 30 MPa, and the strength and toughness of the fibre–resin interface fall with it."),
        stepc(3, "A sharp crack opens under load", "A cohesive crack follows the interface. Under a held load it opens within a few kelvin of the glass transition. The model therefore predicts opening at mid-length, where the fibre is hottest, before the ends.")),
      h("h3", {}, "What has been checked"), crackChecks(),
      h("div", { class: "btnrow" }, h("a", { class: "b primary", href: "#cracking" }, "Full results, figures and limits"),
        h("a", { class: "b", href: (window.CRACKING || {}).zip, download: "mwfrac.zip" }, "Download the code (zip)"), h("a", { class: "b", href: "#cite" }, "How to cite")));
  }
  function heroVideo(allowAuto) {
    const reduce = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    const auto = allowAuto && !INTRO_PLAYED && !reduce;
    const v = h("video", { class: "hero-video", controls: "", muted: "", playsinline: "", preload: auto ? "auto" : "metadata",
      poster: (location.hostname.endsWith("github.io") ? "" : SITE) + VIDEO.poster, "aria-label": "Fibres, not fields: animated explainer of the paper, no sound" },
      h("source", { src: VIDEO.file, type: "video/mp4" }), h("source", { src: SITE + VIDEO.file, type: "video/mp4" }));
    v.muted = true;
    v.lastChild.addEventListener("error", () => v.replaceWith(h("div", { class: "note" }, "The explainer video plays on the public site: ", ext(SITE, SITE.replace("https://", "")), ".")));
    if (auto) { INTRO_PLAYED = true; v.setAttribute("autoplay", ""); v.autoplay = true; }
    return h("figure", { class: "hero" }, v,
      h("figcaption", {}, h("b", {}, "Fibres, not fields"), ": the paper in two and a half minutes, from a 12 cm wave down to 0.1 nm bonds and back up to the laminate. No sound. ",
        "Panels marked MODEL OUTPUT are drawn from the models on this page. ", ext(SITE + VIDEO.file, `Download the video (MP4, ${VIDEO.mb} MB)`), "."));
  }
  function workedExample() {
    const box = h("section", { id: "worked-example", class: "wx" });
    const peek = POLYMERS["PEEK 450G"], bd = M.breakdownFields(10e-3, 2.45e9, peek.er, peek.el, peek.Ebd * 1e6);
    const lam = { lay: "UD (all 0°)", np: 1, t: 0.25, pol: "across 0° fibres (y)", sL: 1e4, sT: 73, er: 12, f: 2.45 };
    const btn = (label, fn) => h("button", { class: "b primary", onclick: fn }, label);
    const stepHead = (n, title) => h("h3", {}, h("span", { class: "wxn" }, n), title);
    box.append(
      h("div", { class: "kicker" }, "Worked example"), h("h2", {}, "Heating a carbon-fibre/PEEK tape to 450 °C"),
      h("p", {}, "A unidirectional tape, 60% carbon fibre by volume in PEEK, 0.25 mm thick and 20 mm wide and not yet consolidated, must reach 450 °C before it can be processed. How long do microwaves take, and what settings bring it there in a fraction of a second? Five steps answer it. Each button opens a module with these values already entered."),
      h("table", { class: "t wxt" }, h("tr", {}, ["Input", "Value", "Basis"].map((x) => h("th", {}, x))),
        [["Fibre volume fraction", "0.60", "given"],
          ["Density ρ", "1,600 kg/m³", "0.6 × 1,800 (T700S fibre) + 0.4 × 1,300 (PEEK 450G)"],
          ["Mean specific heat c̄, 20–450 °C", "1,300 J/(kg K)", "943 at room temperature (fibre 752, PEEK 1,340, by mass). Both rise with temperature, and melting the PEEK crystals adds about 14 kJ/kg (130 J/g at full crystallinity). Check against a DSC trace of your tape."],
          ["Conductivity along / across the fibres", "10,000 / 73 S/m", "module 8 defaults. Across the fibres it is set by fibre contacts (30–200 S/m)."],
          ["Ply permittivity", "12", "module 8 default"],
          ["Thickness, width", "0.25 mm, 20 mm", "given"]].map((r) => h("tr", {}, r.map((c, j) => h("td", j === 1 ? { class: "num" } : {}, c))))));

    // step 1
    const x = 73 * 0.25e-3 * M.ETA0, Asheet = 4 * x / (2 + x) ** 2;
    box.append(stepHead(1, "How much of the microwave power the tape absorbs (module 8)"),
      h("div", { class: "btnrow" }, btn("Open module 8 with these values", () => openWith("laminate", lam)),
        h("button", { class: "b", onclick: () => openWith("laminate", Object.assign({}, lam, { pol: "along 0° fibres (x)" })) }, "Same, field along the fibres")),
      h("p", {}, "With the electric field across the fibres the tape absorbs ", h("b", {}, "35%"), ", reflects 60% and lets 5% through, and the heat spreads through the whole thickness. With the field along the fibres it absorbs only 1% and reflects 99%. So the field should run across the fibres. The frequency sweep shows the same 35% from 0.9 to 18 GHz: a tape this thin acts as a resistive sheet, so any frequency band can be used. Changing the across-fibre conductivity to 30 or 200 S/m moves absorption to 49% or 17%, the largest uncertainty in the estimate."),
      h("div", { class: "step" }, h("div", { class: "why" }, "Thin resistive sheet in free space"),
        h("div", { class: "eq", html: K(`\\begin{aligned}x&=\\sigma_T\\,h\\,\\eta_0=73\\times${T(0.25e-3)}\\times${T(M.ETA0)}=${T(x, 3)}\\\\[2pt] A&=\\dfrac{4x}{(2+x)^2}=${T(Asheet, 3)}\\end{aligned}`, true) })));

    // step 2: calculator
    const cv = { t: 0.5, A: 34.9, rho: 1600, c: 1300, T0: 20, T1: 450, hmm: 0.25, wmm: 20, Lmm: 50 };
    const calcIn = h("div", { class: "card inputs" }), calcOut = h("div", {}), calcSteps = h("div", { class: "steps" }), calcTab = h("div", {});
    const rows = [["t", "Time to reach the target", "s"], ["A", "Absorbed fraction (step 1)", "%"], ["rho", "Density", "kg/m³"], ["c", "Mean specific heat", "J/(kg K)"],
      ["T0", "Start temperature", "°C"], ["T1", "Target temperature", "°C"], ["hmm", "Thickness", "mm"], ["wmm", "Tape width", "mm"], ["Lmm", "Heated length (applicator)", "mm"]];
    let last = {};
    const calc = () => {
      const E2 = cv.rho * cv.c * (cv.T1 - cv.T0) * cv.hmm * 1e-3, qa = E2 / cv.t, S = qa / (cv.A / 100), Epk = Math.sqrt(2 * S * M.ETA0);
      const P = S * cv.wmm * 1e-3 * cv.Lmm * 1e-3, Pv = cv.rho * cv.c * (cv.T1 - cv.T0) * cv.wmm * 1e-3 * cv.hmm * 1e-3;
      last = { S, Epk, P };
      calcOut.innerHTML = "";
      const warn = Epk > bd.air;
      calcOut.append(h("div", { class: "results" }, [
        ["Energy per area", fmt(E2 / 1e4, 3), "J/cm²"], ["Absorbed flux", fmt(qa / 1e4, 3), "W/cm²"], ["Incident flux", fmt(S / 1e4, 3), "W/cm²", true],
        ["Peak field of that flux", fmt(Epk / 1e3, 3), "kV/m", false, warn], ["Incident power, heated zone", fmt(P / 1e3, 3), "kW"], ["Absorbed power per tape speed", fmt(Pv / 1e3, 3), "kW per m/s"],
      ].map(([k, v, un, hl, w]) => h("div", { class: "res" + (hl ? " hl" : "") + (w ? " warn" : "") }, h("div", { class: "k" }, k), h("div", { class: "v", html: `${v}<small>${un}</small>` })))),
      h("div", { class: "note" + (warn ? " off" : "") }, warn
        ? `This field is above ${fmt(bd.air / 1e3, 2)} kV/m, at which bare cut fibre ends arc in air when the field has a component along the fibres (step 5). Keep the field across the fibres.${Epk > bd.matrix ? ` It is also above ${fmt(bd.matrix / 1e3, 2)} kV/m, at which fibre ends arc inside PEEK.` : ""}`
        : "This field is below the arcing threshold of bare fibre ends in air."));
      calcSteps.innerHTML = "";
      [["Energy per unit area to heat the tape", `E''=\\rho\\,\\bar c\\,(T_1-T_0)\\,h=${T(cv.rho)}\\times${T(cv.c)}\\times${T(cv.T1 - cv.T0)}\\times${T(cv.hmm * 1e-3)}=${T(E2)}${u("J\\,m^{-2}")}`],
        ["Absorbed and incident flux", `q_{abs}=\\dfrac{E''}{t}=${T(qa)}${u("W\\,m^{-2}")},\\quad S=\\dfrac{q_{abs}}{A}=${T(S)}${u("W\\,m^{-2}")}`],
        ["Peak field of a plane wave carrying that flux (as in module 1)", `E_{pk}=\\sqrt{2S\\eta_0}=\\sqrt{2\\times${T(S)}\\times${T(M.ETA0)}}=${T(Epk)}${u("V\\,m^{-1}")}`],
        ["Incident power on the heated zone; absorbed power in continuous feed", `P=S\\,w\\,L_h=${T(P)}${u("W")},\\quad \\dfrac{P_{abs}}{v}=\\rho\\,\\bar c\\,(T_1-T_0)\\,w\\,h=${T(Pv)}${u("J\\,m^{-1}")}`]]
        .forEach(([t, tex]) => calcSteps.append(h("div", { class: "step" }, h("div", { class: "t" }, t), h("div", { class: "eq", html: K(tex, true) }))));
      calcTab.innerHTML = "";
      calcTab.append(h("table", { class: "t" }, h("tr", {}, ["Time", "Incident flux", "Absorbed flux", "Peak field", "Power, heated zone"].map((z) => h("th", {}, z))),
        [1, 0.5, 0.25, 0.1].map((tt) => { const q = E2 / tt, s2 = q / (cv.A / 100);
          return h("tr", {}, [`${tt} s`, `${fmt(s2 / 1e4, 3)} W/cm²`, `${fmt(q / 1e4, 3)} W/cm²`, `${fmt(Math.sqrt(2 * s2 * M.ETA0) / 1e3, 3)} kV/m`, `${fmt(s2 * cv.wmm * cv.Lmm * 1e-6 / 1e3, 3)} kW`].map((c, j) => h("td", j ? { class: "num" } : {}, c))); })));
    };
    rows.forEach(([k, label, un]) => {
      const ctl = h("input", { type: "number", step: "any", value: cv[k] });
      ctl.addEventListener("input", () => { const val = parseFloat(ctl.value); if (isFinite(val) && val > 0) { cv[k] = val; calc(); } });
      calcIn.append(h("div", { class: "row" }, h("label", {}, label), ctl, h("span", { class: "unit" }, un)));
    });
    calc();
    box.append(stepHead(2, "Energy, flux, field and power (calculator)"),
      h("p", {}, "Heating the tape to 450 °C takes a fixed energy per unit area. Dividing by the absorbed fraction and the time gives the incident flux, and from it the field and the source power. Change any value; the steps below show the numbers."),
      h("div", { class: "grid2" }, calcIn, calcOut), calcTab,
      h("details", { class: "steps-box" }, h("summary", {}, "Calculation steps and equations"), calcSteps));

    // step 3
    box.append(stepHead(3, "Check the heating over time (module 9)"),
      h("div", { class: "btnrow" }, btn("Open module 9 with the time and flux above", () => openWith("cure", {
        mode: "microwave (2.45 GHz)", L: cv.hmm, rate: 1e7, hold: cv.T1, hours: +(cv.t / 3600).toPrecision(6), dt: Math.min(0.001, cv.t / 200),
        rho: cv.rho, cp: cv.c, kz: 0.4, wr: 0.325, Hr: 0, hc: 55, smax: +last.S.toPrecision(4), sL: 1e4, sT: 73 }, true))),
      h("p", {}, "Module 9 solves the heating through the thickness over time. The button sets the duration to your time, the incident flux to the value above, the reaction enthalpy to zero (PEEK does not cure), a very fast ramp so the microwaves are on from the start, a hold at 450 °C where they switch off, and a face loss coefficient of 55 W/(m² K) that includes radiation at 450 °C. ",
        h("b", {}, "Expected: "), "the face peak reaches about 450 °C at the end of the run (450.8 °C for 0.5 s and 128 W/cm²), with no temperature difference through the thickness, because conduction evens it out in 0.08 s. Read the result cards: the plots record once a minute, so they show nothing for runs under a second. Ignore the cure cards. Module 9 lights both faces with mixed field directions; for this tape that comes within about 7% of one face lit with the field across the fibres."));

    // step 4
    box.append(stepHead(4, "Field strength and source power (module 1)"),
      h("div", { class: "btnrow" }, btn("Open module 1 for this flux", () => openWith("sources", { P: +last.S.toPrecision(4), A: 1 })),
        h("button", { class: "b", onclick: () => openWith("sources", { P: +last.P.toPrecision(4) }) }, "WR-340 waveguide at the zone power")),
      h("p", {}, "With the cavity face area set to 1 m² and the power set to the flux, the “Multimode cavity field” card gives the peak field of that flux (31 kV/m for 128 W/cm²). The second button puts the zone power into a WR-340 waveguide; its TE₁₀ card gives the field at the guide centre (27 kV/m for 1.28 kW)."));

    // step 5
    box.append(stepHead(5, "Arcing at cut fibre ends (module 4)"),
      h("div", { class: "btnrow" }, btn("Open module 4 with PEEK and long fibres", () => openWith("fibre", { mat: "PEEK 450G", er: peek.er, el: peek.el, Ebd: peek.Ebd, k: peek.k, l: 10 }))),
      h("p", {}, `With PEEK and a fibre half-length of 10 mm, cut fibre ends arc at an applied field along the fibres of ${fmt(bd.air / 1e3, 2)} kV/m in air, ${fmt(bd.matrix / 1e3, 2)} kV/m inside PEEK and ${fmt(bd.paschen / 1e3, 2)} kV/m across a fibre break. Every field needed for sub-second heating is above the first, so bare cut ends arc if any field component runs along the fibres: a second reason to keep the field across them and the cut ends out of the strongest field. Below about 0.25 s the field approaches the limits inside the resin.`));

    box.append(h("div", { class: "note wxans" }, h("b", {}, "Answer. "),
      "With the field across the fibres, the tape needs about 22 J/cm² and absorbs about 35% of the incident power at any frequency from 0.9 to 18 GHz. It reaches 450 °C in 0.5 s at about 128 W/cm² incident (31 kV/m), 1.3 kW over a 20 × 50 mm zone, or in 0.1 s at 640 W/cm² (69 kV/m), close to the arcing limit inside the resin."),
      h("p", { class: "wxleft" }, h("b", {}, "Not included: "), "an applicator. The page treats free space with the wave arriving straight on; a tuned applicator, or a metal reflector behind the tape, can raise absorption well above 35% and lower every power above. Conductivity and specific heat are held constant, with melting folded into the mean specific heat. PEEK degrades faster the longer it stays at 450 °C, so control of overshoot matters as much as speed."));
    return box;
  }

  // ------------------------------------------------------------------ static pages
  const STATIC = {
    overview: {
      title: "MICRO-FRACT Explorer", render(main, allowAuto = true) {
        main.append(h("h1", {}, "MICRO-FRACT Explorer"),
          h("p", { class: "lead" }, "Deterministic models that follow a microwave field from the source, through molecules, particles, carbon fibres and their interfaces, to crack growth and to laminate heating. Every module shows its inputs, results, plots and each equation with your numbers substituted. Defaults reproduce the paper."),
          heroVideo(allowAuto),
          h("div", { class: "btnrow startrow" }, h("a", { class: "b primary", href: "#research" }, "Worked research: where a heated fibre cracks its resin"),
            h("a", { class: "b", href: "#example" }, "Worked example: heat a carbon-fibre/PEEK tape to 450 °C"),
            h("a", { class: "b", href: REPO, target: "_blank", rel: "noopener" }, "Source code"), h("a", { class: "b", href: "#cite" }, "How to cite")),
          researchHighlight(),
          h("h2", { class: "gap" }, "The ten modules"),
          h("div", { class: "flow" }, MODS.map((m) => h("a", { href: "#" + m.id }, h("i", {}, `${m.n} · ${m.scale}`), h("b", {}, m.title), h("span", {}, m.lead.split(". ")[0] + ".")))),
          workedExample(),
          h("details", { class: "steps-box closed-forms" }, h("summary", {}, "Closed forms of the paper (seven equations)"),
          h("div", { class: "card", html: [
            ["(1) charging length", "l_d \\approx a\\sqrt{\\dfrac{\\Lambda\\,\\sigma_f}{\\omega\\,\\varepsilon_0\\,\\varepsilon'}}"],
            ["(2) Joule–dielectric crossover", "l^{*}=a\\left[\\dfrac{15\\,\\Lambda^{2}\\,\\sigma_f\\,\\varepsilon''}{8\\,\\omega\\,\\varepsilon_0\\,\\varepsilon'^{2}}\\right]^{1/4}"],
            ["(3) lowest breakdown field", "E_0^{*}\\approx 2.2\\,E_{bd}\\,\\dfrac{a}{l_d}"],
            ["(4) interface tension", "\\sigma_r=\\dfrac{(1+\\nu_m)\\alpha_m-(1+\\nu_f)\\alpha_f}{(1+\\nu_m)/E_m+(1+\\nu_f)(1-2\\nu_f)/E_f}\\,\\Delta T"],
            ["(5) line model", "Z=\\dfrac{1}{\\sigma_f\\pi a^{2}}+j\\omega\\dfrac{\\mu_0\\Lambda}{2\\pi},\\ Y=j\\omega\\dfrac{2\\pi\\varepsilon_0\\varepsilon^{*}}{\\Lambda},\\ \\gamma=\\sqrt{ZY},\\ F=\\dfrac{\\tanh\\gamma l}{\\gamma l}"],
            ["(6) grating conversion", "\\Delta T=\\dfrac{\\Delta\\lambda_T/\\lambda_T}{\\alpha_\\delta},\\ \\varepsilon=\\dfrac{\\Delta\\lambda_S/\\lambda_S-\\alpha_\\delta\\Delta T}{k}"],
            ["(7) field from heating rate", "\\rho c\\,\\dfrac{dT}{dt}=\\omega\\varepsilon_0\\varepsilon''E_{rms}^{2}"],
          ].map(([t, e]) => `<div class="step"><div class="why">${t}</div><div class="eq">${K(e, true)}</div></div>`).join("") })),
          h("div", { class: "note" + (ENGINE ? " engine" : "") }, ENGINE ? "Local Python engine connected: boundary-element and phase-field runs are available in modules 5 and 7."
            : ["This page runs the fast models in your browser. The boundary-element and phase-field solvers run on your own computer: download the open-source package from ",
               ext(REPO, "GitHub"), " and start it as described under “Open source” below. This page then opens with the full engine."]),
          h("h2", {}, "Open source"),
          h("p", {}, "MICRO-FRACT is free and open source. The code, tests and data are at ", ext(REPO, REPO.replace("https://", "")),
            ". Anyone can download, run, change and share it."),
          h("ul", { class: "plain" },
            h("li", {}, h("b", {}, "Download: "), ext(REPO + "/archive/refs/heads/main.zip", "the whole package as a ZIP file"), ", or clone the repository with git."),
            h("li", {}, h("b", {}, "Run the full models: "), "install Python 3.10 or later, unzip the package and double-click MICRO-FRACT.bat (Windows) or MICRO-FRACT.command (macOS). On macOS or Linux you can also open a terminal in the folder and type “bash microfract.sh”. The first start installs what it needs into the folder; later starts open this page with every solver."),
            h("li", {}, h("b", {}, "Reproduce the paper: "), "in the unzipped folder, “pip install .” and then “microfract reproduce”."),
            h("li", {}, h("b", {}, "Licence: "), "Apache-2.0 for the code, which allows use, modification and redistribution, including commercial use, with attribution; CC BY 4.0 for data outputs."),
            h("li", {}, h("b", {}, "Improve it: "), "report a problem or suggest a change through ", ext(REPO + "/issues", "GitHub Issues"), ", or send a pull request; CONTRIBUTING.md explains how.")),
          citeBlock("cite"),
          h("h2", {}, "Funding"),
          h("p", {}, "This work was supported by the UK Engineering and Physical Sciences Research Council (EPSRC), grant ",
            h("a", { href: FUNDING.url, target: "_blank", rel: "noopener" }, FUNDING.ref), " (STRAINcomp, New Investigator Award)."));
      },
    },
    cracking: {
      title: "Fibre–resin cracking", render(main) {
        const C = window.CRACKING || {}, P = (t) => h("p", {}, t);
        const fig = (src, cap) => h("figure", { class: "card", style: "margin:16px 0;max-width:1000px" }, h("img", { src, alt: cap, style: "width:100%;height:auto;background:#fff" }), h("figcaption", { class: "note" }, cap));
        const table = (head, rows) => h("table", { class: "t", style: "max-width:1000px" }, h("tr", {}, head.map((c) => h("th", {}, c))), rows.map((r) => h("tr", {}, r.map((c) => h("td", {}, c)))));
        const ref = (text, doi) => h("li", {}, text + " ", ext("https://doi.org/" + doi, "doi:" + doi));
        main.append(h("div", { class: "kicker" }, "Worked research"),
          h("h1", {}, "Where and when a microwave-heated carbon fibre cracks its resin"),
          h("p", { class: "lead" }, "An open numerical model computes the current and temperature along carbon fibres in a microwave field, then follows a sharp cohesive crack between fibre and epoxy while the resin softens. The code is plain Python (NumPy, SciPy). A COMSOL model file is included and has not yet been run."),
          h("div", { class: "btnrow" }, h("a", { class: "b primary", href: C.zip, download: "mwfrac.zip" }, "Download code and results (zip)"), h("a", { class: "b", href: REPO + "/tree/main/mwfrac", target: "_blank", rel: "noopener" }, "Code in the repository"),
            h("a", { class: "b", href: "#cite" }, "How to cite")),
          crackTiles(),
          h("h2", {}, "1. Heating is not uniform along a fibre"),
          P("For one 3 mm fibre at 2.45 GHz (conductivity 6.3 × 10⁴ S/m, applied field 11 kV/m) the steady temperature rise is 65 K at mid-length and 8 K at the end. The field that gives a 62 K rise at mid-length falls with fibre length: 81 kV/m at 1 mm, 10.7 kV/m at 3 mm, 3.8 kV/m at 6 mm and 2.8 kV/m at 10 mm. An 80 µm fibre barely heats (below 0.002 K at 45 kV/m)."),
          fig(C.fig1, "a, Loss tangent of dilute fibre mixtures against frequency: model (lines) and measured peaks (dots, Breiss 2020). One fibre conductivity (2.19 × 10⁴ S/m) was fitted to the 6 mm peak and used for all three lengths. b, Temperature rise along one 3 mm fibre in epoxy at 11 kV/m, at steady state and after 1 s."),
          h("h2", {}, "2. Debonding and resin strain energy under a held load"),
          P("Two cells are loaded and then heated: a cross-section of 22 fibres (fibre volume fraction 0.53) pulled across the fibres, and one fibre end pulled along the fibre. Across the fibres the first point of the interface passes its peak strength at 53 °C, half of it has done so at 86 °C, and the interface opens between 86 and 88 °C. With an interface that does not soften, opening is delayed to 99 °C."),
          crackScrubber(),
          fig(C.fig3, "Held-load runs against temperature, with an interface that softens with the resin (solid) or stays constant (dashed). a, Fraction of the interface past its peak strength. b, Fraction fully open. c, Resin strain energy relative to 25 °C."),
          table(["Cross-section, no pre-load", "25 °C", "60 °C", "75 °C", "87 °C", "100 °C"], [["Peak transverse stress (MPa)", "54.2", "52.4", "48.0", "28.1", "7.3"], ["Stress at first interface damage (MPa)", "35.2", "28.4", "20.9", "8.2", "0.35"]]),
          fig(C.fig4, "Stress against strain across the fibres at fixed temperatures. a, Interface softens with the resin. b, Interface constant."),
          h("h2", {}, "3. Verification and validation"),
          crackChecks(),
          table(["Check", "Result"], [["Fibre current against boundary elements", "4.7 % at length/diameter 11; below 1 % from 100"], ["Power balance", "0.04 %"], ["Cell stiffness, uniform material", "2.99 against 3.00 GPa"],
            ["Loss-tangent peak of short fibres (Breiss 2020): model against measured", "3 mm: 17.9 against 15 GHz; 6 mm: 8.0 against 8 GHz; 12 mm: 3.8 against 2 GHz"],
            ["Strength after oven irradiation (Nguyen 2012)", "Not reproduced: the model predicts a loss below 1 % after load-free heating to 200 °C; the measurements lost 76–94 %"]]),
          fig(C.fig5, "Strength after exposure divided by the unexposed strength. Measured: carbon-fibre laminates irradiated at 400 W, read from the figures of Nguyen 2012. Model: cells heated without load, cooled, then loaded. a, Against the temperature at the sample centre. b, Against irradiation time."),
          h("h2", {}, "Limits"),
          P("Elastic resin (no matrix cracking, plasticity, decomposition or arcing), uniform temperature within a cell, assumed interface toughness (10 J/m²), cure temperature (80 °C) and glass transition. No measurement yet validates the predicted debonding under microwaves, and the model does not reproduce the strength loss measured after oven irradiation of laminates."),
          h("h2", {}, "References"),
          h("ul", { class: "plain" }, ref("Breiss, H. et al. Micromachines 11, 1081 (2020).", "10.3390/mi11121081"),
            ref("Nguyen, D. K. et al. Relationship of mechanical properties and temperature of carbon fiber-reinforced plastics under microwave irradiation. Clean Technologies and Environmental Policy (2012).", "10.1007/s10098-012-0470-9")),
          citeBlock());
      },
    },
    inputs: {
      title: "Default inputs and sources", render(main) {
        const rows = [["Epoxy LY1564/3487: ε′, tan δ (2.45 GHz), CTE, Tg", "4.25, 0.01, 75 µε/K, 87 °C", SRC.li], ["Epoxy modulus, K_IC", "3.1–3.3 GPa, 0.95–1.05 MPa m^½", SRC.huntsman],
          ["Epoxy dielectric strength", "17.7 MV/m", "typical potting-resin data sheet value"], ["Curing epoxy ε*(cure, T, f)", "Davidson–Cole tables", SRC.zong],
          ["PEEK 450G: Tg, CTE, k, dielectric strength", "143 °C, 55 µε/K, 0.29 W/(m K), 23 MV/m", SRC.victrex], ["PEEK E, ν, K_IC", "4.04 GPa, 0.34, 6.76 MPa m^½", SRC.lesiuk],
          ["T700S: resistivity, radius, axial CTE, k; 90° strength", "1.6 × 10⁻⁵ Ω m, 3.5 µm, −0.38 µε/K, 9.4 W/(m K); 81 MPa", SRC.toray],
          ["UD carbon/epoxy conductivity (Vf ≈ 0.61)", "9,155–10,762 / 62–84 / 15–17 S/m", SRC.jcs], ["Thick-laminate centre peaks (oven)", "91 °C (6 mm), 159 °C (25 mm)", SRC.esposito],
          ["Fibre transverse modulus, Poisson ratio, CTE", "15 GPa, 0.25, 7 µε/K", "typical values, authors' choice"], ["Cure kinetics exponents, enthalpy, activation energy", "m 0.5, n 1.5, 450 kJ/kg, 60 kJ/mol", "typical values, authors' choice"]];
        main.append(h("h1", {}, "Default inputs and their sources"), h("p", { class: "lead" }, "Every default in the modules traces to a source below. Values chosen by the authors where no measurement exists are marked."),
          h("table", { class: "t" }, h("tr", {}, h("th", {}, "Input"), h("th", {}, "Value"), h("th", {}, "Source")), rows.map((r) => h("tr", {}, r.map((c) => h("td", {}, c))))));
      },
    },
  };

  // ------------------------------------------------------------------ module rendering
  const STATE = {};
  function defaults(m) { const o = {}; m.inputs.forEach((i) => { if (i.k) o[i.k] = i.shared ? +(SHARED.E0 / 1e3).toPrecision(5) : i.v; }); return o; }
  function renderModule(m, main) {
    const st = STATE[m.id] || (STATE[m.id] = { v: defaults(m) });
    m.inputs.forEach((i) => { if (i.shared && st.sharedSeen !== SHARED.E0) st.v[i.k] = +(SHARED.E0 / 1e3).toPrecision(5); });
    st.sharedSeen = SHARED.E0;
    main.append(h("h1", {}, `${m.n}. ${m.title}`, h("span", { class: "scaletag" }, m.scale)), h("p", { class: "lead" }, m.lead));
    const inBox = h("div", { class: "card inputs" }), right = h("div", {}), extra = h("div", {}), stepsBox = h("div", { class: "steps" });
    main.append(h("div", { class: "grid2" }, inBox, right), extra, h("details", { class: "steps-box", open: "" }, h("summary", {}, "Calculation steps and equations"), stepsBox));
    const fields = {};
    for (const i of m.inputs) {
      if (i.type === "sep") { inBox.append(h("div", { class: "sep" }, i.label)); continue; }
      let ctl;
      if (i.type === "select") ctl = h("select", {}, i.options.map((o) => h("option", o === st.v[i.k] ? { selected: "" } : {}, o)));
      else ctl = h("input", { type: "number", step: "any", value: st.v[i.k] });
      fields[i.k] = ctl;
      inBox.append(h("div", { class: "row" }, h("label", { html: `${i.label}${i.sym ? ` <span class="sym">${K(i.sym)}</span>` : ""}` }), ctl, h("span", { class: "unit" }, i.unit || "")));
      if (i.help) inBox.append(h("div", { class: "help" }, i.help));
      ctl.addEventListener(i.type === "select" ? "change" : "input", () => {
        st.v[i.k] = i.type === "select" ? ctl.value : parseFloat(ctl.value);
        if (m.presets && i.k === m.presets.key) { const p = m.presets.map[ctl.value]; for (const [fk, pk] of Object.entries(m.presets.fields)) { st.v[fk] = p[pk]; fields[fk].value = p[pk]; } }
        if (m.live !== false) schedule();
      });
    }
    const set = (o) => { for (const [k, val] of Object.entries(o)) { st.v[k] = val; if (fields[k]) fields[k].value = val; } compute(); };
    const btns = h("div", { class: "btnrow" });
    if (m.live === false) btns.append(h("button", { class: "b primary", onclick: () => compute() }, m.runLabel || "Run"));
    btns.append(h("button", { class: "b", onclick: () => { st.v = defaults(m); go(m.id, true); } }, "Reset"),
      h("button", { class: "b", onclick: () => exportModule(m) }, "Export JSON"), h("button", { class: "b", onclick: () => exportCSV(m) }, "Export CSV"));
    inBox.append(btns);
    let timer = null;
    const schedule = () => { clearTimeout(timer); timer = setTimeout(compute, 120); };
    function compute() {
      for (const [k, val] of Object.entries(st.v)) if (typeof val === "number" && !isFinite(val)) return;
      let r;
      try { r = m.run(st.v); } catch (e) { right.innerHTML = `<div class="note off">Could not compute with these inputs: ${e.message}</div>`; return; }
      st.last = r;
      right.innerHTML = ""; extra.innerHTML = ""; stepsBox.innerHTML = "";
      right.append(h("div", { class: "results" }, r.cards.map((c) => h("div", { class: "res" + (c.hl ? " hl" : "") + (c.warn ? " warn" : "") }, h("div", { class: "k" }, c.k), h("div", { class: "v", html: `${c.v}${c.u ? `<small>${c.u}</small>` : ""}` })))));
      if (r.actions) right.append(h("div", { class: "btnrow" }, r.actions.map((a) => h("button", { class: "b", onclick: () => { a.fn(set); if (!a.keep) document.querySelectorAll("#nav a").forEach(() => {}); } }, a.label))));
      right.append(h("div", { class: "plots" }, r.plots || []));
      if (r.sweep) { const holder = h("div", { class: "plots" }); extra.append(h("div", { class: "btnrow" }, h("button", { class: "b", onclick: (ev) => { ev.target.disabled = true; setTimeout(() => { holder.innerHTML = ""; holder.append(r.sweep.run()); ev.target.disabled = false; }, 20); } }, r.sweep.label)), holder); }
      for (const t of r.tables || []) extra.append(h("h3", {}, t.title), h("table", { class: "t" }, h("tr", {}, t.head.map((x) => h("th", {}, x))), t.rows.map((row) => h("tr", {}, row.map((c, j) => h("td", j ? { class: "num" } : {}, c))))));
      if (r.engine) extra.append(engineBox(m, r.engine, st));
      for (const s of r.steps) {
        let tex = s.eq;
        if (!tex) {
          const defn = (x) => /^\s*[^=(]{1,40}?=/.test(x) && !/^\s*[\d.-]/.test(x) && !/^\s*\\(sqrt|dfrac|tfrac|min|exp|tanh)/.test(x);
          const lines = [s.rhs ? `${s.lhs} &= ${s.rhs}` : `${s.lhs} &`];
          if (s.num) lines.push(defn(s.num) || /\\text\{|\\in\b/.test(s.num) ? `&\\qquad \\text{where } ${s.num}` : `&= ${s.num}`);
          if (s.res) lines.push(defn(s.res) ? `&\\qquad \\Rightarrow\\ ${s.res}` : `&= ${s.res}`);
          tex = `\\begin{aligned}${lines.join("\\\\[2pt]")}\\end{aligned}`;
        }
        stepsBox.append(h("div", { class: "step" }, h("div", { class: "t" }, s.t), s.why ? h("div", { class: "why" }, s.why) : null, h("div", { class: "eq", html: K(tex, true) }), s.src ? h("div", { class: "src" }, "Source: " + s.src) : null));
      }
    }
    if (st.autorun) { st.autorun = false; compute(); }
    else if (m.live === false && !st.last) { right.append(h("div", { class: "note" }, `Set the inputs and press “${m.runLabel}”. A 4-hour cure takes about a second.`)); }
    else compute();
  }
  function engineBox(m, eng, st) {
    const box = h("div", { class: "card", style: "margin-top:16px" }), out = h("div", {});
    box.append(h("h3", { style: "margin-top:0" }, eng.label));
    if (!ENGINE) { box.append(h("div", { class: "note off" }, "Needs the local Python engine, which runs on your own computer: download the open-source package from ", ext(REPO, "GitHub"), ", then double-click the MICRO-FRACT launcher or run “microfract gui” (see Overview, “Open source”). The page then reconnects automatically.")); return box; }
    if (eng.form) {
      const pf = { E: 3.2, nu: 0.35, al: 75, gc: 150, tg: 45, k: 0.2, er: 4.25, dT: 50, mode: "fibre", nx: 50 };
      const presets = { "Cured epoxy": { E: 3.2, nu: 0.35, al: 75, gc: 270, tg: 87, k: 0.2, er: 4.25 }, "Part-cured epoxy": { E: 3.2, nu: 0.35, al: 75, gc: 150, tg: 45, k: 0.2, er: 4.25 }, "PEEK 450G": { E: 4.04, nu: 0.34, al: 55, gc: 10000, tg: 143, k: 0.29, er: 3.18 } };
      const grid = h("div", { class: "inputs" }), F = {};
      const psel = h("select", {}, Object.keys(presets).map((p) => h("option", p === "Part-cured epoxy" ? { selected: "" } : {}, p)));
      psel.addEventListener("change", () => { Object.assign(pf, presets[psel.value]); for (const k in F) F[k].value = pf[k]; });
      grid.append(h("div", { class: "row" }, h("label", {}, "Matrix preset"), psel, h("span", {})));
      [["E", "Matrix modulus", "GPa"], ["nu", "Poisson ratio", "–"], ["al", "Matrix CTE", "µε/K"], ["gc", "Fracture energy G_c", "J/m²"], ["tg", "Glass transition", "°C"], ["k", "Matrix conductivity", "W/(m K)"], ["er", "Matrix ε′", "–"], ["dT", "Heating", "K"], ["nx", "Mesh cells per side (paper: 50; 20–80)", "–"]]
        .forEach(([k, l, un]) => { F[k] = h("input", { type: "number", step: "any", value: pf[k] }); F[k].addEventListener("input", () => { pf[k] = parseFloat(F[k].value); }); grid.append(h("div", { class: "row" }, h("label", {}, l), F[k], h("span", { class: "unit" }, un))); });
      const msel = h("select", {}, h("option", {}, "fibre"), h("option", {}, "uniform"));
      msel.addEventListener("change", () => { pf.mode = msel.value; });
      grid.append(h("div", { class: "row" }, h("label", {}, "Heating: fibre (Joule) or uniform"), msel, h("span", {})));
      const btn = h("button", { class: "b primary" }, "Run reference and heated cases");
      btn.addEventListener("click", async () => {
        btn.disabled = true; out.innerHTML = '<span class="spinner"></span>Running the reference and heated phase-field cases…';
        try {
          const r = await (await fetch("api/phasefield", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(pf) })).json();
          if (r.error) throw new Error(r.error);
          out.innerHTML = "";
          out.append(h("div", { class: "results" }, [{ k: "Reference peak", v: fmt(r.ref.peak / 1e3, 4), u: "kN/m" }, { k: "Heated peak", v: fmt(r.hot.peak / 1e3, 4), u: "kN/m" }, { k: "Change", v: fmt(r.change_pct, 3), u: "%", hl: true }, { k: "Run time", v: fmt(r.seconds, 3), u: "s" }]
            .map((c) => h("div", { class: "res" + (c.hl ? " hl" : "") }, h("div", { class: "k" }, c.k), h("div", { class: "v", html: `${c.v}<small>${c.u}</small>` })))),
          h("div", { class: "plots" }, plot({ title: "Force–displacement", xlabel: "top displacement (µm)", ylabel: "force (kN/m)", series: [{ name: "reference", x: r.ref.u, y: r.ref.F, dash: "6 4", color: "#475569" }, { name: `heated, ${pf.mode}`, x: r.hot.u, y: r.hot.F, color: "#be185d" }] }),
            heatmap({ title: "Damage at the end of loading, heated case (grey: fibre; damage along the top edge near the fibre is a boundary effect of the small cell)", n: r.hot.n, v: r.hot.d, boxes: r.fibre_boxes })));
        } catch (e) { out.innerHTML = `<div class="note off">${e.message}</div>`; }
        btn.disabled = false;
      });
      box.append(grid, h("div", { class: "btnrow" }, btn), h("div", { class: "note" }, "The paper's results use 50 cells per side (0.2 mm cell, 4 µm elements; about 1–3 min for both cases). Coarser meshes run faster but move the result: for part-cured epoxy with the fibre at +50 K, 30 cells give −42 % against −32 % at 50 cells. Check mesh convergence before quoting a number."), out);
      return box;
    }
    const btn = h("button", { class: "b primary" }, "Solve");
    btn.addEventListener("click", async () => {
      btn.disabled = true; out.innerHTML = '<span class="spinner"></span>Solving…';
      try { const r = await (await fetch(eng.path, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(eng.body()) })).json(); if (r.error) throw new Error(r.error); out.innerHTML = `<div class="note engine">${eng.show(r)}</div>`; }
      catch (e) { out.innerHTML = `<div class="note off">${e.message}</div>`; }
      btn.disabled = false;
    });
    box.append(h("div", { class: "btnrow" }, btn), out);
    return box;
  }
  function moduleRecord(m) {
    const st = STATE[m.id]; if (!st) return null;
    return { module: m.title, inputs: st.v, results: st.last ? st.last.cards.map((c) => ({ quantity: c.k, value: c.v, unit: c.u })) : null,
      equations: st.last ? st.last.steps.map((s) => ({ step: s.t, tex: s.eq || `${s.lhs} = ${s.rhs}`, substituted: s.num || "", result: s.res || "" })) : null };
  }
  function exportModule(m) { download(`microfract_${m.id}.json`, JSON.stringify(Object.assign({ software: `MICRO-FRACT ${VERSION}`, created: new Date().toISOString() }, moduleRecord(m)), null, 2), "application/json"); }
  function exportCSV(m) {
    const r = moduleRecord(m); if (!r) return;
    let csv = "section,name,value,unit\n";
    for (const [k, v] of Object.entries(r.inputs)) { const i = m.inputs.find((x) => x.k === k); csv += `input,"${i ? i.label : k}","${v}","${i && i.unit ? i.unit : ""}"\n`; }
    for (const c of r.results || []) csv += `result,"${c.quantity}","${String(c.value).replace(/"/g, "'")}","${c.unit}"\n`;
    download(`microfract_${m.id}.csv`, csv, "text/csv");
  }

  // ------------------------------------------------------------------ navigation
  function buildNav() {
    const nav = document.getElementById("nav"); nav.innerHTML = "";
    nav.append(h("a", { href: "#overview", "data-id": "overview" }, h("span", { class: "n" }, "◆"), "Overview"),
      h("div", { class: "group" }, "Research and examples"),
      h("a", { href: "#cracking", "data-id": "cracking" }, h("span", { class: "n" }, "✱"), "Worked research: fibre–resin cracking"),
      h("a", { href: "#example", "data-id": "example" }, h("span", { class: "n" }, "▶"), "Worked example: CF/PEEK tape to 450 °C"));
    let grp = "";
    for (const m of MODS) {
      if (m.group !== grp) { grp = m.group; nav.append(h("div", { class: "group" }, grp)); }
      nav.append(h("a", { href: "#" + m.id, "data-id": m.id }, h("span", { class: "n" }, m.n), m.title.split(":")[0], h("span", { class: "sc" }, m.scale)));
    }
    nav.append(h("div", { class: "group" }, "Reference"), h("a", { href: "#inputs", "data-id": "inputs" }, h("span", { class: "n" }, "§"), "Inputs and sources"),
      h("a", { href: "#cite", "data-id": "cite" }, h("span", { class: "n" }, "❝"), "How to cite"));
  }
  const ANCHOR = { example: "worked-example", research: "research", cite: "cite" };   // sections of the overview
  function go(id, force) {
    const main = document.getElementById("main"); main.innerHTML = "";
    document.querySelectorAll("#nav a").forEach((a) => a.classList.toggle("active", a.dataset.id === id));
    document.body.classList.toggle("ov", !MODS.find((x) => x.id === id) && id !== "inputs" && id !== "cracking");
    const m = MODS.find((x) => x.id === id);
    if (m) renderModule(m, main); else if (ANCHOR[id]) STATIC.overview.render(main, false); else (STATIC[id] || STATIC.overview).render(main);
    main.append(h("footer", {}, `MICRO-FRACT ${VERSION} · open source (Apache-2.0): `, ext(REPO, REPO.replace("https://", "")), DOI ? [" · ", ext(doiUrl(), "doi:" + DOI)] : null,
      " · ", h("a", { href: "#cite" }, "How to cite"), ". Defaults reproduce the paper; the models are deterministic.",
      h("br"), "Supported by the UK Engineering and Physical Sciences Research Council (EPSRC), grant ", h("a", { href: FUNDING.url, target: "_blank", rel: "noopener" }, FUNDING.ref), "."));
    if (ANCHOR[id]) { const w = document.getElementById(ANCHOR[id]); if (w) w.scrollIntoView(); }
    else if (!force) window.scrollTo(0, 0);
  }
  function exportSession() {
    const out = { software: `MICRO-FRACT ${VERSION}`, created: new Date().toISOString(), shared_applied_field_V_per_m: SHARED.E0, modules: {} };
    for (const m of MODS) { const r = moduleRecord(m); if (r) out.modules[m.id] = r; }
    download("microfract_session.json", JSON.stringify(out, null, 2), "application/json");
  }
  async function detectEngine() {
    if (location.protocol === "file:" || !["127.0.0.1", "localhost", "[::1]"].includes(location.hostname)) return;
    try {
      const ctl = new AbortController(); setTimeout(() => ctl.abort(), 1500);
      const r = await fetch("api/ping", { signal: ctl.signal }); if (!r.ok) return;
      const j = await r.json(); ENGINE = !!j.engine;
      const e = document.getElementById("engine"); e.textContent = `Python engine ${j.version}`; e.classList.add("on");
    } catch (e) { /* static hosting: browser models only */ }
  }
  document.getElementById("ver").textContent = "v" + VERSION;
  document.getElementById("btn-export").addEventListener("click", exportSession);
  buildNav();
  window.addEventListener("hashchange", () => go(location.hash.slice(1) || "overview"));
  detectEngine().then(() => go(location.hash.slice(1) || "overview"));
})();
