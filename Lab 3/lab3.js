/* ==========================================================================
   Lab 3 — Random numbers, serial and parallel: symbols + widgets
   ========================================================================== */
window.SYMBOLS = {
  xk: { n: "x<sub>k</sub> — the state", t: "integer", s: "The generator's internal integer. The next one depends only on this one.", py: "x = (a * x + c) % m", f: "x = mod(a*x + c, m)" },
  a: { n: "a — multiplier", t: "integer", s: "Hull–Dobell for m = 2^k: a ≡ 1 (mod 4). RANDU's a = 65539 is the textbook bad choice.", py: "a = 16807", f: "integer(int64), parameter :: a = 16807" },
  c: { n: "c — increment", t: "integer", s: "Must be coprime with m (odd for m = 2^k) for full period. c = 0: multiplicative LCG, period ≤ m − 1.", py: "c = 1013904223", f: "integer(int64), parameter :: c = 1013904223" },
  m: { n: "m — modulus", t: "integer", s: "Number of possible states: the period is at most m. Often 2³¹, 2³² or the prime 2³¹ − 1.", py: "m = 2**31 - 1", f: "integer(int64), parameter :: m = 2147483647" },
  uk: { n: "u<sub>k</sub> — the output", t: "[0, 1)", s: "The state rescaled to the unit interval: what RANDOM_NUMBER gives you.", py: "u = x / m", f: "u = real(x, real64)/m" },
  Mst: { n: "M — number of possible values", t: "count", s: "2³² for 32-bit outputs, 365 for birthdays. Repeats become likely after about √M draws.", py: "M = 2**32", f: "M = 2.0_dp**32" },
  AP: { n: "A — leapfrog multiplier", t: "a^P mod m", s: "Advances the LCG P steps in one multiplication. Computed once by repeated squaring.", py: "A = pow(a, P, m)", f: "aP = powmod(a, int(nproc, int64))" },
  key: { n: "key — the stream's key", t: "integer", s: "Selects one of 2^128 independent counter-based streams (Philox). Usually derived from the run's seed.", py: "bg = np.random.Philox(key=2026)", f: "! Random123 / MKL: key = seed" }
};

(function () {
  const W = (window.WIDGETS = {});

  /* ---------------------------------------------------------- 1. LCG clock, m = 16 */
  W.lcgclock = (root) => {
    UI.head(root, "AN LCG ON A CLOCK · x → (a x + c) mod 16");
    const k = UI.kpis(root, [["x", "current x"], ["n", "steps"], ["per", "period"], ["hd", "Hull–Dobell"]]);
    const P = UI.canvas(root, 330, { pad: [10, 10, 10, 10], h: (w) => Math.min(340, w * 0.8) });
    const c = UI.ctrls(root); let A = 5, C = 3, seq = [];
    UI.select(c, { label: "multiplier a", options: [[5, "a = 5"], [13, "a = 13"], [3, "a = 3"], [9, "a = 9"], [7, "a = 7"]], on: (v) => { A = +v; build(); pl.seek(0); } });
    UI.select(c, { label: "increment c", options: [[3, "c = 3"], [1, "c = 1"], [2, "c = 2"], [0, "c = 0"]], on: (v) => { C = +v; build(); pl.seek(0); } });
    function build() { seq = [1]; for (let i = 0; i < 40; i++) { const x = (A * seq[seq.length - 1] + C) % 16; seq.push(x); } }
    const period = () => { let x = (A * 1 + C) % 16, n = 1; while (x !== 1 && n < 40) { x = (A * x + C) % 16; n++; } return x === 1 ? n : null; };
    const hd = () => (C % 2 === 1 && (A - 1) % 4 === 0 ? "full period ✓" : "fails ✗");
    function draw(t) {
      const s = Math.floor(t);
      P.begin({ xlim: [-1.35, 1.35], ylim: [-1.2, 1.2], axes: false });
      const pos = (v) => [Math.sin(2 * Math.PI * v / 16), Math.cos(2 * Math.PI * v / 16)];
      const seen = new Set(seq.slice(0, s + 1));
      for (let v = 0; v < 16; v++) { const [x, y] = pos(v); P.pts([x], [y], { c: seen.has(v) ? "green" : "faint", r: 13, a: seen.has(v) ? 0.35 : 0.5 }); P.text(x, y, String(v), { align: "center", base: "middle", bold: true, c: "ink" }); }
      for (let i = 0; i < s; i++) { const [x0, y0] = pos(seq[i]), [x1, y1] = pos(seq[i + 1]); P.seg(x0 * 0.86, y0 * 0.86, x1 * 0.86, y1 * 0.86, { c: i === s - 1 ? "red" : "blue", w: i === s - 1 ? 2.5 : 1.2, a: i === s - 1 ? 1 : 0.45 }); }
      const [cx, cy] = pos(seq[s]); P.pts([cx], [cy], { c: "red", r: 15, a: 0.3 });
      const p = period();
      k.set("x", String(seq[s])); k.set("n", String(s)); k.set("per", p ? String(p) : "seed never returns"); k.set("hd", hd());
    }
    build();
    const pl = UI.player(root, { steps: 20, stepTime: 0.7, on: draw, label: (t) => `step ${t} / 20` });
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 2. RANDU in 3-D */
  W.randu = (root) => {
    UI.head(root, "RANDU TRIPLES (u_k, u_k+1, u_k+2) IN THE UNIT CUBE · ROTATE");
    const k = UI.kpis(root, [["g", "generator"], ["n", "triples"], ["v", "9u_k − 6u_k+1 + u_k+2"]]);
    const P = UI.canvas(root, 360, { pad: [10, 10, 10, 10], h: (w) => Math.min(380, w * 0.85) });
    const c = UI.ctrls(root); let gen = "randu", pts = [];
    UI.select(c, { label: "generator", options: [["randu", "RANDU (a = 65539, m = 2³¹)"], ["good", "a good generator"]], on: (v) => { gen = v; build(); draw(pl.t); } });
    function build() {
      pts = [];
      if (gen === "randu") { let x = 1; const nx = () => { x = Number((65539n * BigInt(x)) % 2147483648n); return x / 2147483648; }; let u0 = nx(), u1 = nx(); for (let i = 0; i < 3000; i++) { const u2 = nx(); pts.push([u0, u1, u2]); u0 = u1; u1 = u2; } }
      else { const r = M.rng(7); let u0 = r(), u1 = r(); for (let i = 0; i < 3000; i++) { const u2 = r(); pts.push([u0, u1, u2]); u0 = u1; u1 = u2; } }
      const vals = new Set(pts.map((p) => Math.round(9 * p[0] - 6 * p[1] + p[2])));
      const exact = pts.every((p) => Math.abs(9 * p[0] - 6 * p[1] + p[2] - Math.round(9 * p[0] - 6 * p[1] + p[2])) < 1e-6);
      k.set("g", gen === "randu" ? "RANDU" : "mulberry32"); k.set("n", "3000"); k.set("v", exact ? `always an integer: ${vals.size} values → ${vals.size} planes` : "any real value: no planes");
    }
    // the plane normal is (9, −6, 1): the view that looks along the planes has this direction in the screen plane
    function draw(t) {
      const ang = 2 * Math.PI * t / 12, ca = Math.cos(ang), sa = Math.sin(ang), tilt = 0.35, ct = Math.cos(tilt), st = Math.sin(tilt);
      P.begin({ xlim: [-1, 1], ylim: [-1, 1], axes: false });
      const proj = (p) => { const x = p[0] - 0.5, y = p[1] - 0.5, z = p[2] - 0.5; const X = ca * x + sa * y, Y = -sa * x + ca * y; return [X * 1.15, (ct * z - st * Y) * 1.15]; };
      const E = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], L = [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]];
      L.forEach(([i, j]) => { const a = proj(E[i]), b = proj(E[j]); P.seg(a[0], a[1], b[0], b[1], { c: "line", w: 1 }); });
      const q = pts.map(proj); P.pts(q.map((p) => p[0]), q.map((p) => p[1]), { c: "blue", r: 1.4, a: 0.7 });
    }
    build();
    const pl = UI.player(root, { duration: 12, loop: true, on: draw });
    UI.note(root, "Pause the rotation and drag the slider slowly: at some angles RANDU's cloud becomes a set of thin parallel lines — the 15 planes seen edge-on.");
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 3. xorshift32 step by step */
  W.xorshift = (root) => {
    UI.head(root, "ONE XORSHIFT32 STEP · (13, 17, 5) ON THE 32 BITS OF y");
    const k = UI.kpis(root, [["y", "y (decimal)"], ["op", "operation"], ["n", "outputs so far"]]);
    const P = UI.canvas(root, 230, { pad: [8, 8, 8, 8] });
    const b = UI.btns(root); let y0 = 1;
    UI.button(b, "start from y = 1", () => { y0 = 1; pl.seek(0); }, "ghost");
    UI.button(b, "random start", () => { y0 = (Math.random() * 4294967295) >>> 0 || 1; pl.seek(0); }, "ghost");
    const ops = [["start", (y) => y], ["y ^= y << 13", (y) => (y ^ (y << 13)) >>> 0], ["y ^= y >> 17", (y) => (y ^ (y >>> 17)) >>> 0], ["y ^= y << 5", (y) => (y ^ (y << 5)) >>> 0]];
    function state(t) { let y = y0 >>> 0, prev = y, n = 0; for (let i = 1; i <= t; i++) { prev = y; y = ops[((i - 1) % 3) + 1][1](y); if (i % 3 === 0) n++; } return { y, prev, op: t === 0 ? "start" : ops[((t - 1) % 3) + 1][0], n }; }
    function draw(t) {
      const s = state(t); P.begin({ xlim: [0, 32], ylim: [0, 3], axes: false });
      const row = (v, yy, lab, hl) => { for (let i = 0; i < 32; i++) { const bit = (v >>> (31 - i)) & 1; P.rect(i + 0.06, yy, i + 0.94, yy + 0.8, { c: bit ? (hl ? "orange" : "blue") : "paper", a: bit ? 0.85 : 1, stroke: "line", w: 1 }); } P.text(0, yy + 0.83, lab, { size: 11 }); };
      row(s.prev, 1.75, "before", false); row(s.y, 0.45, "after: " + s.op, true);
      k.set("y", String(s.y)); k.set("op", s.op); k.set("n", String(s.n));
    }
    const pl = UI.player(root, { steps: 9, stepTime: 1.2, on: draw, label: (t) => `operation ${t} / 9` });
    UI.note(root, "Three operations make one output. From y = 1 the outputs are 270369, 67634689, 2647435461 — check them at operations 3, 6 and 9. y = 0 would stay 0 forever.");
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 4. birthday paradox */
  W.birthday = (root) => {
    UI.head(root, "WHEN DO OUTPUT VALUES START TO REPEAT? · BIRTHDAY PARADOX");
    const k = UI.kpis(root, [["M", "possible values M"], ["h", "50% repeat at n ="], ["p", "P(repeat) at your n"]]);
    const P = UI.canvas(root, 280);
    const c = UI.ctrls(root); let bits = 32, ln = 5;
    UI.slider(c, { label: "bits of output", min: 8, max: 64, step: 1, value: 32, fmt: (v) => v + " bits", on: (v) => { bits = v; draw(); } });
    UI.slider(c, { label: "draws n", min: 1, max: 12, step: 0.05, value: 5, fmt: (v) => "10^" + v.toFixed(1), on: (v) => { ln = v; draw(); } });
    function draw() {
      const Mv = Math.pow(2, bits), lo = Math.max(0, bits * 0.30103 / 2 - 3), hi = Math.min(20, bits * 0.30103 / 2 + 2);
      const xs = M.logspace(lo, hi, 200), ps = xs.map((n) => 1 - Math.exp(-n * n / (2 * Mv)));
      P.begin({ xlim: [xs[0], xs[xs.length - 1]], ylim: [0, 1.02], xlog: true, xlabel: "number of draws n", ylabel: "P(at least one repeat)" });
      P.fill(xs, 0, ps, { c: "orange", a: 0.15 }); P.line(xs, ps, { c: "orange", w: 2.5 });
      const h = 1.1774 * Math.sqrt(Mv); P.vline(h, { c: "red", label: "1.18√M" }); P.hline(0.5, { c: "muted" });
      const n = Math.pow(10, ln); if (n >= xs[0] && n <= xs[xs.length - 1]) P.vline(n, { c: "blue", dash: [] });
      k.set("M", "2^" + bits + " = " + M.fmt(Mv, 3)); k.set("h", M.fmt(h, 3)); k.set("p", (1 - Math.exp(-n * n / (2 * Mv))).toFixed(4));
    }
    root._redraw = draw; draw();
  };

  /* ---------------------------------------------------------- 5. same seed vs spawned streams */
  W.seeds = (root) => {
    UI.head(root, "P PROCESSES ESTIMATE π AND AVERAGE · 200 REPETITIONS OF THE WHOLE RUN");
    const k = UI.kpis(root, [["s", "spread, same seed"], ["d", "spread, distinct streams"], ["t", "theory 1.64/√(PN)"]]);
    const P = UI.canvas(root, 280);
    UI.legend(root, [["red", "same seed on every process"], ["green", "one independent stream per process"]]);
    const c = UI.ctrls(root); let np = 8; const N = 2000;
    UI.slider(c, { label: "processes P", min: 0, max: 6, step: 1, value: 3, fmt: (v) => String(2 ** v), on: (v) => { np = 2 ** v; run(); } });
    let same = [], dist = [];
    const est = (r) => { let h = 0; for (let i = 0; i < N; i++) { const x = r(), y = r(); if (x * x + y * y < 1) h++; } return 4 * h / N; };
    function run() {
      same = []; dist = [];
      for (let rep = 0; rep < 200; rep++) {
        const one = est(M.rng(1000 + rep)); same.push(one);           // every process: the same seed -> the same estimate
        let s = 0; for (let p = 0; p < np; p++) s += est(M.rng(((rep + 1) * 7919 + p * 104729) ^ 0x5bd1e995)); dist.push(s / np);
      }
      draw();
    }
    function draw() {
      const lo = Math.PI - 0.15, hi = Math.PI + 0.15, A = M.hist(same, lo, hi, 40), B = M.hist(dist, lo, hi, 40);
      const ym = Math.max(...A.counts, ...B.counts) * 1.1;
      P.begin({ xlim: [lo, hi], ylim: [0, ym], xlabel: "averaged estimate π̂", ylabel: "count (of 200 runs)" });
      P.bars(A.edges, A.counts, { c: "red", a: 0.4 }); P.bars(B.edges, B.counts, { c: "green", a: 0.5 }); P.vline(Math.PI, { c: "ink", label: "π" });
      k.set("s", M.std(same).toExponential(2)); k.set("d", M.std(dist).toExponential(2)); k.set("t", (1.642 / Math.sqrt(np * N)).toExponential(2));
    }
    root._redraw = draw; run();
  };

  /* ---------------------------------------------------------- 6. dealing the sequence */
  W.deal = (root) => {
    UI.head(root, "WHO GETS WHICH RANDOM NUMBER? · 4 PROCESSES");
    const k = UI.kpis(root, [["m", "method"], ["r", "reproducible for any P?"], ["o", "overlap risk"]]);
    const P = UI.canvas(root, 250, { pad: [8, 8, 8, 8] });
    const c = UI.ctrls(root); let mode = "leap";
    const INFO = { leap: ["leapfrog: x_r, x_r+P, …", "yes, if work is indexed globally", "none (one sequence)"], block: ["blocks (jump-ahead)", "per block of work", "none if blocks are long"], param: ["parametrisation (SPRNG)", "no: one generator per process", "none: different generators"], counter: ["counter-based (Philox)", "yes: number i = G(key, i)", "none"] };
    UI.select(c, { label: "method", options: [["leap", "leapfrog"], ["block", "blocks"], ["param", "parametrisation (SPRNG)"], ["counter", "counter-based"]], on: (v) => { mode = v; pl.seek(0); pl.play(); } });
    const COLS = ["blue", "orange", "green", "purple"], NC = 32, NP = 4;
    function owner(i) { if (mode === "leap") return i % NP; if (mode === "block" || mode === "counter") return Math.floor(i / (NC / NP)); return null; }
    function draw(t) {
      P.begin({ xlim: [0, NC], ylim: [0, 6], axes: false }); const shown = Math.min(NC, Math.floor(t * 4));
      if (mode === "param") {
        for (let p = 0; p < NP; p++) { P.text(0, 5.35 - p * 1.3, "generator " + (p + 1) + " (own lag table / multiplier)", { size: 10.5 }); for (let i = 0; i < NC / NP; i++) { const on = i < shown / NP; P.rect(i * 4 + 0.1, 4.2 - p * 1.3, i * 4 + 3.8, 4.95 - p * 1.3, { c: on ? COLS[p] : "paper", a: on ? 0.7 : 1, stroke: "line", w: 1 }); } }
      } else {
        P.text(0, 5.5, mode === "counter" ? "counter i = 0 … 31 (number i = G(key, i), computed directly)" : "one serial sequence x₀ … x₃₁", { size: 10.5 });
        for (let i = 0; i < NC; i++) { const o = owner(i), on = mode === "counter" ? i % (NC / NP) < shown / NP : (mode === "leap" ? i < shown : i % (NC / NP) < shown / NP); P.rect(i + 0.08, 3.6, i + 0.92, 4.9, { c: on ? COLS[o] : "paper", a: on ? 0.75 : 1, stroke: "line", w: 1 }); if (i % 4 === 0) P.text(i + 0.5, 3.45, String(i), { size: 9, align: "center", c: "muted" }); }
        for (let p = 0; p < NP; p++) { P.rect(p * 8 + 0.3, 0.9, p * 8 + 1.3, 1.7, { c: COLS[p], a: 0.75 }); P.text(p * 8 + 1.6, 1.55, "process " + p, { size: 11 }); }
      }
      k.set("m", INFO[mode][0]); k.set("r", INFO[mode][1]); k.set("o", INFO[mode][2]);
    }
    const pl = UI.player(root, { duration: 8, loop: false, on: draw });
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 8. NINT bias (Task 1.2) */
  W.nint = (root) => {
    UI.head(root, "TASK 1.2 · INTEGERS IN [imin, imax] FROM r ∈ [0, 1)");
    const k = UI.kpis(root, [["e", "P(imin), NINT version"], ["i", "P(interior), NINT"], ["u", "P(each), INT version"]]);
    const P = UI.canvas(root, 270);
    UI.legend(root, [["red", "NINT((imax−imin)·r) + imin"], ["green", "imin + INT((imax−imin+1)·r)"]]);
    const c = UI.ctrls(root); let hi = 6, n = 100000;
    UI.slider(c, { label: "imax (imin = 1)", min: 2, max: 10, step: 1, value: 6, on: (v) => { hi = v; draw(); } });
    const b = UI.btns(root); UI.button(b, "draw 10⁵ again", () => draw(), "go");
    function draw() {
      const r = M.rng((Math.random() * 1e9) | 0), K = hi, cn = new Array(K).fill(0), ci = new Array(K).fill(0);
      for (let s = 0; s < n; s++) { const u = r(); cn[Math.round((hi - 1) * u)]++; ci[Math.floor(hi * u)]++; }
      const e = M.linspace(0.5, hi + 0.5, K + 1);
      P.begin({ xlim: [0.5, hi + 0.5], ylim: [0, 1.4 / (hi - 1)], xlabel: "integer", ylabel: "frequency" });
      P.bars(e, cn.map((v) => v / n), { c: "red", a: 0.35 }); P.bars(e, ci.map((v) => v / n), { c: "green", a: 0.45 });
      P.hline(1 / hi, { c: "green", label: "1/" + hi }); P.hline(1 / (hi - 1), { c: "red", label: "1/" + (hi - 1) });
      k.set("e", (cn[0] / n).toFixed(4) + " (theory " + (0.5 / (hi - 1)).toFixed(4) + ")"); k.set("i", (cn[1] / n).toFixed(4)); k.set("u", (1 / hi).toFixed(4));
    }
    root._redraw = draw; draw();
  };
})();
