/* ==========================================================================
   Lesson 14 — Markov chain Monte Carlo: symbols + widgets
   ========================================================================== */
window.SYMBOLS = {
  q: { n: "q(θ) = 𝓛(θ)π(θ) — unnormalised posterior", t: "function", s: "What we can evaluate. MCMC needs only ratios q(y)/q(x).", py: "lq = log_like(th) + log_prior(th)", f: "lq = lnL + lnprior" },
  Z: { n: "Z — the evidence", t: "unknown constant", s: "∫ q(θ) dθ. Cancels in every acceptance ratio: MCMC never needs it.", py: "# never computed by MCMC", f: "! never computed by MCMC" },
  T: { n: "T<sub>ij</sub> — transition matrix", t: "stochastic matrix", s: "Probability of moving from state i to state j in one step. Each row sums to 1.", py: "T = np.array([[0.5, 0.25, 0.25], [0.8, 0.12, 0.08], [0.3, 0.5, 0.2]])", f: "T = reshape([...], [3,3], order=[2,1])" },
  un: { n: "u<sub>n</sub> — distribution after n steps", t: "row vector", s: "Probabilities of the states at step n: u<sub>n+1</sub> = u<sub>n</sub>T.", py: "u = u @ T", f: "u = matmul(u, T)" },
  pist: { n: "π — target / stationary distribution", t: "density", s: "The distribution the chain is built to converge to: the posterior. Stationary: πT = π.", py: "pi = V[:, k].real / V[:, k].real.sum()", f: "! left eigenvector of T for eigenvalue 1" },
  lam2: { n: "λ₂ — second eigenvalue of T", t: "|λ₂| < 1", s: "Sets the speed of convergence: the memory of the start decays like |λ₂|ⁿ.", py: "lam2 = sorted(abs(np.linalg.eigvals(T)))[-2]", f: "! from LAPACK dgeev" },
  alpha: { n: "α(x, y) — acceptance probability", t: "[0, 1]", s: "min(1, π(y)Q(x|y)/π(x)Q(y|x)). Compare ln u with its log.", py: "accept = np.log(rng.random()) < lpy - lpx", f: "accept = log(1.0_dp - u) < lpy - lpx" },
  Qp: { n: "Q(y | x) — proposal density", t: "density", s: "How the candidate is drawn from the current point. Symmetric (random walk) ⇒ it cancels in α.", py: "y = x + s * (L @ rng.standard_normal(d))", f: "y = x + s*matmul(L, z)" },
  sc: { n: "s — proposal scale", t: "number", s: "Multiplies the proposal covariance: N(0, s²C). Optimum ≈ 2.38/√d for a Gaussian target.", py: "s = 2.38 / np.sqrt(d)", f: "s = 2.38_dp/sqrt(real(d, dp))" },
  dd: { n: "d — number of parameters", t: "dimension", s: "3 for the knee (log₁₀σ², log₁₀f<sub>k</sub>, α).", py: "d = len(theta)", f: "integer, parameter :: d = 3" },
  B: { n: "B — between-chain variance", t: "variance × N", s: "N times the variance of the K chain means. Large while chains still remember their starts.", py: "B = N / (K - 1) * np.sum((means - means.mean())**2)", f: "B = N/(K-1.0_dp)*sum((m - sum(m)/K)**2)" },
  W: { n: "W — within-chain variance", t: "variance", s: "Mean of the K chain variances. Underestimates the posterior variance before mixing.", py: "W = c.var(axis=1, ddof=1).mean()", f: "W = sum(s2)/K" },
  V: { n: "V̂ — pooled variance estimate", t: "variance", s: "(N−1)/N W + (K+1)/(KN) B. Overestimates the posterior variance before mixing.", py: "V = (N - 1) / N * W + (K + 1) / (K * N) * B", f: "V = (N-1.0_dp)/N*W + (K+1.0_dp)/(K*N)*B" },
  Rhat: { n: "R̂ — potential scale reduction", t: "≥ 1", s: "√(V̂/W). Require < 1.01 (split chains) after the burn-in.", py: "Rhat = np.sqrt(V / W)", f: "Rhat = sqrt(V/W)" },
  rho: { n: "ρ(t) — autocorrelation at lag t", t: "[−1, 1]", s: "Correlation between samples t steps apart. ρ(0) = 1.", py: "rho = acf(x)", f: "rho(t) = sum((x(1:n-t)-m)*(x(1+t:n)-m))/sum((x-m)**2)" },
  tau: { n: "τ — integrated autocorrelation time", t: "steps", s: "1 + 2Σρ(t): how many steps make one independent sample.", py: "tau = autocorr_time(x)", f: "tau = 1 + 2*sum(rho(1:M))" },
  Neff: { n: "N<sub>eff</sub> — effective sample size", t: "count", s: "N/τ: the number of independent samples the chain is worth.", py: "neff = len(x) / tau", f: "neff = n/tau" },
  Zs: { n: "Z — stretch factor", t: "[1/a, a]", s: "Drawn from g(z) ∝ 1/√z: Z = ((a−1)u + 1)²/a.", py: "z = ((a - 1) * rng.random() + 1)**2 / a", f: "z = ((a-1)*u + 1)**2/a" },
  as: { n: "a — stretch parameter", t: "> 1", s: "Range of the stretch factor. emcee default a = 2.", py: "emcee.moves.StretchMove(a=2.0)", f: "real(dp), parameter :: a = 2.0_dp" },
  rhoc: { n: "ρ — correlation of x₁ and x₂", t: "[−1, 1]", s: "The closer to ±1, the thinner the ellipse and the slower Gibbs moves.", py: "rho = 0.9", f: "real(dp), parameter :: rho = 0.9_dp" }
};

(function () {
  const W = (window.WIDGETS = {});
  const gauss = (r) => { let u = 0; while (u === 0) u = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); };

  /* random-walk MH on any log-density, returns {chain, acc} */
  function mh(logp, x0, step, n, rng) {
    let x = x0.slice(), lp = logp(x), acc = 0; const ch = [];
    for (let t = 0; t < n; t++) {
      const y = x.map((v, i) => v + (Array.isArray(step) ? step[i] : step) * gauss(rng)), ly = logp(y);
      if (Math.log(rng()) < ly - lp) { x = y; lp = ly; acc++; }
      ch.push(x.slice());
    }
    return { chain: ch, acc: acc / n };
  }
  function acf(x, maxlag) { const n = x.length, m = M.mean(x); let v = 0; for (const a of x) v += (a - m) ** 2; const r = []; for (let t = 0; t <= maxlag; t++) { let s = 0; for (let i = 0; i + t < n; i++) s += (x[i] - m) * (x[i + t] - m); r.push(s / v); } return r; }
  function tauOf(x) { const r = acf(x, Math.min(2000, x.length - 1)); let tau = 1; for (let M_ = 1; M_ < r.length; M_++) { tau += 2 * r[M_]; if (M_ >= 5 * tau) return { tau, r, M: M_ }; } return { tau, r, M: r.length - 1 }; }

  /* ---------------------------------------------------------- 1. a walker fills the banana */
  W.cloud = (root) => {
    UI.head(root, "A METROPOLIS WALKER ON A BANANA-SHAPED POSTERIOR");
    const k = UI.kpis(root, [["n", "steps"], ["acc", "acceptance"], ["m", "mean of θ₂ (true 1.0)"]]);
    const P = UI.canvas(root, 330, { h: (w) => Math.min(340, w * 0.75) });
    UI.legend(root, [["faint", "target (contours)"], ["blue", "visited points"], ["red", "the walker now"]]);
    const logp = ([a, b]) => -0.5 * a * a / 4 - 0.5 * (b - 0.5 * a * a + 1) ** 2 / 0.25;   // banana: x2 ≈ x1²/2 − 1
    let ch = [];
    function build() { const r = M.rng(14); const res = mh(logp, [-3, 4], 0.45, 2400, r); ch = res.chain; ch.acc = res.acc; }
    // grid for contours, drawn as a faint image
    const nx = 120, ny = 90, Z = new Array(nx * ny);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const x = -5 + 10 * i / (nx - 1), y = 6 - 8 * j / (ny - 1); Z[j * nx + i] = Math.exp(logp([x, y])); }
    function draw(t) {
      const n = Math.max(1, Math.min(ch.length, Math.floor(t * 120)));
      P.begin({ xlim: [-5, 5], ylim: [-2, 6], xlabel: "θ₁", ylabel: "θ₂" });
      P.image(Z, nx, ny, -5, 5, -2, 6, { cmap: "gray", lo: 1.2, hi: 0, smooth: true });
      const vis = ch.slice(0, n); P.pts(vis.map((p) => p[0]), vis.map((p) => p[1]), { c: "blue", r: 1.6, a: 0.55 });
      const tail = ch.slice(Math.max(0, n - 25), n); P.line(tail.map((p) => p[0]), tail.map((p) => p[1]), { c: "red", w: 1.2, a: 0.7 });
      const cur = ch[n - 1]; P.pts([cur[0]], [cur[1]], { c: "red", r: 5 });
      k.set("n", String(n)); k.set("acc", ch.acc.toFixed(2)); k.set("m", M.mean(vis.slice(Math.min(200, n - 1)).map((p) => p[1])).toFixed(3));
    }
    build();
    const pl = UI.player(root, { duration: 20, loop: false, on: draw });
    UI.note(root, "The walker starts far away (top left): its first steps are burn-in. Only ratios of the target were ever evaluated.");
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 2. three-state Markov chain */
  W.markov3 = (root) => {
    UI.head(root, "u_{n+1} = u_n T · THREE STATES, ONE WALKER");
    const k = UI.kpis(root, [["u", "u_n"], ["e", "max |u_n − π|"], ["f", "walker's visit frequencies"]]);
    const box = UI.el("div", "split"); root.append(box);
    const A = UI.canvas(box, 280, { pad: [8, 8, 8, 8] }), B = UI.canvas(box, 280);
    const T = [[0.5, 0.25, 0.25], [0.8, 0.12, 0.08], [0.3, 0.5, 0.2]], PI = [0.5403, 0.2644, 0.1953], COL = ["blue", "orange", "green"];
    const c = UI.ctrls(root); let u0 = [0.4, 0.5, 0.1];
    UI.select(c, { label: "start u₀", options: [["a", "(0.4, 0.5, 0.1) — the lecture"], ["b", "(0, 0, 1) — surely in state 3"], ["c", "(0, 1, 0) — surely in state 2"]], on: (v) => { u0 = v === "a" ? [0.4, 0.5, 0.1] : v === "b" ? [0, 0, 1] : [0, 1, 0]; build(); pl.seek(0); } });
    let us = [], walk = [];
    function build() {
      us = [u0]; for (let n = 0; n < 12; n++) { const u = us[n]; us.push([0, 1, 2].map((j) => u[0] * T[0][j] + u[1] * T[1][j] + u[2] * T[2][j])); }
      const r = M.rng(3); let s = u0.indexOf(Math.max(...u0)); walk = [s];
      for (let n = 0; n < 400; n++) { const v = r(); s = v < T[s][0] ? 0 : v < T[s][0] + T[s][1] ? 1 : 2; walk.push(s); }
    }
    const pos = [[-0.75, -0.45], [0.75, -0.45], [0, 0.8]];
    function draw(t) {
      const n = Math.floor(t), u = us[Math.min(n, 12)];
      A.begin({ xlim: [-1.3, 1.3], ylim: [-1, 1.25], axes: false });
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) if (i !== j) { const [x0, y0] = pos[i], [x1, y1] = pos[j]; const o = (i < j ? 0.06 : -0.06); A.seg(x0 + o, y0 + o, x1 + o, y1 + o, { c: "line", w: 1 + 4 * T[i][j] }); const mx = 0.55 * x0 + 0.45 * x1 + o * 2.2, my = 0.55 * y0 + 0.45 * y1 + o * 2.2; A.text(mx, my, T[i][j].toFixed(2), { size: 10, align: "center", c: "muted" }); }
      const cur = walk[Math.min(walk.length - 1, n)];
      for (let i = 0; i < 3; i++) { const [x, y] = pos[i]; A.pts([x], [y], { c: COL[i], r: 10 + 34 * u[i], a: 0.35 }); A.pts([x], [y], { c: COL[i], r: 6 }); A.text(x, y - 0.33, `state ${i + 1}: ${u[i].toFixed(3)}`, { align: "center", size: 11, bold: true }); }
      A.pts([pos[cur][0]], [pos[cur][1]], { c: "red", r: 4, stroke: "ink" });
      B.begin({ xlim: [0, 12], ylim: [0, 1], xlabel: "step n", ylabel: "probability" });
      for (let i = 0; i < 3; i++) { B.hline(PI[i], { c: COL[i], w: 1 }); const xs = [...Array(Math.min(n, 12) + 1).keys()]; B.line(xs, xs.map((m) => us[m][i]), { c: COL[i], w: 2.5 }); B.pts(xs, xs.map((m) => us[m][i]), { c: COL[i], r: 3 }); }
      const nv = Math.min(walk.length, Math.max(1, (n + 1) * 30)), fr = [0, 1, 2].map((s) => walk.slice(0, nv).filter((v) => v === s).length / nv);
      k.set("u", "(" + u.map((v) => v.toFixed(3)).join(", ") + ")"); k.set("e", Math.max(...u.map((v, i) => Math.abs(v - PI[i]))).toExponential(1)); k.set("f", "(" + fr.map((v) => v.toFixed(2)).join(", ") + ")  [" + nv + " hops]");
    }
    build();
    const pl = UI.player(root, { steps: 12, stepTime: 0.9, on: draw, label: (t) => `n = ${t} / 12` });
    UI.note(root, "Dashed lines: the stationary π = (0.540, 0.264, 0.195). Whatever the start, the curves land on them within ~6 steps (|λ₂|⁶ = 1.2 × 10⁻⁴). The walker's visit frequencies approach the same numbers.");
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 4. one MH step at a time */
  W.mhstep = (root) => {
    UI.head(root, "METROPOLIS–HASTINGS, ONE STEP AT A TIME · TARGET 0.7 N(−1.5, 0.5²) + 0.3 N(1.5, 0.5²)");
    const k = UI.kpis(root, [["x", "current x → candidate y"], ["r", "π(y)/π(x)"], ["u", "u"], ["d", "decision"]]);
    const box = UI.el("div", "split"); root.append(box);
    const A = UI.canvas(box, 270), B = UI.canvas(box, 270);
    const c = UI.ctrls(root); let sig = 1.0;
    UI.slider(c, { label: "proposal σ", min: -1, max: 0.6, step: 0.05, value: 0, fmt: (v) => Math.pow(10, v).toFixed(2), on: (v) => { sig = Math.pow(10, v); build(); pl.seek(pl.t); } });
    const pdf = (x) => 0.7 * M.npdf(x, -1.5, 0.5) + 0.3 * M.npdf(x, 1.5, 0.5);
    let steps = [];
    function build() { const r = M.rng(41); let x = -1.5; steps = []; for (let t = 0; t < 300; t++) { const y = x + sig * gauss(r), ratio = pdf(y) / pdf(x), u = r(), ok = u < ratio; steps.push({ x, y, ratio, u, ok }); if (ok) x = y; } }
    function draw(t) {
      const n = Math.floor(t), s = steps[n], hist = steps.slice(0, n + 1).map((q) => (q.ok ? q.y : q.x));
      const xs = M.linspace(-4, 4, 300);
      A.begin({ xlim: [-4, 4], ylim: [0, 0.65], xlabel: "x", ylabel: "π(x) and histogram" });
      if (hist.length > 3) { const h = M.hist(hist, -4, 4, 40); A.bars(h.edges, h.dens, { c: "blue", a: 0.3 }); }
      A.line(xs, xs.map(pdf), { c: "ink", w: 2 });
      A.seg(s.x, 0, s.x, pdf(s.x), { c: "blue", w: 3 }); A.pts([s.x], [pdf(s.x)], { c: "blue", r: 5 });
      A.seg(s.y, 0, s.y, pdf(s.y), { c: "orange", w: 3, dash: [4, 3] }); A.pts([s.y], [pdf(s.y)], { c: "orange", r: 5 });
      A.seg(s.x, 0.6, s.y, 0.6, { c: s.ok ? "green" : "red", w: 2 }); A.pts([s.y], [0.6], { c: s.ok ? "green" : "red", r: 4 });
      const from = Math.max(0, n - 120), tr = steps.slice(from, n + 1).map((q) => (q.ok ? q.y : q.x));
      B.begin({ xlim: [from, Math.max(from + 120, n)], ylim: [-4, 4], xlabel: "step t", ylabel: "x_t (trace)" });
      B.line(M.linspace(from, n, tr.length), tr, { c: "blue", w: 1.5 }); B.hline(0, { c: "muted" });
      const acc = steps.slice(0, n + 1).filter((q) => q.ok).length / (n + 1);
      k.set("x", `${s.x.toFixed(2)} → ${s.y.toFixed(2)}`); k.set("r", s.ratio.toFixed(3)); k.set("u", s.u.toFixed(3));
      k.set("d", (s.ok ? "u < ratio: MOVE" : "u ≥ ratio: STAY, record x again") + `  · acc ${acc.toFixed(2)}`);
    }
    build();
    const pl = UI.player(root, { steps: 299, stepTime: 0.9, on: draw, label: (t) => `step ${t}` });
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 5. proposal scale on two peaks */
  W.bimodal = (root) => {
    UI.head(root, "5000 STEPS ON TWO PEAKS · THE PROPOSAL σ DECIDES WHAT YOU SAMPLE");
    const k = UI.kpis(root, [["a", "acceptance"], ["j", "jumps between peaks"], ["s", "time in small peak (true 0.30)"], ["t", "τ"]]);
    const box = UI.el("div", "split"); root.append(box);
    const A = UI.canvas(box, 260), B = UI.canvas(box, 260);
    const c = UI.ctrls(root); let lg = -1;
    UI.slider(c, { label: "proposal σ", min: -1.7, max: 0.5, step: 0.05, value: -1, fmt: (v) => Math.pow(10, v).toFixed(2), on: (v) => { lg = v; draw(); } });
    const b = UI.btns(root); let seed = 1; UI.button(b, "new random seed", () => { seed++; draw(); }, "ghost");
    const logp = ([x]) => Math.log(0.7 * Math.exp(-0.5 * ((x + 1.5) / 0.5) ** 2) + 0.3 * Math.exp(-0.5 * ((x - 1.5) / 0.5) ** 2));
    function draw() {
      const res = mh(logp, [-1.5], Math.pow(10, lg), 5000, M.rng(seed)), x = res.chain.map((p) => p[0]);
      let j = 0; for (let i = 1; i < x.length; i++) if (Math.sign(x[i]) !== Math.sign(x[i - 1])) j++;
      A.begin({ xlim: [0, 5000], ylim: [-4, 4], xlabel: "step t", ylabel: "x" }); A.line(M.linspace(0, 4999, 5000), x, { c: "blue", w: 1 });
      const xs = M.linspace(-4, 4, 300), h = M.hist(x, -4, 4, 50);
      B.begin({ xlim: [-4, 4], ylim: [0, 1], xlabel: "x", ylabel: "density" }); B.bars(h.edges, h.dens, { c: "blue", a: 0.35 });
      B.line(xs, xs.map((v) => Math.exp(logp([v])) / (0.5 * Math.sqrt(2 * Math.PI))), { c: "ink", w: 2 });
      k.set("a", res.acc.toFixed(2)); k.set("j", String(j)); k.set("s", (x.filter((v) => v > 0).length / x.length).toFixed(2)); k.set("t", tauOf(x).tau.toFixed(0));
    }
    root._redraw = draw; draw();
  };

  /* ---------------------------------------------------------- 6. four chains and R-hat */
  W.rhat = (root) => {
    UI.head(root, "FOUR CHAINS FROM DISPERSED STARTS · R̂ = √(V̂/W)");
    const k = UI.kpis(root, [["n", "steps kept N"], ["b", "B / W"], ["r", "R̂ (all steps)"], ["rb", "R̂ after burn-in"]]);
    const box = UI.el("div", "split"); root.append(box);
    const A = UI.canvas(box, 270), B = UI.canvas(box, 270);
    UI.legend(root, [["blue", "chain 1"], ["orange", "chain 2"], ["green", "chain 3"], ["purple", "chain 4"], ["red", "R̂ vs N"]]);
    const c = UI.ctrls(root); let step = 0.3;
    UI.slider(c, { label: "proposal step", min: -1.5, max: 0.7, step: 0.05, value: Math.log10(0.3), fmt: (v) => Math.pow(10, v).toFixed(2), on: (v) => { step = Math.pow(10, v); build(); pl.seek(pl.t); } });
    const logp = ([x]) => -0.5 * x * x, starts = [-8, -4, 4, 8], COL = ["blue", "orange", "green", "purple"], NT = 2000;
    let ch = [], rh = [];
    const rhat = (cs) => { const K = cs.length, N = cs[0].length, m = cs.map(M.mean), v = cs.map((x) => M.std(x) ** 2), g = M.mean(m); const Bv = N / (K - 1) * m.reduce((s, a) => s + (a - g) ** 2, 0), Wv = M.mean(v), V = (N - 1) / N * Wv + (K + 1) / (K * N) * Bv; return { R: Math.sqrt(V / Wv), BW: Bv / Wv }; };
    function build() { ch = starts.map((s, i) => mh(logp, [s], step, NT, M.rng(70 + i)).chain.map((p) => p[0])); rh = []; for (let N = 20; N <= NT; N += 20) rh.push([N, rhat(ch.map((x) => x.slice(0, N))).R]); }
    function draw(t) {
      const N = Math.max(20, Math.round(t * NT / 10 / 20) * 20);
      A.begin({ xlim: [0, NT], ylim: [-9, 9], xlabel: "step t", ylabel: "θ" });
      ch.forEach((x, i) => A.line(M.linspace(0, N - 1, N), x.slice(0, N), { c: COL[i], w: 1.2 }));
      const vis = rh.filter((p) => p[0] <= N);
      B.begin({ xlim: [20, NT], ylim: [1, 20], xlog: true, ylog: true, xlabel: "steps kept N", ylabel: "R̂" });
      B.hline(1.01, { c: "green", label: "1.01" }); B.line(vis.map((p) => p[0]), vis.map((p) => p[1]), { c: "red", w: 2.5 });
      const all = rhat(ch.map((x) => x.slice(0, N))), bi = N > 200 ? rhat(ch.map((x) => x.slice(Math.floor(N / 2), N))) : null;
      k.set("n", String(N)); k.set("b", all.BW.toFixed(1)); k.set("r", all.R.toFixed(3)); k.set("rb", bi ? bi.R.toFixed(3) + " (2nd half)" : "—");
    }
    build();
    const pl = UI.player(root, { duration: 10, loop: false, on: draw });
    UI.note(root, "Target N(0, 1); chains start at −8, −4, 4, 8. With a small step they need hundreds of steps just to reach the target: B ≫ W and R̂ ≫ 1. Discarding the first half (burn-in) brings R̂ down much faster.");
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 7. autocorrelation and tau */
  W.acf = (root) => {
    UI.head(root, "AUTOCORRELATION OF A METROPOLIS CHAIN ON N(0, 1) · 20 000 STEPS");
    const k = UI.kpis(root, [["a", "acceptance"], ["t", "τ"], ["n", "N_eff"], ["e", "error of the mean: naive → true"]]);
    const box = UI.el("div", "split"); root.append(box);
    const A = UI.canvas(box, 260), B = UI.canvas(box, 260);
    const c = UI.ctrls(root); let lg = Math.log10(2.4);
    UI.slider(c, { label: "proposal step", min: -1.3, max: 1.3, step: 0.05, value: lg, fmt: (v) => Math.pow(10, v).toFixed(2), on: (v) => { lg = v; draw(); } });
    function draw() {
      const N = 20000, res = mh(([x]) => -0.5 * x * x, [0], Math.pow(10, lg), N, M.rng(9)), x = res.chain.map((p) => p[0]);
      const T = tauOf(x), L = Math.min(T.r.length - 1, Math.max(30, Math.ceil(6 * T.tau)));
      A.begin({ xlim: [0, 600], ylim: [-3.5, 3.5], xlabel: "step t (first 600)", ylabel: "x" }); A.line(M.linspace(0, 599, 600), x.slice(0, 600), { c: "blue", w: 1.2 });
      B.begin({ xlim: [0, L], ylim: [-0.2, 1], xlabel: "lag t", ylabel: "ρ(t)" });
      const lags = M.linspace(0, L, L + 1); B.fill(lags, 0, T.r.slice(0, L + 1), { c: "purple", a: 0.18 }); B.line(lags, T.r.slice(0, L + 1), { c: "purple", w: 2 }); B.hline(0, { c: "muted" }); if (T.M <= L) B.vline(T.M, { c: "red", label: "window" });
      const s = M.std(x);
      k.set("a", res.acc.toFixed(2)); k.set("t", T.tau.toFixed(1)); k.set("n", Math.round(N / T.tau).toString()); k.set("e", (s / Math.sqrt(N)).toFixed(4) + " → " + (s * Math.sqrt(T.tau / N)).toFixed(4));
    }
    root._redraw = draw; draw();
  };

  /* ---------------------------------------------------------- 8. Goodman–Weare stretch move */
  W.stretch = (root) => {
    UI.head(root, "GOODMAN–WEARE ENSEMBLE · 32 WALKERS ON A THIN TILTED GAUSSIAN (ρ = 0.98)");
    const k = UI.kpis(root, [["s", "sweep"], ["h", "half being moved"], ["a", "acceptance so far"], ["z", "last Z"]]);
    const P = UI.canvas(root, 340, { h: (w) => Math.min(350, w * 0.8) });
    UI.legend(root, [["red", "red half"], ["blue", "blue half"], ["orange", "one stretch move: X_j → X_k line"]]);
    const eps = 0.01, a = 2, logp = ([x1, x2]) => -((x1 - x2) ** 2) / (2 * eps) - (x1 + x2) ** 2 / 2;
    let frames = [];
    function build() {
      const r = M.rng(5); let X = []; for (let i = 0; i < 32; i++) X.push([1.6 + 0.08 * gauss(r), -1.2 + 0.08 * gauss(r)]);
      let acc = 0, tot = 0; frames = [{ X: X.map((p) => p.slice()), mv: null, acc: 0, half: 0 }];
      for (let s = 0; s < 60; s++) for (let h = 0; h < 2; h++) {
        const mine = [...Array(16).keys()].map((i) => i + 16 * h), other = [...Array(16).keys()].map((i) => i + 16 * (1 - h)); let mv = null;
        for (const kk of mine) { const j = other[Math.floor(r() * 16)], z = ((a - 1) * r() + 1) ** 2 / a, Xk = X[kk], Xj = X[j]; const Y = [Xj[0] + z * (Xk[0] - Xj[0]), Xj[1] + z * (Xk[1] - Xj[1])]; const lr = Math.log(z) + logp(Y) - logp(Xk); tot++; if (!mv) mv = { j: Xj.slice(), k: Xk.slice(), y: Y, z }; if (Math.log(r()) < lr) { X[kk] = Y; acc++; } }
        frames.push({ X: X.map((p) => p.slice()), mv, acc: acc / tot, half: h });
      }
    }
    function draw(t) {
      const f = frames[Math.min(frames.length - 1, Math.floor(t))];
      P.begin({ xlim: [-2.6, 2.6], ylim: [-2, 2], xlabel: "x₁", ylabel: "x₂" });
      const th = M.linspace(0, 2 * Math.PI, 120); [1, 2, 3].forEach((n) => { const u = th.map((q) => n * Math.cos(q)), v = th.map((q) => n * Math.sin(q)); P.line(u.map((uu, i) => (uu / Math.SQRT2) + v[i] * Math.sqrt(eps) / Math.SQRT2), u.map((uu, i) => (uu / Math.SQRT2) - v[i] * Math.sqrt(eps) / Math.SQRT2), { c: "faint", w: 1.2 }); });
      if (f.mv) { const { j, k: kk, y } = f.mv; P.seg(j[0] - 3 * (kk[0] - j[0]), j[1] - 3 * (kk[1] - j[1]), j[0] + 3 * (kk[0] - j[0]), j[1] + 3 * (kk[1] - j[1]), { c: "orange", w: 1.2, dash: [4, 3] }); P.pts([y[0]], [y[1]], { c: "orange", r: 6, stroke: "ink" }); }
      P.pts(f.X.slice(0, 16).map((p) => p[0]), f.X.slice(0, 16).map((p) => p[1]), { c: "red", r: 3.5, a: 0.85 });
      P.pts(f.X.slice(16).map((p) => p[0]), f.X.slice(16).map((p) => p[1]), { c: "blue", r: 3.5, a: 0.85 });
      k.set("s", String(Math.ceil(Math.floor(t) / 2))); k.set("h", f.mv ? (f.half === 0 ? "red (partners: blue)" : "blue (partners: red)") : "—"); k.set("a", f.acc.toFixed(2)); k.set("z", f.mv ? f.mv.z.toFixed(2) : "—");
    }
    build();
    const pl = UI.player(root, { steps: 120, stepTime: 0.35, on: draw, label: (t) => `half-sweep ${t} / 120` });
    UI.note(root, "The walkers start in a small ball off to one side. Moves along the lines between walkers follow the thin diagonal by themselves — no proposal covariance was given.");
    root._redraw = () => draw(pl.t);
  };

  /* ---------------------------------------------------------- 9. Gibbs staircase */
  W.gibbs = (root) => {
    UI.head(root, "GIBBS SAMPLING · x₁ | x₂, THEN x₂ | x₁");
    const k = UI.kpis(root, [["r", "ρ"], ["tt", "τ theory (1+ρ²)/(1−ρ²)"], ["tm", "τ measured (20 000 sweeps)"]]);
    const P = UI.canvas(root, 330, { h: (w) => Math.min(340, w * 0.8) });
    const c = UI.ctrls(root); let rho = 0.9;
    UI.slider(c, { label: "correlation ρ", min: 0, max: 0.99, step: 0.01, value: 0.9, on: (v) => { rho = v; build(); pl.seek(0); pl.play(); } });
    let path = [], tm = 0;
    function build() {
      const r = M.rng(8), s = Math.sqrt(1 - rho * rho); let x1 = -2.5, x2 = -2.5; path = [[x1, x2]];
      for (let i = 0; i < 80; i++) { x1 = rho * x2 + s * gauss(r); path.push([x1, x2]); x2 = rho * x1 + s * gauss(r); path.push([x1, x2]); }
      const xs = []; let a = 0, b = 0; for (let i = 0; i < 20000; i++) { a = rho * b + s * gauss(r); b = rho * a + s * gauss(r); xs.push(a); } tm = tauOf(xs).tau;
    }
    function draw(t) {
      const n = Math.max(1, Math.min(path.length, Math.floor(t * 8)));
      P.begin({ xlim: [-3.2, 3.2], ylim: [-3.2, 3.2], xlabel: "x₁", ylabel: "x₂" });
      const th = M.linspace(0, 2 * Math.PI, 120), l1 = Math.sqrt(1 + rho), l2 = Math.sqrt(1 - rho);
      [1, 2].forEach((m) => P.line(th.map((q) => m * (l1 * Math.cos(q) - l2 * Math.sin(q)) / Math.SQRT2), th.map((q) => m * (l1 * Math.cos(q) + l2 * Math.sin(q)) / Math.SQRT2), { c: "faint", w: 1.2 }));
      const v = path.slice(0, n); P.line(v.map((p) => p[0]), v.map((p) => p[1]), { c: "blue", w: 1.4, a: 0.8 }); P.pts(v.filter((_, i) => i % 2 === 0).map((p) => p[0]), v.filter((_, i) => i % 2 === 0).map((p) => p[1]), { c: "blue", r: 2.4 });
      P.pts([v[n - 1][0]], [v[n - 1][1]], { c: "red", r: 5 });
      k.set("r", rho.toFixed(2)); k.set("tt", ((1 + rho * rho) / (1 - rho * rho)).toFixed(1)); k.set("tm", tm.toFixed(1));
    }
    build();
    const pl = UI.player(root, { duration: 20, loop: false, on: draw });
    root._redraw = () => draw(pl.t);
  };
})();
