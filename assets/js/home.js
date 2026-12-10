/* home page: facts, one large canvas animation (a Metropolis walker), and a bookshelf of every unit */
(function () {
  const C = window.COURSE;
  const href = (u) => (u.folder ? u.folder.split("/").map(encodeURIComponent).join("/") + "/index.html" : null);
  const isLab = (u) => u.part === "Laboratory";
  const CASES = ["Programming", "Linear algebra", "Signals", "Inference", "Project"];
  const caseOf = (u) => u.shelf || u.part;

  /* ------------------------------------------------------------ facts */
  const ready = C.units.filter((u) => u.status === "ready");
  const nLessons = ready.reduce((s, u) => s + (u.subs ? u.subs.length : 0), 0);
  const facts = document.getElementById("facts");
  if (facts) facts.innerHTML = [
    [ready.filter((u) => !isLab(u) && u.part !== "Project").length, "theory units"],
    [ready.filter(isLab).length, "laboratories"],
    [nLessons, "lessons"],
    ["F90·Py", "tested code"]
  ].map(([v, t]) => `<div class="fact"><b>${v}</b><span>${t}</span></div>`).join("");

  /* ------------------------------------------------------------ bookshelf */
  const shelf = document.getElementById("shelf"), card = document.getElementById("book-card");
  const hash = (s) => { let h = 7; for (const ch of s) h = (h * 31 + ch.charCodeAt(0)) % 997; return h; };
  const LAMP = '<svg class="lamp" viewBox="0 0 40 34" aria-hidden="true"><path d="M20 0v9" stroke="currentColor" stroke-width="2"/><path d="M8 20 13 9h14l5 11z" fill="currentColor"/><ellipse class="glow" cx="20" cy="22" rx="12" ry="3"/></svg>';
  function book(u) {
    const h = 156 + (hash(u.id + u.name) % 44), w = u.subs ? 24 + u.subs.length * 3.2 : 28;
    const lab = isLab(u), soon = u.status !== "ready", tag = u.label ? u.label.replace("·", "").trim() : u.id;
    const a = document.createElement(soon ? "span" : "a");
    a.className = "book" + (lab ? " lab" : "") + (soon ? " soon" : "") + (u.id === "HSI" ? " proj" : "");
    if (!soon) a.href = href(u);
    a.style.setProperty("--bh", h + "px"); a.style.setProperty("--bw", w.toFixed(0) + "px"); a.style.setProperty("--bc", u.color);
    a.dataset.w = w; a.dataset.id = u.id;
    a.innerHTML = `<i class="tag">${tag}</i><span class="spine">${u.short || u.name}</span>${lab ? '<i class="band"></i>' : ""}`;
    a.setAttribute("aria-label", (u.label ? u.label + " " : u.id + ". ") + u.name + (soon ? " (coming soon)" : ""));
    return a;
  }
  function build() {
    if (!shelf) return;
    shelf.innerHTML = "";
    CASES.forEach((cs) => {
      const us = C.units.filter((u) => caseOf(u) === cs);
      if (!us.length) return;
      const ordered = us.filter((u) => !isLab(u)).concat(us.filter(isLab));        // theory books, then lab books
      const el = document.createElement("div"); el.className = "case";
      el.style.setProperty("--cw", Math.max(70, ordered.reduce((s, u) => s + 27 + (u.subs ? u.subs.length * 3.2 : 4), 16)) + "px");
      el.innerHTML = `<div class="lamps">${LAMP}${us.length > 3 ? LAMP : ""}</div><div class="books"></div><div class="board"></div><div class="case-name">${cs}</div>`;
      const row = el.querySelector(".books"); ordered.forEach((u) => row.append(book(u)));
      shelf.append(el);
    });
    fit();
  }
  /* squeeze spine widths so that every book of a case stays visible on its board */
  function fit() {
    shelf.querySelectorAll(".case").forEach((cs) => {
      const row = cs.querySelector(".books"), bs = [...row.children];
      bs.forEach((b) => b.style.setProperty("--bw", (+b.dataset.w).toFixed(0) + "px"));
      const avail = row.clientWidth - 2, gap = 3 * (bs.length - 1);
      const need = bs.reduce((s, b) => s + +b.dataset.w, 0) + gap;
      if (need > avail) {
        const k = Math.max(0.3, (avail - gap) / (need - gap));
        bs.forEach((b) => b.style.setProperty("--bw", Math.max(17, +b.dataset.w * k).toFixed(1) + "px"));
      }
      cs.classList.toggle("tight", need > avail);
    });
  }
  /* hover cover card */
  function showCard(b) {
    const u = C.units.find((x) => x.id === b.dataset.id); if (!u || !card) return;
    const soon = u.status !== "ready";
    card.innerHTML = `<div class="bc-top" style="background:${u.color}"><small>${u.label ? u.label.replace("·", "").trim() : "Unit " + u.id}</small><b>${u.name}</b></div>
      <p>${u.blurb || "In preparation: added when the notes arrive."}</p>
      <div class="bc-row"><span class="badge">${u.part}</span><span class="badge ${soon ? "" : "g"}">${soon ? "soon" : u.subs.length + " lessons"}</span>${soon ? "" : "<span class=\"bc-open\">open →</span>"}</div>`;
    card.hidden = false;
    const r = b.getBoundingClientRect(), host = card.parentElement.getBoundingClientRect(), cw = card.offsetWidth, ch = card.offsetHeight;
    let x = r.left - host.left + r.width / 2 - cw / 2; x = Math.max(6, Math.min(host.width - cw - 6, x));
    let y = r.top - host.top - ch - 10; if (r.top - ch - 10 < 70) y = r.bottom - host.top + 10;
    card.style.left = x + "px"; card.style.top = y + "px";
  }
  let hideT = 0;
  if (shelf) {
    shelf.addEventListener("pointerover", (e) => { if (e.pointerType === "touch") return; const b = e.target.closest(".book"); if (b) { clearTimeout(hideT); showCard(b); } });
    shelf.addEventListener("pointerout", (e) => { if (e.pointerType === "touch") return; if (!e.relatedTarget || !e.relatedTarget.closest || !e.relatedTarget.closest(".book")) hideT = setTimeout(() => (card.hidden = true), 140); });
    shelf.addEventListener("focusin", (e) => { const b = e.target.closest(".book"); if (b) showCard(b); });
    shelf.addEventListener("focusout", () => (card.hidden = true));
    build();
    let rt = 0; window.addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(fit, 80); });
  }

  /* ------------------------------------------------------------ the large animation: a Metropolis walker */
  const cv = document.getElementById("hero-canvas");
  if (cv) {
    const g = cv.getContext("2d"), reduce = window.matchMedia && matchMedia("(prefers-reduced-motion: reduce)").matches;
    const logp = (a, b) => -a * a / 8 - 2 * (b - 0.5 * a * a + 1) ** 2;             // banana: θ₂ ≈ θ₁²/2 − 1
    let rng = M.rng(14), x = [-3.2, 4.5], lp = logp(x[0], x[1]), pts = [], W = 0, H = 0, dpr = 1, bg = null;
    const gauss = () => Math.sqrt(-2 * Math.log(1 - rng())) * Math.cos(2 * Math.PI * rng());
    const css = (v) => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
    const X = (a) => W * (a + 5) / 10, Y = (b) => H * (1 - (b + 2) / 8);
    function size() {
      dpr = window.devicePixelRatio || 1; const r = cv.getBoundingClientRect(); W = r.width; H = r.height;
      cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); g.setTransform(dpr, 0, 0, dpr, 0, 0); bg = null;
    }
    function background() {                                                    // contour rings of the target, drawn once
      const c = document.createElement("canvas"); c.width = cv.width; c.height = cv.height; const h = c.getContext("2d"); h.setTransform(dpr, 0, 0, dpr, 0, 0);
      h.strokeStyle = css("--faint"); h.lineWidth = 1;
      for (const lv of [-0.5, -2, -4.5]) {
        h.beginPath(); let pen = false;
        for (let s = -1; s <= 1; s += 2) for (let i = 0; i <= 160; i++) {
          const a = -5 + 10 * i / 160, r = -lv - a * a / 8; if (r < 0) { pen = false; continue; }
          const b = 0.5 * a * a - 1 + s * Math.sqrt(r / 2), px = X(a), py = Y(b); pen ? h.lineTo(px, py) : h.moveTo(px, py); pen = true;
        }
        h.stroke();
      }
      bg = c;
    }
    function step() {
      const y = [x[0] + 0.55 * gauss(), x[1] + 0.35 * gauss()], ly = logp(y[0], y[1]);
      const acc = Math.log(rng()) < ly - lp; if (acc) { x = y; lp = ly; }
      pts.push([x[0], x[1]]); if (pts.length > 2600) { pts = []; rng = M.rng((Math.random() * 1e9) | 0); x = [-3.2, 4.5]; lp = logp(x[0], x[1]); }
    }
    function draw() {
      if (!bg) background();
      g.clearRect(0, 0, W, H); g.drawImage(bg, 0, 0, W, H);
      const blue = css("--c-blue"), red = css("--c-red");
      g.fillStyle = blue; g.globalAlpha = 0.5;
      for (const p of pts) { g.beginPath(); g.arc(X(p[0]), Y(p[1]), 1.8, 0, 7); g.fill(); }
      g.globalAlpha = 0.8; g.strokeStyle = red; g.lineWidth = 1.4; g.beginPath();
      pts.slice(-30).forEach((p, i) => (i ? g.lineTo(X(p[0]), Y(p[1])) : g.moveTo(X(p[0]), Y(p[1])))); g.stroke();
      g.globalAlpha = 1; g.fillStyle = red; g.beginPath(); g.arc(X(x[0]), Y(x[1]), 5.5, 0, 7); g.fill();
      g.fillStyle = css("--muted"); g.font = "11px JBM, monospace"; g.fillText(`samples ${pts.length}`, 10, H - 10);
    }
    let last = 0;
    function frame(t) {
      if (!document.hidden && cv.offsetParent && t - last > 33) { last = t; step(); step(); draw(); }
      requestAnimationFrame(frame);
    }
    size(); window.addEventListener("resize", () => { size(); draw(); });
    new MutationObserver(() => { bg = null; draw(); }).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
    if (reduce) { for (let i = 0; i < 1500; i++) step(); draw(); } else requestAnimationFrame(frame);
  }
})();
