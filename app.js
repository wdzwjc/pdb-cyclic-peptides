/* PDB Cyclic Peptide Atlas — Client-side Explorer */

(function () {
  "use strict";

  const state = {
    summary: null,
    allItems: [],
    itemById: new Map(),
    filtered: [],
    page: 1,
    perPage: 48,
    viewMode: "grid",
    svgCache: new Map(),      // chunkId -> { id: svgStr }
    svgInFlight: new Map(),
    detailCache: new Map(),   // chunkId -> { id: detailObj }
    // Filters
    search: "",
    conf: "all",              // all | high | low | review | removed
    verdictFilter: "all",     // all | unreviewed | keep | remove | unsure
    diagFilter: "all",        // all | any_warn | overlap | disconn | open_ring | stretched | clean
    haMin: 0,
    haMax: 256,
    ringMin: null,
    ringMax: null,
    resMin: null,
    resMax: null,
    amideMin: null,
    amideMax: null,
    mwMin: null,
    mwMax: null,
    canon: "all",             // all | canon | noncanon
    receptor: "all",          // all | bound | unbound | covalent
    method: "all",
    maxRes: null,
    reason: "all",
    cycTypes: new Set(),
    sort: "pdbs_desc",
    // Inspection mode & persistent manual reviews
    inspectMode: false,
    boldRing: false,
    highlightRing3D: true,
    showOverlaps3D: true,
    reviews: {},              // gid -> { verdict: 'keep'|'remove'|'unsure', note: string, updated: string }
    // Active modal
    currentDetail: null,
    currentFilteredPos: -1,
    currentInstIdx: 0,
    viewer: null,
    style3d: "stick",
    spinning: false,
  };

  const STORAGE_KEY = "pdb_cp_atlas_manual_reviews_v1";

  function loadReviews() {
    try {
      const raw = localStorage.getItem(STORAGE_KEY);
      if (raw) state.reviews = JSON.parse(raw) || {};
    } catch (_) {
      state.reviews = {};
    }
    updateReviewCountBadge();
  }

  function saveReviews() {
    try {
      localStorage.setItem(STORAGE_KEY, JSON.stringify(state.reviews));
    } catch (_) {}
    updateReviewCountBadge();
  }

  function updateReviewCountBadge() {
    const cnt = Object.values(state.reviews).filter((r) => r && (r.verdict || r.note)).length;
    const el = $("review-count");
    if (el) el.textContent = String(cnt);
  }

  function getReview(gid) {
    return state.reviews[gid] || { verdict: "", note: "" };
  }

  function setVerdict(gid, verdict) {
    const cur = getReview(gid);
    if (!verdict && !cur.note) {
      delete state.reviews[gid];
    } else {
      state.reviews[gid] = { verdict: verdict || "", note: cur.note || "", updated: new Date().toISOString() };
    }
    saveReviews();
    if (state.currentDetail && state.currentDetail.id === gid) {
      syncModalTriageButtons(gid);
    }
    renderPage();
  }

  function setUserNote(gid, note) {
    const cur = getReview(gid);
    if (!note && !cur.verdict) {
      delete state.reviews[gid];
    } else {
      state.reviews[gid] = { verdict: cur.verdict || "", note, updated: new Date().toISOString() };
    }
    saveReviews();
  }

  function setBoldRing(on) {
    state.boldRing = Boolean(on);
    document.body.classList.toggle("bold-ring", state.boldRing);
    $("btn-bold-ring").textContent = `Bold Ring: ${state.boldRing ? "ON" : "OFF"}`;
    $("btn-bold-ring").classList.toggle("active", state.boldRing);
    $("btn-modal-bold-2d").classList.toggle("active", state.boldRing);
    if (state.viewer && state.currentDetail) apply3DStyle();
  }

  function setInspectMode(on) {
    state.inspectMode = Boolean(on);
    document.body.classList.toggle("inspect-mode", state.inspectMode);
    $("btn-inspect-mode").textContent = `Inspection Mode: ${state.inspectMode ? "ON" : "OFF"}`;
    $("btn-inspect-mode").classList.toggle("active", state.inspectMode);
    if (state.inspectMode && !state.boldRing) {
      setBoldRing(true);
    }
    renderPage();
  }

  const $ = (id) => document.getElementById(id);

  function fmtInt(n) {
    return n == null ? "—" : Number(n).toLocaleString();
  }

  function escapeHtml(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function parseOptNum(val) {
    if (val === "" || val == null) return null;
    const n = Number(val);
    return Number.isFinite(n) ? n : null;
  }

  async function loadSvgChunk(chunkId) {
    if (state.svgCache.has(chunkId)) return state.svgCache.get(chunkId);
    if (state.svgInFlight.has(chunkId)) return state.svgInFlight.get(chunkId);
    const fname = `data/svgs/chunk_${String(chunkId).padStart(3, "0")}.json`;
    const p = fetch(fname)
      .then((r) => (r.ok ? r.json() : {}))
      .then((data) => {
        state.svgCache.set(chunkId, data);
        state.svgInFlight.delete(chunkId);
        return data;
      })
      .catch(() => {
        state.svgInFlight.delete(chunkId);
        return {};
      });
    state.svgInFlight.set(chunkId, p);
    return p;
  }

  async function loadDetailChunk(chunkId) {
    if (state.detailCache.has(chunkId)) return state.detailCache.get(chunkId);
    const fname = `data/details/chunk_${String(chunkId).padStart(3, "0")}.json`;
    const res = await fetch(fname);
    if (!res.ok) throw new Error(`Failed to fetch ${fname}`);
    const data = await res.json();
    state.detailCache.set(chunkId, data);
    return data;
  }

  function updateSliderVisual() {
    const minV = Math.max(0, Math.min(256, state.haMin));
    const maxV = Math.max(minV, Math.min(256, state.haMax));
    const fill = $("ha-slider-fill");
    fill.style.left = `${(minV / 256) * 100}%`;
    fill.style.width = `${((maxV - minV) / 256) * 100}%`;
    $("ha-readout").textContent = `${minV} – ${maxV}`;
  }

  function populateDynamicFilters() {
    const reasonCounts = new Map();
    const cycCounts = new Map();
    for (const item of state.allItems) {
      reasonCounts.set(item.r, (reasonCounts.get(item.r) || 0) + 1);
      for (const ct of item.ct) {
        cycCounts.set(ct, (cycCounts.get(ct) || 0) + 1);
      }
    }

    const rSel = $("reason-select");
    const sortedReasons = [...reasonCounts.entries()].sort((a, b) => b[1] - a[1]);
    for (const [r, cnt] of sortedReasons) {
      const opt = document.createElement("option");
      opt.value = r;
      opt.textContent = `${r} (${cnt.toLocaleString()})`;
      rSel.appendChild(opt);
    }

    const cycWrap = $("cyc-checkboxes");
    cycWrap.innerHTML = "";
    const sortedCyc = [...cycCounts.entries()].sort((a, b) => b[1] - a[1]);
    for (const [ct, cnt] of sortedCyc) {
      const row = document.createElement("div");
      row.className = "cb-item";
      row.innerHTML = `
        <label>
          <input type="checkbox" value="${escapeHtml(ct)}" />
          <span>${escapeHtml(ct.replace(/_/g, " "))}</span>
        </label>
        <span class="cb-count">${cnt.toLocaleString()}</span>
      `;
      row.querySelector("input").addEventListener("change", (e) => {
        if (e.target.checked) state.cycTypes.add(ct);
        else state.cycTypes.delete(ct);
        state.page = 1;
        applyFiltersAndRender();
      });
      cycWrap.appendChild(row);
    }
  }

  function applyFilters() {
    const q = state.search.trim().toLowerCase();
    const out = [];

    for (const it of state.allItems) {
      if (state.conf !== "all" && it.c !== state.conf) continue;

      if (state.verdictFilter !== "all") {
        const v = getReview(it.id).verdict || "";
        if (state.verdictFilter === "unreviewed" && v !== "") continue;
        if (state.verdictFilter !== "unreviewed" && v !== state.verdictFilter) continue;
      }

      if (state.diagFilter !== "all") {
        const hasOv = (it.ov || 0) > 0;
        const hasDis = (it.nf || 1) > 1;
        const hasOpen = (it.mr || 0) < 9;
        const hasStretch = (it.mbl || 0) > 2.25;
        const anyWarn = hasOv || hasDis || hasOpen || hasStretch;
        if (state.diagFilter === "any_warn" && !anyWarn) continue;
        if (state.diagFilter === "overlap" && !hasOv) continue;
        if (state.diagFilter === "disconn" && !hasDis) continue;
        if (state.diagFilter === "open_ring" && !hasOpen) continue;
        if (state.diagFilter === "stretched" && !hasStretch) continue;
        if (state.diagFilter === "clean" && anyWarn) continue;
      }

      if (it.ha < state.haMin || it.ha > state.haMax) continue;
      if (state.ringMin !== null && it.mr < state.ringMin) continue;
      if (state.ringMax !== null && it.mr > state.ringMax) continue;
      if (state.resMin !== null && it.nr < state.resMin) continue;
      if (state.resMax !== null && it.nr > state.resMax) continue;
      if (state.amideMin !== null && it.ar < state.amideMin) continue;
      if (state.amideMax !== null && it.ar > state.amideMax) continue;
      if (state.mwMin !== null && it.mw < state.mwMin) continue;
      if (state.mwMax !== null && it.mw > state.mwMax) continue;

      if (state.canon === "canon" && it.can !== 1) continue;
      if (state.canon === "noncanon" && it.can !== 0) continue;

      if (state.receptor === "bound" && it.b !== 1) continue;
      if (state.receptor === "unbound" && it.u !== 1) continue;
      if (state.receptor === "covalent" && it.cov !== 1) continue;

      if (state.method !== "all") {
        const hitMethod = it.m.some((m) => m.toUpperCase().includes(state.method));
        if (!hitMethod) continue;
      }

      if (state.maxRes !== null) {
        if (it.res == null || it.res > state.maxRes) continue;
      }

      if (state.reason !== "all" && it.r !== state.reason) continue;

      if (state.cycTypes.size > 0) {
        let matchedAny = false;
        for (const ct of state.cycTypes) {
          if (it.ct.includes(ct)) {
            matchedAny = true;
            break;
          }
        }
        if (!matchedAny) continue;
      }

      if (q) {
        const hay = it._search;
        if (!hay.includes(q)) continue;
      }

      out.push(it);
    }

    // Sort
    switch (state.sort) {
      case "ha_asc":
        out.sort((a, b) => a.ha - b.ha || b.np - a.np);
        break;
      case "ha_desc":
        out.sort((a, b) => b.ha - a.ha || b.np - a.np);
        break;
      case "ring_desc":
        out.sort((a, b) => b.mr - a.mr || b.np - a.np);
        break;
      case "mw_asc":
        out.sort((a, b) => a.mw - b.mw || b.np - a.np);
        break;
      case "res_asc":
        out.sort((a, b) => (a.res ?? 99) - (b.res ?? 99) || b.np - a.np);
        break;
      case "date_desc":
        out.sort((a, b) => (b.dt || "").localeCompare(a.dt || "") || b.np - a.np);
        break;
      case "pdbs_desc":
      default: {
        const rank = { high: 0, low: 1, review: 2, removed: 3 };
        out.sort((a, b) => ((rank[a.c] ?? 3) - (rank[b.c] ?? 3)) || (b.np - a.np) || (a.ha - b.ha));
        break;
      }
    }

    state.filtered = out;
  }

  function renderStatsAndHistogram() {
    let nHigh = 0;
    let nLow = 0;
    let nReview = 0;
    let nRemoved = 0;
    const pdbSet = new Set();
    const nBins = 26; // ~10 heavy atoms per bin (0..260)
    const bins = new Array(nBins).fill(0);

    for (const it of state.filtered) {
      if (it.c === "high") nHigh++;
      else if (it.c === "low") nLow++;
      else if (it.c === "review") nReview++;
      else nRemoved++;
      for (const p of it.all_pdbs) pdbSet.add(p);
      const bi = Math.min(nBins - 1, Math.floor(it.ha / 10));
      bins[bi]++;
    }

    $("stat-matching").textContent = fmtInt(state.filtered.length);
    $("stat-total-graphs").textContent = `of ${fmtInt(state.allItems.length)} total 2D graphs`;
    $("stat-high").textContent = fmtInt(nHigh);
    $("stat-low").textContent = fmtInt(nLow);
    $("stat-review").textContent = fmtInt(nReview);
    $("stat-removed").textContent = fmtInt(nRemoved);
    $("stat-pdbs").textContent = fmtInt(pdbSet.size);

    const maxBin = Math.max(1, ...bins);
    const histEl = $("ha-histogram");
    histEl.innerHTML = bins
      .map((cnt, i) => {
        const pct = Math.max(cnt > 0 ? 6 : 2, Math.round((cnt / maxBin) * 100));
        const lo = i * 10;
        const hi = Math.min(256, lo + 9);
        return `<div class="hist-bar" style="height:${pct}%" title="Heavy atoms ${lo}–${hi}: ${cnt.toLocaleString()} graphs"></div>`;
      })
      .join("");
  }

  async function renderPage() {
    const total = state.filtered.length;
    const totalPages = Math.max(1, Math.ceil(total / state.perPage));
    if (state.page > totalPages) state.page = totalPages;

    const start = (state.page - 1) * state.perPage;
    const end = Math.min(total, start + state.perPage);
    const slice = state.filtered.slice(start, end);

    $("results-summary").textContent =
      total === 0
        ? "No matching cyclic peptides — try widening filters."
        : `Showing ${fmtInt(start + 1)}–${fmtInt(end)} of ${fmtInt(total)} unique 2D molecular graphs`;

    if (state.viewMode === "grid") {
      $("cards-grid").classList.remove("hidden");
      $("table-wrap").classList.add("hidden");
      renderGrid(slice);
    } else {
      $("cards-grid").classList.add("hidden");
      $("table-wrap").classList.remove("hidden");
      renderTable(slice);
    }

    renderPagination(totalPages);

    // Fetch required SVG chunks for this page in parallel
    if (state.viewMode === "grid" && slice.length > 0) {
      const neededChunks = [...new Set(slice.map((it) => it.sc))];
      await Promise.all(neededChunks.map((cid) => loadSvgChunk(cid)));
      for (const it of slice) {
        const box = document.getElementById(`svg-${it.id}`);
        if (!box) continue;
        const chunk = state.svgCache.get(it.sc);
        const svg = chunk && chunk[it.id];
        if (svg) box.innerHTML = svg;
        else box.innerHTML = `<span class="svg-placeholder">2D preview unavailable</span>`;
      }
    }
  }

  function renderGrid(slice) {
    const grid = $("cards-grid");
    if (slice.length === 0) {
      grid.innerHTML = "";
      return;
    }
    const html = slice
      .map((it) => {
        const confBadge =
          it.c === "high"
            ? `<span class="badge badge-high">High</span>`
            : it.c === "low"
            ? `<span class="badge badge-low">Lower Conf.</span>`
            : it.c === "review"
            ? `<span class="badge badge-review">Examined</span>`
            : `<span class="badge badge-removed">Removed?</span>`;
        const canonBadge =
          it.can === 1
            ? `<span class="badge badge-canon">Canonical</span>`
            : `<span class="badge badge-noncanon">Non-Canon</span>`;
        const rev = getReview(it.id);
        const verdictClass = rev.verdict ? `card-verdict-${rev.verdict}` : "";
        const verdictBadge =
          rev.verdict === "keep"
            ? `<span class="badge badge-high">✓ KEEP</span>`
            : rev.verdict === "remove"
            ? `<span class="badge badge-removed">✕ REMOVE</span>`
            : rev.verdict === "unsure"
            ? `<span class="badge badge-low">? UNSURE</span>`
            : "";

        const diagPills = [];
        if ((it.ov || 0) > 0) diagPills.push(`<span class="badge badge-warn">OVERLAP ${it.ov}</span>`);
        if ((it.nf || 1) > 1) diagPills.push(`<span class="badge badge-warn">${it.nf} FRAGS</span>`);
        if ((it.mr || 0) < 9) diagPills.push(`<span class="badge badge-warn-amber">OPEN RING</span>`);
        if ((it.mbl || 0) > 2.25) diagPills.push(`<span class="badge badge-warn-amber">BOND ${it.mbl}Å</span>`);

        const cachedChunk = state.svgCache.get(it.sc);
        const svgHtml =
          cachedChunk && cachedChunk[it.id]
            ? cachedChunk[it.id]
            : `<span class="svg-placeholder">Rendering 2D graph...</span>`;
        const pdbPills = it.pdbs
          .slice(0, 4)
          .map((p) => `<span class="pdb-pill">${escapeHtml(p)}</span>`)
          .join("");
        const morePdbs =
          it.np > 4 ? `<span class="pdb-pill">+${it.np - 4}</span>` : "";

        return `
          <article class="cp-card ${verdictClass}" data-id="${it.id}">
            <div class="card-top">
              <span class="card-id">${it.id}${it.old_id ? ` <small style="color:#94a3b8">(${it.old_id})</small>` : ""}</span>
              <div class="card-badges">${verdictBadge}${confBadge}${canonBadge}</div>
            </div>
            <div class="card-svg" id="svg-${it.id}">${svgHtml}</div>
            <div class="card-body">
              <div class="card-name" title="${escapeHtml(it.n)}">${escapeHtml(it.n)}</div>
              ${diagPills.length ? `<div class="card-diag-row">${diagPills.join("")}</div>` : ""}
              <div class="metrics-row">
                <span class="metric-pill">HA <b>${it.ha}</b></span>
                <span class="metric-pill">Ring <b>${it.mr}</b></span>
                <span class="metric-pill">Amide <b>${it.ar}</b></span>
                <span class="metric-pill">Res <b>${it.nr}</b></span>
                <span class="metric-pill">PDBs <b>${it.np}</b></span>
              </div>
              <div class="pdb-pills">${pdbPills}${morePdbs}</div>
              <div class="card-triage-row">
                <button class="btn-triage t-keep ${rev.verdict === "keep" ? "active" : ""}" data-card-verdict="keep" data-gid="${it.id}" type="button">Keep</button>
                <button class="btn-triage t-remove ${rev.verdict === "remove" ? "active" : ""}" data-card-verdict="remove" data-gid="${it.id}" type="button">Remove</button>
                <button class="btn-triage t-unsure ${rev.verdict === "unsure" ? "active" : ""}" data-card-verdict="unsure" data-gid="${it.id}" type="button">Unsure</button>
              </div>
            </div>
          </article>
        `;
      })
      .join("");
    grid.innerHTML = html;

    for (const card of grid.querySelectorAll(".cp-card")) {
      card.addEventListener("click", (e) => {
        if (e.target.closest("[data-card-verdict]")) return;
        openDetailModal(card.dataset.id);
      });
    }
    for (const btn of grid.querySelectorAll("[data-card-verdict]")) {
      btn.addEventListener("click", (e) => {
        e.stopPropagation();
        const gid = btn.dataset.gid;
        const v = btn.dataset.cardVerdict;
        const cur = getReview(gid).verdict;
        setVerdict(gid, cur === v ? "" : v);
      });
    }
  }

  function renderTable(slice) {
    const tbody = $("table-body");
    tbody.innerHTML = slice
      .map((it) => {
        const conf =
          it.c === "high"
            ? `<span class="badge badge-high">High</span>`
            : it.c === "low"
            ? `<span class="badge badge-low">Low</span>`
            : it.c === "review"
            ? `<span class="badge badge-review">Examined</span>`
            : `<span class="badge badge-removed">Removed?</span>`;
        return `
          <tr data-id="${it.id}">
            <td><span class="card-id">${it.id}</span></td>
            <td>${conf}</td>
            <td title="${escapeHtml(it.n)}">${escapeHtml(it.n.slice(0, 68))}</td>
            <td>${it.ha}</td>
            <td>${it.mw.toFixed(1)}</td>
            <td>${it.mr}</td>
            <td>${it.ar}</td>
            <td>${it.nr}</td>
            <td>${it.np}</td>
            <td>${it.res != null ? it.res.toFixed(2) + " &Aring;" : "—"}</td>
          </tr>
        `;
      })
      .join("");
    for (const tr of tbody.querySelectorAll("tr")) {
      tr.addEventListener("click", () => openDetailModal(tr.dataset.id));
    }
  }

  function renderPagination(totalPages) {
    const el = $("pagination");
    if (totalPages <= 1) {
      el.innerHTML = "";
      return;
    }
    const btns = [];
    const cur = state.page;
    btns.push(`<button class="page-btn" data-p="${cur - 1}" ${cur <= 1 ? "disabled" : ""}>&larr; Prev</button>`);

    const pages = new Set([1, totalPages, cur - 2, cur - 1, cur, cur + 1, cur + 2]);
    const sorted = [...pages].filter((p) => p >= 1 && p <= totalPages).sort((a, b) => a - b);
    let prev = 0;
    for (const p of sorted) {
      if (prev && p - prev > 1) btns.push(`<span class="dash">&hellip;</span>`);
      btns.push(`<button class="page-btn ${p === cur ? "active" : ""}" data-p="${p}">${p}</button>`);
      prev = p;
    }
    btns.push(`<button class="page-btn" data-p="${cur + 1}" ${cur >= totalPages ? "disabled" : ""}>Next &rarr;</button>`);
    el.innerHTML = btns.join("");

    for (const b of el.querySelectorAll(".page-btn")) {
      b.addEventListener("click", () => {
        const target = Number(b.dataset.p);
        if (target >= 1 && target <= totalPages && target !== state.page) {
          state.page = target;
          renderPage();
          window.scrollTo({ top: 0, behavior: "smooth" });
        }
      });
    }
  }

  function applyFiltersAndRender() {
    applyFilters();
    renderStatsAndHistogram();
    renderPage();
  }

  /* ==================== 2D + 3D Detail Modal ==================== */

  function apply3DStyle() {
    if (!state.viewer) return;
    const det = state.currentDetail;
    const inst = det && det.instances[state.currentInstIdx];
    const ringAtoms = (inst && inst.ring_atoms) || [];
    const overlapAtoms = (inst && inst.overlap_atoms) || [];

    state.viewer.setStyle({}, {});
    const useRingHighlight = state.highlightRing3D && ringAtoms.length > 0;

    if (useRingHighlight) {
      // Dim non-ring side chains so the macrocycle ring pops out unmistakably in 3D
      if (state.style3d === "sphere") {
        state.viewer.setStyle({}, { sphere: { scale: 0.72, opacity: 0.55, colorscheme: "Jmol" } });
        state.viewer.setStyle({ serial: ringAtoms }, { sphere: { scale: 0.95, color: "#f97316" } });
      } else if (state.style3d === "line") {
        state.viewer.setStyle({}, { line: { linewidth: 1.5, colorscheme: "Jmol" } });
        state.viewer.setStyle({ serial: ringAtoms }, { stick: { radius: 0.22, color: "#f97316" } });
      } else if (state.style3d === "ballstick") {
        state.viewer.setStyle(
          {},
          {
            stick: { radius: 0.10, opacity: 0.72, colorscheme: "Jmol" },
            sphere: { scale: 0.22, opacity: 0.72, colorscheme: "Jmol" },
          }
        );
        state.viewer.setStyle(
          { serial: ringAtoms },
          {
            stick: { radius: 0.25, color: "#f97316" },
            sphere: { scale: 0.34, colorscheme: "Jmol" },
          }
        );
      } else {
        // Default Stick with bold orange macrocycle backbone + Jmol heteroatoms
        state.viewer.setStyle({}, { stick: { radius: 0.11, opacity: 0.72, colorscheme: "Jmol" } });
        state.viewer.setStyle(
          { serial: ringAtoms },
          { stick: { radius: state.boldRing ? 0.30 : 0.25, color: "#f97316" } }
        );
      }
    } else {
      if (state.style3d === "stick") {
        state.viewer.setStyle({}, { stick: { radius: 0.18, colorscheme: "Jmol" } });
      } else if (state.style3d === "ballstick") {
        state.viewer.setStyle(
          {},
          {
            stick: { radius: 0.12, colorscheme: "Jmol" },
            sphere: { scale: 0.28, colorscheme: "Jmol" },
          }
        );
      } else if (state.style3d === "sphere") {
        state.viewer.setStyle({}, { sphere: { colorscheme: "Jmol" } });
      } else if (state.style3d === "line") {
        state.viewer.setStyle({}, { line: { linewidth: 2.2, colorscheme: "Jmol" } });
      }
    }

    // Highlight overlapping duplicate atoms (<0.85 A) as bright red translucent spheres
    if (state.showOverlaps3D && overlapAtoms.length > 0) {
      state.viewer.addStyle(
        { serial: overlapAtoms },
        { sphere: { radius: 0.52, color: "#ef4444", opacity: 0.85 } }
      );
    }

    state.viewer.render();
  }

  function syncModalTriageButtons(gid) {
    const rev = getReview(gid);
    $("btn-verdict-keep").classList.toggle("active", rev.verdict === "keep");
    $("btn-verdict-remove").classList.toggle("active", rev.verdict === "remove");
    $("btn-verdict-unsure").classList.toggle("active", rev.verdict === "unsure");
    $("modal-user-note").value = rev.note || "";
  }

  function display3DInstance(idx) {
    const det = state.currentDetail;
    if (!det || !det.instances[idx]) return;
    state.currentInstIdx = idx;
    const inst = det.instances[idx];

    const vEl = $("viewer-3d");
    if (!state.viewer) {
      state.viewer = $3Dmol.createViewer(vEl, { backgroundColor: "#090e1a" });
    }
    state.viewer.clear();

    if (inst.mol_block) {
      state.viewer.addModel(inst.mol_block, "sdf");
      apply3DStyle();
      state.viewer.zoomTo();
      state.viewer.render();
      if (state.spinning) state.viewer.spin("y", 0.6);
    } else {
      state.viewer.render();
    }

    const resTxt = inst.resolution != null ? `${inst.resolution} Å` : "N/A";
    const ctxTxt = inst.covalent_to_receptor
      ? "Covalent to protein receptor"
      : inst.has_receptor
      ? "Bound to protein receptor"
      : "Unbound / standalone";
    $("viewer-caption").innerHTML = `
      <span>
        <b><a href="https://www.rcsb.org/structure/${inst.pdb_id}" target="_blank" rel="noopener">${inst.pdb_id}</a></b>
        &middot; Chain(s) ${escapeHtml(inst.auth_chains.join(", "))}
        &middot; ${escapeHtml(inst.method)} &middot; Res: ${resTxt}
        &middot; ${escapeHtml(inst.release_date || "")}
      </span>
      <span>${ctxTxt}</span>
    `;

    // Highlight active row in PDB table & sync select
    $("conformer-select").value = String(idx);
    for (const tr of $("modal-pdb-tbody").querySelectorAll("tr")) {
      tr.classList.toggle("active-row", Number(tr.dataset.idx) === idx);
    }
  }

  async function openDetailModal(gid) {
    const item = state.itemById.get(gid);
    if (!item) return;

    state.currentFilteredPos = state.filtered.findIndex((x) => x.id === gid);
    const totalF = state.filtered.length;
    if (state.currentFilteredPos >= 0) {
      $("modal-pos").textContent = `${state.currentFilteredPos + 1} / ${totalF}`;
      $("btn-modal-prev").disabled = state.currentFilteredPos <= 0;
      $("btn-modal-next").disabled = state.currentFilteredPos >= totalF - 1;
    } else {
      $("modal-pos").textContent = "—";
      $("btn-modal-prev").disabled = true;
      $("btn-modal-next").disabled = true;
    }

    $("detail-modal").classList.remove("hidden");
    document.body.style.overflow = "hidden";
    $("modal-title").textContent = gid;
    $("modal-name").textContent = "Loading 2D & 3D data...";

    const [svgChunk, detailChunk] = await Promise.all([
      loadSvgChunk(item.sc),
      loadDetailChunk(item.dc),
    ]);
    const det = detailChunk[gid];
    if (!det) return;
    state.currentDetail = det;

    $("modal-title").textContent = det.id;
    $("modal-name").textContent = det.name;

    const oldEl = $("modal-old-id");
    if (det.old_id) {
      oldEl.textContent = `Previously ${det.old_id}`;
      oldEl.classList.remove("hidden");
    } else {
      oldEl.classList.add("hidden");
    }

    const confB = $("modal-conf-badge");
    if (det.confidence === "high") {
      confB.textContent = "High Confidence";
      confB.className = "badge badge-high";
    } else if (det.confidence === "low") {
      confB.textContent = "Lower Confidence";
      confB.className = "badge badge-low";
    } else if (det.confidence === "review") {
      confB.textContent = "Manually Examined / Incomplete";
      confB.className = "badge badge-review";
    } else {
      confB.textContent = "Proposed Removal (Inspect)";
      confB.className = "badge badge-removed";
    }

    // Audit banner + diagnostics
    $("modal-audit-note").textContent = det.audit_note || "";
    const dp = [];
    if ((det.n_overlaps || 0) > 0) dp.push(`<span class="badge badge-warn">OVERLAPPING ATOMS: ${det.n_overlaps} pairs (&lt;0.85Å)</span>`);
    if ((det.n_frags || 1) > 1) dp.push(`<span class="badge badge-warn">DISCONNECTED: ${det.n_frags} fragments</span>`);
    if ((det.max_ring_size || 0) < 9) dp.push(`<span class="badge badge-warn-amber">OPEN RING (max ${det.max_ring_size})</span>`);
    if ((det.max_bond_len || 0) > 2.25) dp.push(`<span class="badge badge-warn-amber">MAX BOND: ${det.max_bond_len}Å</span>`);
    if (dp.length === 0) dp.push(`<span class="badge badge-high">CLEAN 3D GEOMETRY</span>`);
    $("modal-diag-pills").innerHTML = dp.join("");
    syncModalTriageButtons(det.id);

    const canB = $("modal-canon-badge");
    canB.textContent = det.is_canonical ? "Canonical L-AA" : "Non-Canonical";
    canB.className = `badge ${det.is_canonical ? "badge-canon" : "badge-noncanon"}`;

    $("modal-vilya-badge").classList.toggle("hidden", !det.vilya_riptides_like);

    $("modal-svg").innerHTML = svgChunk[gid] || `<span class="svg-placeholder">No 2D SVG</span>`;

    const props = [
      ["Heavy Atoms", det.n_heavy],
      ["Mol. Weight", `${det.mol_weight.toFixed(1)} Da`],
      ["Max Ring", `${det.max_ring_size} atoms`],
      ["Macro Rings", det.n_macro_rings],
      ["Ring Amides", det.n_amides_in_ring],
      ["Ring Esters", det.n_esters_in_ring],
      ["Disulfides", det.n_disulfides_in_ring],
      ["Thioethers", det.n_thioethers_in_ring],
      ["Residues", det.n_residues],
      ["Vilya BB Atoms", det.vilya_bb_atoms],
      ["PDB Entries", det.n_pdbs],
      ["AA Ring Motifs", det.n_aa_motifs_in_ring],
    ];
    $("modal-props").innerHTML = props
      .map(([k, v]) => `<div class="prop-item"><div class="prop-k">${k}</div><div class="prop-v">${v}</div></div>`)
      .join("");

    $("modal-cyc-tags").innerHTML = det.cyclization_types
      .map((t) => `<span class="badge badge-blue">${escapeHtml(t.replace(/_/g, " "))}</span>`)
      .join("");

    $("modal-reason-tags").innerHTML = det.reasons
      .map((r) => `<span class="badge badge-neutral">${escapeHtml(r)}</span>`)
      .join("");

    const isoSec = $("modal-iso-section");
    if (det.stereoisomers && det.stereoisomers.length > 0) {
      isoSec.classList.remove("hidden");
      $("modal-iso-links").innerHTML = det.stereoisomers
        .map((sid) => `<button class="mini-chip iso-jump" data-id="${sid}" type="button">${sid}</button>`)
        .join("");
      for (const b of $("modal-iso-links").querySelectorAll(".iso-jump")) {
        b.addEventListener("click", () => openDetailModal(b.dataset.id));
      }
    } else {
      isoSec.classList.add("hidden");
    }

    $("modal-seq").textContent = det.sequence || "—";
    $("modal-smiles").textContent = det.smiles || "—";
    $("modal-inchikey").textContent = det.inchikey || "—";

    // Populate conformer selector & PDB table
    const sel = $("conformer-select");
    sel.innerHTML = "";
    const tbody = $("modal-pdb-tbody");
    tbody.innerHTML = "";
    $("modal-pdb-count").textContent = `Experimental PDB Structures (${det.instances.length})`;

    det.instances.forEach((inst, idx) => {
      const has3d = Boolean(inst.mol_block);
      if (has3d) {
        const opt = document.createElement("option");
        opt.value = String(idx);
        const rStr = inst.resolution != null ? `${inst.resolution}Å` : inst.method.split(" ")[0];
        opt.textContent = `${inst.pdb_id} (Ch ${inst.auth_chains.join(",")}, ${rStr})`;
        sel.appendChild(opt);
      }

      const tr = document.createElement("tr");
      tr.dataset.idx = String(idx);
      const ctxBadge = inst.covalent_to_receptor
        ? `<span class="badge badge-low">Covalent</span>`
        : inst.has_receptor
        ? `<span class="badge badge-blue">Bound</span>`
        : `<span class="badge badge-neutral">Unbound</span>`;
      tr.innerHTML = `
        <td><a href="https://www.rcsb.org/structure/${inst.pdb_id}" target="_blank" rel="noopener"><b>${inst.pdb_id}</b></a></td>
        <td>${escapeHtml(inst.auth_chains.join(", "))}${inst.n_copies > 1 ? ` (&times;${inst.n_copies})` : ""}</td>
        <td>${escapeHtml(inst.method.replace("X-RAY DIFFRACTION", "X-RAY").replace("SOLUTION NMR", "NMR").replace("ELECTRON MICROSCOPY", "Cryo-EM"))}</td>
        <td>${inst.resolution != null ? inst.resolution.toFixed(2) : "—"}</td>
        <td>${escapeHtml(inst.release_date || "—")}</td>
        <td>${ctxBadge}</td>
        <td>${has3d ? `<button class="btn-mini view-3d-btn" data-idx="${idx}" type="button">View 3D</button>` : `<span class="panel-note">Meta only</span>`}</td>
      `;
      tbody.appendChild(tr);
    });

    for (const b of tbody.querySelectorAll(".view-3d-btn")) {
      b.addEventListener("click", () => display3DInstance(Number(b.dataset.idx)));
    }

    // Show first instance with 3D coordinates
    const first3d = det.instances.findIndex((x) => Boolean(x.mol_block));
    setTimeout(() => {
      if (state.viewer) state.viewer.resize();
      if (first3d >= 0) display3DInstance(first3d);
    }, 50);
  }

  function closeDetailModal() {
    $("detail-modal").classList.add("hidden");
    document.body.style.overflow = "";
    if (state.viewer) state.viewer.spin(false);
    state.spinning = false;
    $("btn-spin").classList.remove("active");
  }

  function downloadFile(filename, content, mime) {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function resetFilters() {
    state.search = "";
    state.conf = "all";
    state.verdictFilter = "all";
    state.diagFilter = "all";
    state.haMin = 0;
    state.haMax = 256;
    state.ringMin = null;
    state.ringMax = null;
    state.resMin = null;
    state.resMax = null;
    state.amideMin = null;
    state.amideMax = null;
    state.mwMin = null;
    state.mwMax = null;
    state.canon = "all";
    state.receptor = "all";
    state.method = "all";
    state.maxRes = null;
    state.reason = "all";
    state.cycTypes.clear();
    state.page = 1;

    $("search-input").value = "";
    $("verdict-select").value = "all";
    $("diag-select").value = "all";
    $("ha-min").value = "0";
    $("ha-max").value = "256";
    $("ha-slider-min").value = "0";
    $("ha-slider-max").value = "256";
    $("ring-min").value = "";
    $("ring-max").value = "";
    $("res-min").value = "";
    $("res-max").value = "";
    $("amide-min").value = "";
    $("amide-max").value = "";
    $("mw-min").value = "";
    $("mw-max").value = "";
    $("canon-select").value = "all";
    $("receptor-select").value = "all";
    $("method-select").value = "all";
    $("max-res-input").value = "";
    $("reason-select").value = "all";
    for (const cb of $("cyc-checkboxes").querySelectorAll("input")) cb.checked = false;
    for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
      b.classList.toggle("active", b.dataset.conf === "all");
    }
    for (const c of $("preset-chips").querySelectorAll(".chip")) c.classList.remove("active");
    updateSliderVisual();
    applyFiltersAndRender();
  }

  function applyPreset(name) {
    resetFilters();
    const chip = document.querySelector(`.chip[data-preset="${name}"]`);
    if (chip) chip.classList.add("active");

    if (name === "ha40_60") {
      state.haMin = 40;
      state.haMax = 60;
      $("ha-min").value = "40";
      $("ha-max").value = "60";
      $("ha-slider-min").value = "40";
      $("ha-slider-max").value = "60";
    } else if (name === "vilya_riptides") {
      state.conf = "high";
      state.ringMin = 12;
      state.resMax = 20;
      $("ring-min").value = "12";
      $("res-max").value = "20";
      for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
        b.classList.toggle("active", b.dataset.conf === "high");
      }
    } else if (name === "high") {
      state.conf = "high";
      for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
        b.classList.toggle("active", b.dataset.conf === "high");
      }
    } else if (name === "low") {
      state.conf = "low";
      for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
        b.classList.toggle("active", b.dataset.conf === "low");
      }
    } else if (name === "review") {
      state.conf = "review";
      for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
        b.classList.toggle("active", b.dataset.conf === "review");
      }
      setInspectMode(true);
    } else if (name === "removed") {
      state.conf = "removed";
      for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
        b.classList.toggle("active", b.dataset.conf === "removed");
      }
      setInspectMode(true);
    } else if (name === "warnings") {
      state.diagFilter = "any_warn";
      $("diag-select").value = "any_warn";
      setInspectMode(true);
    } else if (name === "noncanon") {
      state.canon = "noncanon";
      $("canon-select").value = "noncanon";
    } else if (name === "bound") {
      state.receptor = "bound";
      $("receptor-select").value = "bound";
    }
    updateSliderVisual();
    applyFiltersAndRender();
  }

  function wireEvents() {
    let searchTimer = null;
    $("search-input").addEventListener("input", (e) => {
      clearTimeout(searchTimer);
      searchTimer = setTimeout(() => {
        state.search = e.target.value;
        state.page = 1;
        applyFiltersAndRender();
      }, 140);
    });

    // Heavy atoms dual inputs & dual slider
    const syncHa = (minV, maxV) => {
      let lo = Math.max(0, Math.min(256, Number(minV) || 0));
      let hi = Math.max(0, Math.min(256, maxV === "" ? 256 : Number(maxV)));
      if (lo > hi) [lo, hi] = [hi, lo];
      state.haMin = lo;
      state.haMax = hi;
      $("ha-min").value = String(lo);
      $("ha-max").value = String(hi);
      $("ha-slider-min").value = String(lo);
      $("ha-slider-max").value = String(hi);
      state.page = 1;
      updateSliderVisual();
      applyFiltersAndRender();
    };

    $("ha-min").addEventListener("change", () => syncHa($("ha-min").value, $("ha-max").value));
    $("ha-max").addEventListener("change", () => syncHa($("ha-min").value, $("ha-max").value));
    $("ha-slider-min").addEventListener("input", () => {
      const lo = Math.min(Number($("ha-slider-min").value), state.haMax);
      syncHa(lo, state.haMax);
    });
    $("ha-slider-max").addEventListener("input", () => {
      const hi = Math.max(Number($("ha-slider-max").value), state.haMin);
      syncHa(state.haMin, hi);
    });

    for (const btn of document.querySelectorAll("[data-ha]")) {
      btn.addEventListener("click", () => {
        const [lo, hi] = btn.dataset.ha.split(",").map(Number);
        syncHa(lo, hi);
      });
    }

    for (const btn of document.querySelectorAll("[data-ring]")) {
      btn.addEventListener("click", () => {
        const [lo, hi] = btn.dataset.ring.split(",");
        $("ring-min").value = lo;
        $("ring-max").value = hi;
        state.ringMin = parseOptNum(lo);
        state.ringMax = parseOptNum(hi);
        state.page = 1;
        applyFiltersAndRender();
      });
    }

    // Confidence segmented control
    for (const btn of $("conf-seg").querySelectorAll(".seg-btn")) {
      btn.addEventListener("click", () => {
        state.conf = btn.dataset.conf;
        for (const b of $("conf-seg").querySelectorAll(".seg-btn")) b.classList.toggle("active", b === btn);
        state.page = 1;
        applyFiltersAndRender();
      });
    }

    // Presets
    for (const chip of $("preset-chips").querySelectorAll(".chip")) {
      chip.addEventListener("click", () => applyPreset(chip.dataset.preset));
    }

    // Numeric range inputs
    const numMap = [
      ["ring-min", "ringMin"],
      ["ring-max", "ringMax"],
      ["res-min", "resMin"],
      ["res-max", "resMax"],
      ["amide-min", "amideMin"],
      ["amide-max", "amideMax"],
      ["mw-min", "mwMin"],
      ["mw-max", "mwMax"],
      ["max-res-input", "maxRes"],
    ];
    for (const [id, key] of numMap) {
      $(id).addEventListener("input", (e) => {
        state[key] = parseOptNum(e.target.value);
        state.page = 1;
        applyFiltersAndRender();
      });
    }

    // Selects
    $("canon-select").addEventListener("change", (e) => {
      state.canon = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });
    $("receptor-select").addEventListener("change", (e) => {
      state.receptor = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });
    $("method-select").addEventListener("change", (e) => {
      state.method = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });
    $("reason-select").addEventListener("change", (e) => {
      state.reason = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });
    $("sort-select").addEventListener("change", (e) => {
      state.sort = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });
    $("per-page-select").addEventListener("change", (e) => {
      state.perPage = Number(e.target.value);
      state.page = 1;
      renderPage();
    });

    $("btn-grid").addEventListener("click", () => {
      state.viewMode = "grid";
      $("btn-grid").classList.add("active");
      $("btn-table").classList.remove("active");
      renderPage();
    });
    $("btn-table").addEventListener("click", () => {
      state.viewMode = "table";
      $("btn-table").classList.add("active");
      $("btn-grid").classList.remove("active");
      renderPage();
    });
    $("btn-reset").addEventListener("click", resetFilters);

    // Inspection mode & bold ring buttons
    $("btn-inspect-mode").addEventListener("click", () => setInspectMode(!state.inspectMode));
    $("btn-bold-ring").addEventListener("click", () => setBoldRing(!state.boldRing));
    $("btn-modal-bold-2d").addEventListener("click", () => setBoldRing(!state.boldRing));

    $("btn-ring-3d").addEventListener("click", () => {
      state.highlightRing3D = !state.highlightRing3D;
      $("btn-ring-3d").classList.toggle("active", state.highlightRing3D);
      apply3DStyle();
    });
    $("btn-overlaps-3d").addEventListener("click", () => {
      state.showOverlaps3D = !state.showOverlaps3D;
      $("btn-overlaps-3d").classList.toggle("active", state.showOverlaps3D);
      apply3DStyle();
    });

    // Verdict & diagnostics filters
    $("verdict-select").addEventListener("change", (e) => {
      state.verdictFilter = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });
    $("diag-select").addEventListener("change", (e) => {
      state.diagFilter = e.target.value;
      state.page = 1;
      applyFiltersAndRender();
    });

    // Modal prev / next navigation & triage buttons
    const stepModal = (delta) => {
      const nextPos = state.currentFilteredPos + delta;
      if (nextPos >= 0 && nextPos < state.filtered.length) {
        openDetailModal(state.filtered[nextPos].id);
      }
    };
    $("btn-modal-prev").addEventListener("click", () => stepModal(-1));
    $("btn-modal-next").addEventListener("click", () => stepModal(1));

    for (const btn of [$("btn-verdict-keep"), $("btn-verdict-remove"), $("btn-verdict-unsure")]) {
      btn.addEventListener("click", () => {
        if (!state.currentDetail) return;
        const v = btn.dataset.verdict;
        const cur = getReview(state.currentDetail.id).verdict;
        setVerdict(state.currentDetail.id, cur === v ? "" : v);
      });
    }
    $("btn-verdict-clear").addEventListener("click", () => {
      if (!state.currentDetail) return;
      setVerdict(state.currentDetail.id, "");
    });
    $("modal-user-note").addEventListener("input", (e) => {
      if (!state.currentDetail) return;
      setUserNote(state.currentDetail.id, e.target.value);
    });

    const buildReviewPayload = () => {
      const rows = [];
      for (const [gid, rev] of Object.entries(state.reviews)) {
        if (!rev || (!rev.verdict && !rev.note)) continue;
        const it = state.itemById.get(gid);
        rows.push({
          group_id: gid,
          old_id: it ? (it.old_id || "") : "",
          verdict: rev.verdict || "",
          note: rev.note || "",
          tier: it ? it.c : "",
          reason: it ? it.r : "",
          pdb_ids: it ? it.all_pdbs : [],
          heavy_atoms: it ? it.ha : null,
          max_ring_size: it ? it.mr : null,
          name: it ? it.n : "",
          smiles: it ? it.smi : "",
          updated: rev.updated || "",
        });
      }
      return rows;
    };

    $("btn-copy-reviews").addEventListener("click", () => {
      const rows = buildReviewPayload();
      const summaryLines = rows.map((r) => `${r.verdict.toUpperCase() || "NOTE"} ${r.group_id}${r.old_id ? " (" + r.old_id + ")" : ""} [${r.pdb_ids.slice(0, 3).join(",")}]${r.note ? " - " + r.note : ""}`);
      const text = summaryLines.length ? summaryLines.join("\n") : "No manual verdicts saved yet.";
      navigator.clipboard.writeText(text).then(() => {
        const b = $("btn-copy-reviews");
        b.textContent = `Copied (${rows.length})!`;
        setTimeout(() => (b.textContent = "Copy Reviews"), 1400);
      });
    });

    $("btn-export-reviews").addEventListener("click", () => {
      const rows = buildReviewPayload();
      downloadFile(
        `pdb_cp_manual_reviews_${rows.length}.json`,
        JSON.stringify(rows, null, 2),
        "application/json"
      );
    });

    // Detail modal controls
    $("modal-close").addEventListener("click", closeDetailModal);
    $("modal-backdrop").addEventListener("click", closeDetailModal);
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") {
        closeDetailModal();
        $("method-modal").classList.add("hidden");
        document.body.style.overflow = "";
        return;
      }
      // Keyboard triage & stepping when Detail Modal is open and not typing in an input
      const modalOpen = !$("detail-modal").classList.contains("hidden");
      const tag = (e.target && e.target.tagName) || "";
      if (!modalOpen || tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") return;
      if (e.key === "ArrowLeft") {
        e.preventDefault();
        stepModal(-1);
      } else if (e.key === "ArrowRight") {
        e.preventDefault();
        stepModal(1);
      } else if (e.key === "k" || e.key === "K") {
        if (state.currentDetail) setVerdict(state.currentDetail.id, "keep");
      } else if (e.key === "r" || e.key === "R") {
        if (state.currentDetail) setVerdict(state.currentDetail.id, "remove");
      } else if (e.key === "u" || e.key === "U") {
        if (state.currentDetail) setVerdict(state.currentDetail.id, "unsure");
      }
    });

    $("conformer-select").addEventListener("change", (e) => {
      display3DInstance(Number(e.target.value));
    });

    for (const btn of document.querySelectorAll(".style-btn")) {
      btn.addEventListener("click", () => {
        state.style3d = btn.dataset.style;
        for (const b of document.querySelectorAll(".style-btn")) b.classList.toggle("active", b === btn);
        apply3DStyle();
      });
    }

    $("btn-spin").addEventListener("click", () => {
      state.spinning = !state.spinning;
      $("btn-spin").classList.toggle("active", state.spinning);
      if (state.viewer) state.viewer.spin(state.spinning ? "y" : false, 0.6);
    });

    $("btn-reset-3d").addEventListener("click", () => {
      if (state.viewer) {
        state.viewer.zoomTo();
        state.viewer.render();
      }
    });

    $("btn-dl-sdf").addEventListener("click", () => {
      const det = state.currentDetail;
      if (!det) return;
      const inst = det.instances[state.currentInstIdx];
      if (!inst || !inst.mol_block) return;
      const sdf = `${inst.mol_block}\n>  <GROUP_ID>\n${det.id}\n\n>  <PDB_ID>\n${inst.pdb_id}\n\n>  <SMILES>\n${det.smiles}\n\n$$$$\n`;
      downloadFile(`${det.id}_${inst.pdb_id}.sdf`, sdf, "chemical/x-mdl-sdfile");
    });

    $("btn-dl-all-sdf").addEventListener("click", () => {
      const det = state.currentDetail;
      if (!det) return;
      const blocks = det.instances
        .filter((x) => Boolean(x.mol_block))
        .map(
          (inst) =>
            `${inst.mol_block}\n>  <GROUP_ID>\n${det.id}\n\n>  <PDB_ID>\n${inst.pdb_id}\n\n>  <CHAINS>\n${inst.auth_chains.join(",")}\n\n>  <SMILES>\n${det.smiles}\n\n$$$$\n`
        );
      if (blocks.length === 0) return;
      downloadFile(`${det.id}_all_3d.sdf`, blocks.join(""), "chemical/x-mdl-sdfile");
    });

    for (const b of document.querySelectorAll(".copy-btn")) {
      b.addEventListener("click", () => {
        const text = $(b.dataset.target).textContent;
        navigator.clipboard.writeText(text).then(() => {
          const orig = b.textContent;
          b.textContent = "Copied!";
          setTimeout(() => (b.textContent = orig), 1100);
        });
      });
    }

    // Methodology modal
    $("btn-methodology").addEventListener("click", () => {
      $("method-modal").classList.remove("hidden");
      document.body.style.overflow = "hidden";
    });
    $("method-close").addEventListener("click", () => {
      $("method-modal").classList.add("hidden");
      document.body.style.overflow = "";
    });
    $("method-backdrop").addEventListener("click", () => {
      $("method-modal").classList.add("hidden");
      document.body.style.overflow = "";
    });

    // Exports
    $("btn-export-csv").addEventListener("click", () => {
      const header = [
        "group_id", "confidence", "reason", "canonical", "heavy_atoms", "mol_weight",
        "max_ring_size", "ring_amides", "residues", "n_pdbs", "best_resolution",
        "pdb_ids", "smiles", "inchikey", "name",
      ];
      const esc = (v) => `"${String(v ?? "").replace(/"/g, '""')}"`;
      const lines = [header.join(",")];
      for (const it of state.filtered) {
        lines.push(
          [
            it.id,
            it.c,
            it.r,
            it.can === 1 ? "true" : "false",
            it.ha,
            it.mw,
            it.mr,
            it.ar,
            it.nr,
            it.np,
            it.res ?? "",
            it.all_pdbs.join(";"),
            it.smi,
            it.ik,
            it.n,
          ]
            .map(esc)
            .join(",")
        );
      }
      downloadFile(`pdb_cyclic_peptides_filtered_${state.filtered.length}.csv`, lines.join("\n"), "text/csv");
    });

    $("btn-export-json").addEventListener("click", () => {
      const payload = state.filtered.map((it) => ({
        group_id: it.id,
        confidence: it.c,
        reason: it.r,
        cyclization_types: it.ct,
        is_canonical: it.can === 1,
        heavy_atoms: it.ha,
        mol_weight: it.mw,
        max_ring_size: it.mr,
        ring_amides: it.ar,
        residues: it.nr,
        n_pdbs: it.np,
        pdb_ids: it.all_pdbs,
        best_resolution: it.res,
        smiles: it.smi,
        inchikey: it.ik,
        name: it.n,
      }));
      downloadFile(
        `pdb_cyclic_peptides_filtered_${state.filtered.length}.json`,
        JSON.stringify(payload, null, 2),
        "application/json"
      );
    });
  }

  async function init() {
    loadReviews();
    wireEvents();
    updateSliderVisual();
    try {
      const [sumRes, idxRes] = await Promise.all([
        fetch("data/summary.json"),
        fetch("data/index.json"),
      ]);
      if (!sumRes.ok || !idxRes.ok) throw new Error("Dataset JSON not found");
      state.summary = await sumRes.json();
      const rawItems = await idxRes.json();

      for (const it of rawItems) {
        it._search = [
          it.id,
          it.n,
          it.seq,
          it.smi,
          it.ik,
          it.r,
          it.all_pdbs.join(" "),
        ]
          .join(" ")
          .toLowerCase();
        state.itemById.set(it.id, it);
      }
      state.allItems = rawItems;

      $("stat-scanned").textContent = `Scanned ${fmtInt(state.summary.total_pdb_files_scanned)} PDB mmCIFs`;
      $("method-summary-box").textContent = JSON.stringify(state.summary, null, 2);

      populateDynamicFilters();
      $("loading-banner").classList.add("hidden");

      // Support URL params like ?ha_min=40&ha_max=60&conf=high&q=1cwa
      const params = new URLSearchParams(window.location.search);
      if (params.has("ha_min")) {
        state.haMin = Number(params.get("ha_min")) || 0;
        $("ha-min").value = String(state.haMin);
        $("ha-slider-min").value = String(state.haMin);
      }
      if (params.has("ha_max")) {
        state.haMax = Number(params.get("ha_max")) || 256;
        $("ha-max").value = String(state.haMax);
        $("ha-slider-max").value = String(state.haMax);
      }
      if (params.has("conf")) {
        state.conf = params.get("conf");
        for (const b of $("conf-seg").querySelectorAll(".seg-btn")) {
          b.classList.toggle("active", b.dataset.conf === state.conf);
        }
      }
      if (params.has("q")) {
        state.search = params.get("q");
        $("search-input").value = state.search;
      }
      if (params.get("inspect") === "1" || state.conf === "removed" || state.conf === "review") {
        setInspectMode(true);
      }

      updateSliderVisual();
      applyFiltersAndRender();
    } catch (err) {
      $("loading-banner").innerHTML = `<span style="color:#f87171">Error loading dataset: ${escapeHtml(err.message)}</span>`;
    }
  }

  init();
})();
