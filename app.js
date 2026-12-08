/* PDB Cyclic Peptide Atlas — Client-side Explorer */

(function () {
  "use strict";

  const HA_LIMIT = 256;

  const state = {
    summary: null,
    dataVersion: "",
    allItems: [],
    itemById: new Map(),
    filtered: [],
    page: 1,
    perPage: 48,
    viewMode: "grid",
    svgCache: new Map(),      // chunkId -> { id: svgStr }
    svgInFlight: new Map(),
    detailCache: new Map(),   // chunkId -> { id: detailObj }
    copiesCache: new Map(),   // gid -> { pdb_id: { copyIdxStr: copyObj } }
    copiesInFlight: new Map(),
    ensemblesCache: new Map(), // gid -> { pdb_id: { model_nums, copies: { copyIdxStr: ensObj } } }
    ensemblesInFlight: new Map(),
    // Filters
    search: "",
    conf: "all",              // all | high | low | review | removed
    verdictFilter: "all",     // all | unreviewed | keep | remove | unsure
    diagFilter: "all",        // all | any_warn | overlap | disconn | open_ring | stretched | clean
    haMin: 0,
    haMax: HA_LIMIT,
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
    showMetals3D: true,
    showBondOutliers3D: false,
    showOutlierCriteria: false,
    reviews: {},              // gid -> { verdict: 'keep'|'remove'|'unsure', note: string, updated: string }
    // Active modal
    currentDetail: null,
    currentFilteredPos: -1,
    currentInstIdx: 0,
    currentCopyIdx: 0,
    currentModelIdx: 0,
    activeView: null,         // resolved active (PDB, copy, model) geometry & metadata
    displaySeq: 0,            // monotonic request counter to prevent async race conditions
    viewer: null,
    style3d: "stick",
    spinning: false,
    selectedAtomSerial: null, // 1-based serial in current 3D instance
    selectedMetalIdx: null,   // 0-based index into inst.metals
    selectedOutlierKey: null, // "u-v" key of focused anomalous covalent bond
    parsedMol: null,          // parsed atoms, bonds, overlaps, bondOutliers & PDB labels for active instance
    // Atlas-wide Structural Review & Corpus Term / Candidate Audit
    structuralAudit: null,    // { summary, by_gid }
    corpusAudit: null,        // { summary, candidate_category_meta, terms, candidates }
    termById: new Map(),      // tid -> termObj
    auditStatus: "all",       // all | new | existing | any_finding | clean_audit
    auditReason: "all",
    auditSeverity: "all",
    auditEvidence: "all",
    termFilter: "all",
    matchingFindings: [],     // ordered flat array of matching finding objects across state.filtered
    globalFindingPos: 0,
    showAuditHighlight3D: true,
    focusedFinding: null,
    modalAuditFilter: "all",  // all | new | active_conf
    workspaceMode: "atlas",   // atlas | corpus
    wsTab: "candidates",      // candidates | terms
    candSearch: "",
    candCat: "all",
    candPrio: "all",
    candTerm: "all",
    candVerdict: "all",
    candViewMode: "grid",     // grid | table
    candSort: "priority",
    candPage: 1,
    candPerPage: 48,
    candRenderSeq: 0,
    quarViewMode: "grid",     // grid | table
    quarRenderSeq: 0,
    exclViewMode: "grid",     // grid | table
    exclRenderSeq: 0,
    candSvgCache: new Map(),  // chunkId -> { pdb_id: svgStr }
    candSvgInFlight: new Map(),
    termSearch: "",
    termCatFilter: "all",
    candReviews: {},          // pdb_id -> { verdict: 'approve'|'defer'|'reject', note: string, updated: string }
    candidateModalActive: false,
    candidateListContext: [], // array of PDB IDs for modal Prev/Next stepping
    candidateListKind: "candidates", // candidates | quarantined
    candidateDetailCache: new Map(), // pdb_id -> loaded data/candidates/<PDB>.json
    historicalExclusions: null,      // loaded data/historical_exclusions.json
  };

  // Non-covalent metal elements excluded from covalent bond-length outlier diagnostics
  const METAL_ELEMENT_SET = new Set([
    "Li","Be","Na","Mg","Al","K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga",
    "Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Cs","Ba",
    "La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb","Lu",
    "Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Th","U",
  ]);

  // Element-pair & bond-order-specific covalent length windows [min, max, ideal] in Angstroms
  // Calibrated to Cordero et al. (2008) / CSD Mogul medians for both short and long outliers.
  const COVALENT_BOND_BOUNDS = {
    "C-C-1": [1.28, 1.78, 1.53], "C-C-2": [1.18, 1.52, 1.34], "C-C-3": [1.08, 1.35, 1.20], "C-C-4": [1.22, 1.58, 1.40],
    "C-N-1": [1.16, 1.72, 1.45], "C-N-2": [1.12, 1.48, 1.28], "C-N-3": [1.05, 1.32, 1.16], "C-N-4": [1.18, 1.55, 1.34],
    "C-O-1": [1.12, 1.68, 1.43], "C-O-2": [1.08, 1.45, 1.23], "C-O-4": [1.18, 1.55, 1.36],
    "N-N-1": [1.25, 1.65, 1.42], "N-N-2": [1.12, 1.45, 1.25], "N-N-4": [1.18, 1.52, 1.33],
    "N-O-1": [1.20, 1.62, 1.40], "N-O-2": [1.08, 1.42, 1.22],
    "O-O-1": [1.25, 1.68, 1.47],
    "C-S-1": [1.55, 2.08, 1.82], "C-S-2": [1.45, 1.88, 1.65], "C-S-4": [1.52, 1.95, 1.72],
    "S-S-1": [1.80, 2.30, 2.04],
    "O-S-1": [1.30, 1.82, 1.50], "O-S-2": [1.28, 1.72, 1.45],
    "N-S-1": [1.45, 1.95, 1.66],
    "O-P-1": [1.32, 1.85, 1.58], "O-P-2": [1.30, 1.75, 1.48],
    "C-P-1": [1.62, 2.08, 1.84], "N-P-1": [1.48, 1.95, 1.68], "P-S-1": [1.80, 2.28, 2.05],
    "C-F-1": [1.18, 1.56, 1.35], "C-Cl-1": [1.55, 1.98, 1.76], "Br-C-1": [1.72, 2.15, 1.94], "C-I-1": [1.92, 2.38, 2.14],
    "C-Se-1": [1.72, 2.18, 1.95], "Se-Se-1": [2.10, 2.58, 2.34], "S-Se-1": [1.95, 2.42, 2.19],
  };

  const COV_RADII = {
    C: 0.76, N: 0.71, O: 0.66, S: 1.05, P: 1.07, F: 0.57,
    Cl: 1.02, Br: 1.20, I: 1.39, Se: 1.20, B: 0.84, Si: 1.11, As: 1.19,
  };

  const BOND_ORDER_NAME = { 1: "single", 2: "double", 3: "triple", 4: "aromatic" };

  function evaluateCovalentBond(e1, e2, order, dist) {
    if (METAL_ELEMENT_SET.has(e1) || METAL_ELEMENT_SET.has(e2)) {
      return { isMetal: true, isOutlier: false, kind: null };
    }
    const ord = order >= 1 && order <= 4 ? order : 1;
    const a = e1 <= e2 ? e1 : e2;
    const b = e1 <= e2 ? e2 : e1;
    const key = `${a}-${b}-${ord}`;
    let min, max, ideal;
    if (COVALENT_BOND_BOUNDS[key]) {
      [min, max, ideal] = COVALENT_BOND_BOUNDS[key];
    } else {
      const r1 = COV_RADII[e1] || 0.80;
      const r2 = COV_RADII[e2] || 0.80;
      const adj = ord === 2 ? 0.16 : ord === 3 ? 0.26 : ord === 4 ? 0.08 : 0.0;
      ideal = Math.round((r1 + r2 - adj) * 100) / 100;
      min = Math.round(Math.max(0.85, ideal - 0.25) * 100) / 100;
      max = Math.round((ideal + 0.28) * 100) / 100;
    }
    const isShort = dist < min;
    const isLong = dist > max;
    const kind = isLong ? "long" : isShort ? "short" : null;
    const delta = isLong ? dist - max : isShort ? dist - min : 0;
    return {
      isMetal: false,
      isOutlier: isShort || isLong,
      kind,
      min,
      max,
      ideal,
      delta,
      pairLabel: `${e1}–${e2} ${BOND_ORDER_NAME[ord] || "single"}`,
    };
  }

  const METAL_COLORS = {
    Fe: "#e06633",
    Zn: "#7d80b0",
    Ca: "#22c55e",
    Mg: "#84cc16",
    Cu: "#d97706",
    Mn: "#a855f7",
    Na: "#c084fc",
    K:  "#9333ea",
    Co: "#ec4899",
    Ni: "#10b981",
    Cd: "#facc15",
    Y:  "#38bdf8",
    Ga: "#f472b6",
    // Non-metal virtual ions (anions & polyatomic ions)
    SO4: "#eab308",
    PO4: "#f97316",
    "2PO": "#f97316",
    Cl: "#22c55e",
    Br: "#b45309",
    I:  "#a855f7",
    F:  "#4ade80",
    FMT: "#38bdf8",
    ACT: "#38bdf8",
    AZI: "#60a5fa",
    SCN: "#eab308",
    NO3: "#60a5fa",
    BCT: "#38bdf8",
    OXL: "#38bdf8",
  };

  const ION_ATOM_COLORS = {
    S: "#eab308",
    P: "#f97316",
    O: "#ef4444",
    N: "#3b82f6",
    C: "#cbd5e1",
    F: "#4ade80",
    Cl: "#22c55e",
    Br: "#b45309",
    I: "#a855f7",
    B: "#f472b6",
  };

  const NON_METAL_ION_LABELS = new Set([
    "SO4", "PO4", "2PO", "Cl", "Br", "I", "F", "FMT", "ACT", "AZI", "SCN", "NO3", "BCT", "OXL", "TFA", "BO3", "NH4",
  ]);

  function isNonMetalVirtualIon(m) {
    return Boolean(m && (m.kind === "anion" || m.kind === "polyatomic_ion" || NON_METAL_ION_LABELS.has(m.el)));
  }

  const STORAGE_KEY = "pdb_cp_atlas_manual_reviews_v1";
  const CAND_STORAGE_KEY = "pdb_cp_candidate_reviews_v1";

  function loadCandReviews() {
    try {
      const raw = localStorage.getItem(CAND_STORAGE_KEY);
      if (raw) state.candReviews = JSON.parse(raw) || {};
    } catch (_) {
      state.candReviews = {};
    }
    updateCandReviewCountBadge();
  }

  function saveCandReviews() {
    try {
      localStorage.setItem(CAND_STORAGE_KEY, JSON.stringify(state.candReviews));
    } catch (_) {}
    updateCandReviewCountBadge();
  }

  function updateCandReviewCountBadge() {
    const cnt = Object.values(state.candReviews).filter((r) => r && (r.verdict || r.note)).length;
    const el = $("cand-review-count");
    if (el) el.textContent = String(cnt);
  }

  function getCandReview(pdbId) {
    return state.candReviews[pdbId] || { verdict: "", note: "" };
  }

  function setCandVerdict(pdbId, verdict) {
    const cur = getCandReview(pdbId);
    if (!verdict && !cur.note) {
      delete state.candReviews[pdbId];
    } else {
      state.candReviews[pdbId] = { verdict: verdict || "", note: cur.note || "", updated: new Date().toISOString() };
    }
    saveCandReviews();
    renderCandidatesWorkspace();
    if (state.wsTab === "quarantined") renderQuarantinedWorkspace();
    if (state.candidateModalActive && state.currentDetail && state.currentDetail._candRaw && state.currentDetail._candRaw.pdb_id === pdbId) {
      syncModalCandTriageButtons(pdbId);
    }
  }

  function setCandNote(pdbId, note) {
    const cur = getCandReview(pdbId);
    if (!note && !cur.verdict) {
      delete state.candReviews[pdbId];
    } else {
      state.candReviews[pdbId] = { verdict: cur.verdict || "", note, updated: new Date().toISOString() };
    }
    saveCandReviews();
  }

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
    const qv = state.dataVersion ? `?v=${state.dataVersion}` : "";
    const fname = `data/svgs/chunk_${String(chunkId).padStart(3, "0")}.json${qv}`;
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

  async function loadCandSvgChunk(chunkId) {
    if (chunkId == null) return {};
    if (state.candSvgCache.has(chunkId)) return state.candSvgCache.get(chunkId);
    if (state.candSvgInFlight.has(chunkId)) return state.candSvgInFlight.get(chunkId);
    const qv = state.dataVersion ? `?v=${state.dataVersion}` : "";
    const fname = `data/candidates/svg_chunk_${String(chunkId).padStart(3, "0")}.json${qv}`;
    const p = fetch(fname)
      .then((r) => (r.ok ? r.json() : {}))
      .then((data) => {
        state.candSvgCache.set(chunkId, data);
        state.candSvgInFlight.delete(chunkId);
        return data;
      })
      .catch(() => {
        state.candSvgInFlight.delete(chunkId);
        return {};
      });
    state.candSvgInFlight.set(chunkId, p);
    return p;
  }

  async function loadDetailChunk(chunkId) {
    if (state.detailCache.has(chunkId)) return state.detailCache.get(chunkId);
    const qv = state.dataVersion ? `?v=${state.dataVersion}` : "";
    const fname = `data/details/chunk_${String(chunkId).padStart(3, "0")}.json${qv}`;
    const res = await fetch(fname);
    if (!res.ok) throw new Error(`Failed to fetch ${fname}`);
    const data = await res.json();
    state.detailCache.set(chunkId, data);
    return data;
  }

  async function loadGroupCopies(gid) {
    if (state.copiesCache.has(gid)) return state.copiesCache.get(gid);
    if (state.copiesInFlight.has(gid)) return state.copiesInFlight.get(gid);
    const qv = state.dataVersion ? `?v=${state.dataVersion}` : "";
    const fname = `data/copies/${encodeURIComponent(gid)}.json${qv}`;
    const p = fetch(fname)
      .then((r) => {
        if (!r.ok) throw new Error(`HTTP ${r.status} loading copies for ${gid}`);
        return r.json();
      })
      .then((data) => {
        state.copiesCache.set(gid, data);
        state.copiesInFlight.delete(gid);
        return data;
      })
      .catch((err) => {
        state.copiesInFlight.delete(gid);
        throw err;
      });
    state.copiesInFlight.set(gid, p);
    return p;
  }

  async function loadGroupEnsembles(gid) {
    if (state.ensemblesCache.has(gid)) return state.ensemblesCache.get(gid);
    if (state.ensemblesInFlight.has(gid)) return state.ensemblesInFlight.get(gid);
    const qv = state.dataVersion ? `?v=${state.dataVersion}` : "";
    const fname = `data/ensembles/${encodeURIComponent(gid)}.json${qv}`;
    const p = fetch(fname)
      .then((r) => {
        if (!r.ok) throw new Error(`HTTP ${r.status} loading ensemble models for ${gid}`);
        return r.json();
      })
      .then((data) => {
        state.ensemblesCache.set(gid, data);
        state.ensemblesInFlight.delete(gid);
        return data;
      })
      .catch((err) => {
        state.ensemblesInFlight.delete(gid);
        throw err;
      });
    state.ensemblesInFlight.set(gid, p);
    return p;
  }

  function setViewerLoadStatus(text, isError = false) {
    const el = $("viewer-load-status");
    if (!el) return;
    if (!text) {
      el.textContent = "";
      el.classList.add("hidden");
      el.classList.remove("error");
      return;
    }
    el.textContent = text;
    el.classList.remove("hidden");
    el.classList.toggle("error", Boolean(isError));
  }

  function getActiveView() {
    if (state.activeView) return state.activeView;
    const det = state.currentDetail;
    return det && det.instances[state.currentInstIdx] ? det.instances[state.currentInstIdx] : null;
  }

  function fmtCoord10(v) {
    const s = Number(v).toFixed(4);
    return s.length >= 10 ? s.slice(0, 10) : s.padStart(10, " ");
  }

  function packResAtomsFromExpanded(expandedList) {
    const packed = [];
    for (const item of expandedList) {
      if (!item) continue;
      const tok = item.occ < 0.995 ? `${item.name}@${item.occ.toFixed(2)}` : item.name;
      const last = packed[packed.length - 1];
      if (last && last[0] === item.chain && last[1] === item.res && last[2] === item.seq) {
        last[3].push(tok);
      } else {
        packed.push([item.chain, item.res, item.seq, [tok]]);
      }
    }
    return packed;
  }

  /**
   * Apply deposited coordinates of another model onto a copy's base V2000/V3000 MOL block.
   * Never silently substitutes Model 1 coordinates: if any atoms are missing (null) in the
   * deposited model (e.g., 2DA8 Model 6), those atoms and incident bonds are omitted cleanly
   * and returned in `origToNew` so 2D mapping, ring atoms, metals, and Atom Inspector stay exact.
   */
  function applyModelCoordsToMolBlock(baseMolBlock, flatCoords, baseResAtoms, baseRingAtoms, baseMetals, baseMap2d) {
    if (!baseMolBlock || !Array.isArray(flatCoords)) {
      return null;
    }
    const lines = baseMolBlock.split(/\r?\n/);
    if (lines.length < 5) return null;
    const isV3000 = (lines[3] || "").includes("V3000");

    // Detect whether any coordinate is null/non-finite (genuine missing atoms in deposited model)
    const natCoord = Math.floor(flatCoords.length / 3);
    const presentMask = new Array(natCoord).fill(true);
    let nPresent = 0;
    for (let i = 0; i < natCoord; i++) {
      const x = flatCoords[3 * i];
      const y = flatCoords[3 * i + 1];
      const z = flatCoords[3 * i + 2];
      const ok = x !== null && y !== null && z !== null && Number.isFinite(Number(x)) && Number.isFinite(Number(y)) && Number.isFinite(Number(z));
      presentMask[i] = ok;
      if (ok) nPresent += 1;
    }
    const hasMissing = nPresent < natCoord;

    if (!hasMissing) {
      // Fast exact in-place coordinate replacement (preserving all topology, bonds, charges)
      if (isV3000) {
        const out = [];
        let inAtom = false;
        for (const ln of lines) {
          if (ln.startsWith("M  V30 BEGIN ATOM")) { inAtom = true; out.push(ln); continue; }
          if (ln.startsWith("M  V30 END ATOM")) { inAtom = false; out.push(ln); continue; }
          if (inAtom && ln.startsWith("M  V30 ")) {
            const parts = ln.slice(7).trim().split(/\s+/);
            const idx = parseInt(parts[0], 10);
            if (idx >= 1 && idx <= natCoord) {
              const i0 = idx - 1;
              parts[2] = Number(flatCoords[3 * i0]).toFixed(4);
              parts[3] = Number(flatCoords[3 * i0 + 1]).toFixed(4);
              parts[4] = Number(flatCoords[3 * i0 + 2]).toFixed(4);
              out.push("M  V30 " + parts.join(" "));
              continue;
            }
          }
          out.push(ln);
        }
        return {
          mol_block: out.join("\n"),
          res_atoms: baseResAtoms,
          ring_atoms: baseRingAtoms,
          metals: baseMetals,
          map2d: baseMap2d,
        };
      } else {
        const nat = parseInt(lines[3].slice(0, 3), 10);
        if (nat !== natCoord) return null;
        const out = lines.slice(0, 4);
        for (let i = 0; i < nat; i++) {
          const ln = lines[4 + i] || "";
          out.push(
            fmtCoord10(flatCoords[3 * i]) +
            fmtCoord10(flatCoords[3 * i + 1]) +
            fmtCoord10(flatCoords[3 * i + 2]) +
            ln.slice(30)
          );
        }
        for (let i = 4 + nat; i < lines.length; i++) out.push(lines[i]);
        return {
          mol_block: out.join("\n"),
          res_atoms: baseResAtoms,
          ring_atoms: baseRingAtoms,
          metals: baseMetals,
          map2d: baseMap2d,
        };
      }
    }

    // Missing atoms present in deposited model: build clean subset MOL block without substituting Model 1 coords
    const origToNew = new Map();
    let nextSerial = 1;
    for (let i = 0; i < natCoord; i++) {
      if (presentMask[i]) {
        origToNew.set(i + 1, nextSerial);
        nextSerial += 1;
      }
    }

    let subMolBlock = "";
    if (!isV3000) {
      const nat = parseInt(lines[3].slice(0, 3), 10);
      const nbd = parseInt(lines[3].slice(3, 6), 10);
      if (nat !== natCoord) return null;
      const newAtomLines = [];
      for (let i = 0; i < nat; i++) {
        if (!presentMask[i]) continue;
        const ln = lines[4 + i] || "";
        newAtomLines.push(
          fmtCoord10(flatCoords[3 * i]) +
          fmtCoord10(flatCoords[3 * i + 1]) +
          fmtCoord10(flatCoords[3 * i + 2]) +
          ln.slice(30)
        );
      }
      const newBondLines = [];
      for (let i = 0; i < nbd; i++) {
        const ln = lines[4 + nat + i] || "";
        const u = parseInt(ln.slice(0, 3), 10);
        const v = parseInt(ln.slice(3, 6), 10);
        const nu = origToNew.get(u);
        const nv = origToNew.get(v);
        if (nu && nv) {
          newBondLines.push(String(nu).padStart(3, " ") + String(nv).padStart(3, " ") + ln.slice(6));
        }
      }
      const tailLines = [];
      for (let i = 4 + nat + nbd; i < lines.length; i++) {
        const ln = lines[i] || "";
        if (ln.startsWith("M  CHG")) {
          const parts = ln.slice(6).trim().split(/\s+/).map(Number);
          const cnt = parts[0] || 0;
          const kept = [];
          for (let k = 0; k < cnt; k++) {
            const nu = origToNew.get(parts[1 + 2 * k]);
            if (nu) kept.push([nu, parts[2 + 2 * k]]);
          }
          if (kept.length > 0) {
            const pairs = kept.map(([a, c]) => `${String(a).padStart(4, " ")}${String(c).padStart(4, " ")}`).join("");
            tailLines.push(`M  CHG${String(kept.length).padStart(3, " ")}${pairs}`);
          }
        } else {
          tailLines.push(ln);
        }
      }
      const countsLine = String(newAtomLines.length).padStart(3, " ") + String(newBondLines.length).padStart(3, " ") + lines[3].slice(6);
      subMolBlock = [...lines.slice(0, 3), countsLine, ...newAtomLines, ...newBondLines, ...tailLines].join("\n");
    } else {
      // V3000 subsetting
      const out = [];
      let inAtom = false;
      let inBond = false;
      let bondCounter = 0;
      const keptBonds = [];
      const keptAtoms = [];
      for (const ln of lines) {
        if (ln.startsWith("M  V30 BEGIN ATOM")) { inAtom = true; continue; }
        if (ln.startsWith("M  V30 END ATOM")) { inAtom = false; continue; }
        if (ln.startsWith("M  V30 BEGIN BOND")) { inBond = true; continue; }
        if (ln.startsWith("M  V30 END BOND")) { inBond = false; continue; }
        if (inAtom && ln.startsWith("M  V30 ")) {
          const parts = ln.slice(7).trim().split(/\s+/);
          const idx = parseInt(parts[0], 10);
          const ni = origToNew.get(idx);
          if (ni) {
            const i0 = idx - 1;
            parts[0] = String(ni);
            parts[2] = Number(flatCoords[3 * i0]).toFixed(4);
            parts[3] = Number(flatCoords[3 * i0 + 1]).toFixed(4);
            parts[4] = Number(flatCoords[3 * i0 + 2]).toFixed(4);
            keptAtoms.push("M  V30 " + parts.join(" "));
          }
        } else if (inBond && ln.startsWith("M  V30 ")) {
          const parts = ln.slice(7).trim().split(/\s+/);
          const nu = origToNew.get(parseInt(parts[2], 10));
          const nv = origToNew.get(parseInt(parts[3], 10));
          if (nu && nv) {
            bondCounter += 1;
            parts[0] = String(bondCounter);
            parts[2] = String(nu);
            parts[3] = String(nv);
            keptBonds.push("M  V30 " + parts.join(" "));
          }
        }
      }
      for (const ln of lines) {
        if (ln.startsWith("M  V30 COUNTS")) {
          const p = ln.slice(13).trim().split(/\s+/);
          p[0] = String(keptAtoms.length);
          p[1] = String(keptBonds.length);
          out.push("M  V30 COUNTS " + p.join(" "));
        } else if (ln.startsWith("M  V30 BEGIN ATOM")) {
          out.push(ln, ...keptAtoms);
        } else if (ln.startsWith("M  V30 BEGIN BOND")) {
          out.push(ln, ...keptBonds);
        } else if ((ln.startsWith("M  V30 ") && !ln.startsWith("M  V30 BEGIN") && !ln.startsWith("M  V30 END") && !ln.startsWith("M  V30 COUNTS"))) {
          // skip old atom/bond body lines
        } else {
          out.push(ln);
        }
      }
      subMolBlock = out.join("\n");
    }

    const expOrig = expandResAtoms(baseResAtoms);
    const keptExp = [];
    for (let i = 1; i <= natCoord; i++) {
      if (origToNew.has(i)) keptExp.push(expOrig[i] || null);
    }
    const subResAtoms = packResAtomsFromExpanded(keptExp);
    const subRing = (baseRingAtoms || []).map((s) => origToNew.get(s)).filter((x) => x != null);
    const subMetals = (baseMetals || []).map((m) => ({
      ...m,
      coords: (m.coords || [])
        .map((c) => (c.length >= 3 ? [origToNew.get(c[0]), c[1], c[2]] : [origToNew.get(c[0]), c[1]]))
        .filter(([ns]) => ns != null),
    })).filter((m) => m.coords.length > 0);
    const subMap2d = [];
    const n2dLen = baseMap2d ? baseMap2d.length : natCoord;
    for (let i = 0; i < n2dLen; i++) {
      const origSer = baseMap2d ? baseMap2d[i] : i + 1;
      subMap2d.push(origToNew.get(origSer) || 0);
    }

    return {
      mol_block: subMolBlock,
      res_atoms: subResAtoms,
      ring_atoms: subRing,
      metals: subMetals,
      map2d: subMap2d,
    };
  }

  function updateSliderVisual() {
    const minV = Math.max(0, Math.min(HA_LIMIT, state.haMin));
    const maxV = Math.max(minV, Math.min(HA_LIMIT, state.haMax));
    const fill = $("ha-slider-fill");
    fill.style.left = `${(minV / HA_LIMIT) * 100}%`;
    fill.style.width = `${((maxV - minV) / HA_LIMIT) * 100}%`;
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

    populateAuditAndTermFilters();
  }

  function populateAuditAndTermFilters() {
    // 1. Structural Audit Reason dropdown
    const arSel = $("audit-reason-select");
    if (arSel && state.structuralAudit && state.structuralAudit.summary) {
      arSel.innerHTML = `<option value="all">All Issue Reasons</option>`;
      const rMeta = state.structuralAudit.summary.reason_meta || {};
      const rCountsNew = state.structuralAudit.summary.by_reason_newly_suspected || {};
      const rCountsAll = state.structuralAudit.summary.by_reason_all || {};
      const keys = Object.keys(rMeta).sort((a, b) => (rCountsNew[b] || 0) - (rCountsNew[a] || 0));
      for (const rk of keys) {
        const opt = document.createElement("option");
        opt.value = rk;
        opt.textContent = `${rMeta[rk].label} (${fmtInt(rCountsNew[rk] || 0)} new / ${fmtInt(rCountsAll[rk] || 0)} total)`;
        arSel.appendChild(opt);
      }
      const nsCnt = state.structuralAudit.summary.affected_counts &&
        state.structuralAudit.summary.affected_counts.newly_suspected &&
        state.structuralAudit.summary.affected_counts.newly_suspected.graphs;
      if (nsCnt != null && $("newly-suspected-count")) {
        $("newly-suspected-count").textContent = fmtInt(nsCnt);
      }
    }

    // 2. Evidenced PDB Corpus Terms dropdown + Candidate Workspace dropdowns
    const tSel = $("term-select");
    const candCatSel = $("cand-cat-select");
    const candTermSel = $("cand-term-select");
    if (state.corpusAudit) {
      const terms = state.corpusAudit.terms || [];
      state.termById.clear();
      for (const t of terms) state.termById.set(t.id, t);

      if (tSel) {
        tSel.innerHTML = `<option value="all">All Evidenced PDB Terms (${terms.filter((t) => !t.is_confounder).length} families)</option>`;
        const posTerms = terms
          .filter((t) => !t.is_confounder && (t.counts.confirmed_atlas_graphs || 0) > 0)
          .sort((a, b) => b.counts.confirmed_atlas_graphs - a.counts.confirmed_atlas_graphs);
        for (const t of posTerms) {
          const opt = document.createElement("option");
          opt.value = t.id;
          opt.textContent = `${t.label} (${fmtInt(t.counts.confirmed_atlas_graphs)} graphs)`;
          tSel.appendChild(opt);
        }
      }

      if (candCatSel) {
        const cands = state.corpusAudit.candidates || [];
        const quars = state.corpusAudit.quarantined_ambiguous || [];
        const excls = state.corpusAudit.excluded_historical_matches || [];
        const rec = state.corpusAudit.reconciliation || {};
        const catMeta = state.corpusAudit.candidate_category_meta || {};
        const catCounts = rec.active_by_category || state.corpusAudit.summary.candidates_by_category || state.corpusAudit.summary.candidate_counts_by_category || {};
        candCatSel.innerHTML = `<option value="all">All Active Categories (${cands.length})</option>`;
        for (const [ck, cm] of Object.entries(catMeta)) {
          const opt = document.createElement("option");
          opt.value = ck;
          opt.textContent = `${cm.label} (${catCounts[ck] || 0})`;
          candCatSel.appendChild(opt);
        }
        if ($("candidate-total-count")) $("candidate-total-count").textContent = String(cands.length);
        if ($("ws-cand-tab-count")) $("ws-cand-tab-count").textContent = String(cands.length);
        if ($("ws-quar-tab-count")) $("ws-quar-tab-count").textContent = String(quars.length);
        if ($("ws-excl-tab-count")) $("ws-excl-tab-count").textContent = String(excls.length);
        if ($("corpus-ws-subtitle") && rec.starting_candidates) {
          $("corpus-ws-subtitle").innerHTML =
            `Full-archive scan of <b>263,763 / 263,763</b> PDB mmCIFs (0 failed) + 52,302 CCD definitions. ` +
            `Reconciled <b>${rec.starting_candidates}</b> starting candidates against complete removal/merge history (<code>${rec.historical_rejected_events_checked || 151}</code> rejected events, <code>${rec.historical_merged_events_distinguished || 65}</code> merges distinguished): ` +
            `<b>${cands.length}</b> active reviewable &middot; <b>${quars.length}</b> quarantined &middot; <b>${excls.length}</b> historically excluded. ` +
            `<b>${cands.length + quars.length} / ${cands.length + quars.length}</b> remaining candidates have interactive 2D/3D views strictly separate from the <b>${fmtInt(state.allItems.length || 3086)}</b> confirmed atlas graphs` +
            (rec.merged_into_atlas_count ? ` (<b>${rec.merged_into_atlas_count}</b> high-priority candidate PDBs merged into <b>${rec.merged_into_atlas_graphs || 64}</b> confirmed atlas graphs).` : `.`);
        }
      }

      if (candTermSel) {
        candTermSel.innerHTML = `<option value="all">All Matched Terms</option>`;
        const posCandTerms = terms
          .filter((t) => !t.is_confounder && (t.counts.candidate_review_pdbs || 0) > 0)
          .sort((a, b) => b.counts.candidate_review_pdbs - a.counts.candidate_review_pdbs);
        for (const t of posCandTerms) {
          const opt = document.createElement("option");
          opt.value = t.id;
          opt.textContent = `${t.label} (${t.counts.candidate_review_pdbs})`;
          candTermSel.appendChild(opt);
        }
      }

      const notesBox = $("corpus-schema-notes");
      if (notesBox) {
        const items = [];
        const rec = state.corpusAudit.reconciliation;
        if (rec) {
          items.push(
            `<div class="schema-note-item"><b>Historical Reconciliation &amp; 2D/3D Coverage:</b> ${rec.starting_candidates} starting &rarr; <b>${rec.active_reviewable_count}</b> active reviewable, <b>${rec.excluded_previously_removed_count}</b> historically excluded (Insulins matching curator-removed CP03058/CP03059/CP03038), <b>${rec.quarantined_ambiguous_count}</b> quarantined for separate inspection, and <b>${rec.dkp_target_corrections_count}</b> DKP cofactor mis-targets corrected (HEM/GTP/ANP &rarr; actual DKP ligand). All ${rec.candidates_with_2d3d_views} inspectable candidates use actual deposited coordinates (never inventing closed rings or missing atoms) and are guarded by <code>${escapeHtml(rec.regression_check || "filter_code/test_candidate_reconciliation.py")}</code>.</div>`
          );
        }
        if (Array.isArray(state.corpusAudit.summary.key_schema_findings)) {
          state.corpusAudit.summary.key_schema_findings.forEach((s, idx) => {
            items.push(`<div class="schema-note-item"><b>Audit Finding ${idx + 1}:</b> ${escapeHtml(s)}</div>`);
          });
        }
        notesBox.innerHTML = items.join("");
      }
    }
  }

  function hasActiveAuditFilters() {
    return (
      state.auditStatus !== "all" ||
      state.auditReason !== "all" ||
      state.auditSeverity !== "all" ||
      state.auditEvidence !== "all"
    );
  }

  function matchesAuditFindingPredicate(f) {
    if (!f) return false;
    if (state.auditStatus === "new" && f.status !== "new") return false;
    if (state.auditStatus === "existing" && f.status !== "existing_annotation") return false;
    if (state.auditStatus === "clean_audit") return false;
    if (state.auditReason !== "all" && f.reason !== state.auditReason) return false;
    if (state.auditSeverity !== "all" && f.severity !== state.auditSeverity) return false;
    if (state.auditEvidence !== "all" && !(Array.isArray(f.ev_tags) && f.ev_tags.includes(state.auditEvidence))) {
      return false;
    }
    return true;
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
      if (state.receptor === "protein" && it.bp !== 1) continue;
      if (state.receptor === "dna" && it.bd !== 1) continue;
      if (state.receptor === "rna" && it.br !== 1) continue;
      if (state.receptor === "unbound" && it.u !== 1) continue;
      if (state.receptor === "covalent" && it.cov !== 1) continue;
      if (state.receptor === "metal" && !(it.met && it.met.length > 0)) continue;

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

      // Evidenced PDB Corpus Term filter
      if (state.termFilter !== "all") {
        if (!Array.isArray(it.tm) || !it.tm.includes(state.termFilter)) continue;
      }

      // Atlas-wide Structural Audit filters (exact conformer-finding conjunction)
      if (hasActiveAuditFilters()) {
        if (state.auditStatus === "clean_audit") {
          if ((it.af_n || 0) > 0 || (it.af_e || 0) > 0) continue;
        } else if (state.structuralAudit && state.structuralAudit.by_gid) {
          const flist = state.structuralAudit.by_gid[it.id] || [];
          if (!flist.some(matchesAuditFindingPredicate)) continue;
        } else {
          // Fast fallback using index summary keys
          if (state.auditStatus === "new" && !(it.af_n > 0)) continue;
          if (state.auditStatus === "existing" && !(it.af_e > 0)) continue;
          if (state.auditStatus === "any_finding" && !((it.af_n || 0) + (it.af_e || 0) > 0)) continue;
          if (state.auditReason !== "all" && !(it.af_r && it.af_r.includes(state.auditReason))) continue;
          if (state.auditSeverity !== "all" && it.af_asev !== state.auditSeverity && it.af_sev !== state.auditSeverity) continue;
          if (state.auditEvidence !== "all" && !(it.af_ev && it.af_ev.includes(state.auditEvidence))) continue;
        }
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
    rebuildMatchingFindingsList();
  }

  function rebuildMatchingFindingsList() {
    const list = [];
    if (state.structuralAudit && state.structuralAudit.by_gid && state.auditStatus !== "clean_audit") {
      for (const it of state.filtered) {
        const flist = state.structuralAudit.by_gid[it.id] || [];
        for (const f of flist) {
          if (matchesAuditFindingPredicate(f)) {
            list.push(f);
          }
        }
      }
    }
    state.matchingFindings = list;
    if (state.globalFindingPos >= list.length) {
      state.globalFindingPos = 0;
    }
    syncAuditButtonsAndNav();
  }

  function syncAuditButtonsAndNav() {
    const isNewOnly =
      state.auditStatus === "new" &&
      state.auditReason === "all" &&
      state.auditSeverity === "all" &&
      state.auditEvidence === "all";
    const btnNs = $("btn-newly-suspected");
    if (btnNs) btnNs.classList.toggle("active", state.auditStatus === "new");
    const chipNs = document.querySelector(`.chip[data-preset="newly_suspected"]`);
    if (chipNs) chipNs.classList.toggle("active", isNewOnly);

    const navBar = $("findings-nav-bar");
    if (!navBar) return;
    const showNav = hasActiveAuditFilters() && state.auditStatus !== "clean_audit";
    navBar.classList.toggle("hidden", !showNav);
    if (!showNav) return;

    const totalF = state.matchingFindings.length;
    const totalG = state.filtered.length;
    const sumEl = $("findings-nav-summary");
    if (sumEl) {
      sumEl.innerHTML = `Matching <b>${fmtInt(totalF)}</b> conformer-scoped finding${totalF === 1 ? "" : "s"} across <b>${fmtInt(totalG)}</b> 2D graph${totalG === 1 ? "" : "s"} <span style="color:var(--text-muted)">(audited 3,022 graphs &middot; 3,922 PDBs &middot; 6,745 copies &middot; 25,312 conformers; 0 skipped/failed)</span>`;
    }
    const posEl = $("finding-global-pos");
    if (posEl) {
      posEl.textContent = totalF > 0 ? `Finding ${fmtInt(state.globalFindingPos + 1)} / ${fmtInt(totalF)}` : "0 findings";
    }
    if ($("btn-finding-prev-global")) $("btn-finding-prev-global").disabled = totalF <= 1;
    if ($("btn-finding-next-global")) $("btn-finding-next-global").disabled = totalF <= 1;
    if ($("btn-finding-open-cur")) $("btn-finding-open-cur").disabled = totalF === 0;
  }

  function renderStatsAndHistogram() {
    let nHigh = 0;
    let nLow = 0;
    let nReview = 0;
    let nRemoved = 0;
    const pdbSet = new Set();
    const nBins = 26; // 10 heavy atoms per bin (0..260)
    const binW = 10;
    const bins = new Array(nBins).fill(0);

    for (const it of state.filtered) {
      if (it.c === "high") nHigh++;
      else if (it.c === "low") nLow++;
      else if (it.c === "review") nReview++;
      else nRemoved++;
      for (const p of it.all_pdbs) pdbSet.add(p);
      const bi = Math.min(nBins - 1, Math.floor(it.ha / binW));
      bins[bi]++;
    }

    $("stat-matching").textContent = fmtInt(state.filtered.length);
    $("stat-total-graphs").textContent = `of ${fmtInt(state.allItems.length)} total 2D graphs`;
    $("stat-high").textContent = fmtInt(nHigh);
    $("stat-low").textContent = fmtInt(nLow);
    const statRev = $("stat-review");
    if (statRev) statRev.textContent = fmtInt(nReview);
    const statRem = $("stat-removed");
    if (statRem) statRem.textContent = fmtInt(nRemoved);
    $("stat-pdbs").textContent = fmtInt(pdbSet.size);

    const maxBin = Math.max(1, ...bins);
    const histEl = $("ha-histogram");
    histEl.innerHTML = bins
      .map((cnt, i) => {
        const pct = Math.max(cnt > 0 ? 6 : 2, Math.round((cnt / maxBin) * 100));
        const lo = i * binW;
        const hi = Math.min(HA_LIMIT, lo + binW - 1);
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
        const isMultiTargetGroup = it.bp === 1 && (it.bd === 1 || it.br === 1);
        if (it.bp === 1) {
          const pTitle = isMultiTargetGroup
            ? "Grouped 2D graph has multiple binding states across its PDBs/copies: includes at least one Protein-bound structure/copy (qualifies for Protein-Bound) as well as nucleic-acid-bound structure(s)"
            : "Group includes at least one Protein-bound structure/copy (non-self polypeptide >=50 res within 5.0 A or covalent to protein)";
          diagPills.push(`<span class="badge badge-blue" title="${pTitle}">Protein-bound</span>`);
        }
        if (it.bd === 1) {
          const dTitle = isMultiTargetGroup
            ? "Grouped 2D graph includes non-covalent DNA-bound structure(s)/copy(ies) (<=4.5 A) in addition to Protein-bound structure(s)"
            : "Group includes at least one non-covalent DNA-bound structure/copy (direct heavy-atom contacts <=4.5 A)";
          diagPills.push(`<span class="badge badge-dna" title="${dTitle}">DNA-bound</span>`);
        }
        if (it.br === 1) {
          const rTitle = isMultiTargetGroup
            ? "Grouped 2D graph includes non-covalent RNA-bound structure(s)/copy(ies) (<=4.5 A) in addition to Protein-bound structure(s)"
            : "Group includes at least one non-covalent RNA-bound structure/copy (direct heavy-atom contacts <=4.5 A)";
          diagPills.push(`<span class="badge badge-rna" title="${rTitle}">RNA-bound</span>`);
        }
        if (it.met && it.met.length > 0) {
          const hasNonMet = it.met.some((x) => NON_METAL_ION_LABELS.has(x));
          const hasMet = it.met.some((x) => !NON_METAL_ION_LABELS.has(x));
          const vLabel = hasMet && hasNonMet ? "Virtual Metal/Ion" : hasNonMet ? "Virtual Ion" : "Virtual Metal";
          diagPills.push(`<span class="badge badge-metal" title="Non-covalent coordinated virtual metal/ion(s) rendered in 3D (2D covalent graph unchanged)">${vLabel}: ${escapeHtml(it.met.join(", "))}</span>`);
        }
        if ((it.af_n || 0) > 0) {
          diagPills.push(`<span class="badge badge-audit-new" title="Newly suspected structural/data findings across deposited PDBs/copies/models (click card to inspect)">NEW SUSPECTED: ${it.af_n}</span>`);
        } else if ((it.af_e || 0) > 0 && hasActiveAuditFilters()) {
          diagPills.push(`<span class="badge badge-audit-existing" title="Previously documented annotation(s)">EXISTING ANNOT: ${it.af_e}</span>`);
        }
        if (state.termFilter !== "all" && state.termById.has(state.termFilter)) {
          const tObj = state.termById.get(state.termFilter);
          diagPills.push(`<span class="badge badge-term" title="Matched evidenced PDB corpus term">${escapeHtml(tObj.label.slice(0, 28))}</span>`);
        }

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
        const allAvgConfirmed =
          it.avg_pdbs && it.avg_pdbs.length > 0 &&
          it.avg_pdbs.every((p) => (it.nmr_ave_pdbs || []).some((s) => s.startsWith(`${p} `)));
        const avgPdbsPill =
          it.avg_pdbs && it.avg_pdbs.length > 0
            ? allAvgConfirmed
              ? `<span class="pdb-pill pdb-pill-avg" title="Confirmed NMR average PDB(s), not counted as separate structures: ${escapeHtml(it.avg_pdbs.join(", "))}">+${it.avg_pdbs.length} NMR ave</span>`
              : `<span class="pdb-pill pdb-pill-avg" title="Linked NMR companion PDB(s), not counted as separate structures: ${escapeHtml(it.avg_pdbs.join(", "))}">+${it.avg_pdbs.length} NMR linked</span>`
            : "";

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
              <div class="pdb-pills">${pdbPills}${morePdbs}${avgPdbsPill}</div>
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

  function attachEllipsisJump(el, totalPages, onJump) {
    for (const eb of el.querySelectorAll(".page-ellipsis-btn")) {
      eb.addEventListener("click", () => {
        const inp = document.createElement("input");
        inp.type = "number";
        inp.min = "1";
        inp.max = String(totalPages);
        inp.inputMode = "numeric";
        inp.className = "page-ellipsis-input";
        inp.placeholder = `1–${totalPages}`;
        inp.setAttribute("aria-label", `Enter page number (1 to ${totalPages})`);

        let done = false;
        const restore = () => {
          if (done) return;
          done = true;
          if (inp.parentNode) inp.replaceWith(eb);
        };
        const commit = () => {
          const n = parseInt(String(inp.value), 10);
          if (!Number.isFinite(n)) {
            restore();
            return;
          }
          done = true;
          const target = Math.max(1, Math.min(totalPages, n));
          if (!onJump(target) && inp.parentNode) {
            inp.replaceWith(eb);
          }
        };

        inp.addEventListener("keydown", (e) => {
          if (e.key === "Enter") {
            e.preventDefault();
            commit();
          } else if (e.key === "Escape") {
            e.preventDefault();
            restore();
          }
        });
        inp.addEventListener("blur", restore);
        eb.replaceWith(inp);
        inp.focus();
      });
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
      if (prev && p - prev > 1) {
        btns.push(`<button class="page-btn page-ellipsis-btn" type="button" title="Click to enter a page number">&hellip;</button>`);
      }
      btns.push(`<button class="page-btn ${p === cur ? "active" : ""}" data-p="${p}">${p}</button>`);
      prev = p;
    }
    btns.push(`<button class="page-btn" data-p="${cur + 1}" ${cur >= totalPages ? "disabled" : ""}>Next &rarr;</button>`);
    el.innerHTML = btns.join("");

    const goToPage = (target) => {
      if (target >= 1 && target <= totalPages && target !== state.page) {
        state.page = target;
        renderPage();
        window.scrollTo({ top: 0, behavior: "smooth" });
        return true;
      }
      return false;
    };

    for (const b of el.querySelectorAll(".page-btn[data-p]")) {
      b.addEventListener("click", () => goToPage(Number(b.dataset.p)));
    }
    attachEllipsisJump(el, totalPages, goToPage);
  }

  function applyFiltersAndRender() {
    applyFilters();
    renderStatsAndHistogram();
    renderPage();
  }

  /* ==================== 2D + 3D Detail Modal & Clickable Atom Inspector ==================== */

  function expandResAtoms(resAtoms) {
    const out = [null]; // 1-based index
    if (!Array.isArray(resAtoms)) return out;
    for (const grp of resAtoms) {
      const [chain, res, seq, names] = grp;
      for (const tok of names) {
        const atIdx = tok.indexOf("@");
        const name = atIdx >= 0 ? tok.slice(0, atIdx) : tok;
        const occ = atIdx >= 0 ? Number(tok.slice(atIdx + 1)) : 1.0;
        out.push({ chain, res, seq, name, occ });
      }
    }
    return out;
  }

  function parseMolBlock(molBlock, resAtoms) {
    if (!molBlock) return null;
    const lines = molBlock.split(/\r?\n/);
    if (lines.length < 5) return null;

    const labels = expandResAtoms(resAtoms);
    const atoms = [null]; // 1-based
    const adj = [null];
    const rawBonds = [];
    let nat = 0;

    if ((lines[3] || "").includes("V3000")) {
      // Parse V3000 CTAB (used for metal-chelators like 1EFD or complex stereochemistry)
      let inAtom = false;
      let inBond = false;
      for (const ln of lines) {
        if (ln.startsWith("M  V30 BEGIN ATOM")) { inAtom = true; continue; }
        if (ln.startsWith("M  V30 END ATOM")) { inAtom = false; continue; }
        if (ln.startsWith("M  V30 BEGIN BOND")) { inBond = true; continue; }
        if (ln.startsWith("M  V30 END BOND")) { inBond = false; continue; }
        if (inAtom && ln.startsWith("M  V30 ")) {
          const parts = ln.slice(7).trim().split(/\s+/);
          const idx = parseInt(parts[0], 10);
          const elem = parts[1] || "C";
          const x = parseFloat(parts[2]);
          const y = parseFloat(parts[3]);
          const z = parseFloat(parts[4]);
          let chg = 0;
          for (const tok of parts.slice(5)) {
            if (tok.startsWith("CHG=")) chg = parseInt(tok.slice(4), 10) || 0;
          }
          if (idx >= 1) {
            atoms[idx] = { serial: idx, elem, x, y, z, charge: chg, pdb: labels[idx] || null };
            adj[idx] = [];
            if (idx > nat) nat = idx;
          }
        } else if (inBond && ln.startsWith("M  V30 ")) {
          const parts = ln.slice(7).trim().split(/\s+/);
          const ord = parseInt(parts[1], 10) || 1;
          const u = parseInt(parts[2], 10);
          const v = parseInt(parts[3], 10);
          if (u >= 1 && v >= 1 && u !== v) rawBonds.push([u, v, ord]);
        }
      }
      if (nat <= 0) return null;
      for (let i = 1; i <= nat; i++) {
        if (!adj[i]) adj[i] = [];
      }
    } else {
      nat = parseInt(lines[3].slice(0, 3), 10);
      const nbd = parseInt(lines[3].slice(3, 6), 10);
      if (!Number.isFinite(nat) || nat <= 0) return null;

      for (let i = 0; i < nat; i++) {
        const ln = lines[4 + i] || "";
        const x = parseFloat(ln.slice(0, 10));
        const y = parseFloat(ln.slice(10, 20));
        const z = parseFloat(ln.slice(20, 30));
        const elem = ln.slice(31, 34).trim();
        atoms.push({
          serial: i + 1,
          elem,
          x,
          y,
          z,
          charge: 0,
          pdb: labels[i + 1] || null,
        });
        adj.push([]);
      }

      for (let i = 0; i < nbd; i++) {
        const ln = lines[4 + nat + i] || "";
        const u = parseInt(ln.slice(0, 3), 10);
        const v = parseInt(ln.slice(3, 6), 10);
        const ord = parseInt(ln.slice(6, 9), 10) || 1;
        if (u >= 1 && u <= nat && v >= 1 && v <= nat && u !== v) {
          rawBonds.push([u, v, ord]);
        }
      }

      // Parse formal charges from M  CHG lines
      for (let i = 4 + nat + nbd; i < lines.length; i++) {
        const ln = lines[i] || "";
        if (ln.startsWith("M  CHG")) {
          const parts = ln.slice(6).trim().split(/\s+/).map(Number);
          const cnt = parts[0] || 0;
          for (let k = 0; k < cnt; k++) {
            const idx = parts[1 + 2 * k];
            const chg = parts[2 + 2 * k];
            if (idx >= 1 && idx <= nat && Number.isFinite(chg)) {
              atoms[idx].charge = chg;
            }
          }
        }
      }
    }

    const seenBonds = new Set();
    const bondOutliers = [];
    let totalCovalentBonds = 0;
    let metalBondCount = 0;
    for (const [uRaw, vRaw, ord] of rawBonds) {
      const u = Math.min(uRaw, vRaw);
      const v = Math.max(uRaw, vRaw);
      const bKey = `${u}-${v}`;
      if (seenBonds.has(bKey) || !atoms[u] || !atoms[v]) continue;
      seenBonds.add(bKey);
      const au = atoms[u];
      const av = atoms[v];
      const d = Math.hypot(au.x - av.x, au.y - av.y, au.z - av.z);
      const ev = evaluateCovalentBond(au.elem, av.elem, ord, d);
      if (ev.isMetal) {
        metalBondCount += 1;
      } else {
        totalCovalentBonds += 1;
      }
      adj[u].push({ to: v, order: ord, dist: d, outlierKind: ev.kind, isMetal: ev.isMetal });
      adj[v].push({ to: u, order: ord, dist: d, outlierKind: ev.kind, isMetal: ev.isMetal });
      if (ev.isOutlier) {
        bondOutliers.push({
          key: bKey,
          u,
          v,
          order: ord,
          dist: d,
          kind: ev.kind,
          min: ev.min,
          max: ev.max,
          ideal: ev.ideal,
          delta: ev.delta,
          pairLabel: ev.pairLabel,
        });
      }
    }
    bondOutliers.sort((a, b) => Math.abs(b.delta) - Math.abs(a.delta));

    // Find close overlapping atom pairs (< 0.85 A)
    const overlaps = [null];
    for (let i = 1; i <= nat; i++) overlaps.push([]);
    for (let i = 1; i <= nat; i++) {
      const ai = atoms[i];
      if (!ai) continue;
      for (let j = i + 1; j <= nat; j++) {
        const aj = atoms[j];
        if (!aj) continue;
        const dx = ai.x - aj.x;
        const dy = ai.y - aj.y;
        const dz = ai.z - aj.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < 0.85 * 0.85) {
          const d = Math.sqrt(d2);
          overlaps[i].push({ to: j, dist: d });
          overlaps[j].push({ to: i, dist: d });
        }
      }
    }

    return { nat, atoms, adj, overlaps, bondOutliers, totalCovalentBonds, metalBondCount };
  }

  function formatAtomShort(atom) {
    if (!atom) return "";
    const chg = atom.charge > 0 ? `+${atom.charge > 1 ? atom.charge : ""}` : atom.charge < 0 ? `${atom.charge === -1 ? "-" : atom.charge}` : "";
    if (atom.pdb) {
      return `#${atom.serial} ${atom.elem}${chg} (${atom.pdb.res}${atom.pdb.seq}.${atom.pdb.name})`;
    }
    return `#${atom.serial} ${atom.elem}${chg}`;
  }

  function attach2DAtomHitTargets() {
    const det = state.currentDetail;
    const av = getActiveView();
    const svgEl = $("modal-svg").querySelector("svg");
    if (!svgEl || !det || !Array.isArray(det.a2d) || det.a2d.length < 2) return;

    const oldLayer = svgEl.querySelector(".atom-hit-layer");
    if (oldLayer) oldLayer.remove();

    const ns = "http://www.w3.org/2000/svg";
    const layer = document.createElementNS(ns, "g");
    layer.setAttribute("class", "atom-hit-layer");

    const n2d = Math.floor(det.a2d.length / 2);
    const map2d = av && Array.isArray(av.map2d) && av.map2d.length === n2d ? av.map2d : null;
    const pm = state.parsedMol;

    for (let i = 0; i < n2d; i++) {
      const cx = det.a2d[2 * i];
      const cy = det.a2d[2 * i + 1];
      const serial3d = map2d ? map2d[i] : i + 1;
      if (!serial3d || serial3d <= 0) continue;
      const c = document.createElementNS(ns, "circle");
      c.setAttribute("class", "atom-hit");
      c.setAttribute("cx", String(cx));
      c.setAttribute("cy", String(cy));
      c.setAttribute("r", "8.5");
      c.dataset.serial = String(serial3d);
      c.dataset.a2d = String(i + 1);

      const atomObj = pm && pm.atoms[serial3d];
      const title = document.createElementNS(ns, "title");
      title.textContent = atomObj ? formatAtomShort(atomObj) : `Atom #${serial3d}`;
      c.appendChild(title);

      c.addEventListener("click", (e) => {
        e.stopPropagation();
        selectAtom(serial3d);
      });
      layer.appendChild(c);
    }
    svgEl.appendChild(layer);
    sync2DAtomHighlight();
  }

  function sync2DAtomHighlight() {
    const svgEl = $("modal-svg").querySelector("svg");
    if (!svgEl) return;
    const sel = state.selectedAtomSerial;
    const selM = state.selectedMetalIdx;
    const det = state.currentDetail;
    const av = getActiveView();
    const pm = state.parsedMol;
    const nbrSet = new Set();
    if (sel && pm && pm.adj[sel]) {
      for (const e of pm.adj[sel]) nbrSet.add(e.to);
    }
    const donorSet = new Set();
    if (selM !== null && av && Array.isArray(av.metals) && av.metals[selM]) {
      for (const [aSer] of av.metals[selM].coords) donorSet.add(aSer);
    }
    for (const c of svgEl.querySelectorAll(".atom-hit")) {
      const s = Number(c.dataset.serial);
      c.classList.toggle("selected", sel !== null && s === sel);
      c.classList.toggle("neighbor", sel !== null && nbrSet.has(s));
      c.classList.toggle("metal-donor", selM !== null && donorSet.has(s));
    }

    // Remove any stale 2D anomalous-bond overlay layer before re-drawing
    const oldOutLayer = svgEl.querySelector(".outlier-2d-layer");
    if (oldOutLayer) oldOutLayer.remove();

    if (state.showBondOutliers3D && pm && pm.bondOutliers.length > 0 && det && Array.isArray(det.a2d)) {
      const n2d = Math.floor(det.a2d.length / 2);
      const map2d = av && Array.isArray(av.map2d) && av.map2d.length === n2d ? av.map2d : null;
      const serialTo2d = new Map();
      for (let i = 0; i < n2d; i++) {
        const ser = map2d ? map2d[i] : i + 1;
        if (ser > 0) serialTo2d.set(ser, [det.a2d[2 * i], det.a2d[2 * i + 1]]);
      }
      const ns = "http://www.w3.org/2000/svg";
      const outLayer = document.createElementNS(ns, "g");
      outLayer.setAttribute("class", "outlier-2d-layer");
      for (const o of pm.bondOutliers) {
        const p1 = serialTo2d.get(o.u);
        const p2 = serialTo2d.get(o.v);
        if (!p1 || !p2) continue;
        const isFoc = state.selectedOutlierKey === o.key;
        const line = document.createElementNS(ns, "line");
        line.setAttribute("class", `outlier-2d-line ${o.kind}${isFoc ? " focused" : ""}`);
        line.setAttribute("x1", String(p1[0]));
        line.setAttribute("y1", String(p1[1]));
        line.setAttribute("x2", String(p2[0]));
        line.setAttribute("y2", String(p2[1]));
        outLayer.appendChild(line);
        for (const pt of [p1, p2]) {
          const dot = document.createElementNS(ns, "circle");
          dot.setAttribute("class", `outlier-2d-dot ${o.kind}`);
          dot.setAttribute("cx", String(pt[0]));
          dot.setAttribute("cy", String(pt[1]));
          dot.setAttribute("r", isFoc ? "7.5" : "5.8");
          outLayer.appendChild(dot);
        }
      }
      const hitLayer = svgEl.querySelector(".atom-hit-layer");
      if (hitLayer) svgEl.insertBefore(outLayer, hitLayer);
      else svgEl.appendChild(outLayer);
    }

    // Linked 2D Structural Audit Finding Highlight Overlay
    const oldAuditLayer = svgEl.querySelector(".audit-2d-layer");
    if (oldAuditLayer) oldAuditLayer.remove();

    if (state.showAuditHighlight3D && state.focusedFinding && det && Array.isArray(det.a2d)) {
      const f = state.focusedFinding;
      const n2d = Math.floor(det.a2d.length / 2);
      const map2d = av && Array.isArray(av.map2d) && av.map2d.length === n2d ? av.map2d : null;
      const serialTo2d = new Map();
      for (let i = 0; i < n2d; i++) {
        const ser = map2d ? map2d[i] : i + 1;
        if (ser > 0) serialTo2d.set(ser, [det.a2d[2 * i], det.a2d[2 * i + 1]]);
      }
      const ns = "http://www.w3.org/2000/svg";
      const auditLayer = document.createElementNS(ns, "g");
      auditLayer.setAttribute("class", "audit-2d-layer");
      const hlKind = f.hl_kind || "bond_gap";

      for (const [u, v] of f.bonds || []) {
        const p1 = serialTo2d.get(u);
        const p2 = serialTo2d.get(v);
        if (!p1 || !p2) continue;
        const ln = document.createElementNS(ns, "line");
        ln.setAttribute("class", `audit-2d-line ${hlKind}`);
        ln.setAttribute("x1", String(p1[0]));
        ln.setAttribute("y1", String(p1[1]));
        ln.setAttribute("x2", String(p2[0]));
        ln.setAttribute("y2", String(p2[1]));
        auditLayer.appendChild(ln);
      }
      for (const ser of f.atoms || []) {
        const pt = serialTo2d.get(ser);
        if (!pt) continue;
        const ring = document.createElementNS(ns, "circle");
        ring.setAttribute("class", `audit-2d-ring-outer ${hlKind}`);
        ring.setAttribute("cx", String(pt[0]));
        ring.setAttribute("cy", String(pt[1]));
        ring.setAttribute("r", "9.6");
        auditLayer.appendChild(ring);
      }
      const hitLayer = svgEl.querySelector(".atom-hit-layer");
      if (hitLayer) svgEl.insertBefore(auditLayer, hitLayer);
      else svgEl.appendChild(auditLayer);
    }
  }

  function renderAtomInspector() {
    const box = $("atom-inspector");
    if (!box) return;
    const sel = state.selectedAtomSerial;
    const selM = state.selectedMetalIdx;
    const pm = state.parsedMol;
    const av = getActiveView();
    const metals = (av && av.metals) || [];

    // Case A: Virtual coordinated metal or bound non-metal ion selected
    if (selM !== null && metals[selM]) {
      const m = metals[selM];
      const isPoly = Array.isArray(m.atoms) && m.atoms.length > 0;
      const isIon = isNonMetalVirtualIon(m);
      const donorHtml = m.coords
        .map((c) => {
          const [aSer, d, ionAtIdx] = c;
          const da = pm && pm.atoms[aSer];
          const lbl = da && da.pdb ? `${da.pdb.res}${da.pdb.seq}.${da.pdb.name}` : da ? da.elem : `Atom`;
          const ionAtLbl = isPoly && ionAtIdx != null && m.atoms[ionAtIdx] ? `${escapeHtml(m.atoms[ionAtIdx].name)} ` : "";
          return `<button class="atom-nbr-chip metal-chip" data-jump-atom="${aSer}" type="button" title="Jump to interacting CP atom #${aSer} in 2D &amp; 3D">${ionAtLbl}&middot;&middot;&middot; #${aSer} ${escapeHtml(lbl)} <b>${d.toFixed(2)}Å</b></button>`;
        })
        .join("");
      const atomDesc = isPoly
        ? `${m.atoms.length} atoms (${m.atoms.map((a) => a.name).join(", ")})`
        : `Atom ${m.name}`;

      box.innerHTML = `
        <div class="atom-insp-top">
          <div class="atom-insp-title">
            <span class="atom-serial-badge metal-badge">VIRTUAL ${escapeHtml(m.el)}</span>
            <span class="atom-pdb-label">Chain ${escapeHtml(m.chain)} &middot; ${escapeHtml(m.comp)} ${escapeHtml(m.seq)} &middot; ${escapeHtml(atomDesc)}${m.occ < 0.995 ? ` &middot; occ ${m.occ.toFixed(2)}` : ""}</span>
            <span class="badge badge-metal">Non-covalent virtual ion (not in 2D graph)</span>
            <span class="atom-coords">(${m.x.toFixed(2)}, ${m.y.toFixed(2)}, ${m.z.toFixed(2)}) &Aring;</span>
          </div>
          <div class="atom-insp-actions">
            <button id="btn-metal-center" class="btn-mini" type="button" title="Center 3D view near this virtual ion">Zoom</button>
            <button id="btn-atom-clear" class="btn-mini" type="button" title="Clear selection">&times; Clear</button>
          </div>
        </div>
        <div class="atom-nbrs-row">
          <span class="atom-nbr-label">${isIon ? "Interacting CP atoms" : "Coordinating donors"} (${m.coords.length}):</span>
          ${donorHtml}
        </div>
      `;

      for (const b of box.querySelectorAll("[data-jump-atom]")) {
        b.addEventListener("click", () => selectAtom(Number(b.dataset.jumpAtom), true));
      }
      const mcBtn = $("btn-metal-center");
      if (mcBtn) {
        mcBtn.addEventListener("click", () => {
          if (state.viewer) {
            state.viewer.center({ x: m.x, y: m.y, z: m.z });
            state.viewer.render();
          }
        });
      }
      const clrBtn = $("btn-atom-clear");
      if (clrBtn) clrBtn.addEventListener("click", () => clearAtomSelection());
      return;
    }

    if (!sel || !pm || !pm.atoms[sel]) {
      const hasAnyIon = metals.some((m) => isNonMetalVirtualIon(m));
      const hasAnyMet = metals.some((m) => !isNonMetalVirtualIon(m));
      const noun = hasAnyMet && hasAnyIon ? "metal/ion(s)" : hasAnyIon ? "ion(s)" : "metal ion(s)";
      const mHint = metals.length
        ? ` &middot; <b>${metals.length} clickable virtual ${noun}</b> shown in 3D: ${metals.map((m, idx) => `<button class="atom-nbr-chip metal-chip" data-jump-metal="${idx}" type="button" style="margin-left:3px">${escapeHtml(m.el)} (${escapeHtml(m.comp)}${escapeHtml(m.seq)})</button>`).join("")}`
        : "";
      box.innerHTML = `<span class="atom-inspector-hint">Click any atom in the 2D graph or 3D viewer to inspect its PDB residue, coordinates, bond lengths &amp; overlaps.${mHint}</span>`;
      for (const b of box.querySelectorAll("[data-jump-metal]")) {
        b.addEventListener("click", () => selectMetal(Number(b.dataset.jumpMetal), true));
      }
      return;
    }

    const atom = pm.atoms[sel];
    const chgStr = atom.charge > 0 ? `+${atom.charge > 1 ? atom.charge : ""}` : atom.charge < 0 ? `${atom.charge === -1 ? "-" : atom.charge}` : "";
    const ringSet = new Set((av && av.ring_atoms) || []);
    const inRing = ringSet.has(sel);
    const ovList = pm.overlaps[sel] || [];
    const nbrs = pm.adj[sel] || [];

    // Check if this covalent atom coordinates/interacts with any virtual metal or bound ion(s)
    const coordMetals = [];
    metals.forEach((m, mIdx) => {
      for (const c of m.coords) {
        const [aSer, d, ionAtIdx] = c;
        if (aSer === sel) {
          const ionAtName = Array.isArray(m.atoms) && ionAtIdx != null && m.atoms[ionAtIdx] ? m.atoms[ionAtIdx].name : null;
          coordMetals.push({ mIdx, m, d, ionAtName });
        }
      }
    });

    const pdbTxt = atom.pdb
      ? `Chain ${escapeHtml(atom.pdb.chain)} &middot; ${escapeHtml(atom.pdb.res)} ${escapeHtml(atom.pdb.seq)} &middot; Atom ${escapeHtml(atom.pdb.name)}${atom.pdb.occ < 0.995 ? ` &middot; occ ${atom.pdb.occ.toFixed(2)}` : ""}`
      : `SDF Serial #${atom.serial}`;

    const roleBadges = [
      inRing
        ? `<span class="badge badge-low">Macrocycle Ring</span>`
        : `<span class="badge badge-neutral">Exocyclic / Sidechain</span>`,
    ];
    if (ovList.length > 0) {
      roleBadges.push(`<span class="badge badge-warn">OVERLAP (${ovList.length})</span>`);
    }
    if (coordMetals.length > 0) {
      const hasIonHit = coordMetals.some((x) => isNonMetalVirtualIon(x.m));
      const hasMetHit = coordMetals.some((x) => !isNonMetalVirtualIon(x.m));
      roleBadges.push(`<span class="badge badge-metal">${hasMetHit && hasIonHit ? "Metal/Ion Contact" : hasIonHit ? "Ion Contact" : "Metal Donor"}</span>`);
    }

    const bondOrderSym = { 1: "–", 2: "=", 3: "≡", 4: "≈" };
    const nbrHtml = nbrs.length
      ? nbrs
          .map((e) => {
            const na = pm.atoms[e.to];
            const warn = Boolean(e.outlierKind);
            const sym = bondOrderSym[e.order] || "–";
            const lbl = na && na.pdb ? `${na.pdb.res}${na.pdb.seq}.${na.pdb.name}` : na ? na.elem : "";
            const titleTxt = e.isMetal
              ? `Metal coordination bond to #${e.to} (excluded from covalent outlier check)`
              : warn
              ? `Anomalous ${e.outlierKind} covalent bond to #${e.to} — click to jump`
              : `Click to jump to atom #${e.to}`;
            return `<button class="atom-nbr-chip ${warn ? "bond-warn" : ""}" data-jump-atom="${e.to}" type="button" title="${escapeHtml(titleTxt)}">${sym} #${e.to} ${escapeHtml(lbl)} <b>${e.dist.toFixed(2)}Å</b></button>`;
          })
          .join("")
      : `<span class="atom-inspector-hint">Unbonded (isolated atom)</span>`;

    const metHtml = coordMetals.length
      ? `<div class="atom-nbrs-row"><span class="atom-nbr-label">Virtual metal/ion contact:</span>${coordMetals
          .map(({ mIdx, m, d, ionAtName }) => `<button class="atom-nbr-chip metal-chip" data-jump-metal="${mIdx}" type="button">&middot;&middot;&middot; [Virtual] ${escapeHtml(m.el)} (${escapeHtml(m.comp)}${escapeHtml(m.seq)}${ionAtName ? `&middot;${escapeHtml(ionAtName)}` : ""}) <b>${d.toFixed(2)}Å</b></button>`)
          .join("")}</div>`
      : "";

    const ovHtml = ovList.length
      ? `<div class="atom-nbrs-row"><span class="atom-nbr-label">Close &lt;0.85Å:</span>${ovList
          .map((o) => {
            const oa = pm.atoms[o.to];
            const lbl = oa && oa.pdb ? `${oa.pdb.res}${oa.pdb.seq}.${oa.pdb.name}` : oa ? oa.elem : "";
            return `<button class="atom-nbr-chip ov-warn" data-jump-atom="${o.to}" type="button">#${o.to} ${escapeHtml(lbl)} <b>${o.dist.toFixed(2)}Å</b></button>`;
          })
          .join("")}</div>`
      : "";

    box.innerHTML = `
      <div class="atom-insp-top">
        <div class="atom-insp-title">
          <span class="atom-serial-badge">#${atom.serial} ${escapeHtml(atom.elem)}${escapeHtml(chgStr)}</span>
          <span class="atom-pdb-label">${pdbTxt}</span>
          ${roleBadges.join("")}
          <span class="atom-coords">(${atom.x.toFixed(2)}, ${atom.y.toFixed(2)}, ${atom.z.toFixed(2)}) &Aring;</span>
        </div>
        <div class="atom-insp-actions">
          <button id="btn-atom-center" class="btn-mini" type="button" title="Zoom 3D viewer near this atom">Zoom</button>
          <button id="btn-atom-clear" class="btn-mini" type="button" title="Clear atom selection">&times; Clear</button>
        </div>
      </div>
      <div class="atom-nbrs-row">
        <span class="atom-nbr-label">Bonded (${nbrs.length}):</span>
        ${nbrHtml}
      </div>
      ${metHtml}
      ${ovHtml}
    `;

    for (const b of box.querySelectorAll("[data-jump-atom]")) {
      b.addEventListener("click", () => selectAtom(Number(b.dataset.jumpAtom), true));
    }
    for (const b of box.querySelectorAll("[data-jump-metal]")) {
      b.addEventListener("click", () => selectMetal(Number(b.dataset.jumpMetal), true));
    }
    const cBtn = $("btn-atom-center");
    if (cBtn) {
      cBtn.addEventListener("click", () => {
        if (state.viewer && state.selectedAtomSerial) {
          state.viewer.zoomTo({ index: state.selectedAtomSerial - 1 }, 260);
          state.viewer.render();
        }
      });
    }
    const clrBtn = $("btn-atom-clear");
    if (clrBtn) {
      clrBtn.addEventListener("click", () => clearAtomSelection());
    }
  }

  function clearAtomSelection() {
    state.selectedAtomSerial = null;
    state.selectedMetalIdx = null;
    sync2DAtomHighlight();
    renderAtomInspector();
    if (state.viewer) apply3DStyle();
  }

  function selectAtom(serial3d, forceSelect = false) {
    if (!serial3d || !state.parsedMol || !state.parsedMol.atoms[serial3d]) return;
    if (!forceSelect && state.selectedAtomSerial === serial3d && state.selectedMetalIdx === null) {
      clearAtomSelection();
      return;
    }
    state.selectedMetalIdx = null;
    state.selectedAtomSerial = serial3d;
    sync2DAtomHighlight();
    renderAtomInspector();
    if (state.viewer) apply3DStyle();
  }

  function selectMetal(metalIdx, forceSelect = false) {
    const av = getActiveView();
    const metals = (av && av.metals) || [];
    if (metalIdx == null || !metals[metalIdx]) return;
    if (!forceSelect && state.selectedMetalIdx === metalIdx) {
      clearAtomSelection();
      return;
    }
    state.selectedAtomSerial = null;
    state.selectedMetalIdx = metalIdx;
    sync2DAtomHighlight();
    renderAtomInspector();
    if (state.viewer) apply3DStyle();
  }

  function formatOutlierAtom(atom) {
    if (!atom) return "?";
    if (atom.pdb) {
      return `#${atom.serial} ${atom.pdb.chain}:${atom.pdb.res}${atom.pdb.seq}.${atom.pdb.name}`;
    }
    return `#${atom.serial} ${atom.elem}`;
  }

  function focusBondOutlier(key) {
    const pm = state.parsedMol;
    if (!pm) return;
    const target = pm.bondOutliers.find((o) => o.key === key);
    if (!target) return;
    state.showBondOutliers3D = true;
    state.selectedOutlierKey = key;
    state.selectedMetalIdx = null;
    state.selectedAtomSerial = null;
    sync2DAtomHighlight();
    renderAtomInspector();
    renderBondOutliersPanel();
    if (state.viewer) {
      apply3DStyle();
      const zoomSet = new Set([target.u - 1, target.v - 1]);
      for (const e of pm.adj[target.u] || []) zoomSet.add(e.to - 1);
      for (const e of pm.adj[target.v] || []) zoomSet.add(e.to - 1);
      state.viewer.zoomTo({ index: [...zoomSet] }, 320);
      state.viewer.render();
    }
  }

  function renderBondOutliersPanel() {
    const btn = $("btn-bond-outliers-3d");
    const panel = $("bond-outliers-panel");
    const det = state.currentDetail;
    const inst = det && det.instances[state.currentInstIdx];
    const av = getActiveView();
    const pm = state.parsedMol;
    const outs = (pm && pm.bondOutliers) || [];
    const nOut = outs.length;
    const nLong = outs.filter((o) => o.kind === "long").length;
    const nShort = outs.filter((o) => o.kind === "short").length;
    const nMetalMol = (pm && pm.metalBondCount) || 0;
    const nVirtMet = ((av && av.metals) || []).reduce((acc, m) => acc + ((m.coords && m.coords.length) || 0), 0);

    if (btn) {
      btn.textContent = `Bond Outliers (${nOut})`;
      btn.classList.toggle("has-outliers", nOut > 0);
      btn.classList.toggle("active", state.showBondOutliers3D);
    }
    if (!panel) return;
    if (!state.showBondOutliers3D || !inst || !av || !pm) {
      panel.classList.add("hidden");
      panel.innerHTML = "";
      return;
    }
    panel.classList.remove("hidden");

    const chStr = (av.auth_chains || inst.auth_chains || []).join(", ");
    const modSuffix = av.nModels > 1 ? ` · Model ${av.modelNum}/${av.nModels}` : "";
    const copySuffix = av.nCopies > 1 ? ` · Copy ${av.copyIdx + 1}/${av.nCopies}` : "";
    const pdbLabel = `${inst.pdb_id} (Ch ${chStr}${copySuffix}${modSuffix})`;
    const parts = [];
    if (nLong > 0) parts.push(`${nLong} long`);
    if (nShort > 0) parts.push(`${nShort} short`);
    const summaryTxt = nOut > 0 ? parts.join(", ") : `0 of ${pm.totalCovalentBonds} covalent bonds`;
    const metExcl = [];
    if (nVirtMet > 0) metExcl.push(`${nVirtMet} virtual metal–donor`);
    if (nMetalMol > 0) metExcl.push(`${nMetalMol} MOL-block metal`);
    const metNote = metExcl.length ? ` &middot; excl. ${metExcl.join(" + ")} coordination` : "";

    const criteriaHtml = state.showOutlierCriteria
      ? `<div class="bond-outliers-criteria">
          <b>Read-only covalent bond diagnostic</b> (does not auto-edit records): evaluates every non-metal covalent bond in the active PDB's MOL block against element-pair &amp; bond-order reference windows (Cordero et al. / CSD Mogul medians) for both <b>short</b> and <b>long</b> outliers — e.g. <code>C–C</code> single 1.28–1.78 &Aring; (double 1.18–1.52, arom 1.22–1.58), <code>C–N</code> single 1.16–1.72 &Aring;, <code>C–O</code> single 1.12–1.68 / double 1.08–1.45 &Aring;, <code>N–N</code> single 1.25–1.65 &Aring;, <code>C–S</code> single 1.55–2.08 &Aring;, <code>S–S</code> 1.80–2.30 &Aring;, plus halogen/P/Se tables and covalent-radius fallback (<code>r1+r2−adj</code>, [&minus;0.25, +0.28] &Aring;). <b>Metal coordination excluded:</b> virtual metal ions (dashed lines) and metal-atom MOL bonds are never flagged as covalent outliers.
        </div>`
      : "";

    let bodyHtml = "";
    if (nOut === 0) {
      bodyHtml = `<div class="bond-outliers-clean">&#10003; Clean covalent geometry in ${escapeHtml(pdbLabel)}: all ${pm.totalCovalentBonds} covalent bonds fall within element-pair &amp; bond-order reference windows.</div>`;
    } else {
      const rowsHtml = outs
        .map((o) => {
          const au = pm.atoms[o.u];
          const av = pm.atoms[o.v];
          const isFoc = state.selectedOutlierKey === o.key;
          const sign = o.delta >= 0 ? "+" : "";
          return `
            <button class="outlier-row${isFoc ? " focused" : ""}" data-outlier-key="${o.key}" type="button" title="Click to zoom and focus this anomalous bond in 3D &amp; 2D">
              <span class="outlier-kind ${o.kind}">${o.kind.toUpperCase()}</span>
              <span class="outlier-atoms">${escapeHtml(formatOutlierAtom(au))} &ndash; ${escapeHtml(formatOutlierAtom(av))}</span>
              <span class="outlier-pair-type">${escapeHtml(o.pairLabel)}</span>
              <span class="outlier-dist ${o.kind}">${o.dist.toFixed(2)} &Aring;<span class="outlier-exp">(${o.min.toFixed(2)}–${o.max.toFixed(2)}, ${sign}${o.delta.toFixed(2)})</span></span>
            </button>
          `;
        })
        .join("");
      bodyHtml = `<div class="bond-outliers-list">${rowsHtml}</div>`;
    }

    panel.innerHTML = `
      <div class="bond-outliers-header">
        <div class="bond-outliers-title">
          <span>Anomalous Covalent Bonds &middot; ${escapeHtml(pdbLabel)}</span>
          <span class="bond-outliers-meta">(${summaryTxt}${metNote} &middot; read-only diagnostic)</span>
        </div>
        <div class="bond-outliers-actions">
          ${nOut > 0 && state.selectedOutlierKey ? `<button id="btn-outlier-reset-view" class="btn-mini" type="button" title="Zoom back to full molecule">Reset View</button>` : ""}
          <button id="btn-outlier-criteria" class="btn-mini${state.showOutlierCriteria ? " active" : ""}" type="button">${state.showOutlierCriteria ? "Hide Criteria" : "Criteria"}</button>
        </div>
      </div>
      ${criteriaHtml}
      ${bodyHtml}
    `;

    const critBtn = $("btn-outlier-criteria");
    if (critBtn) {
      critBtn.addEventListener("click", () => {
        state.showOutlierCriteria = !state.showOutlierCriteria;
        renderBondOutliersPanel();
      });
    }
    const rstBtn = $("btn-outlier-reset-view");
    if (rstBtn) {
      rstBtn.addEventListener("click", () => {
        state.selectedOutlierKey = null;
        sync2DAtomHighlight();
        renderBondOutliersPanel();
        if (state.viewer) {
          apply3DStyle();
          state.viewer.zoomTo();
          state.viewer.render();
        }
      });
    }
    for (const row of panel.querySelectorAll("[data-outlier-key]")) {
      row.addEventListener("click", () => focusBondOutlier(row.dataset.outlierKey));
    }
  }

  function apply3DStyle() {
    if (!state.viewer) return;
    const av = getActiveView();
    const ringIdx = ((av && av.ring_atoms) || []).map((s) => s - 1).filter((i) => i >= 0);
    // Compute overlap atom indices dynamically from the active copy+model parsedMol so model switching updates overlaps live!
    const overlapSet = new Set();
    if (state.parsedMol && Array.isArray(state.parsedMol.overlaps)) {
      for (let i = 1; i <= state.parsedMol.nat; i++) {
        if (state.parsedMol.overlaps[i] && state.parsedMol.overlaps[i].length > 0) {
          overlapSet.add(i - 1);
        }
      }
    }
    const overlapIdx = [...overlapSet];

    state.viewer.removeAllLabels();
    state.viewer.removeAllShapes();
    state.viewer.setStyle({}, {});
    const useRingHighlight = state.highlightRing3D && ringIdx.length > 0;
    const hasActiveOutliers =
      state.showBondOutliers3D &&
      state.parsedMol &&
      state.parsedMol.bondOutliers.length > 0;
    const hasFocusedOutlier = hasActiveOutliers && Boolean(state.selectedOutlierKey);
    const hasFocusedAudit =
      state.showAuditHighlight3D &&
      Boolean(state.focusedFinding) &&
      Boolean(state.parsedMol);
    // When Bond Outliers or Audit Highlight overlay is ON, soften background sticks so crowded atoms never hide the highlighted region
    const bgOp = (hasFocusedOutlier || hasFocusedAudit) ? 0.34 : hasActiveOutliers ? 0.50 : 0.72;
    const ringOp = (hasFocusedOutlier || hasFocusedAudit) ? 0.44 : hasActiveOutliers ? 0.62 : 1.0;
    const ringStickR = (hasActiveOutliers || hasFocusedAudit) ? 0.14 : (state.boldRing ? 0.30 : 0.25);

    if (useRingHighlight) {
      // Dim non-ring side chains so the macrocycle ring pops out unmistakably in 3D
      if (state.style3d === "sphere") {
        state.viewer.setStyle({}, { sphere: { scale: 0.72, opacity: hasActiveOutliers ? 0.32 : 0.55, colorscheme: "Jmol" } });
        state.viewer.setStyle({ index: ringIdx }, { sphere: { scale: 0.95, opacity: ringOp, color: "#f97316" } });
      } else if (state.style3d === "line") {
        state.viewer.setStyle({}, { line: { linewidth: 1.5, opacity: bgOp, colorscheme: "Jmol" } });
        state.viewer.setStyle({ index: ringIdx }, { stick: { radius: hasActiveOutliers ? 0.12 : 0.22, opacity: ringOp, color: "#f97316" } });
      } else if (state.style3d === "ballstick") {
        state.viewer.setStyle(
          {},
          {
            stick: { radius: 0.10, opacity: bgOp, colorscheme: "Jmol" },
            sphere: { scale: 0.22, opacity: bgOp, colorscheme: "Jmol" },
          }
        );
        state.viewer.setStyle(
          { index: ringIdx },
          {
            stick: { radius: ringStickR, opacity: ringOp, color: "#f97316" },
            sphere: { scale: hasActiveOutliers ? 0.24 : 0.34, opacity: ringOp, colorscheme: "Jmol" },
          }
        );
      } else {
        // Default Stick with bold orange macrocycle backbone + Jmol heteroatoms
        state.viewer.setStyle({}, { stick: { radius: hasActiveOutliers ? 0.09 : 0.11, opacity: bgOp, colorscheme: "Jmol" } });
        state.viewer.setStyle(
          { index: ringIdx },
          { stick: { radius: ringStickR, opacity: ringOp, color: "#f97316" } }
        );
      }
    } else {
      if (state.style3d === "stick") {
        state.viewer.setStyle({}, { stick: { radius: hasActiveOutliers ? 0.11 : 0.18, opacity: hasActiveOutliers ? bgOp : 1.0, colorscheme: "Jmol" } });
      } else if (state.style3d === "ballstick") {
        state.viewer.setStyle(
          {},
          {
            stick: { radius: 0.12, opacity: hasActiveOutliers ? bgOp : 1.0, colorscheme: "Jmol" },
            sphere: { scale: 0.28, opacity: hasActiveOutliers ? bgOp : 1.0, colorscheme: "Jmol" },
          }
        );
      } else if (state.style3d === "sphere") {
        state.viewer.setStyle({}, { sphere: { opacity: hasActiveOutliers ? 0.35 : 1.0, colorscheme: "Jmol" } });
      } else if (state.style3d === "line") {
        state.viewer.setStyle({}, { line: { linewidth: 2.2, opacity: hasActiveOutliers ? bgOp : 1.0, colorscheme: "Jmol" } });
      }
    }

    // Highlight overlapping duplicate atoms (<0.85 A) as bright red translucent spheres
    if (state.showOverlaps3D && overlapIdx.length > 0) {
      state.viewer.addStyle(
        { index: overlapIdx },
        { sphere: { radius: 0.52, color: "#ef4444", opacity: 0.85 } }
      );
    }

    // Highlight clicked/selected atom with bright cyan halo + floating 3D label
    if (state.selectedAtomSerial && state.parsedMol && state.parsedMol.atoms[state.selectedAtomSerial]) {
      const a = state.parsedMol.atoms[state.selectedAtomSerial];
      state.viewer.addStyle(
        { index: state.selectedAtomSerial - 1 },
        { sphere: { radius: 0.48, color: "#06b6d4", opacity: 0.85 } }
      );
      const lblTxt = a.pdb ? `#${a.serial} ${a.pdb.res}${a.pdb.seq}.${a.pdb.name}` : `#${a.serial} ${a.elem}`;
      state.viewer.addLabel(lblTxt, {
        position: { x: a.x, y: a.y, z: a.z },
        backgroundColor: "#0f172a",
        backgroundOpacity: 0.88,
        borderColor: "#06b6d4",
        borderThickness: 1.5,
        fontColor: "#67e8f9",
        fontSize: 12,
        inFront: true,
      });
    }

    // Render non-covalent coordinated virtual metal ion(s) and bound non-metal ion(s) (monoatomic & polyatomic)
    const metals = (av && av.metals) || [];
    if (state.showMetals3D && metals.length > 0 && state.parsedMol) {
      metals.forEach((m, mIdx) => {
        const isSel = state.selectedMetalIdx === mIdx;
        const baseCol = METAL_COLORS[m.el] || "#d946ef";
        const drawCol = isSel ? "#06b6d4" : baseCol;
        const isPoly = Array.isArray(m.atoms) && m.atoms.length > 0;

        if (isPoly) {
          // Polyatomic virtual ion (e.g., SO4, PO4, FMT, ACT, AZI): ball-and-stick atoms + internal covalent bonds
          for (const ia of m.atoms) {
            const aCol = isSel ? "#06b6d4" : (ION_ATOM_COLORS[ia.el] || baseCol);
            const isCenter = ia.el === "S" || ia.el === "P" || ia.el === "B";
            state.viewer.addSphere({
              center: { x: ia.x, y: ia.y, z: ia.z },
              radius: isSel ? (isCenter ? 0.56 : 0.44) : (isCenter ? 0.46 : 0.35),
              color: aCol,
              opacity: isSel ? 0.98 : 0.92,
              clickable: true,
              callback: () => selectMetal(mIdx),
            });
          }
          for (const [bi, bj] of (m.bonds || [])) {
            const a1 = m.atoms[bi];
            const a2 = m.atoms[bj];
            if (!a1 || !a2) continue;
            state.viewer.addCylinder({
              start: { x: a1.x, y: a1.y, z: a1.z },
              end: { x: a2.x, y: a2.y, z: a2.z },
              radius: isSel ? 0.16 : 0.13,
              fromCap: 1,
              toCap: 1,
              color: isSel ? "#06b6d4" : "#e2e8f0",
              opacity: 0.94,
            });
          }
        } else {
          // Monoatomic virtual ion (metal or halide anion)
          state.viewer.addSphere({
            center: { x: m.x, y: m.y, z: m.z },
            radius: isSel ? 0.78 : 0.62,
            color: drawCol,
            opacity: isSel ? 0.96 : 0.85,
            clickable: true,
            callback: () => selectMetal(mIdx),
          });
        }

        for (const c of (m.coords || [])) {
          const [aSer, , ionAtIdx] = c;
          const da = state.parsedMol.atoms[aSer];
          if (!da) continue;
          const startPt =
            isPoly && ionAtIdx != null && m.atoms[ionAtIdx]
              ? { x: m.atoms[ionAtIdx].x, y: m.atoms[ionAtIdx].y, z: m.atoms[ionAtIdx].z }
              : { x: m.x, y: m.y, z: m.z };
          state.viewer.addCylinder({
            start: startPt,
            end: { x: da.x, y: da.y, z: da.z },
            radius: isSel ? 0.075 : 0.055,
            dashed: true,
            dashLength: 0.16,
            gapLength: 0.12,
            color: drawCol,
            opacity: 0.9,
          });
        }
        state.viewer.addLabel(`${m.el} (virtual)`, {
          position: { x: m.x, y: m.y, z: m.z },
          backgroundColor: "#1e1b4b",
          backgroundOpacity: 0.88,
          borderColor: drawCol,
          borderThickness: isSel ? 2.0 : 1.2,
          fontColor: isSel ? "#67e8f9" : "#f5d0fe",
          fontSize: 11,
          inFront: true,
        });
      });
    }

    // Highlight candidate crystallographic symmetry-link anchors (amber) & severed receptor-link anchors (magenta) in 3D
    if (av && state.parsedMol) {
      const symAnchors = av.symm_anchor_atoms || [];
      for (const ser of symAnchors) {
        const a = state.parsedMol.atoms[ser];
        if (!a) continue;
        state.viewer.addSphere({
          center: { x: a.x, y: a.y, z: a.z },
          radius: 0.56,
          color: "#f59e0b",
          opacity: 0.72,
          clickable: true,
          callback: () => selectAtom(ser),
        });
        const lbl = a.pdb ? `Sym-link ${a.pdb.res}${a.pdb.seq}.${a.pdb.name}` : `Sym-link #${ser}`;
        state.viewer.addLabel(lbl, {
          position: { x: a.x, y: a.y, z: a.z },
          backgroundColor: "#451a03",
          backgroundOpacity: 0.9,
          borderColor: "#f59e0b",
          borderThickness: 1.4,
          fontColor: "#fde68a",
          fontSize: 10.5,
          inFront: true,
        });
      }
      const recAnchors = av.receptor_anchor_atoms || [];
      for (const ser of recAnchors) {
        const a = state.parsedMol.atoms[ser];
        if (!a) continue;
        state.viewer.addSphere({
          center: { x: a.x, y: a.y, z: a.z },
          radius: 0.54,
          color: "#d946ef",
          opacity: 0.72,
          clickable: true,
          callback: () => selectAtom(ser),
        });
        const lbl = a.pdb ? `Receptor link ${a.pdb.res}${a.pdb.seq}.${a.pdb.name}` : `Receptor link #${ser}`;
        state.viewer.addLabel(lbl, {
          position: { x: a.x, y: a.y, z: a.z },
          backgroundColor: "#3b0764",
          backgroundOpacity: 0.9,
          borderColor: "#d946ef",
          borderThickness: 1.4,
          fontColor: "#f5d0fe",
          fontSize: 10.5,
          inFront: true,
        });
      }
    }

    // Highlight anomalous covalent bonds (short & long) with unmistakable end-to-end thick continuous
    // cylinders + outer glow sheath + clean endpoint caps + midpoint length labels
    if (hasActiveOutliers) {
      const outs = state.parsedMol.bondOutliers;
      const pm = state.parsedMol;
      const MAX_AUTO_LABELS = 15;
      outs.forEach((o, oIdx) => {
        const au = pm.atoms[o.u];
        const av = pm.atoms[o.v];
        if (!au || !av) return;
        const isFoc = state.selectedOutlierKey === o.key;
        const isLong = o.kind === "long";
        const coreCol = isFoc ? "#fff34f" : (isLong ? "#ff1e56" : "#e879f9");
        const glowCol = isFoc ? (isLong ? "#ff1e56" : "#d946ef") : (isLong ? "#ff4d6d" : "#f0abfc");
        const coreR = isFoc ? 0.40 : 0.34;
        const glowR = isFoc ? 0.62 : 0.54;

        // 1. Thick opaque continuous core cylinder along the exact bond segment (au -> av)
        state.viewer.addCylinder({
          start: { x: au.x, y: au.y, z: au.z },
          end: { x: av.x, y: av.y, z: av.z },
          radius: coreR,
          fromCap: 1,
          toCap: 1,
          color: coreCol,
          opacity: 1.0,
          clickable: true,
          callback: () => focusBondOutlier(o.key),
        });
        // 2. Continuous translucent outer glow sheath along the entire bond segment
        state.viewer.addCylinder({
          start: { x: au.x, y: au.y, z: au.z },
          end: { x: av.x, y: av.y, z: av.z },
          radius: glowR,
          fromCap: 1,
          toCap: 1,
          color: glowCol,
          opacity: isFoc ? 0.44 : 0.34,
        });
        // 3. Clean matching joint spheres at the two endpoints so the bond reads as one continuous highlighted rod
        state.viewer.addSphere({
          center: { x: au.x, y: au.y, z: au.z },
          radius: coreR * 1.12,
          color: coreCol,
          opacity: 1.0,
        });
        state.viewer.addSphere({
          center: { x: av.x, y: av.y, z: av.z },
          radius: coreR * 1.12,
          color: coreCol,
          opacity: 1.0,
        });

        if (isFoc || oIdx < MAX_AUTO_LABELS) {
          const mx = (au.x + av.x) / 2;
          const my = (au.y + av.y) / 2;
          const mz = (au.z + av.z) / 2;
          const lbl = isFoc
            ? `★ ${o.dist.toFixed(2)} Å (${o.kind.toUpperCase()})`
            : `${o.dist.toFixed(2)} Å (${o.kind})`;
          state.viewer.addLabel(lbl, {
            position: { x: mx, y: my, z: mz },
            screenOffset: { x: 14, y: -24 },
            backgroundColor: isFoc ? "#18181b" : (isLong ? "#4c0519" : "#3b0764"),
            backgroundOpacity: 0.92,
            borderColor: coreCol,
            borderThickness: isFoc ? 2.4 : 1.5,
            fontColor: isFoc ? "#fef08a" : (isLong ? "#fecdd3" : "#f5d0fe"),
            fontSize: isFoc ? 13 : 11.5,
            inFront: true,
          });
        }
      });
    }

    // Render Linked 3D Highlight for Focused Structural Audit Finding (color-matched to .audit-legend)
    if (hasFocusedAudit) {
      const f = state.focusedFinding;
      const pm = state.parsedMol;
      const hlKind = f.hl_kind || "bond_gap";
      const PALETTE = {
        bond_gap:     { core: "#fff34f", glow: "#ff1e56", bg: "#4c0519", fg: "#fef08a", dashed: false },
        bond_outlier: { core: "#fff34f", glow: "#ff1e56", bg: "#4c0519", fg: "#fef08a", dashed: false },
        clash:        { core: "#ff5722", glow: "#fb923c", bg: "#431407", fg: "#ffedd5", dashed: true  },
        chirality:    { core: "#c084fc", glow: "#9333ea", bg: "#3b0764", fg: "#f3e8ff", dashed: false },
        distortion:   { core: "#c084fc", glow: "#9333ea", bg: "#3b0764", fg: "#f3e8ff", dashed: false },
        missing_occ:  { core: "#facc15", glow: "#ca8a04", bg: "#422006", fg: "#fef9c3", dashed: false },
        metadata:     { core: "#38bdf8", glow: "#0284c7", bg: "#082f49", fg: "#e0f2fe", dashed: true  },
      };
      const pal = PALETTE[hlKind] || PALETTE.bond_gap;

      for (const [u, v] of f.bonds || []) {
        const au = pm.atoms[u];
        const avAt = pm.atoms[v];
        if (!au || !avAt) continue;
        state.viewer.addCylinder({
          start: { x: au.x, y: au.y, z: au.z },
          end: { x: avAt.x, y: avAt.y, z: avAt.z },
          radius: pal.dashed ? 0.24 : 0.36,
          dashed: pal.dashed,
          dashLength: 0.22,
          gapLength: 0.14,
          fromCap: 1,
          toCap: 1,
          color: pal.core,
          opacity: 1.0,
        });
        state.viewer.addCylinder({
          start: { x: au.x, y: au.y, z: au.z },
          end: { x: avAt.x, y: avAt.y, z: avAt.z },
          radius: 0.56,
          fromCap: 1,
          toCap: 1,
          color: pal.glow,
          opacity: 0.34,
        });
      }

      const validAtoms = [];
      for (const ser of f.atoms || []) {
        const aObj = pm.atoms[ser];
        if (!aObj) continue;
        validAtoms.push(aObj);
        state.viewer.addSphere({
          center: { x: aObj.x, y: aObj.y, z: aObj.z },
          radius: (f.atoms.length > 8) ? 0.42 : 0.52,
          color: pal.core,
          opacity: 0.92,
        });
      }

      if (validAtoms.length > 0) {
        let cx = 0, cy = 0, cz = 0;
        for (const aObj of validAtoms) {
          cx += aObj.x; cy += aObj.y; cz += aObj.z;
        }
        cx /= validAtoms.length; cy /= validAtoms.length; cz /= validAtoms.length;
        const rMeta = (state.structuralAudit && state.structuralAudit.summary && state.structuralAudit.summary.reason_meta) || {};
        const rShort = (rMeta[f.reason] && rMeta[f.reason].label) || f.reason;
        state.viewer.addLabel(`★ ${f.region} · ${rShort}`, {
          position: { x: cx, y: cy, z: cz },
          screenOffset: { x: 14, y: -26 },
          backgroundColor: pal.bg,
          backgroundOpacity: 0.94,
          borderColor: pal.core,
          borderThickness: 2.2,
          fontColor: pal.fg,
          fontSize: 12,
          inFront: true,
        });
      }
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

  const PARTNER_META = {
    protein: { label: "Protein", cls: "badge-blue", rule: "non-self polypeptide >=50 residues & >256 heavy atoms, heavy-atom distance <=5.0 A" },
    dna: { label: "DNA", cls: "badge-dna", rule: "non-self DNA polymer >=2 nt, >=3 heavy-atom contact pairs <=4.5 A across >=2 CP atoms (non-covalent)" },
    rna: { label: "RNA", cls: "badge-rna", rule: "non-self RNA polymer >=2 nt, >=3 heavy-atom contact pairs <=4.5 A across >=2 CP atoms (non-covalent)" },
  };

  function formatPartnersShort(bpList, isCov) {
    const bp = Array.isArray(bpList) ? bpList : [];
    const parts = [];
    if (isCov) parts.push("Cov-Protein");
    for (const p of bp) {
      if (p === "protein" && isCov) continue;
      parts.push((PARTNER_META[p] && PARTNER_META[p].label) || p);
    }
    return parts.length ? parts.join("+") : "Unbound";
  }

  function renderCopyContextHtml(av) {
    const bp = Array.isArray(av.binding_partners) ? av.binding_partners : (av.has_receptor ? ["protein"] : []);
    const pchains = av.partner_chains || {};
    const isCov = Boolean(av.covalent_to_receptor);
    const copyCh = (av.auth_chains || []).join(", ");

    if (!isCov && bp.length === 0) {
      return `<span class="badge badge-neutral" title="Displayed AU copy Ch ${escapeHtml(copyCh)} has no direct heavy-atom contacts with non-self Protein (<=5.0 A), DNA, or RNA (<=4.5 A) polymers in the asymmetric unit">Unbound / standalone</span>`;
    }

    const badges = [];
    if (isCov) {
      const chTxt = pchains.protein && pchains.protein.length ? ` (Ch ${pchains.protein.join(", ")})` : "";
      badges.push(`<span class="badge badge-low" title="Displayed AU copy Ch ${escapeHtml(copyCh)} has an explicit covalent attachment to large receptor protein${escapeHtml(chTxt)}">Covalent to Protein${escapeHtml(chTxt)}</span>`);
    }
    for (const p of bp) {
      if (p === "protein" && isCov) continue;
      const pm = PARTNER_META[p] || { label: p, cls: "badge-blue", rule: "" };
      const chList = pchains[p] || [];
      const chPreview = chList.length > 4 ? `${chList.slice(0, 3).join(", ")}…(+${chList.length - 3})` : chList.join(", ");
      const chTxt = chPreview ? ` (Ch ${chPreview})` : "";
      const fullCh = chList.length ? ` chain(s) ${chList.join(", ")}` : "";
      const title = `Displayed AU copy Ch ${copyCh} directly contacts ${pm.label}${fullCh}: ${pm.rule}`;
      badges.push(`<span class="badge ${pm.cls}" title="${escapeHtml(title)}">Bound to ${pm.label}${escapeHtml(chTxt)}</span>`);
    }
    return `<span class="ctx-badges-wrap">${badges.join("")}</span>`;
  }

  function renderPdbContextHtml(inst) {
    const isCov = Boolean(inst.covalent_to_receptor);
    const bp = Array.isArray(inst.pdb_binding_partners)
      ? inst.pdb_binding_partners
      : (Array.isArray(inst.binding_partners) ? inst.binding_partners : (inst.has_receptor ? ["protein"] : []));
    const varies = Array.isArray(inst.pdb_binding_partners);
    const pchains = inst.partner_chains || {};

    if (!isCov && bp.length === 0) {
      return `<span class="badge badge-neutral" title="No direct heavy-atom contacts with non-self Protein, DNA, or RNA polymers in the asymmetric unit">Unbound</span>`;
    }
    const badges = [];
    if (isCov) {
      badges.push(`<span class="badge badge-low" title="Covalent attachment to large receptor protein">Covalent</span>`);
    }
    for (const p of bp) {
      if (p === "protein" && isCov) continue;
      const pm = PARTNER_META[p] || { label: p, cls: "badge-blue", rule: "" };
      const chList = pchains[p] || [];
      const chNote = chList.length ? ` (default copy contacts Ch ${chList.join(", ")})` : "";
      badges.push(`<span class="badge ${pm.cls}" title="${escapeHtml(`${pm.label}-bound${chNote}: ${pm.rule}`)}">${pm.label}</span>`);
    }
    if (varies && Array.isArray(inst.copies_meta)) {
      const summary = inst.copies_meta
        .map((cm) => `Ch ${(cm.ch || []).join(",")}: ${formatPartnersShort(cm.bp, isCov)}`)
        .join("; ");
      badges.push(`<span class="ctx-copy-varies" title="Binding context differs across AU copies in this PDB — ${escapeHtml(summary)}">(varies by copy)</span>`);
    }
    return `<span class="ctx-badges-wrap">${badges.join("")}</span>`;
  }

  function renderGroupTargetBadgesHtml(item, det) {
    if (!item) return "";
    const insts = det && Array.isArray(det.instances) ? det.instances : [];
    const nTot = insts.length;
    let nProt = 0, nDna = 0, nRna = 0, nUnb = 0, nCov = 0;
    for (const inst of insts) {
      const bp = Array.isArray(inst.pdb_binding_partners)
        ? inst.pdb_binding_partners
        : (Array.isArray(inst.binding_partners) ? inst.binding_partners : (inst.has_receptor ? ["protein"] : []));
      if (inst.covalent_to_receptor) nCov += 1;
      if (bp.includes("protein") || inst.covalent_to_receptor) nProt += 1;
      if (bp.includes("dna")) nDna += 1;
      if (bp.includes("rna")) nRna += 1;
      if (inst.pdb_has_unbound_copy || (!inst.covalent_to_receptor && bp.length === 0)) nUnb += 1;
    }
    const cntStr = (n) => (nTot > 1 && n > 0 ? ` (${n}/${nTot} PDBs)` : "");
    const parts = [];
    if (item.cov === 1) {
      parts.push(`<span class="badge badge-low" title="Group-level summary across all PDBs in this 2D graph: ${nCov}/${nTot} PDBs covalently attached to receptor protein">Group: Covalent-Protein${cntStr(nCov)}</span>`);
    } else if (item.bp === 1) {
      parts.push(`<span class="badge badge-blue" title="Group-level summary across all PDBs in this 2D graph: ${nProt}/${nTot} PDBs have at least one Protein-bound AU copy (qualifies for Protein-Bound filter)">Group: Protein-bound${cntStr(nProt)}</span>`);
    }
    if (item.bd === 1) {
      parts.push(`<span class="badge badge-dna" title="Group-level summary across all PDBs in this 2D graph: ${nDna}/${nTot} PDBs have at least one non-covalent DNA-bound AU copy (<=4.5 A)">Group: DNA-bound${cntStr(nDna)}</span>`);
    }
    if (item.br === 1) {
      parts.push(`<span class="badge badge-rna" title="Group-level summary across all PDBs in this 2D graph: ${nRna}/${nTot} PDBs have at least one non-covalent RNA-bound AU copy (<=4.5 A)">Group: RNA-bound${cntStr(nRna)}</span>`);
    }
    if (item.u === 1 && parts.length === 0) {
      parts.push(`<span class="badge badge-neutral" title="Group-level summary: all deposited copies in this 2D graph are unbound / standalone in the asymmetric unit">Group: Unbound</span>`);
    } else if (item.u === 1 && parts.length > 0) {
      parts.push(`<span class="badge badge-neutral" title="Group-level summary: ${nUnb}/${nTot} PDBs in this 2D graph also include an unbound / standalone structure or AU copy">+Unbound${cntStr(nUnb)}</span>`);
    }
    return parts.join("");
  }

  function getTrainingFlag(inst, copyIdx, modelNum) {
    if (!inst || !inst.training_flags) return null;
    const key = `${copyIdx}:${modelNum || "1"}`;
    return inst.training_flags[key] || null;
  }

  function populateCopySelector(inst, activeCopyIdx) {
    const sel = $("copy-select");
    if (!sel) return;
    sel.innerHTML = "";
    const nCopies = inst.n_copies || 1;
    const nModels = inst.n_models || 1;
    const defIdx = inst.default_copy_idx ?? 0;
    const copiesVaryCtx = Array.isArray(inst.pdb_binding_partners);
    if (nCopies > 1 && Array.isArray(inst.copies_meta) && inst.copies_meta.length === nCopies) {
      inst.copies_meta.forEach((cm, ci) => {
        const opt = document.createElement("option");
        opt.value = String(ci);
        const chStr = (cm.ch || []).join(",");
        const tags = [];
        if (ci === defIdx || cm.def) tags.push("default");
        const tf = nModels === 1 ? getTrainingFlag(inst, ci, "1") : null;
        if (tf && tf.label) tags.push(tf.label);
        if (copiesVaryCtx && Array.isArray(cm.bp)) {
          tags.push(formatPartnersShort(cm.bp, Boolean(inst.covalent_to_receptor)));
        }
        if (cm.met && cm.met.length) tags.push(`+${cm.met.join(",")}`);
        if (cm.mbl != null) tags.push(`max ${Number(cm.mbl).toFixed(2)}Å`);
        if (cm.no > 0) tags.push(`${cm.no} outlier${cm.no > 1 ? "s" : ""}`);
        if (cm.ov > 0) tags.push(`${cm.ov} overlap${cm.ov > 1 ? "s" : ""}`);
        opt.textContent = `Copy ${ci + 1}/${nCopies}: Ch ${chStr}${tags.length ? ` (${tags.join(", ")})` : ""}`;
        sel.appendChild(opt);
      });
      sel.disabled = false;
      sel.value = String(activeCopyIdx);
    } else {
      const dispCh = (inst.displayed_chains || inst.auth_chains || []).join(",");
      const opt = document.createElement("option");
      opt.value = "0";
      opt.textContent = `Ch ${dispCh || "—"} (1/1)`;
      sel.appendChild(opt);
      sel.disabled = true;
      sel.value = "0";
    }
  }

  function populateModelSelector(inst, copyIdx, activeModelIdx) {
    const sel = $("model-select");
    const prevBtn = $("btn-model-prev");
    const nextBtn = $("btn-model-next");
    if (!sel) return;
    sel.innerHTML = "";
    const nModels = inst.n_models || 1;
    const modelNums = Array.isArray(inst.model_nums) && inst.model_nums.length === nModels
      ? inst.model_nums
      : Array.from({ length: nModels }, (_, i) => String(i + 1));
    const missSum = inst.missing_model_summary || {};

    modelNums.forEach((mn, mi) => {
      const opt = document.createElement("option");
      opt.value = String(mi);
      const notes = [];
      const tf = getTrainingFlag(inst, copyIdx, mn);
      if (tf) {
        if (tf.nmr_ave_label && tf.label) notes.push(`${tf.nmr_ave_label} · ${tf.label}`);
        else if (tf.label) notes.push(tf.label);
      }
      const missCnt = missSum[`${copyIdx}:${mn}`];
      if (missCnt) notes.push(`missing ${missCnt} atoms`);
      const suffix = notes.length ? ` (${notes.join(", ")})` : "";
      opt.textContent = nModels > 1 ? `Model ${mn} / ${nModels}${suffix}` : `Model ${mn} / 1${suffix}`;
      sel.appendChild(opt);
    });
    sel.disabled = nModels <= 1;
    sel.value = String(Math.max(0, Math.min(nModels - 1, activeModelIdx)));
    if (prevBtn) {
      prevBtn.classList.toggle("hidden", nModels <= 1);
      prevBtn.disabled = nModels <= 1 || activeModelIdx <= 0;
    }
    if (nextBtn) {
      nextBtn.classList.toggle("hidden", nModels <= 1);
      nextBtn.disabled = nModels <= 1 || activeModelIdx >= nModels - 1;
    }
  }

  function syncModelStepButtons(inst, activeModelIdx) {
    const nModels = inst.n_models || 1;
    const prevBtn = $("btn-model-prev");
    const nextBtn = $("btn-model-next");
    if (prevBtn) prevBtn.disabled = nModels <= 1 || activeModelIdx <= 0;
    if (nextBtn) nextBtn.disabled = nModels <= 1 || activeModelIdx >= nModels - 1;
  }

  function findingAppliesToActiveConformer(f, instIdx, copyIdx, modelNum, nModels) {
    if (!f) return false;
    if (f.inst_idx !== instIdx || f.copy_idx !== copyIdx) return false;
    if (f.n_models_hit >= nModels) return true;
    if (f.focus_model === modelNum) return true;
    if (Array.isArray(f.models) && f.models.includes(modelNum)) return true;
    return false;
  }

  function renderAuditFindingsPanel() {
    const panel = $("audit-findings-panel");
    const det = state.currentDetail;
    const auditBtn = $("btn-audit-3d");
    if (!panel || !det) return;

    const allFindings = (state.structuralAudit && state.structuralAudit.by_gid && state.structuralAudit.by_gid[det.id]) || [];
    if (auditBtn) {
      auditBtn.textContent = allFindings.length > 0 ? `Audit (${allFindings.length})` : "Audit";
      auditBtn.classList.toggle("active", state.showAuditHighlight3D && Boolean(state.focusedFinding));
      auditBtn.disabled = allFindings.length === 0;
    }

    if (allFindings.length === 0) {
      panel.classList.add("hidden");
      panel.innerHTML = "";
      return;
    }

    panel.classList.remove("hidden");
    const av = getActiveView();
    const curInstIdx = state.currentInstIdx;
    const curCopyIdx = av ? av.copyIdx : 0;
    const curModelNum = av ? av.modelNum : "1";
    const curNModels = av ? av.nModels : 1;

    const nNew = allFindings.filter((f) => f.status === "new").length;
    const nEx = allFindings.length - nNew;
    const activeConfFindings = allFindings.filter((f) =>
      findingAppliesToActiveConformer(f, curInstIdx, curCopyIdx, curModelNum, curNModels)
    );

    let shown = allFindings;
    if (state.modalAuditFilter === "new") {
      shown = allFindings.filter((f) => f.status === "new");
    } else if (state.modalAuditFilter === "active_conf") {
      shown = activeConfFindings;
    }

    const rMeta = (state.structuralAudit && state.structuralAudit.summary && state.structuralAudit.summary.reason_meta) || {};
    const evMeta = (state.structuralAudit && state.structuralAudit.summary && state.structuralAudit.summary.evidence_meta) || {};

    const curIdxInAll = state.focusedFinding
      ? allFindings.findIndex((f) => f.fid === state.focusedFinding.fid)
      : -1;

    const rowsHtml = shown.length === 0
      ? `<div class="bond-outliers-clean">No findings in this sub-filter (${escapeHtml(state.modalAuditFilter)}). Switch filter tab above to view all ${allFindings.length} finding(s) on ${escapeHtml(det.id)}.</div>`
      : shown
          .map((f) => {
            const isFoc = Boolean(state.focusedFinding && state.focusedFinding.fid === f.fid);
            const rLabel = (rMeta[f.reason] && rMeta[f.reason].label) || f.reason;
            const statusBadge = f.status === "new"
              ? `<span class="af-status-new">NEWLY SUSPECTED</span>`
              : `<span class="af-status-existing" title="${escapeHtml(f.existing_note || "Covered by existing annotation")}">EXISTING ANNOT</span>`;
            const chStr = (f.chains || []).join(",");
            const copyPart = f.n_copies > 1 ? `Copy ${f.copy_idx + 1}/${f.n_copies} (Ch ${chStr})` : `Ch ${chStr}`;
            const modPart = f.n_models > 1
              ? (f.n_models_hit === f.n_models
                  ? `All ${f.n_models} models (focus M${f.focus_model})`
                  : `${f.n_models_hit}/${f.n_models} models (focus M${f.focus_model})`)
              : `Model 1`;
            const evPills = (f.ev_tags || [])
              .map((et) => `<span class="af-ev-pill" title="${escapeHtml(evMeta[et] || et)}">${escapeHtml(evMeta[et] || et)}</span>`)
              .join("");
            const modelChips =
              f.n_models > 1 && Array.isArray(f.models) && f.models.length > 1
                ? f.models
                    .filter((m) => m !== "...")
                    .slice(0, 6)
                    .map((mn) => `<button class="af-model-chip" data-fid="${escapeHtml(f.fid)}" data-mnum="${escapeHtml(mn)}" type="button" title="Jump directly to Model ${escapeHtml(mn)}">M${escapeHtml(mn)}</button>`)
                    .join("")
                : "";
            const exNoteHtml = f.existing_note
              ? `<div style="color:#93c5fd;font-size:0.69rem;margin-top:2px"><b>Prior annotation:</b> ${escapeHtml(f.existing_note)}</div>`
              : "";
            return `
              <div class="audit-finding-card sev-${escapeHtml(f.severity)}${isFoc ? " focused" : ""}" data-fid="${escapeHtml(f.fid)}">
                <div class="af-header">
                  <div class="af-badges">
                    ${statusBadge}
                    <span class="af-sev ${escapeHtml(f.severity)}">${escapeHtml(f.severity)}</span>
                    <b>${escapeHtml(rLabel)}</b>
                  </div>
                  <span class="af-scope">${escapeHtml(f.pdb)} &middot; ${escapeHtml(copyPart)} &middot; ${escapeHtml(modPart)}</span>
                </div>
                <div class="af-region">Target: ${escapeHtml(f.region)}</div>
                <div class="af-summary">${escapeHtml(f.summary)}</div>
                ${exNoteHtml}
                <div class="af-ev-row">
                  <span><b>Evidence:</b></span>
                  ${evPills}
                  <span>${escapeHtml(f.ev_text)}</span>
                  ${modelChips}
                </div>
              </div>
            `;
          })
          .join("");

    panel.innerHTML = `
      <div class="audit-panel-top">
        <div class="audit-panel-title">
          <span>Structural Review Findings (${allFindings.length}: <b>${nNew} new</b>, ${nEx} existing)</span>
          <button class="mini-chip ${state.modalAuditFilter === "all" ? "active" : ""}" data-mafilter="all" type="button">All (${allFindings.length})</button>
          <button class="mini-chip ${state.modalAuditFilter === "new" ? "active" : ""}" data-mafilter="new" type="button">Newly Suspected (${nNew})</button>
          <button class="mini-chip ${state.modalAuditFilter === "active_conf" ? "active" : ""}" data-mafilter="active_conf" type="button">Active Conformer (${activeConfFindings.length})</button>
        </div>
        <div class="audit-panel-nav">
          <button id="btn-modal-finding-prev" class="btn-mini" type="button" title="Previous finding (Shortcut: [)">&lsaquo; Prev Finding</button>
          <span style="font-family:'JetBrains Mono',monospace;font-size:0.71rem;color:var(--text-muted)">${curIdxInAll >= 0 ? `${curIdxInAll + 1}/${allFindings.length}` : "click finding"}</span>
          <button id="btn-modal-finding-next" class="btn-mini" type="button" title="Next finding (Shortcut: ])">Next Finding &rsaquo;</button>
          ${state.focusedFinding ? `<button id="btn-modal-finding-clear" class="btn-mini" type="button">Clear Highlight</button>` : ""}
        </div>
      </div>
      <div class="audit-legend" aria-label="2D and 3D Highlight Legend">
        <span class="audit-legend-title">2D + 3D Legend:</span>
        <span class="legend-item"><span class="legend-swatch sw-bond-gap"></span>Bond Gap / Outlier</span>
        <span class="legend-item"><span class="legend-swatch sw-clash"></span>Steric Clash / Overlap (dashed)</span>
        <span class="legend-item"><span class="legend-swatch sw-chirality"></span>Chirality / Angle / Twisted &omega;</span>
        <span class="legend-item"><span class="legend-swatch sw-missing"></span>Truncated / Zero-Occ Region</span>
        <span class="legend-item"><span class="legend-swatch sw-meta"></span>Missing _struct_conn</span>
      </div>
      <div class="audit-findings-list">${rowsHtml}</div>
    `;

    for (const mb of panel.querySelectorAll("[data-mafilter]")) {
      mb.addEventListener("click", () => {
        state.modalAuditFilter = mb.dataset.mafilter;
        renderAuditFindingsPanel();
      });
    }
    for (const card of panel.querySelectorAll(".audit-finding-card")) {
      card.addEventListener("click", (e) => {
        if (e.target.closest(".af-model-chip")) return;
        const fid = card.dataset.fid;
        const fObj = allFindings.find((x) => x.fid === fid);
        if (fObj) navigateToFinding(fObj);
      });
    }
    for (const mc of panel.querySelectorAll(".af-model-chip")) {
      mc.addEventListener("click", (e) => {
        e.stopPropagation();
        const fid = mc.dataset.fid;
        const mnum = mc.dataset.mnum;
        const fObj = allFindings.find((x) => x.fid === fid);
        if (fObj) navigateToFinding({ ...fObj, focus_model: mnum });
      });
    }
    const prevFBtn = $("btn-modal-finding-prev");
    const nextFBtn = $("btn-modal-finding-next");
    if (prevFBtn) prevFBtn.addEventListener("click", () => stepModalFinding(-1));
    if (nextFBtn) nextFBtn.addEventListener("click", () => stepModalFinding(1));
    const clrBtn = $("btn-modal-finding-clear");
    if (clrBtn) {
      clrBtn.addEventListener("click", () => {
        state.focusedFinding = null;
        sync2DAtomHighlight();
        apply3DStyle();
        renderAuditFindingsPanel();
      });
    }
  }

  async function navigateToFinding(f) {
    if (!f) return;
    state.showAuditHighlight3D = true;

    // Sync globalFindingPos if this finding is in state.matchingFindings
    const gIdx = state.matchingFindings.findIndex((x) => x.fid === f.fid);
    if (gIdx >= 0) {
      state.globalFindingPos = gIdx;
      syncAuditButtonsAndNav();
    }

    if (state.workspaceMode !== "atlas") {
      setWorkspaceMode("atlas");
    }

    const modalClosed = $("detail-modal").classList.contains("hidden");
    if (modalClosed || !state.currentDetail || state.currentDetail.id !== f.gid) {
      await openDetailModal(f.gid, { targetFinding: f });
      return;
    }

    const det = state.currentDetail;
    const inst = det.instances[f.inst_idx];
    if (!inst) return;
    const nModels = inst.n_models || 1;
    const modelNums = Array.isArray(inst.model_nums) && inst.model_nums.length === nModels
      ? inst.model_nums
      : Array.from({ length: nModels }, (_, i) => String(i + 1));
    const targetModelIdx = Math.max(0, modelNums.indexOf(String(f.focus_model)));

    if (
      state.currentInstIdx === f.inst_idx &&
      state.currentCopyIdx === f.copy_idx &&
      state.currentModelIdx === targetModelIdx &&
      state.activeView
    ) {
      state.focusedFinding = f;
      sync2DAtomHighlight();
      apply3DStyle();
      renderAuditFindingsPanel();
      if (state.viewer && Array.isArray(f.atoms) && f.atoms.length > 0) {
        const idx0 = f.atoms.map((s) => s - 1).filter((i) => i >= 0);
        if (idx0.length > 0) state.viewer.zoomTo({ index: idx0 }, 350);
      }
    } else {
      populateCopySelector(inst, f.copy_idx);
      populateModelSelector(inst, f.copy_idx, targetModelIdx);
      await resolveAndRenderSelection(f.inst_idx, f.copy_idx, targetModelIdx, {
        keepAtomSelection: false,
        keepFinding: f,
      });
    }
  }

  function stepGlobalFinding(delta) {
    const list = state.matchingFindings;
    if (!list || list.length === 0) return;
    const n = list.length;
    state.globalFindingPos = ((state.globalFindingPos + delta) % n + n) % n;
    syncAuditButtonsAndNav();
    navigateToFinding(list[state.globalFindingPos]);
  }

  function stepModalFinding(delta) {
    if (hasActiveAuditFilters() && state.matchingFindings.length > 0) {
      stepGlobalFinding(delta);
      return;
    }
    const det = state.currentDetail;
    if (!det || !state.structuralAudit || !state.structuralAudit.by_gid) return;
    const list = state.structuralAudit.by_gid[det.id] || [];
    if (list.length === 0) return;
    const curIdx = state.focusedFinding ? list.findIndex((x) => x.fid === state.focusedFinding.fid) : -1;
    const nextIdx = curIdx < 0 ? 0 : ((curIdx + delta) % list.length + list.length) % list.length;
    navigateToFinding(list[nextIdx]);
  }

  function renderResolvedActiveView(av, inst, { keepAtomSelection = false, keepFinding = null } = {}) {
    const prevAtomSerial = keepAtomSelection ? state.selectedAtomSerial : null;
    state.activeView = av;
    state.currentCopyIdx = av.copyIdx;
    state.currentModelIdx = av.modelIdx;
    state.selectedMetalIdx = null;
    state.selectedOutlierKey = null;
    if (keepFinding) {
      state.focusedFinding = keepFinding;
    } else if (
      state.focusedFinding &&
      !findingAppliesToActiveConformer(state.focusedFinding, state.currentInstIdx, av.copyIdx, av.modelNum, av.nModels)
    ) {
      // Never leak a copy- or model-specific finding highlight onto an unaffected copy/model!
      state.focusedFinding = null;
    }
    state.parsedMol = parseMolBlock(av.mol_block, av.res_atoms);
    state.selectedAtomSerial =
      prevAtomSerial && state.parsedMol && state.parsedMol.atoms[prevAtomSerial]
        ? prevAtomSerial
        : null;

    attach2DAtomHitTargets();
    sync2DAtomHighlight();
    renderAtomInspector();
    renderBondOutliersPanel();
    renderAuditFindingsPanel();

    const mBtn = $("btn-metals-3d");
    const avMetals = av.metals || [];
    const nMet = avMetals.length;
    if (mBtn) {
      const hasIon = avMetals.some((m) => isNonMetalVirtualIon(m));
      const hasMet = avMetals.some((m) => !isNonMetalVirtualIon(m));
      const lbl = nMet === 0 ? "Metals/Ions" : hasMet && hasIon ? `Metals/Ions (${nMet})` : hasIon ? `Ions (${nMet})` : `Metals (${nMet})`;
      mBtn.textContent = lbl;
      mBtn.classList.toggle("active", state.showMetals3D && nMet > 0);
      mBtn.disabled = nMet === 0;
    }

    const vEl = $("viewer-3d");
    if (!state.viewer) {
      state.viewer = $3Dmol.createViewer(vEl, { backgroundColor: "#090e1a" });
    }
    state.viewer.clear();

    if (av.mol_block) {
      state.viewer.addModel(av.mol_block, "sdf");
      state.viewer.setClickable({}, true, (atom) => {
        if (!atom || atom.index == null) return;
        const ser = Number(atom.index) + 1;
        if (ser >= 1) selectAtom(ser);
      });
      apply3DStyle();
      state.viewer.zoomTo();
      state.viewer.render();
      if (state.spinning) state.viewer.spin("y", 0.6);
    } else {
      state.viewer.render();
    }

    // Build exact identity caption + explicit disclosures
    const resTxt = inst.resolution != null ? `${inst.resolution} Å` : "N/A";
    const ctxHtml = renderCopyContextHtml(av);
    const metalEls = [...new Set((av.metals || []).map((m) => m.el))];
    const metalFlagHtml = metalEls.length
      ? `<span class="badge-metal" style="margin-left:5px" title="Non-covalent coordinated virtual metal ion(s) shown in 3D (not part of the 2D covalent graph)">+Virtual ${escapeHtml(metalEls.join(", "))}</span>`
      : "";

    const dispChStr = (av.auth_chains || []).join(", ");
    const copyPillHtml = av.nCopies > 1
      ? `<span class="active-identity-pill" title="Asymmetric-unit copy ${av.copyIdx + 1} of ${av.nCopies} (all AU copies: ${escapeHtml(inst.auth_chains.join(", "))}; no symmetry expansion)">Displaying Ch ${escapeHtml(dispChStr)} (Copy ${av.copyIdx + 1}/${av.nCopies}${av.isDefaultCopy ? ", default" : ""})</span>`
      : `<span class="active-identity-pill">Displaying Ch ${escapeHtml(dispChStr)} (1/1)</span>`;
    const modelPillHtml = av.nModels > 1
      ? `<span class="active-model-pill" title="Deposited ensemble model ${escapeHtml(av.modelNum)} of ${av.nModels}">Model ${escapeHtml(av.modelNum)}/${av.nModels}</span>`
      : `<span class="active-model-pill">Model ${escapeHtml(av.modelNum)}/1</span>`;

    const nmrAvePillHtml =
      av.trainingFlag && av.trainingFlag.nmr_ave_label
        ? `<span class="badge-nmr-ave-confirmed" title="Verified NMR average scoped strictly to ${escapeHtml(inst.pdb_id)} · Ch ${escapeHtml(dispChStr)} · Model ${escapeHtml(av.modelNum)}/${av.nModels}">${escapeHtml(av.trainingFlag.nmr_ave_label)}</span>`
        : inst.nmr_avg_of && inst.nmr_avg_confirmed === false
          ? `<span class="badge-nmr-companion-unv" title="${escapeHtml(inst.nmr_avg_note || "")}">NMR companion of ${escapeHtml(inst.nmr_avg_of)} (review)</span>`
          : "";
    const trainingFlagPillHtml = av.trainingFlag
      ? `<span class="badge-training-bad" title="Explicit training flag scoped strictly to ${escapeHtml(inst.pdb_id)} · Ch ${escapeHtml(dispChStr)} · Model ${escapeHtml(av.modelNum)}/${av.nModels}">${escapeHtml(av.trainingFlag.label)}</span>`
      : "";
    const trainingFlagBannerHtml = av.trainingFlag
      ? av.trainingFlag.nmr_ave_label
        ? `<div class="training-flag-banner"><b>NMR Average Audit &mdash; ${escapeHtml(av.trainingFlag.nmr_ave_label)} &middot; ${escapeHtml(av.trainingFlag.label)}</b> (${escapeHtml(inst.pdb_id)} &middot; Ch ${escapeHtml(dispChStr)} &middot; Model ${escapeHtml(av.modelNum)}/${av.nModels}): ${escapeHtml(av.trainingFlag.reason)}</div>`
        : `<div class="training-flag-banner"><b>Curator Flag &mdash; ${escapeHtml(av.trainingFlag.label)}</b> (${escapeHtml(inst.pdb_id)} &middot; Ch ${escapeHtml(dispChStr)} &middot; Model ${escapeHtml(av.modelNum)}/${av.nModels}): ${escapeHtml(av.trainingFlag.reason)}</div>`
      : inst.nmr_avg_of && inst.nmr_avg_confirmed === false
        ? `<div class="curation-override-note"><b>Uncertain Legacy NMR Companion (Not Flagged Bad for Training):</b> ${escapeHtml(inst.nmr_avg_note || "")}</div>`
        : "";

    const curationHtml = inst.curation_override
      ? `<div class="curation-override-note"><b>Curated Topology / Default Provenance${inst.raw_ccd_id ? ` (Raw PDB CCD ${escapeHtml(inst.raw_ccd_id)})` : ""}:</b> ${escapeHtml(inst.curation_override)}</div>`
      : "";

    let missingHtml = "";
    if (av.missingAtoms && av.missingAtoms.length > 0) {
      const groupedRes = [...new Set(av.missingAtoms.map((s) => {
        const p = s.split(":");
        return p.length >= 3 ? `${p[0]}:${p[1]}${p[2]}` : s;
      }))];
      const preview = groupedRes.slice(0, 12).join(", ") + (groupedRes.length > 12 ? `, … (+${groupedRes.length - 12} more residues)` : "");
      missingHtml = `<div class="missing-atoms-warning"><b>Incomplete Deposited Model:</b> Model ${escapeHtml(av.modelNum)} of ${escapeHtml(inst.pdb_id)} (Ch ${escapeHtml(dispChStr)}) is missing <b>${av.missingAtoms.length}</b> heavy atom${av.missingAtoms.length > 1 ? "s" : ""} relative to Model 1 (${escapeHtml(preview)}). Only the ${state.parsedMol ? state.parsedMol.nat : "?"} atoms actually deposited in Model ${escapeHtml(av.modelNum)} are shown &amp; exported — no Model 1 coordinates were substituted.</div>`;
    }

    const sibParts = [];
    if (Array.isArray(inst.sibling_other_groups) && inst.sibling_other_groups.length > 0) {
      const itemsHtml = inst.sibling_other_groups.map((s) => {
        const links = s.gids.map((g) => `<button class="sibling-jump-btn" data-jump-gid="${escapeHtml(g)}" type="button">${escapeHtml(g)}</button>`).join("");
        return `Ch ${escapeHtml(s.ch)} (${links})`;
      });
      sibParts.push(`<span><b>Same-entity AU copies in other 2D graph(s)/stereoisomers:</b> ${itemsHtml.join(", ")}.</span>`);
    }
    if (Array.isArray(inst.sibling_incomplete) && inst.sibling_incomplete.length > 0) {
      const itemsTxt = inst.sibling_incomplete
        .map((s) => `Ch ${escapeHtml(s.ch)} (${s.nh} vs ${s.ref} heavy atoms)`)
        .join(", ");
      sibParts.push(`<span><b>Absent/incomplete same-entity AU chain(s) excluded from this 2D graph:</b> ${itemsTxt}.</span>`);
    }
    const sibHtml = sibParts.length
      ? `<div class="sibling-disclosure-note">${sibParts.join(" ")}</div>`
      : "";

    $("viewer-caption").innerHTML = `
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;width:100%;flex-wrap:wrap">
        <span style="display:inline-flex;align-items:center;gap:5px;flex-wrap:wrap">
          <b><a href="https://www.rcsb.org/structure/${inst.pdb_id}" target="_blank" rel="noopener">${inst.pdb_id}</a></b>
          ${copyPillHtml}${modelPillHtml}${nmrAvePillHtml}${trainingFlagPillHtml}${metalFlagHtml}
          <span>&middot; ${escapeHtml(inst.method)} &middot; Res: ${resTxt} &middot; ${escapeHtml(inst.release_date || "")}</span>
        </span>
        <span>${ctxHtml}</span>
      </div>
      ${trainingFlagBannerHtml}
      ${missingHtml}
      ${curationHtml}
      ${sibHtml}
    `;

    for (const btn of $("viewer-caption").querySelectorAll("[data-jump-gid]")) {
      btn.addEventListener("click", () => openDetailModal(btn.dataset.jumpGid));
    }

    // Candidate-specific disclosures panel (missing residues/atoms, fragments, symmetry links, receptor links, DKP fix, atlas links)
    const candDiscEl = $("modal-cand-disclosures");
    if (candDiscEl) {
      const det = state.currentDetail;
      if (det && det._isCandidate && det._candRaw) {
        const cd = det._candRaw;
        const rows = [];
        rows.push(
          `<div class="cand-disclosure-row is-info"><b>Deposited Coordinate Fidelity:</b> Displaying exact deposited coordinates for <code>${escapeHtml(cd.pdb_id)}</code> (Ch <code>${escapeHtml(dispChStr)}</code>, asym <code>${escapeHtml((av.asym_ids || []).join(","))}</code>, Copy ${av.copyIdx + 1}/${av.nCopies}, Model ${escapeHtml(av.modelNum)}/${av.nModels}, <b>${av.n_heavy ?? (state.parsedMol ? state.parsedMol.nat : "?")}</b> heavy atoms, max ring <b>${av.max_ring_size ?? "?"}</b>). No atoms or ring closures were invented.</div>`
        );
        if (cd.target_fixed) {
          rows.push(`<div class="cand-disclosure-row is-info"><b>DKP Target Correction:</b> ${escapeHtml(cd.target_fixed.note)}</div>`);
        }
        if (cd.quarantine_info) {
          rows.push(`<div class="cand-disclosure-row"><b>Quarantine Reason (${escapeHtml(cd.quarantine_info.code)}):</b> ${escapeHtml(cd.quarantine_info.reason)}</div>`);
        }
        if (cd.exclusion_info) {
          const ei = cd.exclusion_info;
          rows.push(`<div class="cand-disclosure-row"><b>Historical Exclusion (Read-Only Rejection, NOT Merge):</b> Matched <code>${escapeHtml((ei.matched_historical_ids || []).join(", "))}</code> (Ref PDBs: <code>${escapeHtml((ei.matched_historical_pdbs || []).join(", "))}</code>, commit <code>${escapeHtml(ei.matched_commit || "")}</code>). ${escapeHtml(ei.match_evidence || "")}. ${escapeHtml(ei.exclusion_rationale || "")}</div>`);
        }
        if (Array.isArray(cd.extra_disclosures)) {
          for (const ed of cd.extra_disclosures) {
            rows.push(`<div class="cand-disclosure-row"><b>Structural Disclosure:</b> ${escapeHtml(ed)}</div>`);
          }
        }
        if ((av.n_frags || 1) > 1) {
          rows.push(`<div class="cand-disclosure-row"><b>Disconnected Deposited Graph:</b> Contains <b>${av.n_frags}</b> separate covalent fragments in the deposited coordinates; open gaps are preserved faithfully without artificial ring closure.</div>`);
        }
        const missRes = av.missing_residues || [];
        if (missRes.length > 0) {
          const internalM = missRes.filter((r) => r.pos === "internal");
          const termM = missRes.filter((r) => r.pos !== "internal");
          const preview = missRes.slice(0, 12).map((r) => `${r.chain}:${r.comp}${r.seq_id} (${r.pos})`).join(", ") + (missRes.length > 12 ? `, … (+${missRes.length - 12} more)` : "");
          rows.push(`<div class="cand-disclosure-row"><b>Unmodeled Polymer Residues (${missRes.length} total: ${internalM.length} internal, ${termM.length} terminal):</b> ${escapeHtml(preview)}</div>`);
        }
        const missHA = av.missing_heavy_atoms || [];
        if (missHA.length > 0) {
          rows.push(`<div class="cand-disclosure-row"><b>Missing Heavy Atoms vs CCD (${missHA.length} residue${missHA.length > 1 ? "s" : ""}):</b> ${escapeHtml(missHA.slice(0, 10).join("; "))}${missHA.length > 10 ? ` … (+${missHA.length - 10})` : ""}</div>`);
        }
        const symLinks = av.symm_links || [];
        if (symLinks.length > 0) {
          rows.push(`<div class="cand-disclosure-row"><b>Crystallographic Symmetry-Mate Crosslinks (${symLinks.length}, anchors highlighted amber in 2D &amp; 3D; no symmetry mates generated):</b> ${escapeHtml(symLinks.join("; "))}</div>`);
        }
        const recLinks = av.covalent_to_receptor_links || [];
        if (recLinks.length > 0) {
          rows.push(`<div class="cand-disclosure-row"><b>Severed Covalent Link(s) to Large Receptor (anchors highlighted magenta in 2D &amp; 3D):</b> ${escapeHtml(recLinks.join("; "))}</div>`);
        }
        const nbClose = av.non_bonded_close_contacts || [];
        if (nbClose.length > 0) {
          rows.push(`<div class="cand-disclosure-row"><b>Non-Bonded Close Contacts (&le;1.85 Å, NOT bonded):</b> ${escapeHtml(nbClose.join("; "))}</div>`);
        }
        if (Array.isArray(cd.atlas_related) && cd.atlas_related.length > 0) {
          const relBtns = cd.atlas_related.map((ar) => {
            const lbl = ar.match_type === "exact_2d_graph_in_confirmed_atlas"
              ? `${ar.gid} (exact 2D graph, PDBs: ${(ar.pdbs || []).join(",")})`
              : ar.match_type === "exact_sequence_in_confirmed_atlas"
                ? `${ar.gid} (exact sequence, PDBs: ${(ar.pdbs || []).join(",")})`
                : `${ar.gid} (${Math.round((ar.score || 0) * 100)}% 4-mer match, PDBs: ${(ar.pdbs || []).join(",")})`;
            return `<button class="sibling-jump-btn" data-cand-jump-gid="${escapeHtml(ar.gid)}" type="button">${escapeHtml(lbl)}</button>`;
          }).join(" ");
          rows.push(`<div class="cand-disclosure-row is-link"><b>Related Confirmed Atlas Entry (existing confirmed graph, NOT a rejection):</b> ${relBtns}</div>`);
        }
        candDiscEl.innerHTML = rows.join("");
        candDiscEl.classList.remove("hidden");
        for (const jb of candDiscEl.querySelectorAll("[data-cand-jump-gid]")) {
          jb.addEventListener("click", () => {
            const gid = jb.dataset.candJumpGid;
            setWorkspaceMode("atlas");
            openDetailModal(gid);
          });
        }
        // Also keep header/identifiers synced when switching heterogeneous AU copies
        if (av.sequence != null) $("modal-seq").textContent = av.sequence || "—";
        if (av.smiles != null) $("modal-smiles").textContent = av.smiles || "—";
        if (av.inchikey != null) $("modal-inchikey").textContent = av.inchikey || "—";
      } else {
        candDiscEl.classList.add("hidden");
        candDiscEl.innerHTML = "";
      }
    }

    // Sync selectors & PDB table highlight
    $("conformer-select").value = String(state.currentInstIdx);
    if ($("copy-select")) $("copy-select").value = String(av.copyIdx);
    if ($("model-select")) $("model-select").value = String(av.modelIdx);
    syncModelStepButtons(inst, av.modelIdx);
    for (const tr of $("modal-pdb-tbody").querySelectorAll("tr")) {
      tr.classList.toggle("active-row", Number(tr.dataset.idx) === state.currentInstIdx);
    }
  }

  async function resolveAndRenderSelection(instIdx, copyIdx, modelIdx, { keepAtomSelection = false, keepFinding = null } = {}) {
    const det = state.currentDetail;
    if (!det || !det.instances[instIdx]) return;
    const inst = det.instances[instIdx];
    const reqSeq = ++state.displaySeq;

    const nCopies = inst.n_copies || 1;
    const defIdx = inst.default_copy_idx ?? 0;
    const safeCopyIdx = Math.max(0, Math.min(nCopies - 1, copyIdx));
    const nModels = inst.n_models || 1;
    const modelNums = Array.isArray(inst.model_nums) && inst.model_nums.length === nModels
      ? inst.model_nums
      : Array.from({ length: nModels }, (_, i) => String(i + 1));
    const safeModelIdx = Math.max(0, Math.min(nModels - 1, modelIdx));
    const modelNum = modelNums[safeModelIdx] || "1";

    // Step 1: Resolve base copy (Model 1) — candidate copies are inline; atlas non-default copies lazy-load
    let baseCopy = null;
    let candCopyRaw = null;
    if (det._isCandidate && det._candRaw && Array.isArray(det._candRaw.copies)) {
      const cp = det._candRaw.copies[safeCopyIdx];
      if (!cp || !cp.mol_block) {
        setViewerLoadStatus(`Copy ${safeCopyIdx + 1} unavailable for candidate ${inst.pdb_id}`, true);
        return;
      }
      candCopyRaw = cp;
      baseCopy = {
        auth_chains: cp.auth_chains || [],
        asym_ids: cp.asym_ids || [],
        mol_block: cp.mol_block,
        res_atoms: cp.res_atoms || [],
        ring_atoms: cp.ring_atoms || [],
        metals: cp.metals || [],
        map2d: null,
        has_receptor: Boolean(cp.has_receptor),
        binding_partners: Array.isArray(cp.binding_partners) ? cp.binding_partners : [],
        partner_chains: cp.partner_chains || {},
        covalent_to_receptor: Boolean(cp.covalent_to_receptor),
        mean_bfactor: cp.mean_bfactor,
      };
      // Dynamically update 2D SVG + a2d when switching between heterogeneous candidate copies!
      const useSvg = cp.svg || det._candRaw.svg;
      const useA2d = cp.a2d || det._candRaw.a2d;
      det.a2d = useA2d;
      if ($("modal-svg") && useSvg) {
        $("modal-svg").innerHTML = useSvg;
      }
    } else if (safeCopyIdx === defIdx) {
      baseCopy = {
        auth_chains: inst.displayed_chains || inst.auth_chains || [],
        asym_ids: inst.asym_ids || [],
        mol_block: inst.mol_block,
        res_atoms: inst.res_atoms || [],
        ring_atoms: inst.ring_atoms || [],
        metals: inst.metals || [],
        map2d: inst.map2d || null,
        has_receptor: Boolean(inst.has_receptor),
        binding_partners: Array.isArray(inst.binding_partners) ? inst.binding_partners : (inst.has_receptor ? ["protein"] : []),
        partner_chains: inst.partner_chains || {},
        covalent_to_receptor: Boolean(inst.covalent_to_receptor),
        mean_bfactor: inst.mean_bfactor,
      };
    } else {
      setViewerLoadStatus(`Loading AU Copy ${safeCopyIdx + 1}/${nCopies}…`);
      try {
        const copiesData = await loadGroupCopies(det.id);
        if (reqSeq !== state.displaySeq) return;
        const pdbCopies = copiesData && copiesData[inst.pdb_id];
        const cObj = pdbCopies && pdbCopies[String(safeCopyIdx)];
        if (!cObj || !cObj.mol_block) {
          throw new Error(`Copy ${safeCopyIdx + 1} unavailable for ${inst.pdb_id}`);
        }
        baseCopy = {
          auth_chains: cObj.auth_chains || [],
          asym_ids: cObj.asym_ids || [],
          mol_block: cObj.mol_block,
          res_atoms: cObj.res_atoms || [],
          ring_atoms: cObj.ring_atoms || [],
          metals: cObj.metals || [],
          map2d: cObj.map2d || null,
          has_receptor: Boolean(cObj.has_receptor),
          binding_partners: Array.isArray(cObj.binding_partners) ? cObj.binding_partners : (cObj.has_receptor ? ["protein"] : []),
          partner_chains: cObj.partner_chains || {},
          covalent_to_receptor: Boolean(inst.covalent_to_receptor),
          mean_bfactor: cObj.mean_bfactor,
        };
      } catch (err) {
        if (reqSeq !== state.displaySeq) return;
        setViewerLoadStatus(`Failed to load Copy ${safeCopyIdx + 1}: ${err.message} (no substitution)`, true);
        if (state.activeView && $("copy-select")) $("copy-select").value = String(state.activeView.copyIdx);
        return;
      }
    }

    // Step 2: If Model > 1, resolve ensemble coordinates for this exact (PDB, copy)
    let activeMolBlock = baseCopy.mol_block;
    let activeResAtoms = baseCopy.res_atoms;
    let activeRingAtoms = baseCopy.ring_atoms;
    let activeMetals = baseCopy.metals;
    let activeMap2d = baseCopy.map2d;
    let missingAtoms = [];

    if (safeModelIdx > 0 && nModels > 1) {
      setViewerLoadStatus(`Loading Model ${modelNum}/${nModels}…`);
      try {
        let flatCoords = null;
        let modelMetals = baseCopy.metals;
        if (det._isCandidate && candCopyRaw) {
          const cEns = candCopyRaw.ensemble;
          const cmap = cEns && (cEns.coords || cEns.model_coords);
          flatCoords = cmap && cmap[modelNum];
          if (!cEns || !Array.isArray(flatCoords)) {
            throw new Error(`Model ${modelNum} coordinates unavailable for candidate ${inst.pdb_id} Copy ${safeCopyIdx + 1}`);
          }
          missingAtoms = (cEns.missing_by_model && cEns.missing_by_model[modelNum]) || [];
          modelMetals =
            cEns.metals_by_model && Object.prototype.hasOwnProperty.call(cEns.metals_by_model, modelNum)
              ? cEns.metals_by_model[modelNum]
              : baseCopy.metals;
        } else {
          const ensData = await loadGroupEnsembles(det.id);
          if (reqSeq !== state.displaySeq) return;
          const pdbEns = ensData && ensData[inst.pdb_id];
          const copyEns = pdbEns && pdbEns.copies && pdbEns.copies[String(safeCopyIdx)];
          flatCoords = copyEns && copyEns.coords && copyEns.coords[modelNum];
          if (!copyEns || !Array.isArray(flatCoords)) {
            throw new Error(`Model ${modelNum} coordinates unavailable for ${inst.pdb_id} Copy ${safeCopyIdx + 1}`);
          }
          missingAtoms = (copyEns.missing_by_model && copyEns.missing_by_model[modelNum]) || [];
          modelMetals =
            copyEns.metals_by_model && Object.prototype.hasOwnProperty.call(copyEns.metals_by_model, modelNum)
              ? copyEns.metals_by_model[modelNum]
              : baseCopy.metals;
        }
        const applied = applyModelCoordsToMolBlock(
          baseCopy.mol_block,
          flatCoords,
          baseCopy.res_atoms,
          baseCopy.ring_atoms,
          modelMetals,
          baseCopy.map2d
        );
        if (!applied) {
          throw new Error(`Coordinate alignment error for Model ${modelNum}`);
        }
        activeMolBlock = applied.mol_block;
        activeResAtoms = applied.res_atoms;
        activeRingAtoms = applied.ring_atoms;
        activeMetals = applied.metals;
        activeMap2d = applied.map2d;
      } catch (err) {
        if (reqSeq !== state.displaySeq) return;
        setViewerLoadStatus(`Failed to load Model ${modelNum}: ${err.message} (no substitution)`, true);
        if (state.activeView && $("model-select")) $("model-select").value = String(state.activeView.modelIdx);
        return;
      }
    }

    setViewerLoadStatus("");
    state.currentInstIdx = instIdx;

    const av = {
      pdb_id: inst.pdb_id,
      copyIdx: safeCopyIdx,
      nCopies,
      isDefaultCopy: safeCopyIdx === defIdx,
      auth_chains: baseCopy.auth_chains,
      asym_ids: baseCopy.asym_ids,
      modelIdx: safeModelIdx,
      modelNum,
      nModels,
      mol_block: activeMolBlock,
      res_atoms: activeResAtoms,
      ring_atoms: activeRingAtoms,
      metals: activeMetals,
      map2d: activeMap2d,
      has_receptor: baseCopy.has_receptor,
      binding_partners: baseCopy.binding_partners,
      partner_chains: baseCopy.partner_chains,
      covalent_to_receptor: baseCopy.covalent_to_receptor,
      mean_bfactor: baseCopy.mean_bfactor,
      missingAtoms,
      trainingFlag: getTrainingFlag(inst, safeCopyIdx, modelNum),
      // Candidate-only disclosures (undefined in confirmed atlas mode)
      ...(candCopyRaw ? {
        n_heavy: candCopyRaw.n_heavy,
        max_ring_size: candCopyRaw.max_ring_size,
        n_frags: candCopyRaw.n_frags,
        smiles: candCopyRaw.smiles,
        inchikey: candCopyRaw.inchikey,
        sequence: candCopyRaw.sequence,
        missing_residues: candCopyRaw.missing_residues || [],
        missing_heavy_atoms: candCopyRaw.missing_heavy_atoms || [],
        symm_links: candCopyRaw.symm_links || [],
        symm_anchor_atoms: candCopyRaw.symm_anchor_atoms || [],
        covalent_to_receptor_links: candCopyRaw.covalent_to_receptor_links || [],
        receptor_anchor_atoms: candCopyRaw.receptor_anchor_atoms || [],
        non_bonded_close_contacts: candCopyRaw.non_bonded_close_contacts || [],
      } : {}),
    };
    renderResolvedActiveView(av, inst, { keepAtomSelection, keepFinding });
  }

  function display3DInstance(idx) {
    const det = state.currentDetail;
    if (!det || !det.instances[idx]) return;
    state.currentInstIdx = idx;
    const inst = det.instances[idx];
    const defCopyIdx = inst.default_copy_idx ?? 0;
    state.currentCopyIdx = defCopyIdx;
    state.currentModelIdx = 0;
    populateCopySelector(inst, defCopyIdx);
    populateModelSelector(inst, defCopyIdx, 0);
    setViewerLoadStatus("");
    resolveAndRenderSelection(idx, defCopyIdx, 0, { keepAtomSelection: false });
  }

  function selectCopy(copyIdx) {
    const det = state.currentDetail;
    const inst = det && det.instances[state.currentInstIdx];
    if (!inst) return;
    const nModels = inst.n_models || 1;
    const nextModelIdx = Math.max(0, Math.min(nModels - 1, state.currentModelIdx));
    populateModelSelector(inst, copyIdx, nextModelIdx);
    resolveAndRenderSelection(state.currentInstIdx, copyIdx, nextModelIdx, { keepAtomSelection: false });
  }

  function selectModel(modelIdx) {
    const det = state.currentDetail;
    const inst = det && det.instances[state.currentInstIdx];
    if (!inst) return;
    const nModels = inst.n_models || 1;
    const safeModelIdx = Math.max(0, Math.min(nModels - 1, modelIdx));
    resolveAndRenderSelection(state.currentInstIdx, state.currentCopyIdx, safeModelIdx, { keepAtomSelection: true });
  }

  async function openDetailModal(gid, opts = {}) {
    const item = state.itemById.get(gid);
    if (!item) return;
    state.candidateModalActive = false;
    if ($("modal-cand-banner")) $("modal-cand-banner").classList.add("hidden");
    if ($("modal-atlas-triage")) $("modal-atlas-triage").classList.remove("hidden");
    if ($("modal-cand-triage")) $("modal-cand-triage").classList.add("hidden");
    if ($("modal-cand-disclosures")) $("modal-cand-disclosures").classList.add("hidden");
    if ($("btn-dl-all-sdf")) $("btn-dl-all-sdf").classList.remove("hidden");
    if (!opts.targetFinding) {
      state.focusedFinding = null;
      state.modalAuditFilter = "all";
    }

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
    $("modal-svg").innerHTML = `<span class="svg-placeholder">Loading 2D graph…</span>`;
    $("modal-diag-pills").innerHTML = "";
    $("modal-audit-note").textContent = "";
    $("viewer-caption").innerHTML = "";
    if (state.viewer) {
      state.viewer.clear();
      state.viewer.render();
    }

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
    const tgtEl = $("modal-target-badges");
    if (tgtEl) tgtEl.innerHTML = renderGroupTargetBadgesHtml(item, det);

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

    const termsSec = $("modal-terms-section");
    if (termsSec) {
      const tmList = (item && item.tm) || [];
      if (tmList.length > 0) {
        termsSec.classList.remove("hidden");
        $("modal-term-tags").innerHTML = tmList
          .map((tid) => {
            const tObj = state.termById.get(tid);
            const lbl = tObj ? tObj.label : tid;
            return `<button class="mini-chip term-jump" data-tid="${escapeHtml(tid)}" type="button" title="Filter confirmed atlas by '${escapeHtml(lbl)}'">${escapeHtml(lbl)}</button>`;
          })
          .join("");
        for (const tb of $("modal-term-tags").querySelectorAll(".term-jump")) {
          tb.addEventListener("click", () => {
            const tid = tb.dataset.tid;
            closeDetailModal();
            state.termFilter = tid;
            if ($("term-select")) $("term-select").value = tid;
            state.page = 1;
            applyFiltersAndRender();
          });
        }
      } else {
        termsSec.classList.add("hidden");
      }
    }

    $("modal-seq").textContent = det.sequence || "—";
    $("modal-smiles").textContent = det.smiles || "—";
    $("modal-inchikey").textContent = det.inchikey || "—";

    // Populate conformer selector & PDB table
    const sel = $("conformer-select");
    sel.innerHTML = "";
    const tbody = $("modal-pdb-tbody");
    tbody.innerHTML = "";
    const idxEntry = item || state.itemById.get(det.id) || {};
    const uncountedSet = new Set(idxEntry.avg_pdbs || []);
    const nUncountedInst = det.instances.filter((x) => uncountedSet.has(x.pdb_id)).length;
    const nIndepInst = det.instances.length - nUncountedInst;
    const allUncConfirmed = nUncountedInst > 0 && det.instances
      .filter((x) => uncountedSet.has(x.pdb_id))
      .every((x) => x.nmr_avg_confirmed === true);
    $("modal-pdb-count").textContent =
      nUncountedInst > 0
        ? allUncConfirmed
          ? `Experimental PDB Structures (${nIndepInst} + ${nUncountedInst} NMR ave, uncounted)`
          : `Experimental PDB Structures (${nIndepInst} + ${nUncountedInst} linked NMR companion${nUncountedInst > 1 ? "s" : ""}, uncounted)`
        : `Experimental PDB Structures (${det.instances.length})`;

    det.instances.forEach((inst, idx) => {
      const has3d = Boolean(inst.mol_block);
      const instMetalEls = [...new Set((inst.metals || []).map((m) => m.el))];
      const nCopies = inst.n_copies || 1;
      const nModels = inst.n_models || 1;
      const dispCh = (inst.displayed_chains || inst.auth_chains || []).join(",");
      const isUncounted = uncountedSet.has(inst.pdb_id);
      const isConfPairedAve = Boolean(inst.nmr_avg_of && inst.nmr_avg_confirmed === true);
      const isConfStandaloneAve = Boolean(inst.nmr_avg_standalone && inst.nmr_avg_confirmed === true);
      const isUnvCompanion = Boolean(inst.nmr_avg_of && inst.nmr_avg_confirmed === false);
      const embModels = Array.isArray(inst.embedded_nmr_ave_models) ? inst.embedded_nmr_ave_models : [];
      if (has3d) {
        const opt = document.createElement("option");
        opt.value = String(idx);
        const rStr = inst.resolution != null ? `${inst.resolution}Å` : inst.method.split(" ")[0];
        const copyPart = nCopies > 1 ? `${nCopies} copies, def Ch ${dispCh}` : `Ch ${dispCh}`;
        const modPart = nModels > 1 ? `, ${nModels} models` : "";
        const metSuffix = instMetalEls.length ? ` [+${instMetalEls.join(",")}]` : "";
        let avgSuffix = "";
        if (isConfPairedAve) {
          avgSuffix = ` — NMR ave of ${inst.nmr_avg_of}, bad for training${isUncounted ? ", uncounted" : ""}`;
        } else if (isConfStandaloneAve) {
          avgSuffix = ` — NMR ave, bad for training`;
        } else if (isUnvCompanion) {
          avgSuffix = ` — NMR companion of ${inst.nmr_avg_of} (review${isUncounted ? ", uncounted" : ""})`;
        } else if (embModels.length > 0) {
          avgSuffix = ` [Model ${embModels.join(",")}: NMR ave · bad for training]`;
        }
        opt.textContent = `${inst.pdb_id} (${copyPart}${modPart}, ${rStr}${metSuffix}${avgSuffix})`;
        sel.appendChild(opt);
      }

      const tr = document.createElement("tr");
      tr.dataset.idx = String(idx);
      if (isConfPairedAve || isConfStandaloneAve || isUnvCompanion) tr.classList.add("nmr-avg-row");
      const ctxBadge = renderPdbContextHtml(inst);
      let avgBadge = "";
      if (isConfPairedAve) {
        avgBadge = `<span class="badge-nmr-ave-confirmed" style="margin-left:5px" title="${escapeHtml(inst.nmr_avg_note || "")}">NMR ave of ${escapeHtml(inst.nmr_avg_of)}</span><span class="badge-training-bad" style="margin-left:4px" title="Separately deposited NMR average PDB — flagged bad for training">bad for training</span>`;
      } else if (isConfStandaloneAve) {
        avgBadge = `<span class="badge-nmr-ave-confirmed" style="margin-left:5px" title="${escapeHtml(inst.nmr_avg_note || "")}">NMR ave</span><span class="badge-training-bad" style="margin-left:4px" title="Standalone deposited NMR minimized average PDB — flagged bad for training">bad for training</span>`;
      } else if (isUnvCompanion) {
        avgBadge = `<span class="badge-nmr-companion-unv" style="margin-left:5px" title="${escapeHtml(inst.nmr_avg_note || "")}">NMR companion of ${escapeHtml(inst.nmr_avg_of)} (review)</span>`;
      }
      const metBadge = instMetalEls.length
        ? `<span class="badge-metal" style="margin-left:5px" title="${escapeHtml((inst.metals || []).map((m) => `Virtual ${m.el} (${m.comp}${m.seq}): ${m.coords.length} donors`).join("; "))}">+${escapeHtml(instMetalEls.join(","))}</span>`
        : "";
      const chainPreview = inst.auth_chains.length > 8
        ? `${inst.auth_chains.slice(0, 6).join(", ")}, … (+${inst.auth_chains.length - 6})`
        : inst.auth_chains.join(", ");
      const copyCell = nCopies > 1
        ? `<span title="All AU chains: ${escapeHtml(inst.auth_chains.join(", "))}">${escapeHtml(chainPreview)} <b>(&times;${nCopies})</b> <span style="color:var(--text-muted);font-size:0.7rem">def: ${escapeHtml(dispCh)}</span></span>`
        : escapeHtml(dispCh);
      const embBadge = embModels.length > 0
        ? ` <span class="badge-nmr-emb-model" title="${escapeHtml(inst.embedded_nmr_ave_note || "")}">Model ${escapeHtml(embModels.join(","))}: NMR ave &middot; bad for training</span>`
        : "";
      const modelCell = nModels > 1
        ? `<span class="badge-models">${nModels} models</span>${embBadge}`
        : `1${embBadge}`;
      tr.innerHTML = `
        <td><a href="https://www.rcsb.org/structure/${inst.pdb_id}" target="_blank" rel="noopener"><b>${inst.pdb_id}</b></a>${avgBadge}${metBadge}</td>
        <td>${copyCell}</td>
        <td>${modelCell}</td>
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

    // Show target finding's exact (PDB, copy, model) if navigated via Structural Audit, else default first 3D instance
    const tf = opts && opts.targetFinding;
    const first3d = det.instances.findIndex((x) => Boolean(x.mol_block));
    setTimeout(() => {
      if (state.viewer) state.viewer.resize();
      if (tf && det.instances[tf.inst_idx]) {
        const tInst = det.instances[tf.inst_idx];
        const nM = tInst.n_models || 1;
        const mNums = Array.isArray(tInst.model_nums) && tInst.model_nums.length === nM
          ? tInst.model_nums
          : Array.from({ length: nM }, (_, i) => String(i + 1));
        const mIdx = Math.max(0, mNums.indexOf(String(tf.focus_model)));
        state.currentInstIdx = tf.inst_idx;
        state.currentCopyIdx = tf.copy_idx;
        state.currentModelIdx = mIdx;
        populateCopySelector(tInst, tf.copy_idx);
        populateModelSelector(tInst, tf.copy_idx, mIdx);
        resolveAndRenderSelection(tf.inst_idx, tf.copy_idx, mIdx, { keepAtomSelection: false, keepFinding: tf });
      } else if (first3d >= 0) {
        // Auto-focus first matching finding if an audit filter is active!
        let autoF = null;
        if (hasActiveAuditFilters() && state.structuralAudit && state.structuralAudit.by_gid) {
          const gFindings = (state.structuralAudit.by_gid[gid] || []).filter(matchesAuditFindingPredicate);
          if (gFindings.length > 0) autoF = gFindings[0];
        }
        if (autoF && det.instances[autoF.inst_idx]) {
          const aInst = det.instances[autoF.inst_idx];
          const nM = aInst.n_models || 1;
          const mNums = Array.isArray(aInst.model_nums) && aInst.model_nums.length === nM
            ? aInst.model_nums
            : Array.from({ length: nM }, (_, i) => String(i + 1));
          const mIdx = Math.max(0, mNums.indexOf(String(autoF.focus_model)));
          state.currentInstIdx = autoF.inst_idx;
          state.currentCopyIdx = autoF.copy_idx;
          state.currentModelIdx = mIdx;
          populateCopySelector(aInst, autoF.copy_idx);
          populateModelSelector(aInst, autoF.copy_idx, mIdx);
          resolveAndRenderSelection(autoF.inst_idx, autoF.copy_idx, mIdx, { keepAtomSelection: false, keepFinding: autoF });
        } else {
          display3DInstance(first3d);
        }
      }
    }, 50);
  }

  async function loadCandidateDetail(pdbId) {
    if (state.candidateDetailCache.has(pdbId)) {
      return state.candidateDetailCache.get(pdbId);
    }
    const url = `data/candidates/${encodeURIComponent(pdbId)}.json?v=${state.dataVersion}`;
    let lastErr = null;
    for (let attempt = 0; attempt < 3; attempt++) {
      try {
        const res = await fetch(url, { cache: "no-store" });
        if (res.ok) {
          const data = await res.json();
          state.candidateDetailCache.set(pdbId, data);
          return data;
        }
        lastErr = new Error(`HTTP ${res.status} loading candidate ${pdbId}`);
        if (res.status < 500) break;
      } catch (err) {
        lastErr = err;
      }
      await new Promise((r) => setTimeout(r, 350 * (attempt + 1)));
    }
    throw lastErr || new Error(`Candidate 2D/3D data unavailable for ${pdbId}`);
  }

  async function loadHistoricalExclusions() {
    if (state.historicalExclusions) return state.historicalExclusions;
    const res = await fetch(`data/historical_exclusions.json?v=${state.dataVersion}`, { cache: "no-store" });
    if (!res.ok) throw new Error("historical_exclusions.json not found");
    state.historicalExclusions = await res.json();
    return state.historicalExclusions;
  }

  function syncModalCandTriageButtons(pdbId) {
    const rev = getCandReview(pdbId);
    const v = rev.verdict || "";
    if ($("btn-cand-approve")) $("btn-cand-approve").classList.toggle("active", v === "approve");
    if ($("btn-cand-defer")) $("btn-cand-defer").classList.toggle("active", v === "defer");
    if ($("btn-cand-reject")) $("btn-cand-reject").classList.toggle("active", v === "reject");
    if ($("modal-user-note")) $("modal-user-note").value = rev.note || "";
  }

  async function openCandidateDetailModal(pdbId, listKind = "candidates") {
    state.candidateModalActive = true;
    state.candidateListKind = listKind;
    state.focusedFinding = null;
    state.modalAuditFilter = "all";

    const listArr = state.candidateListContext || [];
    state.currentFilteredPos = listArr.indexOf(pdbId);
    const totalF = listArr.length;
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
    if ($("modal-atlas-triage")) $("modal-atlas-triage").classList.add("hidden");
    if ($("modal-cand-triage")) $("modal-cand-triage").classList.remove("hidden");
    if ($("btn-dl-all-sdf")) $("btn-dl-all-sdf").classList.add("hidden");
    $("modal-title").textContent = `CANDIDATE ${pdbId}`;
    $("modal-name").textContent = "Loading candidate 2D & 3D deposited coordinates...";
    $("modal-svg").innerHTML = `<span class="svg-placeholder">Loading candidate 2D graph…</span>`;
    $("modal-diag-pills").innerHTML = "";
    $("modal-audit-note").textContent = "";
    $("viewer-caption").innerHTML = "";
    if ($("modal-cand-disclosures")) {
      $("modal-cand-disclosures").classList.add("hidden");
      $("modal-cand-disclosures").innerHTML = "";
    }
    if (state.viewer) {
      state.viewer.clear();
      state.viewer.render();
    }

    let cd = null;
    try {
      cd = await loadCandidateDetail(pdbId);
    } catch (err) {
      $("modal-name").textContent = `Error: ${err.message}`;
      return;
    }

    const isQuar = cd.reconciliation_status === "quarantined_ambiguous";
    const isExcl = cd.reconciliation_status === "excluded_previously_removed" || cd.reconciliation_status === "excluded_curator_decision" || listKind === "excluded";
    const defIdx = cd.default_copy_idx ?? 0;
    const defCp = cd.copies[defIdx] || cd.copies[0];
    const catMeta = (state.corpusAudit && state.corpusAudit.candidate_category_meta) || {};
    const cm = catMeta[cd.category] || { label: cd.category, desc: "" };

    if ($("modal-cand-triage")) $("modal-cand-triage").classList.toggle("hidden", isExcl);

    // Banner clearly separating candidate / quarantined / excluded from confirmed atlas
    const banner = $("modal-cand-banner");
    if (banner) {
      banner.classList.remove("hidden");
      banner.classList.toggle("is-quarantined", isQuar);
      banner.classList.toggle("is-excluded", isExcl);
      banner.innerHTML = isExcl
        ? `<span><b>HISTORICAL EXCLUSION (READ-ONLY) — PREVIOUSLY REMOVED FROM ATLAS</b> &middot; Matched <b>${escapeHtml(((cd.exclusion_info && cd.exclusion_info.matched_historical_ids) || []).join(", "))}</b> (commit ${escapeHtml((cd.exclusion_info && cd.exclusion_info.matched_commit) || "")}).</span><span>Read-only provenance view &middot; Excluded from active candidates &amp; atlas</span>`
        : isQuar
        ? `<span><b>QUARANTINED CANDIDATE — SEPARATE FROM CONFIRMED ATLAS &amp; ACTIVE REVIEW</b> &middot; Held out for separate review (${escapeHtml((cd.quarantine_info && cd.quarantine_info.code) || "ambiguous")}).</span><span>Exact deposited coordinates &middot; Never invents closed rings</span>`
        : `<span><b>CANDIDATE FOR REVIEW — SEPARATE FROM CONFIRMED ATLAS</b> &middot; Category: <b>${escapeHtml(cm.label)}</b> (priority: ${escapeHtml(cd.priority)})</span><span>Exact deposited coordinates &middot; Never invents closed rings</span>`;
    }

    // Build synthetic detail object compatible with the shared 2D/3D viewer engine
    const allAuthChains = [...new Set(cd.copies.flatMap((c) => c.auth_chains || []))];
    const copiesMeta = cd.copies.map((c, ci) => ({
      ch: c.auth_chains || [],
      asym: c.asym_ids || [],
      def: ci === defIdx ? 1 : 0,
      bp: c.binding_partners || [],
      met: [...new Set((c.metals || []).map((m) => m.el))],
      mbl: c.max_bond_len,
      no: c.n_outliers || 0,
      ov: c.n_overlaps || 0,
    }));
    const missingModelSummary = {};
    cd.copies.forEach((c, ci) => {
      const mbm = (c.ensemble && c.ensemble.missing_by_model) || {};
      for (const [mn, mlist] of Object.entries(mbm)) {
        if (Array.isArray(mlist) && mlist.length > 0) {
          missingModelSummary[`${ci}:${mn}`] = mlist.length;
        }
      }
    });
    const synthInst = {
      pdb_id: cd.pdb_id,
      method: (cd.method || []).join(", ") || "—",
      resolution: cd.res != null ? cd.res : null,
      release_date: cd.release || "",
      auth_chains: allAuthChains,
      displayed_chains: defCp.auth_chains || [],
      asym_ids: defCp.asym_ids || [],
      n_copies: cd.n_copies || cd.copies.length,
      default_copy_idx: defIdx,
      copies_meta: copiesMeta,
      missing_model_summary: missingModelSummary,
      n_models: cd.n_models || 1,
      model_nums: cd.model_nums || ["1"],
      mol_block: defCp.mol_block,
      res_atoms: defCp.res_atoms || [],
      ring_atoms: defCp.ring_atoms || [],
      metals: defCp.metals || [],
      has_receptor: Boolean(defCp.has_receptor),
      binding_partners: defCp.binding_partners || [],
      partner_chains: defCp.partner_chains || {},
      covalent_to_receptor: Boolean(defCp.covalent_to_receptor),
      mean_bfactor: defCp.mean_bfactor,
      training_flags: cd.training_flags || null,
    };

    const det = {
      id: `CAND:${cd.pdb_id}`,
      _isCandidate: true,
      _candRaw: cd,
      _candListKind: listKind,
      name: cd.title || cd.pdb_id,
      smiles: defCp.smiles || "",
      inchikey: defCp.inchikey || "",
      sequence: defCp.sequence || "",
      a2d: cd.a2d || [],
      instances: [synthInst],
    };
    state.currentDetail = det;

    $("modal-title").textContent = cd.pdb_id;
    $("modal-name").textContent = cd.title || "—";
    $("modal-old-id").classList.add("hidden");

    const confB = $("modal-conf-badge");
    confB.textContent = isExcl
      ? "Excluded (Historical Rejection)"
      : isQuar
      ? "Quarantined Candidate"
      : `Candidate · ${cm.label}`;
    confB.className = `badge ${isExcl ? "badge-excluded" : isQuar ? "badge-quarantined" : "badge-candidates-sep"}`;

    const canB = $("modal-canon-badge");
    canB.textContent = isExcl ? "READ-ONLY" : `${cd.priority.toUpperCase()} priority`;
    canB.className = `badge ${isExcl ? "badge-removed" : cd.priority === "high" ? "badge-warn-amber" : "badge-neutral"}`;
    $("modal-vilya-badge").classList.add("hidden");

    const tgtEl = $("modal-target-badges");
    if (tgtEl) {
      const bp = defCp.binding_partners || [];
      tgtEl.innerHTML = bp.length
        ? bp.map((p) => `<span class="badge badge-blue">${escapeHtml(p.toUpperCase())}-bound</span>`).join(" ")
        : `<span class="badge badge-neutral">Unbound / Standalone</span>`;
    }

    $("modal-audit-note").textContent = cd.reason || "";
    const dp = [];
    if ((defCp.n_overlaps || 0) > 0) dp.push(`<span class="badge badge-warn">OVERLAPS: ${defCp.n_overlaps}</span>`);
    if ((defCp.n_frags || 1) > 1) dp.push(`<span class="badge badge-warn">DISCONNECTED: ${defCp.n_frags} fragments</span>`);
    if ((defCp.symm_links || []).length > 0) dp.push(`<span class="badge badge-warn-amber">SYMMETRY LINKS: ${defCp.symm_links.length}</span>`);
    if ((defCp.missing_residues || []).length > 0) dp.push(`<span class="badge badge-warn-amber">UNMODELED RES: ${defCp.missing_residues.length}</span>`);
    if ((defCp.covalent_to_receptor_links || []).length > 0) dp.push(`<span class="badge badge-blue">COVALENT TO RECEPTOR</span>`);
    if (cd.target_fixed) dp.push(`<span class="badge badge-high">DKP TARGET FIXED (${escapeHtml(cd.target_fixed.to_ccd)})</span>`);
    if (dp.length === 0) dp.push(`<span class="badge badge-high">COMPLETE DEPOSITED COPY</span>`);
    $("modal-diag-pills").innerHTML = dp.join("");
    syncModalCandTriageButtons(cd.pdb_id);

    $("modal-svg").innerHTML = cd.svg || `<span class="svg-placeholder">No 2D SVG</span>`;

    const props = [
      ["Heavy Atoms", defCp.n_heavy],
      ["Mol. Weight", `${(defCp.mol_weight || 0).toFixed(1)} Da`],
      ["Max Ring", `${defCp.max_ring_size} atoms`],
      ["Fragments", defCp.n_frags || 1],
      ["AU Copies", cd.n_copies || 1],
      ["Models", cd.n_models || 1],
      ["Chains", (defCp.auth_chains || []).join(", ") || "—"],
      ["Asym ID(s)", (defCp.asym_ids || []).join(", ") || "—"],
      ["Resolution", cd.res != null ? `${cd.res.toFixed(2)} Å` : "N/A"],
      ["Release", cd.release || "—"],
      ["Max Bond", defCp.max_bond_len != null ? `${defCp.max_bond_len} Å` : "—"],
      ["Mean B-fac", defCp.mean_bfactor != null ? `${defCp.mean_bfactor}` : "—"],
    ];
    $("modal-props").innerHTML = props
      .map(([k, v]) => `<div class="prop-item"><div class="prop-k">${k}</div><div class="prop-v">${escapeHtml(String(v))}</div></div>`)
      .join("");

    $("modal-cyc-tags").innerHTML = (cd.raw_terms || [])
      .map((rt) => `<span class="raw-syn-chip">${escapeHtml(rt)}</span>`)
      .join("") || `<span class="panel-note">—</span>`;

    $("modal-reason-tags").innerHTML = (cd.sources || [])
      .map((s) => `<span class="src-chip">${escapeHtml(s)}</span>`)
      .join("") || `<span class="panel-note">—</span>`;

    $("modal-iso-section").classList.add("hidden");

    const termsSec = $("modal-terms-section");
    if (termsSec) {
      const tmList = cd.terms || [];
      if (tmList.length > 0) {
        termsSec.classList.remove("hidden");
        $("modal-term-tags").innerHTML = tmList
          .map((tid) => {
            const tObj = state.termById.get(tid);
            return `<span class="badge badge-term">${escapeHtml(tObj ? tObj.label : tid)}</span>`;
          })
          .join(" ");
      } else {
        termsSec.classList.add("hidden");
      }
    }

    $("modal-seq").textContent = defCp.sequence || "—";
    $("modal-smiles").textContent = defCp.smiles || "—";
    $("modal-inchikey").textContent = defCp.inchikey || "—";

    // Populate PDB selector & AU Copies table
    const sel = $("conformer-select");
    sel.innerHTML = "";
    const opt = document.createElement("option");
    opt.value = "0";
    const rStr = cd.res != null ? `${cd.res.toFixed(2)}Å` : synthInst.method.split(",")[0];
    opt.textContent = `${cd.pdb_id} (${cd.n_copies} ${cd.n_copies > 1 ? "copies" : "copy"}, ${cd.n_models} ${cd.n_models > 1 ? "models" : "model"}, ${rStr})`;
    sel.appendChild(opt);

    $("modal-pdb-count").textContent = `Deposited AU Copies in ${cd.pdb_id} (${cd.copies.length} ${cd.copies.length > 1 ? "copies" : "copy"}, ${cd.n_models} ${cd.n_models > 1 ? "models" : "model"})`;
    const tbody = $("modal-pdb-tbody");
    tbody.innerHTML = cd.copies
      .map((cp, ci) => {
        const ctx = (cp.binding_partners || []).length ? cp.binding_partners.join("+").toUpperCase() : "Unbound";
        return `
          <tr data-cand-copy-row="${ci}" class="${ci === defIdx ? "active-row" : ""}">
            <td><a href="https://www.rcsb.org/structure/${escapeHtml(cd.pdb_id)}" target="_blank" rel="noopener"><b>${escapeHtml(cd.pdb_id)}</b></a></td>
            <td>Ch ${escapeHtml((cp.auth_chains || []).join(","))} <span style="color:var(--text-muted);font-size:0.7rem">(asym ${escapeHtml((cp.asym_ids || []).join(","))}${ci === defIdx ? ", default" : ""})</span></td>
            <td>${cd.n_models > 1 ? `<span class="badge-models">${cd.n_models} models</span>` : "1"}</td>
            <td>${escapeHtml(synthInst.method.replace("X-RAY DIFFRACTION", "X-RAY").replace("SOLUTION NMR", "NMR").replace("ELECTRON MICROSCOPY", "Cryo-EM"))}</td>
            <td>${cd.res != null ? cd.res.toFixed(2) : "—"}</td>
            <td>${cp.n_heavy} HA · ring ${cp.max_ring_size}</td>
            <td>${escapeHtml(ctx)}</td>
            <td><button class="btn-mini cand-copy-btn" data-cidx="${ci}" type="button">View Copy ${ci + 1}</button></td>
          </tr>
        `;
      })
      .join("");

    for (const b of tbody.querySelectorAll(".cand-copy-btn")) {
      b.addEventListener("click", () => {
        const ci = Number(b.dataset.cidx);
        selectCopy(ci);
        for (const tr of tbody.querySelectorAll("tr")) {
          tr.classList.toggle("active-row", Number(tr.dataset.candCopyRow) === ci);
        }
      });
    }

    setTimeout(() => {
      if (state.viewer) state.viewer.resize();
      display3DInstance(0);
    }, 50);
  }

  function closeDetailModal() {
    $("detail-modal").classList.add("hidden");
    document.body.style.overflow = "";
    state.candidateModalActive = false;
    if ($("modal-cand-banner")) $("modal-cand-banner").classList.add("hidden");
    if ($("modal-atlas-triage")) $("modal-atlas-triage").classList.remove("hidden");
    if ($("modal-cand-triage")) $("modal-cand-triage").classList.add("hidden");
    if ($("modal-cand-disclosures")) {
      $("modal-cand-disclosures").classList.add("hidden");
      $("modal-cand-disclosures").innerHTML = "";
    }
    if ($("btn-dl-all-sdf")) $("btn-dl-all-sdf").classList.remove("hidden");
    state.displaySeq += 1;
    state.activeView = null;
    state.selectedAtomSerial = null;
    state.selectedMetalIdx = null;
    state.selectedOutlierKey = null;
    state.focusedFinding = null;
    state.parsedMol = null;
    setViewerLoadStatus("");
    const panel = $("bond-outliers-panel");
    if (panel) {
      panel.classList.add("hidden");
      panel.innerHTML = "";
    }
    const afPanel = $("audit-findings-panel");
    if (afPanel) {
      afPanel.classList.add("hidden");
      afPanel.innerHTML = "";
    }
    if (state.viewer) {
      state.viewer.removeAllLabels();
      state.viewer.removeAllShapes();
      state.viewer.spin(false);
    }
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
    state.haMax = HA_LIMIT;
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
    state.auditStatus = "all";
    state.auditReason = "all";
    state.auditSeverity = "all";
    state.auditEvidence = "all";
    state.termFilter = "all";
    state.globalFindingPos = 0;
    state.page = 1;

    $("search-input").value = "";
    $("verdict-select").value = "all";
    $("diag-select").value = "all";
    if ($("audit-status-select")) $("audit-status-select").value = "all";
    if ($("audit-reason-select")) $("audit-reason-select").value = "all";
    if ($("audit-severity-select")) $("audit-severity-select").value = "all";
    if ($("audit-evidence-select")) $("audit-evidence-select").value = "all";
    if ($("term-select")) $("term-select").value = "all";
    $("ha-min").value = "0";
    $("ha-max").value = String(HA_LIMIT);
    $("ha-slider-min").value = "0";
    $("ha-slider-max").value = String(HA_LIMIT);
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

    if (name === "newly_suspected") {
      setWorkspaceMode("atlas");
      state.auditStatus = "new";
      if ($("audit-status-select")) $("audit-status-select").value = "new";
      setInspectMode(true);
    } else if (name === "ha_le256") {
      state.haMin = 0;
      state.haMax = 256;
      $("ha-min").value = "0";
      $("ha-max").value = "256";
      $("ha-slider-min").value = "0";
      $("ha-slider-max").value = "256";
    } else if (name === "ha_le96") {
      state.haMin = 0;
      state.haMax = 96;
      $("ha-min").value = "0";
      $("ha-max").value = "96";
      $("ha-slider-min").value = "0";
      $("ha-slider-max").value = "96";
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
    } else if (name === "protein") {
      state.receptor = "protein";
      $("receptor-select").value = "protein";
    } else if (name === "dna") {
      state.receptor = "dna";
      $("receptor-select").value = "dna";
    } else if (name === "rna") {
      state.receptor = "rna";
      $("receptor-select").value = "rna";
    } else if (name === "bound") {
      state.receptor = "bound";
      $("receptor-select").value = "bound";
    }
    updateSliderVisual();
    applyFiltersAndRender();
  }

  function setWorkspaceMode(mode, tab = null) {
    state.workspaceMode = mode === "corpus" ? "corpus" : "atlas";
    if (tab) state.wsTab = tab;
    const isCorpus = state.workspaceMode === "corpus";
    const mainLayout = document.querySelector("main.layout");
    const statsStrip = $("stats-strip");
    const wsSec = $("corpus-workspace");
    if (mainLayout) mainLayout.classList.toggle("hidden", isCorpus);
    if (statsStrip) statsStrip.classList.toggle("hidden", isCorpus);
    if (wsSec) wsSec.classList.toggle("hidden", !isCorpus);
    const btnWs = $("btn-corpus-workspace");
    if (btnWs) btnWs.classList.toggle("active", isCorpus);

    if (isCorpus) {
      for (const b of $("corpus-ws-tabs").querySelectorAll(".seg-btn")) {
        b.classList.toggle("active", b.dataset.wstab === state.wsTab);
      }
      if ($("ws-panel-candidates")) $("ws-panel-candidates").classList.toggle("hidden", state.wsTab !== "candidates");
      if ($("ws-panel-quarantined")) $("ws-panel-quarantined").classList.toggle("hidden", state.wsTab !== "quarantined");
      if ($("ws-panel-excluded")) $("ws-panel-excluded").classList.toggle("hidden", state.wsTab !== "excluded");
      if ($("ws-panel-terms")) $("ws-panel-terms").classList.toggle("hidden", state.wsTab !== "terms");
      if (state.wsTab === "candidates") renderCandidatesWorkspace();
      else if (state.wsTab === "quarantined") renderQuarantinedWorkspace();
      else if (state.wsTab === "excluded") renderExcludedWorkspace();
      else renderTermAuditWorkspace();
    }
  }

  function buildCandidateCardHtml(c, catMeta, kind) {
    const cm = catMeta[c.category] || { label: c.category, desc: "" };
    const rev = getCandReview(c.pdb_id);
    const verdictClass = rev.verdict ? `card-verdict-${rev.verdict}` : "";
    const verdictBadge =
      rev.verdict === "approve"
        ? `<span class="badge badge-high">✓ APPROVE</span>`
        : rev.verdict === "reject"
        ? `<span class="badge badge-removed">✕ REJECT</span>`
        : rev.verdict === "defer"
        ? `<span class="badge badge-low">? DEFER</span>`
        : "";
    const prioBadge = kind === "quarantined"
      ? `<span class="badge badge-quarantined">${escapeHtml(c.quarantine_code || "quarantined")}</span>`
      : `<span class="af-sev ${c.priority === "high" ? "high" : c.priority === "medium" ? "medium" : "low"}">${escapeHtml(c.priority)}</span>`;

    const diagPills = [];
    if (c.bad_for_training) diagPills.push(`<span class="badge-training-bad" title="${escapeHtml(c.training_flag_reason || "Flagged bad for training")}">${escapeHtml(c.training_flag_label || "bad for training")}</span>`);
    if (Array.isArray(c.metals) && c.metals.length > 0) diagPills.push(`<span class="badge-metal" title="Non-covalent coordinated virtual metal ion(s) rendered in 3D (not part of the 2D covalent graph)">+Virtual ${escapeHtml(c.metals.join(", "))}</span>`);
    if (c.whole_over_256_ha) diagPills.push(`<span class="badge-cand-disc" title="Full deposited chain is over 256 HA as a whole (${escapeHtml(String(c.whole_chain_modeled_ha || ">256"))} modeled HA + unmodeled residues); only the cyclic-peptide fragment is shown">Whole chain &gt;256 HA</span>`);
    if ((c.n_frags || 1) > 1) diagPills.push(`<span class="badge-cand-disc">${c.n_frags} frags (open)</span>`);
    if (c.has_missing_disclosure) diagPills.push(`<span class="badge-cand-disc">Missing res/atoms</span>`);
    if (c.has_symm_links) diagPills.push(`<span class="badge-cand-disc">Symm link</span>`);
    if (c.has_receptor_links) diagPills.push(`<span class="badge-cand-disc">Cov-receptor</span>`);
    if (c.has_nb_close_contacts) diagPills.push(`<span class="badge-cand-disc">Unbonded close contact</span>`);
    if (c.target_fixed) {
      diagPills.push(`<span class="badge-dkp-fixed" title="${escapeHtml(c.target_fixed.note)}">Target fixed: ${escapeHtml(c.target_fixed.from_ccd)} &rarr; ${escapeHtml(c.target_fixed.to_ccd)}</span>`);
    }
    if (Array.isArray(c.atlas_related) && c.atlas_related.length > 0) {
      const ar = c.atlas_related[0];
      const relPrefix = ar.match_type === "exact_2d_graph_in_confirmed_atlas"
        ? "Exact 2D graph in"
        : ar.match_type === "exact_sequence_in_confirmed_atlas"
          ? "Exact seq in"
          : "Related to";
      diagPills.push(`<button class="badge-atlas-rel" data-jump-atlas="${escapeHtml(ar.gid)}" type="button" title="Related confirmed atlas entry (not a rejection): ${escapeHtml(ar.name || ar.gid)}">${relPrefix} ${escapeHtml(ar.gid)} &rarr;</button>`);
    }

    const cachedChunk = c.sc != null ? state.candSvgCache.get(c.sc) : null;
    const svgHtml = cachedChunk && cachedChunk[c.pdb_id]
      ? cachedChunk[c.pdb_id]
      : `<span class="svg-placeholder">Rendering 2D graph...</span>`;

    const termPills = (c.terms || [])
      .slice(0, 3)
      .map((tid) => {
        const tObj = state.termById.get(tid);
        return `<span class="badge badge-term">${escapeHtml(tObj ? tObj.label.slice(0, 24) : tid)}</span>`;
      })
      .join("");
    const methShort = (c.method || [])
      .map((m) => m.replace("X-RAY DIFFRACTION", "X-Ray").replace("SOLUTION NMR", "NMR").replace("ELECTRON MICROSCOPY", "Cryo-EM"))
      .join("/");
    const resStr = c.res != null ? `${c.res.toFixed(2)}Å` : (methShort || "N/A");
    const svgBoxId = kind === "quarantined" ? `quar-svg-${c.pdb_id}` : `cand-svg-${c.pdb_id}`;
    const vAttr = kind === "quarantined" ? "data-qverdict" : "data-cverdict";
    const pAttr = kind === "quarantined" ? "data-qpdb" : "data-cpdb";

    return `
      <article class="cp-card ${verdictClass}" data-cand-card="${escapeHtml(c.pdb_id)}">
        <div class="card-top">
          <span class="card-id">${escapeHtml(c.pdb_id)}${c.chain ? ` <small style="color:#94a3b8">Ch ${escapeHtml(c.chain)}</small>` : ""}</span>
          <div class="card-badges">${verdictBadge}${prioBadge}</div>
        </div>
        <div class="card-svg" id="${svgBoxId}">${svgHtml}</div>
        <div class="card-body">
          <div class="cand-card-cat" title="${escapeHtml(cm.desc || cm.label)}">${escapeHtml(cm.label)}</div>
          <div class="card-name" title="${escapeHtml(c.title || "")}">${escapeHtml(c.title || "—")}</div>
          ${diagPills.length ? `<div class="card-diag-row">${diagPills.join("")}</div>` : ""}
          <div class="metrics-row">
            <span class="metric-pill">HA <b>${c.n_heavy != null ? c.n_heavy : "—"}</b></span>
            <span class="metric-pill">Ring <b>${c.max_ring != null ? c.max_ring : "—"}</b></span>
            <span class="metric-pill">Copies <b>${c.n_copies || 1}</b></span>
            <span class="metric-pill">Models <b>${c.n_models || 1}</b></span>
            <span class="metric-pill"><b>${escapeHtml(resStr)}</b></span>
          </div>
          ${termPills ? `<div class="pdb-pills">${termPills}</div>` : ""}
          <div class="cand-card-triage-row">
            <button class="btn-triage t-keep ${rev.verdict === "approve" ? "active" : ""}" ${vAttr}="approve" ${pAttr}="${escapeHtml(c.pdb_id)}" type="button">Approve</button>
            <button class="btn-triage t-unsure ${rev.verdict === "defer" ? "active" : ""}" ${vAttr}="defer" ${pAttr}="${escapeHtml(c.pdb_id)}" type="button">Defer</button>
            <button class="btn-triage t-remove ${rev.verdict === "reject" ? "active" : ""}" ${vAttr}="reject" ${pAttr}="${escapeHtml(c.pdb_id)}" type="button">Reject</button>
          </div>
        </div>
      </article>
    `;
  }

  function renderCandPagination(totalPages) {
    const el = $("cand-pagination");
    if (!el) return;
    if (totalPages <= 1) {
      el.innerHTML = "";
      return;
    }
    const cur = state.candPage;
    const btns = [];
    btns.push(`<button class="page-btn" data-cp="${cur - 1}" ${cur <= 1 ? "disabled" : ""}>&larr; Prev</button>`);
    const pages = new Set([1, totalPages, cur - 2, cur - 1, cur, cur + 1, cur + 2]);
    const sorted = [...pages].filter((p) => p >= 1 && p <= totalPages).sort((a, b) => a - b);
    let prev = 0;
    for (const p of sorted) {
      if (prev && p - prev > 1) {
        btns.push(`<button class="page-btn page-ellipsis-btn" type="button" title="Click to enter a page number">&hellip;</button>`);
      }
      btns.push(`<button class="page-btn ${p === cur ? "active" : ""}" data-cp="${p}">${p}</button>`);
      prev = p;
    }
    btns.push(`<button class="page-btn" data-cp="${cur + 1}" ${cur >= totalPages ? "disabled" : ""}>Next &rarr;</button>`);
    el.innerHTML = btns.join("");
    const goToCandPage = (target) => {
      if (target >= 1 && target <= totalPages && target !== state.candPage) {
        state.candPage = target;
        renderCandidatesWorkspace();
        window.scrollTo({ top: 0, behavior: "smooth" });
        return true;
      }
      return false;
    };
    for (const b of el.querySelectorAll(".page-btn[data-cp]")) {
      b.addEventListener("click", () => goToCandPage(Number(b.dataset.cp)));
    }
    attachEllipsisJump(el, totalPages, goToCandPage);
  }

  async function renderCandidatesWorkspace() {
    const tbody = $("cand-tbody");
    const grid = $("cand-cards-grid");
    const tableWrap = $("cand-table-wrap");
    if (!tbody || !grid || !state.corpusAudit) return;
    const cands = state.corpusAudit.candidates || [];
    const catMeta = state.corpusAudit.candidate_category_meta || {};
    const q = state.candSearch.trim().toLowerCase();

    const filtered = cands.filter((c) => {
      if (state.candCat !== "all" && c.category !== state.candCat) return false;
      if (state.candPrio !== "all" && c.priority !== state.candPrio) return false;
      if (state.candTerm !== "all" && !(Array.isArray(c.terms) && c.terms.includes(state.candTerm))) return false;
      if (state.candVerdict !== "all") {
        const v = getCandReview(c.pdb_id).verdict || "";
        if (state.candVerdict === "unreviewed" && v !== "") return false;
        if (state.candVerdict !== "unreviewed" && v !== state.candVerdict) return false;
      }
      if (q) {
        const hay = [
          c.pdb_id,
          c.title,
          c.seq,
          c.category,
          c.reason,
          (c.terms || []).join(" "),
          (c.raw_terms || []).join(" "),
        ]
          .join(" ")
          .toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    // Apply sort
    const prioRank = { high: 0, medium: 1, low: 2 };
    if (state.candSort === "ha_asc") {
      filtered.sort((a, b) => (a.n_heavy ?? 9999) - (b.n_heavy ?? 9999) || a.pdb_id.localeCompare(b.pdb_id));
    } else if (state.candSort === "ha_desc") {
      filtered.sort((a, b) => (b.n_heavy ?? -1) - (a.n_heavy ?? -1) || a.pdb_id.localeCompare(b.pdb_id));
    } else if (state.candSort === "ring_desc") {
      filtered.sort((a, b) => (b.max_ring ?? -1) - (a.max_ring ?? -1) || a.pdb_id.localeCompare(b.pdb_id));
    } else if (state.candSort === "res_asc") {
      filtered.sort((a, b) => (a.res ?? 999) - (b.res ?? 999) || a.pdb_id.localeCompare(b.pdb_id));
    } else if (state.candSort === "date_desc") {
      filtered.sort((a, b) => (b.release || "").localeCompare(a.release || "") || a.pdb_id.localeCompare(b.pdb_id));
    } else if (state.candSort === "pdb_asc") {
      filtered.sort((a, b) => a.pdb_id.localeCompare(b.pdb_id));
    } else {
      filtered.sort((a, b) => (prioRank[a.priority] ?? 3) - (prioRank[b.priority] ?? 3));
    }

    const total = filtered.length;
    const perPage = state.candPerPage || 48;
    const totalPages = Math.max(1, Math.ceil(total / perPage));
    if (state.candPage > totalPages) state.candPage = totalPages;
    const start = (state.candPage - 1) * perPage;
    const end = Math.min(start + perPage, total);
    const slice = filtered.slice(start, end);
    const filteredIds = filtered.map((c) => c.pdb_id);

    if ($("cand-results-count")) {
      $("cand-results-count").textContent =
        total === 0
          ? `0 matching candidate entries (of ${fmtInt(cands.length)} reconciled active candidates)`
          : `Showing ${start + 1}–${end} of ${fmtInt(total)} matching active candidates (${fmtInt(cands.length)} total; 100% with 2D/3D views)`;
    }

    const isGrid = state.candViewMode === "grid";
    grid.classList.toggle("hidden", !isGrid);
    if (tableWrap) tableWrap.classList.toggle("hidden", isGrid);
    if ($("btn-cand-grid")) $("btn-cand-grid").classList.toggle("active", isGrid);
    if ($("btn-cand-table")) $("btn-cand-table").classList.toggle("active", !isGrid);

    const renderSeq = ++state.candRenderSeq;

    if (isGrid) {
      grid.innerHTML = slice.length
        ? slice.map((c) => buildCandidateCardHtml(c, catMeta, "candidates")).join("")
        : `<div class="panel-note" style="padding:20px">No candidate entries match the current filters.</div>`;

      for (const card of grid.querySelectorAll("[data-cand-card]")) {
        card.addEventListener("click", (e) => {
          if (e.target.closest("[data-cverdict]") || e.target.closest("[data-jump-atlas]")) return;
          state.candidateListContext = filteredIds;
          openCandidateDetailModal(card.dataset.candCard, "candidates");
        });
      }
      for (const b of grid.querySelectorAll("[data-jump-atlas]")) {
        b.addEventListener("click", (e) => {
          e.stopPropagation();
          setWorkspaceMode("atlas");
          openDetailModal(b.dataset.jumpAtlas);
        });
      }
      for (const b of grid.querySelectorAll("[data-cverdict]")) {
        b.addEventListener("click", (e) => {
          e.stopPropagation();
          const pid = b.dataset.cpdb;
          const v = b.dataset.cverdict;
          const cur = getCandReview(pid).verdict;
          setCandVerdict(pid, cur === v ? "" : v);
        });
      }

      renderCandPagination(totalPages);

      if (slice.length > 0) {
        const neededChunks = [...new Set(slice.map((c) => c.sc).filter((x) => x != null))];
        await Promise.all(neededChunks.map((cid) => loadCandSvgChunk(cid)));
        if (renderSeq !== state.candRenderSeq) return;
        for (const c of slice) {
          const box = document.getElementById(`cand-svg-${c.pdb_id}`);
          if (!box) continue;
          const chunk = c.sc != null ? state.candSvgCache.get(c.sc) : null;
          const svg = chunk && chunk[c.pdb_id];
          if (svg) box.innerHTML = svg;
          else box.innerHTML = `<span class="svg-placeholder">2D preview unavailable</span>`;
        }
      }
      return;
    }

    tbody.innerHTML = slice
      .map((c) => {
        const cm = catMeta[c.category] || { label: c.category, desc: "" };
        const prioBadge = `<span class="af-sev ${c.priority === "high" ? "high" : c.priority === "medium" ? "medium" : "low"}">${escapeHtml(c.priority)}</span>`;
        const termBadges = (c.terms || [])
          .slice(0, 4)
          .map((tid) => {
            const tObj = state.termById.get(tid);
            return `<span class="badge badge-term">${escapeHtml(tObj ? tObj.label.slice(0, 26) : tid)}</span>`;
          })
          .join(" ");
        const rawChips = (c.raw_terms || [])
          .map((rw) => `<span class="raw-syn-chip">${escapeHtml(rw)}</span>`)
          .join("");
        const srcChips = (c.sources || [])
          .map((s) => `<span class="src-chip">${escapeHtml(s)}</span>`)
          .join("");
        const methShort = (c.method || [])
          .map((m) => m.replace("X-RAY DIFFRACTION", "X-Ray").replace("SOLUTION NMR", "NMR").replace("ELECTRON MICROSCOPY", "Cryo-EM"))
          .join(", ");
        const rev = getCandReview(c.pdb_id);
        const targetFixBadge = c.target_fixed
          ? `<div class="badge-dkp-fixed" title="${escapeHtml(c.target_fixed.note)}">Target fixed: ${escapeHtml(c.target_fixed.from_ccd)} &rarr; ${escapeHtml(c.target_fixed.to_ccd)}</div>`
          : "";
        const atlasRelHtml = Array.isArray(c.atlas_related) && c.atlas_related.length > 0
          ? c.atlas_related.slice(0, 2).map((ar) => {
              const relPrefix = ar.match_type === "exact_2d_graph_in_confirmed_atlas"
                ? "Exact 2D graph in"
                : ar.match_type === "exact_sequence_in_confirmed_atlas"
                  ? "Exact seq in"
                  : "Related to";
              return `<button class="badge-atlas-rel" data-jump-atlas="${escapeHtml(ar.gid)}" type="button" title="Related confirmed atlas entry (not a rejection): ${escapeHtml(ar.name || ar.gid)}">${relPrefix} ${escapeHtml(ar.gid)} &rarr;</button>`;
            }).join(" ")
          : "";
        const discChips = [];
        if (c.bad_for_training) discChips.push(`<span class="badge-training-bad" title="${escapeHtml(c.training_flag_reason || "Flagged bad for training")}">${escapeHtml(c.training_flag_label || "bad for training")}</span>`);
        if (Array.isArray(c.metals) && c.metals.length > 0) discChips.push(`<span class="badge-metal" title="Non-covalent coordinated virtual metal ion(s) rendered in 3D (not part of the 2D covalent graph)">+Virtual ${escapeHtml(c.metals.join(", "))}</span>`);
        if (c.whole_over_256_ha) discChips.push(`<span class="badge-cand-disc" title="Full deposited chain is over 256 HA as a whole (${escapeHtml(String(c.whole_chain_modeled_ha || ">256"))} modeled HA + unmodeled residues); only the cyclic-peptide fragment is shown">Whole chain &gt;256 HA</span>`);
        if ((c.n_frags || 1) > 1) discChips.push(`<span class="badge-cand-disc">${c.n_frags} frags (open)</span>`);
        if (c.has_missing_disclosure) discChips.push(`<span class="badge-cand-disc">Missing res/atoms</span>`);
        if (c.has_symm_links) discChips.push(`<span class="badge-cand-disc">Symm link</span>`);
        if (c.has_receptor_links) discChips.push(`<span class="badge-cand-disc">Cov-receptor</span>`);
        if (c.has_nb_close_contacts) discChips.push(`<span class="badge-cand-disc">Unbonded close contact</span>`);
        return `
          <tr>
            <td style="white-space:nowrap">
              <div><b style="font-family:'JetBrains Mono',monospace;font-size:0.88rem;color:#e2e8f0">${escapeHtml(c.pdb_id)}</b></div>
              ${c.chain ? `<div style="font-family:'JetBrains Mono',monospace;font-size:0.69rem;color:var(--text-muted)">Ch ${escapeHtml(c.chain)}${c.asym ? ` (asym ${escapeHtml(c.asym)})` : ""}</div>` : ""}
              <div><button class="btn-inspect-2d3d" data-cand-open="${escapeHtml(c.pdb_id)}" type="button">Inspect 2D / 3D</button></div>
              <div style="margin-top:4px"><a href="https://www.rcsb.org/structure/${escapeHtml(c.pdb_id)}" target="_blank" rel="noopener" style="font-size:0.68rem;color:var(--text-muted)">RCSB Entry &nearr;</a></div>
            </td>
            <td>
              <div>${prioBadge}</div>
              <div style="font-weight:600;font-size:0.77rem;margin-top:3px" title="${escapeHtml(cm.desc)}">${escapeHtml(cm.label)}</div>
              ${targetFixBadge}
              ${atlasRelHtml ? `<div style="margin-top:2px">${atlasRelHtml}</div>` : ""}
            </td>
            <td style="max-width:300px">
              <div style="font-weight:500">${escapeHtml(c.title || "—")}</div>
              ${c.seq ? `<code style="display:block;margin-top:3px;font-size:0.69rem;color:#93c5fd;word-break:break-all">${escapeHtml(c.seq)}</code>` : ""}
            </td>
            <td style="font-family:'JetBrains Mono',monospace;font-size:0.74rem;white-space:nowrap">
              <div>HA: <b>${c.n_heavy != null ? c.n_heavy : "—"}</b></div>
              <div>Ring: <b>${c.max_ring != null ? c.max_ring : "—"}</b></div>
              <div style="color:var(--text-muted)">${c.n_copies || 1} ${(c.n_copies || 1) > 1 ? "copies" : "copy"} &middot; ${c.n_models || 1}m</div>
            </td>
            <td style="font-size:0.74rem;white-space:nowrap">
              <div>${escapeHtml(methShort || "—")}</div>
              <div style="color:var(--text-muted)">${c.res != null ? `${c.res.toFixed(2)} Å` : "N/A"} &middot; ${escapeHtml(c.release || "")}</div>
            </td>
            <td style="max-width:240px">
              <div style="display:flex;flex-wrap:wrap;gap:3px;margin-bottom:3px">${termBadges}</div>
              <div>${rawChips}</div>
            </td>
            <td style="max-width:320px;font-size:0.74rem">
              <div>${escapeHtml(c.reason)}</div>
              ${discChips.length ? `<div style="margin-top:3px">${discChips.join("")}</div>` : ""}
              <div style="margin-top:3px">${srcChips}</div>
            </td>
            <td>
              <div class="cand-triage-wrap">
                <div class="cand-triage-btns">
                  <button class="btn-triage t-keep ${rev.verdict === "approve" ? "active" : ""}" data-cverdict="approve" data-cpdb="${escapeHtml(c.pdb_id)}" type="button">Approve</button>
                  <button class="btn-triage t-unsure ${rev.verdict === "defer" ? "active" : ""}" data-cverdict="defer" data-cpdb="${escapeHtml(c.pdb_id)}" type="button">Defer</button>
                  <button class="btn-triage t-remove ${rev.verdict === "reject" ? "active" : ""}" data-cverdict="reject" data-cpdb="${escapeHtml(c.pdb_id)}" type="button">Reject</button>
                </div>
                <input class="cand-note-input" data-cnote="${escapeHtml(c.pdb_id)}" type="text" value="${escapeHtml(rev.note || "")}" placeholder="Curator note..." />
              </div>
            </td>
          </tr>
        `;
      })
      .join("");

    renderCandPagination(totalPages);

    for (const b of tbody.querySelectorAll("[data-cand-open]")) {
      b.addEventListener("click", () => {
        state.candidateListContext = filteredIds;
        openCandidateDetailModal(b.dataset.candOpen, "candidates");
      });
    }
    for (const b of tbody.querySelectorAll("[data-jump-atlas]")) {
      b.addEventListener("click", () => {
        setWorkspaceMode("atlas");
        openDetailModal(b.dataset.jumpAtlas);
      });
    }
    for (const b of tbody.querySelectorAll("[data-cverdict]")) {
      b.addEventListener("click", () => {
        const pid = b.dataset.cpdb;
        const v = b.dataset.cverdict;
        const cur = getCandReview(pid).verdict;
        setCandVerdict(pid, cur === v ? "" : v);
      });
    }
    for (const inp of tbody.querySelectorAll("[data-cnote]")) {
      inp.addEventListener("input", (e) => setCandNote(inp.dataset.cnote, e.target.value));
    }
  }

  async function renderQuarantinedWorkspace() {
    const tbody = $("quar-tbody");
    const grid = $("quar-cards-grid");
    const tableWrap = $("quar-table-wrap");
    if (!tbody || !grid || !state.corpusAudit) return;
    const quars = state.corpusAudit.quarantined_ambiguous || [];
    const catMeta = state.corpusAudit.candidate_category_meta || {};
    const quarIds = quars.map((c) => c.pdb_id);
    if ($("quar-results-count")) {
      $("quar-results-count").textContent = `${quars.length} quarantined / ambiguous candidates held separately from the active review list (all ${quars.length} have interactive 2D/3D inspection views).`;
    }
    const isGrid = state.quarViewMode === "grid";
    grid.classList.toggle("hidden", !isGrid);
    if (tableWrap) tableWrap.classList.toggle("hidden", isGrid);
    if ($("btn-quar-grid")) $("btn-quar-grid").classList.toggle("active", isGrid);
    if ($("btn-quar-table")) $("btn-quar-table").classList.toggle("active", !isGrid);

    const renderSeq = ++state.quarRenderSeq;

    if (isGrid) {
      grid.innerHTML = quars.length
        ? quars.map((c) => buildCandidateCardHtml(c, catMeta, "quarantined")).join("")
        : `<div class="panel-note" style="padding:20px">0 quarantined / ambiguous items remaining (all previously quarantined items have been resolved into Historical Exclusions).</div>`;
      for (const card of grid.querySelectorAll("[data-cand-card]")) {
        card.addEventListener("click", (e) => {
          if (e.target.closest("[data-qverdict]") || e.target.closest("[data-jump-atlas]")) return;
          state.candidateListContext = quarIds;
          openCandidateDetailModal(card.dataset.candCard, "quarantined");
        });
      }
      for (const b of grid.querySelectorAll("[data-qverdict]")) {
        b.addEventListener("click", (e) => {
          e.stopPropagation();
          const pid = b.dataset.qpdb;
          const v = b.dataset.qverdict;
          const cur = getCandReview(pid).verdict;
          setCandVerdict(pid, cur === v ? "" : v);
        });
      }
      const neededChunks = [...new Set(quars.map((c) => c.sc).filter((x) => x != null))];
      await Promise.all(neededChunks.map((cid) => loadCandSvgChunk(cid)));
      if (renderSeq !== state.quarRenderSeq) return;
      for (const c of quars) {
        const box = document.getElementById(`quar-svg-${c.pdb_id}`);
        if (!box) continue;
        const chunk = c.sc != null ? state.candSvgCache.get(c.sc) : null;
        const svg = chunk && chunk[c.pdb_id];
        if (svg) box.innerHTML = svg;
        else box.innerHTML = `<span class="svg-placeholder">2D preview unavailable</span>`;
      }
      return;
    }

    tbody.innerHTML = quars
      .map((c) => {
        const cm = catMeta[c.category] || { label: c.category };
        const rev = getCandReview(c.pdb_id);
        const relHist = (c.related_historical_ids || []).length
          ? `<div style="margin-top:4px;font-size:0.71rem;color:var(--text-muted)">Related historical: <code>${escapeHtml(c.related_historical_ids.join(", "))}</code>${c.related_commit ? ` (<code>${escapeHtml(c.related_commit)}</code>)` : ""}</div>`
          : "";
        return `
          <tr>
            <td style="white-space:nowrap">
              <div><b style="font-family:'JetBrains Mono',monospace;font-size:0.88rem;color:#fde68a">${escapeHtml(c.pdb_id)}</b></div>
              ${c.chain ? `<div style="font-family:'JetBrains Mono',monospace;font-size:0.69rem;color:var(--text-muted)">Ch ${escapeHtml(c.chain)} (asym ${escapeHtml(c.asym || "")})</div>` : ""}
              <div><button class="btn-inspect-2d3d" data-quar-open="${escapeHtml(c.pdb_id)}" type="button">Inspect 2D / 3D</button></div>
              <div style="margin-top:4px"><a href="https://www.rcsb.org/structure/${escapeHtml(c.pdb_id)}" target="_blank" rel="noopener" style="font-size:0.68rem;color:var(--text-muted)">RCSB Entry &nearr;</a></div>
            </td>
            <td style="font-size:0.76rem;font-weight:600">${escapeHtml(cm.label)}</td>
            <td style="max-width:290px">
              <div style="font-weight:500">${escapeHtml(c.title || "—")}</div>
              ${c.seq ? `<code style="display:block;margin-top:3px;font-size:0.69rem;color:#93c5fd;word-break:break-all">${escapeHtml(c.seq)}</code>` : ""}
            </td>
            <td style="font-family:'JetBrains Mono',monospace;font-size:0.74rem;white-space:nowrap">
              <div>HA: <b>${c.n_heavy}</b></div>
              <div>Ring: <b>${c.max_ring}</b></div>
              <div style="color:var(--text-muted)">${c.n_copies || 1} ${(c.n_copies || 1) > 1 ? "copies" : "copy"} &middot; ${c.n_models || 1}m</div>
            </td>
            <td style="max-width:230px">
              <span class="badge-quarantined">${escapeHtml(c.quarantine_code || "ambiguous")}</span>
              ${relHist}
            </td>
            <td style="max-width:360px;font-size:0.75rem">${escapeHtml(c.quarantine_reason || c.reason || "")}</td>
            <td>
              <div class="cand-triage-wrap">
                <div class="cand-triage-btns">
                  <button class="btn-triage t-keep ${rev.verdict === "approve" ? "active" : ""}" data-qverdict="approve" data-qpdb="${escapeHtml(c.pdb_id)}" type="button">Approve</button>
                  <button class="btn-triage t-unsure ${rev.verdict === "defer" ? "active" : ""}" data-qverdict="defer" data-qpdb="${escapeHtml(c.pdb_id)}" type="button">Defer</button>
                  <button class="btn-triage t-remove ${rev.verdict === "reject" ? "active" : ""}" data-qverdict="reject" data-qpdb="${escapeHtml(c.pdb_id)}" type="button">Reject</button>
                </div>
                <input class="cand-note-input" data-qnote="${escapeHtml(c.pdb_id)}" type="text" value="${escapeHtml(rev.note || "")}" placeholder="Curator note..." />
              </div>
            </td>
          </tr>
        `;
      })
      .join("");

    for (const b of tbody.querySelectorAll("[data-quar-open]")) {
      b.addEventListener("click", () => {
        state.candidateListContext = quarIds;
        openCandidateDetailModal(b.dataset.quarOpen, "quarantined");
      });
    }
    for (const b of tbody.querySelectorAll("[data-qverdict]")) {
      b.addEventListener("click", () => {
        const pid = b.dataset.qpdb;
        const v = b.dataset.qverdict;
        const cur = getCandReview(pid).verdict;
        setCandVerdict(pid, cur === v ? "" : v);
      });
    }
    for (const inp of tbody.querySelectorAll("[data-qnote]")) {
      inp.addEventListener("input", (e) => setCandNote(inp.dataset.qnote, e.target.value));
    }
  }

  function buildExcludedCardHtml(e, catMeta) {
    const cm = catMeta[e.original_category] || { label: e.original_category };
    const cachedChunk = e.sc != null ? state.candSvgCache.get(e.sc) : null;
    const svgHtml = cachedChunk && cachedChunk[e.pdb_id]
      ? cachedChunk[e.pdb_id]
      : `<span class="svg-placeholder">Rendering 2D graph...</span>`;
    const matchedIds = (e.matched_historical_ids || []).join(", ");
    const matchedPdbs = (e.matched_historical_pdbs || []).join(", ");
    return `
      <article class="cp-card card-excluded" data-excl-card="${escapeHtml(e.pdb_id)}">
        <div class="card-top">
          <span class="card-id">${escapeHtml(e.pdb_id)}${e.chain ? ` <small style="color:#94a3b8">Ch ${escapeHtml(e.chain)}</small>` : ""}</span>
          <div class="card-badges"><span class="badge-excluded">EXCLUDED</span></div>
        </div>
        <div class="card-svg" id="excl-svg-${escapeHtml(e.pdb_id)}">${svgHtml}</div>
        <div class="card-body">
          <div class="cand-card-cat" title="${escapeHtml(cm.desc || cm.label)}">Orig: ${escapeHtml(cm.label)}</div>
          <div class="card-name" title="${escapeHtml(e.title || "")}">${escapeHtml(e.title || "—")}</div>
          <div class="card-diag-row">
            <span class="badge-cand-disc">Matched ${escapeHtml(matchedIds || "—")}</span>
            ${matchedPdbs ? `<span class="badge-cand-disc">Ref ${escapeHtml(matchedPdbs)}</span>` : ""}
            ${e.matched_commit ? `<span class="badge-cand-disc">${escapeHtml(e.matched_commit)}</span>` : ""}
          </div>
          <div class="metrics-row">
            <span class="metric-pill">HA <b>${e.n_heavy != null ? e.n_heavy : "—"}</b></span>
            <span class="metric-pill">Ring <b>${e.max_ring != null ? e.max_ring : "—"}</b></span>
            <span class="metric-pill">Copies <b>${e.n_copies || 1}</b></span>
            <span class="metric-pill">Models <b>${e.n_models || 1}</b></span>
          </div>
          <div class="cand-card-readonly-foot">
            <span>Rejection (read-only)</span>
            <span style="color:var(--text-muted)">Click to inspect 2D/3D</span>
          </div>
        </div>
      </article>
    `;
  }

  async function renderExcludedWorkspace() {
    const tbody = $("excl-tbody");
    const grid = $("excl-cards-grid");
    const tableWrap = $("excl-table-wrap");
    const strip = $("excl-summary-strip");
    if (!tbody || !grid || !state.corpusAudit) return;
    const excls = state.corpusAudit.excluded_historical_matches || [];
    const rec = state.corpusAudit.reconciliation || {};
    const catMeta = state.corpusAudit.candidate_category_meta || {};
    const exclIds = excls.map((e) => e.pdb_id);

    let ledger = state.historicalExclusions;
    if (!ledger) {
      try {
        ledger = await loadHistoricalExclusions();
      } catch (_) {}
    }
    if (strip) {
      const lsum = (ledger && ledger.summary) || {};
      const nIns = rec.excluded_historical_insulin_count || 9;
      const nLow = rec.excluded_low_priority_dkp_count || 33;
      const nHa = rec.excluded_ha_cap_total_count || rec.excluded_ha_cap_from_atlas_count || 0;
      const nCur = Math.max(0, excls.length - nIns - nLow - nHa);
      strip.innerHTML = `
        <div><b>Read-Only Historical Reconciliation Ledger:</b> Checked all <b>${rec.starting_candidates || 222}</b> starting candidates against <b>${lsum.total_rejected_events_absent_from_head || rec.historical_rejected_events_checked || 151}</b> historical rejection events (<b>${lsum.unique_rejected_gids || 138}</b> unique GIDs, <b>${lsum.unique_rejected_pdbs || 92}</b> unique PDBs across full git history &amp; review exports), cleanly distinguished from <b>${lsum.total_merged_or_remapped_events || rec.historical_merged_events_distinguished || 65}</b> historical ID merges/remaps (merges are NOT rejections).</div>
        <div><b>Reconciled Outcome:</b> <b>${excls.length}</b> excluded entities (<b>${nIns}</b> Insulins + <b>${nLow}</b> low-priority DKPs${nCur ? ` + <b>${nCur}</b> curator-rejected` : ""}${nHa ? ` + <b>${nHa}</b> &gt;256 HA` : ""}) &middot; <b>${rec.merged_into_atlas_count || 0}</b> merged into Confirmed Atlas (<b>${rec.merged_into_atlas_graphs || 0}</b> graphs &le;256 HA) &middot; <b>${rec.quarantined_ambiguous_count ?? 0}</b> quarantined &middot; <b>${rec.active_reviewable_count ?? 25}</b> remaining active candidates. Persistent regression check: <code>${escapeHtml(rec.regression_check || "filter_code/test_candidate_reconciliation.py")}</code> &middot; <a href="data/historical_exclusions.json" target="_blank" rel="noopener">Download full historical_exclusions.json &nearr;</a></div>
      `;
    }
    if ($("excl-results-count")) {
      const nIns = rec.excluded_historical_insulin_count || 9;
      const nLow = rec.excluded_low_priority_dkp_count || 33;
      const nHa = rec.excluded_ha_cap_total_count || rec.excluded_ha_cap_from_atlas_count || 0;
      const nCur = Math.max(0, excls.length - nIns - nLow - nHa);
      $("excl-results-count").textContent = `${excls.length} excluded entities (${nIns} Insulins + ${nLow} low-priority DKPs${nCur ? ` + ${nCur} curator-rejected` : ""}${nHa ? ` + ${nHa} >256 HA` : ""}; read-only 2D/3D inspection preserved).`;
    }

    const isGrid = state.exclViewMode === "grid";
    grid.classList.toggle("hidden", !isGrid);
    if (tableWrap) tableWrap.classList.toggle("hidden", isGrid);
    if ($("btn-excl-grid")) $("btn-excl-grid").classList.toggle("active", isGrid);
    if ($("btn-excl-table")) $("btn-excl-table").classList.toggle("active", !isGrid);

    const renderSeq = ++state.exclRenderSeq;

    if (isGrid) {
      grid.innerHTML = excls.map((e) => buildExcludedCardHtml(e, catMeta)).join("");
      for (const card of grid.querySelectorAll("[data-excl-card]")) {
        card.addEventListener("click", () => {
          state.candidateListContext = exclIds;
          openCandidateDetailModal(card.dataset.exclCard, "excluded");
        });
      }
      const neededChunks = [...new Set(excls.map((e) => e.sc).filter((x) => x != null))];
      await Promise.all(neededChunks.map((cid) => loadCandSvgChunk(cid)));
      if (renderSeq !== state.exclRenderSeq) return;
      for (const e of excls) {
        const box = document.getElementById(`excl-svg-${e.pdb_id}`);
        if (!box) continue;
        const chunk = e.sc != null ? state.candSvgCache.get(e.sc) : null;
        const svg = chunk && chunk[e.pdb_id];
        if (svg) box.innerHTML = svg;
        else box.innerHTML = `<span class="svg-placeholder">2D preview unavailable</span>`;
      }
      return;
    }

    tbody.innerHTML = excls
      .map((e) => {
        const cm = catMeta[e.original_category] || { label: e.original_category };
        return `
          <tr>
            <td style="white-space:nowrap">
              <div><b style="font-family:'JetBrains Mono',monospace;font-size:0.88rem;color:#fca5a5">${escapeHtml(e.pdb_id)}</b></div>
              <div style="font-family:'JetBrains Mono',monospace;font-size:0.69rem;color:var(--text-muted)">Ch ${escapeHtml(e.chain || "")} &middot; ${e.n_heavy} HA &middot; ring ${e.max_ring}</div>
              ${e.has_2d3d ? `<div><button class="btn-inspect-2d3d" data-excl-open="${escapeHtml(e.pdb_id)}" type="button">Inspect 2D / 3D</button></div>` : ""}
              <div style="margin-top:4px"><a href="https://www.rcsb.org/structure/${escapeHtml(e.pdb_id)}" target="_blank" rel="noopener" style="font-size:0.68rem;color:var(--text-muted)">RCSB Entry &nearr;</a></div>
            </td>
            <td style="font-size:0.75rem">${escapeHtml(cm.label)}</td>
            <td style="max-width:290px">
              <div style="font-weight:500">${escapeHtml(e.title || "—")}</div>
              ${e.seq ? `<code style="display:block;margin-top:3px;font-size:0.68rem;color:#93c5fd;word-break:break-all">${escapeHtml(e.seq.slice(0, 120))}${e.seq.length > 120 ? "…" : ""}</code>` : ""}
            </td>
            <td style="white-space:nowrap"><span class="badge-excluded">REJECTION (NOT MERGE)</span></td>
            <td style="font-family:'JetBrains Mono',monospace;font-size:0.74rem;white-space:nowrap">
              <div><b>${escapeHtml((e.matched_historical_ids || []).join(", "))}</b></div>
              <div style="color:var(--text-muted)">Ref PDBs: ${escapeHtml((e.matched_historical_pdbs || []).join(", "))}</div>
              <div style="color:var(--text-muted)">Commit: <code>${escapeHtml(e.matched_commit || "")}</code></div>
            </td>
            <td style="max-width:420px;font-size:0.75rem">
              <div><b style="color:#fca5a5">Entity Match:</b> ${escapeHtml(e.match_evidence || "")}</div>
              <div style="margin-top:4px;color:#cbd5e1"><b>Preserved Rationale:</b> ${escapeHtml(e.exclusion_rationale || "")}</div>
            </td>
          </tr>
        `;
      })
      .join("");

    for (const b of tbody.querySelectorAll("[data-excl-open]")) {
      b.addEventListener("click", () => {
        state.candidateListContext = exclIds;
        openCandidateDetailModal(b.dataset.exclOpen, "excluded");
      });
    }
  }

  function renderTermAuditWorkspace() {
    const tbody = $("term-audit-tbody");
    if (!tbody || !state.corpusAudit) return;
    const terms = state.corpusAudit.terms || [];
    const q = state.termSearch.trim().toLowerCase();

    const filtered = terms.filter((t) => {
      if (state.termCatFilter === "positive" && t.is_confounder) return false;
      if (state.termCatFilter !== "all" && state.termCatFilter !== "positive" && t.category !== state.termCatFilter) {
        return false;
      }
      if (q) {
        const hay = [
          t.id,
          t.label,
          t.category,
          t.criteria,
          t.validated_positive,
          t.validated_false_positive_or_boundary,
          (t.preserved_raw_terms || []).map((x) => x.term).join(" "),
          Object.keys(t.sources || {}).join(" "),
        ]
          .join(" ")
          .toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    if ($("term-results-count")) {
      $("term-results-count").textContent = `Showing ${filtered.length} of ${terms.length} audited corpus term & confounder families`;
    }

    tbody.innerHTML = filtered
      .map((t) => {
        const rawHtml = (t.preserved_raw_terms || [])
          .map((rw) => `<span class="raw-syn-chip">${escapeHtml(rw.term)} <b>(${fmtInt(rw.count)})</b></span>`)
          .join("");
        const srcHtml = Object.entries(t.sources || {})
          .map(([sk, sv]) => `<span class="src-chip">${escapeHtml(sk)}: ${fmtInt(sv)}</span>`)
          .join("");
        const c = t.counts || {};
        const catBadge = t.is_confounder
          ? `<span class="badge badge-removed">Confounder / Non-CP</span>`
          : `<span class="badge badge-term">${escapeHtml(t.category.replace(/_/g, " "))}</span>`;
        const filterAtlasBtn = !t.is_confounder && (c.confirmed_atlas_graphs || 0) > 0
          ? `<button class="btn-mini" data-filter-atlas-term="${escapeHtml(t.id)}" type="button" style="margin-top:4px">Filter Atlas (${fmtInt(c.confirmed_atlas_graphs)}) &rarr;</button>`
          : "";
        const filterCandBtn = !t.is_confounder && (c.candidate_review_pdbs || 0) > 0
          ? `<button class="btn-mini" data-filter-cand-term="${escapeHtml(t.id)}" type="button" style="margin-top:4px">View Candidates (${fmtInt(c.candidate_review_pdbs)}) &rarr;</button>`
          : "";
        return `
          <tr>
            <td style="min-width:210px">
              <div style="font-weight:700;font-size:0.83rem">${escapeHtml(t.label)}</div>
              <div style="margin-top:4px">${catBadge} <code style="font-size:0.68rem;color:var(--text-muted)">${escapeHtml(t.id)}</code></div>
            </td>
            <td style="max-width:290px">${rawHtml || "—"}</td>
            <td style="max-width:290px;font-size:0.74rem">
              <div style="margin-bottom:4px">${escapeHtml(t.criteria)}</div>
              <div>${srcHtml}</div>
            </td>
            <td style="font-family:'JetBrains Mono',monospace;font-weight:700">${fmtInt(c.corpus_pdbs || 0)}</td>
            <td style="font-size:0.75rem;white-space:nowrap">
              <div><b>${fmtInt(c.confirmed_atlas_graphs || 0)}</b> graphs</div>
              <div style="color:var(--text-muted)">${fmtInt(c.confirmed_atlas_pdbs || 0)} PDBs</div>
              ${filterAtlasBtn}
            </td>
            <td style="font-size:0.74rem;white-space:nowrap">
              <div>Candidates: <b>${fmtInt(c.candidate_review_pdbs || 0)}</b></div>
              <div style="color:var(--text-muted)">&gt;256 HA / FP: ${fmtInt(c.other_non_atlas_gt256_or_fp_pdbs || 0)}</div>
              ${c.curated_removed_pdbs ? `<div style="color:var(--text-muted)">Curator-excl: ${c.curated_removed_pdbs}</div>` : ""}
              ${filterCandBtn}
            </td>
            <td style="max-width:340px;font-size:0.74rem">
              <div><b style="color:var(--green)">Hit:</b> ${escapeHtml(t.validated_positive)}</div>
              <div style="margin-top:3px"><b style="color:var(--amber)">FP / Boundary:</b> ${escapeHtml(t.validated_false_positive_or_boundary)}</div>
            </td>
          </tr>
        `;
      })
      .join("");

    for (const b of tbody.querySelectorAll("[data-filter-atlas-term]")) {
      b.addEventListener("click", () => {
        const tid = b.dataset.filterAtlasTerm;
        resetFilters();
        state.termFilter = tid;
        if ($("term-select")) $("term-select").value = tid;
        setWorkspaceMode("atlas");
        applyFiltersAndRender();
      });
    }
    for (const b of tbody.querySelectorAll("[data-filter-cand-term]")) {
      b.addEventListener("click", () => {
        const tid = b.dataset.filterCandTerm;
        state.candCat = "all";
        state.candPrio = "all";
        state.candVerdict = "all";
        state.candSearch = "";
        state.candTerm = tid;
        if ($("cand-cat-select")) $("cand-cat-select").value = "all";
        if ($("cand-prio-select")) $("cand-prio-select").value = "all";
        if ($("cand-verdict-select")) $("cand-verdict-select").value = "all";
        if ($("cand-search-input")) $("cand-search-input").value = "";
        if ($("cand-term-select")) $("cand-term-select").value = tid;
        setWorkspaceMode("corpus", "candidates");
      });
    }
  }

  function wireEvents() {
    // One-click All Newly Suspected & Corpus/Candidate Workspace controls
    if ($("btn-newly-suspected")) {
      $("btn-newly-suspected").addEventListener("click", () => {
        if (
          state.workspaceMode === "atlas" &&
          state.auditStatus === "new" &&
          state.auditReason === "all" &&
          state.auditSeverity === "all" &&
          state.auditEvidence === "all"
        ) {
          resetFilters();
        } else {
          applyPreset("newly_suspected");
        }
      });
    }
    if ($("btn-corpus-workspace")) {
      $("btn-corpus-workspace").addEventListener("click", () => {
        setWorkspaceMode(state.workspaceMode === "corpus" ? "atlas" : "corpus");
      });
    }
    if ($("btn-back-to-atlas")) {
      $("btn-back-to-atlas").addEventListener("click", () => setWorkspaceMode("atlas"));
    }
    if ($("btn-sidebar-terms")) {
      $("btn-sidebar-terms").addEventListener("click", () => setWorkspaceMode("corpus", "terms"));
    }
    if ($("corpus-ws-tabs")) {
      for (const b of $("corpus-ws-tabs").querySelectorAll(".seg-btn")) {
        b.addEventListener("click", () => setWorkspaceMode("corpus", b.dataset.wstab));
      }
    }
    if ($("btn-export-cand-reviews")) {
      $("btn-export-cand-reviews").addEventListener("click", () => {
        const rows = Object.entries(state.candReviews)
          .filter(([, r]) => r && (r.verdict || r.note))
          .map(([pdb_id, r]) => ({ pdb_id, ...r }));
        downloadFile(`pdb_cp_candidate_reviews_${rows.length}.json`, JSON.stringify(rows, null, 2), "application/json");
      });
    }

    // Structural Audit sidebar filters & Global Findings Navigator
    for (const [elId, stateKey] of [
      ["audit-status-select", "auditStatus"],
      ["audit-reason-select", "auditReason"],
      ["audit-severity-select", "auditSeverity"],
      ["audit-evidence-select", "auditEvidence"],
      ["term-select", "termFilter"],
    ]) {
      const el = $(elId);
      if (el) {
        el.addEventListener("change", (e) => {
          state[stateKey] = e.target.value;
          state.globalFindingPos = 0;
          state.page = 1;
          setWorkspaceMode("atlas");
          applyFiltersAndRender();
        });
      }
    }
    if ($("btn-open-first-finding")) {
      $("btn-open-first-finding").addEventListener("click", () => {
        if (!hasActiveAuditFilters()) {
          applyPreset("newly_suspected");
        }
        if (state.matchingFindings.length > 0) {
          navigateToFinding(state.matchingFindings[state.globalFindingPos] || state.matchingFindings[0]);
        }
      });
    }
    if ($("btn-finding-prev-global")) {
      $("btn-finding-prev-global").addEventListener("click", () => stepGlobalFinding(-1));
    }
    if ($("btn-finding-next-global")) {
      $("btn-finding-next-global").addEventListener("click", () => stepGlobalFinding(1));
    }
    if ($("btn-finding-open-cur")) {
      $("btn-finding-open-cur").addEventListener("click", () => {
        if (state.matchingFindings.length > 0) {
          navigateToFinding(state.matchingFindings[state.globalFindingPos] || state.matchingFindings[0]);
        }
      });
    }
    if ($("btn-audit-3d")) {
      $("btn-audit-3d").addEventListener("click", () => {
        state.showAuditHighlight3D = !state.showAuditHighlight3D;
        $("btn-audit-3d").classList.toggle("active", state.showAuditHighlight3D && Boolean(state.focusedFinding));
        sync2DAtomHighlight();
        apply3DStyle();
      });
    }

    // Candidate & Term Workspace filters, sort, pagination & Grid/Table toggle
    if ($("cand-search-input")) {
      $("cand-search-input").addEventListener("input", (e) => {
        state.candSearch = e.target.value;
        state.candPage = 1;
        renderCandidatesWorkspace();
      });
    }
    for (const [cid, ckey] of [
      ["cand-cat-select", "candCat"],
      ["cand-prio-select", "candPrio"],
      ["cand-term-select", "candTerm"],
      ["cand-verdict-select", "candVerdict"],
    ]) {
      if ($(cid)) {
        $(cid).addEventListener("change", (e) => {
          state[ckey] = e.target.value;
          state.candPage = 1;
          renderCandidatesWorkspace();
        });
      }
    }
    if ($("cand-sort-select")) {
      $("cand-sort-select").addEventListener("change", (e) => {
        state.candSort = e.target.value;
        state.candPage = 1;
        renderCandidatesWorkspace();
      });
    }
    if ($("cand-per-page-select")) {
      $("cand-per-page-select").addEventListener("change", (e) => {
        state.candPerPage = Number(e.target.value) || 48;
        state.candPage = 1;
        renderCandidatesWorkspace();
      });
    }
    if ($("btn-cand-grid")) {
      $("btn-cand-grid").addEventListener("click", () => {
        state.candViewMode = "grid";
        renderCandidatesWorkspace();
      });
    }
    if ($("btn-cand-table")) {
      $("btn-cand-table").addEventListener("click", () => {
        state.candViewMode = "table";
        renderCandidatesWorkspace();
      });
    }
    if ($("btn-quar-grid")) {
      $("btn-quar-grid").addEventListener("click", () => {
        state.quarViewMode = "grid";
        renderQuarantinedWorkspace();
      });
    }
    if ($("btn-quar-table")) {
      $("btn-quar-table").addEventListener("click", () => {
        state.quarViewMode = "table";
        renderQuarantinedWorkspace();
      });
    }
    if ($("btn-excl-grid")) {
      $("btn-excl-grid").addEventListener("click", () => {
        state.exclViewMode = "grid";
        renderExcludedWorkspace();
      });
    }
    if ($("btn-excl-table")) {
      $("btn-excl-table").addEventListener("click", () => {
        state.exclViewMode = "table";
        renderExcludedWorkspace();
      });
    }
    if ($("term-audit-search")) {
      $("term-audit-search").addEventListener("input", (e) => {
        state.termSearch = e.target.value;
        renderTermAuditWorkspace();
      });
    }
    if ($("term-cat-filter")) {
      $("term-cat-filter").addEventListener("change", (e) => {
        state.termCatFilter = e.target.value;
        renderTermAuditWorkspace();
      });
    }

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
      let lo = Math.max(0, Math.min(HA_LIMIT, Number(minV) || 0));
      let hi = Math.max(0, Math.min(HA_LIMIT, maxV === "" ? HA_LIMIT : Number(maxV)));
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
      for (const c of $("preset-chips").querySelectorAll(".chip")) {
        if (["protein", "dna", "rna", "bound"].includes(c.dataset.preset)) {
          c.classList.toggle("active", c.dataset.preset === state.receptor);
        }
      }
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
    $("btn-metals-3d").addEventListener("click", () => {
      state.showMetals3D = !state.showMetals3D;
      $("btn-metals-3d").classList.toggle("active", state.showMetals3D);
      if (!state.showMetals3D && state.selectedMetalIdx !== null) {
        state.selectedMetalIdx = null;
        sync2DAtomHighlight();
        renderAtomInspector();
      }
      apply3DStyle();
    });
    $("btn-bond-outliers-3d").addEventListener("click", () => {
      state.showBondOutliers3D = !state.showBondOutliers3D;
      if (!state.showBondOutliers3D) {
        state.selectedOutlierKey = null;
      }
      sync2DAtomHighlight();
      renderBondOutliersPanel();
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
      if (state.candidateModalActive) {
        const listArr = state.candidateListContext || [];
        const nextPos = state.currentFilteredPos + delta;
        if (nextPos >= 0 && nextPos < listArr.length) {
          openCandidateDetailModal(listArr[nextPos], state.candidateListKind);
        }
        return;
      }
      const nextPos = state.currentFilteredPos + delta;
      if (nextPos >= 0 && nextPos < state.filtered.length) {
        openDetailModal(state.filtered[nextPos].id);
      }
    };
    $("btn-modal-prev").addEventListener("click", () => stepModal(-1));
    $("btn-modal-next").addEventListener("click", () => stepModal(1));

    for (const btn of [$("btn-verdict-keep"), $("btn-verdict-remove"), $("btn-verdict-unsure")]) {
      btn.addEventListener("click", () => {
        if (!state.currentDetail || state.candidateModalActive) return;
        const v = btn.dataset.verdict;
        const cur = getReview(state.currentDetail.id).verdict;
        setVerdict(state.currentDetail.id, cur === v ? "" : v);
      });
    }
    $("btn-verdict-clear").addEventListener("click", () => {
      if (!state.currentDetail || state.candidateModalActive) return;
      setVerdict(state.currentDetail.id, "");
    });
    for (const btn of [$("btn-cand-approve"), $("btn-cand-defer"), $("btn-cand-reject")]) {
      if (!btn) continue;
      btn.addEventListener("click", () => {
        if (!state.candidateModalActive || !state.currentDetail || !state.currentDetail._candRaw) return;
        const pid = state.currentDetail._candRaw.pdb_id;
        const v = btn.dataset.cmodalVerdict;
        const cur = getCandReview(pid).verdict;
        setCandVerdict(pid, cur === v ? "" : v);
      });
    }
    if ($("btn-cand-clear")) {
      $("btn-cand-clear").addEventListener("click", () => {
        if (!state.candidateModalActive || !state.currentDetail || !state.currentDetail._candRaw) return;
        setCandVerdict(state.currentDetail._candRaw.pdb_id, "");
      });
    }
    $("modal-user-note").addEventListener("input", (e) => {
      if (!state.currentDetail) return;
      if (state.candidateModalActive && state.currentDetail._candRaw) {
        setCandNote(state.currentDetail._candRaw.pdb_id, e.target.value);
      } else {
        setUserNote(state.currentDetail.id, e.target.value);
      }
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
        if (state.currentDetail && !state.candidateModalActive) setVerdict(state.currentDetail.id, "keep");
      } else if (e.key === "r" || e.key === "R") {
        if (state.currentDetail && !state.candidateModalActive) setVerdict(state.currentDetail.id, "remove");
      } else if (e.key === "[") {
        e.preventDefault();
        if (!state.candidateModalActive) stepModalFinding(-1);
      } else if (e.key === "]") {
        e.preventDefault();
        if (!state.candidateModalActive) stepModalFinding(1);
      } else if (e.key === "u" || e.key === "U") {
        if (state.currentDetail && !state.candidateModalActive) setVerdict(state.currentDetail.id, "unsure");
      }
    });

    $("conformer-select").addEventListener("change", (e) => {
      display3DInstance(Number(e.target.value));
    });
    $("copy-select").addEventListener("change", (e) => {
      selectCopy(Number(e.target.value));
    });
    $("model-select").addEventListener("change", (e) => {
      selectModel(Number(e.target.value));
    });
    $("btn-model-prev").addEventListener("click", () => {
      selectModel(state.currentModelIdx - 1);
    });
    $("btn-model-next").addEventListener("click", () => {
      selectModel(state.currentModelIdx + 1);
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
      const av = getActiveView();
      if (!av || !av.mol_block) return;
      const chList = (av.auth_chains || []).join(",");
      const chSlug = (av.auth_chains || []).join("_").replace(/[^A-Za-z0-9_-]/g, "") || "copy";
      const missingTag = av.missingAtoms && av.missingAtoms.length > 0
        ? `\n>  <MISSING_ATOMS_NOTE>\nDeposited Model ${av.modelNum} omits ${av.missingAtoms.length} heavy atoms relative to Model 1: ${av.missingAtoms.join(",")}\n`
        : "";
      const nmrAveTag = av.trainingFlag && av.trainingFlag.nmr_ave_label
        ? `\n>  <NMR_AVE_LABEL>\n${av.trainingFlag.nmr_ave_label}\n${av.trainingFlag.nmr_ave_parent ? `\n>  <NMR_AVE_PARENT_PDB>\n${av.trainingFlag.nmr_ave_parent}\n` : ""}`
        : "";
      const flagTag = av.trainingFlag
        ? `${nmrAveTag}\n>  <TRAINING_FLAG>\n${av.trainingFlag.label}\n\n>  <TRAINING_FLAG_REASON>\n${av.trainingFlag.reason}\n`
        : "";
      if (det._isCandidate && det._candRaw) {
        const cd = det._candRaw;
        const symTag = (av.symm_links || []).length ? `\n>  <SYMMETRY_LINKS>\n${av.symm_links.join("; ")}\n` : "";
        const missResTag = (av.missing_residues || []).length ? `\n>  <UNMODELED_RESIDUES>\n${av.missing_residues.length}\n` : "";
        const sdf = `${av.mol_block}\n>  <CANDIDATE_STATUS>\n${cd.reconciliation_status}\n\n>  <CANDIDATE_CATEGORY>\n${cd.category}\n\n>  <PDB_ID>\n${av.pdb_id}\n\n>  <COPY_INDEX>\n${av.copyIdx + 1} of ${av.nCopies || 1}\n\n>  <CHAINS>\n${chList}\n\n>  <MODEL>\n${av.modelNum || "1"} of ${av.nModels || 1}\n\n>  <SMILES>\n${av.smiles || det.smiles}\n${symTag}${missResTag}${missingTag}\n$$$$\n`;
        const fname = `CAND_${av.pdb_id}_ch${chSlug}_model${av.modelNum || "1"}.sdf`;
        downloadFile(fname, sdf, "chemical/x-mdl-sdfile");
        return;
      }
      const sdf = `${av.mol_block}\n>  <GROUP_ID>\n${det.id}\n\n>  <PDB_ID>\n${av.pdb_id}\n\n>  <COPY_INDEX>\n${av.copyIdx + 1} of ${av.nCopies || 1}\n\n>  <CHAINS>\n${chList}\n\n>  <MODEL>\n${av.modelNum || "1"} of ${av.nModels || 1}\n\n>  <SMILES>\n${det.smiles}\n${flagTag}${missingTag}\n$$$$\n`;
      const fname = (av.nCopies > 1 || av.nModels > 1)
        ? `${det.id}_${av.pdb_id}_ch${chSlug}_model${av.modelNum || "1"}.sdf`
        : `${det.id}_${av.pdb_id}.sdf`;
      downloadFile(fname, sdf, "chemical/x-mdl-sdfile");
    });

    $("btn-dl-all-sdf").addEventListener("click", () => {
      const det = state.currentDetail;
      if (!det) return;
      const blocks = det.instances
        .filter((x) => Boolean(x.mol_block))
        .map((inst) => {
          const defCi = inst.default_copy_idx ?? 0;
          const m1Tf = getTrainingFlag(inst, defCi, "1");
          const m1NmrTag = m1Tf && m1Tf.nmr_ave_label
            ? `\n>  <NMR_AVE_LABEL>\n${m1Tf.nmr_ave_label}\n${m1Tf.nmr_ave_parent ? `\n>  <NMR_AVE_PARENT_PDB>\n${m1Tf.nmr_ave_parent}\n` : ""}`
            : "";
          const m1FlagTag = m1Tf
            ? `${m1NmrTag}\n>  <TRAINING_FLAG>\n${m1Tf.label}\n\n>  <TRAINING_FLAG_REASON>\n${m1Tf.reason}\n`
            : "";
          const embNote = Array.isArray(inst.embedded_nmr_ave_models) && inst.embedded_nmr_ave_models.length > 0
            ? `\n>  <EMBEDDED_NMR_AVE_MODELS>\nModel ${inst.embedded_nmr_ave_models.join(",")} (flagged NMR ave / bad for training; other ensemble models unflagged)\n`
            : "";
          return `${inst.mol_block}\n>  <GROUP_ID>\n${det.id}\n\n>  <PDB_ID>\n${inst.pdb_id}\n\n>  <DISPLAYED_CHAINS>\n${(inst.displayed_chains || inst.auth_chains).join(",")}\n\n>  <ALL_AU_CHAINS>\n${inst.auth_chains.join(",")}\n\n>  <MODEL>\n1 of ${inst.n_models || 1}\n\n>  <SMILES>\n${det.smiles}\n${m1FlagTag}${embNote}\n$$$$\n`;
        });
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
        "protein_bound", "dna_bound", "rna_bound", "unbound", "covalent_to_protein",
        "pdb_ids", "nmr_avg_pdbs_uncounted", "confirmed_nmr_ave_pdbs",
        "embedded_nmr_ave_models", "bad_for_training_conformers",
        "smiles", "inchikey", "name",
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
            it.bp === 1 ? "true" : "false",
            it.bd === 1 ? "true" : "false",
            it.br === 1 ? "true" : "false",
            it.u === 1 ? "true" : "false",
            it.cov === 1 ? "true" : "false",
            it.all_pdbs.join(";"),
            (it.avg_pdbs || []).join(";"),
            (it.nmr_ave_pdbs || []).join(";"),
            (it.emb_nmr_ave || []).join(";"),
            (it.bad_conf || []).join(";"),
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
        protein_bound: it.bp === 1,
        dna_bound: it.bd === 1,
        rna_bound: it.br === 1,
        unbound: it.u === 1,
        covalent_to_protein: it.cov === 1,
        pdb_ids: it.all_pdbs,
        nmr_avg_pdbs_uncounted: it.avg_pdbs || [],
        confirmed_nmr_ave_pdbs: it.nmr_ave_pdbs || [],
        embedded_nmr_ave_models: it.emb_nmr_ave || [],
        bad_for_training_conformers: it.bad_conf || [],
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
    loadCandReviews();
    wireEvents();
    updateSliderVisual();
    try {
      const sumRes = await fetch("data/summary.json", { cache: "no-store" });
      if (!sumRes.ok) throw new Error("Summary JSON not found");
      state.summary = await sumRes.json();
      state.dataVersion = encodeURIComponent(
        state.summary.data_version ||
          `${state.summary.unique_2d_graphs}-${state.summary.unique_pdb_entries}-${state.summary.manually_removed_count || 0}`
      );
      const [idxRes, saRes, caRes] = await Promise.all([
        fetch(`data/index.json?v=${state.dataVersion}`, { cache: "no-store" }),
        fetch(`data/structural_audit.json?v=${state.dataVersion}`, { cache: "no-store" }).catch(() => null),
        fetch(`data/corpus_audit.json?v=${state.dataVersion}`, { cache: "no-store" }).catch(() => null),
      ]);
      if (!idxRes.ok) throw new Error("Dataset index JSON not found");
      const rawItems = await idxRes.json();
      if (saRes && saRes.ok) state.structuralAudit = await saRes.json();
      if (caRes && caRes.ok) {
        state.corpusAudit = await caRes.json();
        for (const t of state.corpusAudit.terms || []) {
          state.termById.set(t.id, t);
        }
      }

      for (const it of rawItems) {
        const termLabels = (it.tm || [])
          .map((tid) => (state.termById.get(tid) ? state.termById.get(tid).label : tid))
          .join(" ");
        it._search = [
          it.id,
          it.n,
          it.seq,
          it.smi,
          it.ik,
          it.r,
          it.all_pdbs.join(" "),
          (it.avg_pdbs || []).join(" "),
          (it.met || []).map((m) => `metal:${m} ion:${m} ${m}`).join(" "),
          termLabels,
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

      // Support URL params like ?ha_min=40&ha_max=60&conf=high&q=1cwa&audit=new&term=cyclotide&workspace=candidates
      const params = new URLSearchParams(window.location.search);
      if (params.has("ha_min")) {
        state.haMin = Number(params.get("ha_min")) || 0;
        $("ha-min").value = String(state.haMin);
        $("ha-slider-min").value = String(state.haMin);
      }
      if (params.has("ha_max")) {
        state.haMax = Number(params.get("ha_max")) || HA_LIMIT;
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
      if (params.has("audit")) {
        state.auditStatus = params.get("audit");
        if ($("audit-status-select")) $("audit-status-select").value = state.auditStatus;
      }
      if (params.has("term")) {
        state.termFilter = params.get("term");
        if ($("term-select")) $("term-select").value = state.termFilter;
      }
      if (params.get("inspect") === "1" || state.conf === "removed" || state.conf === "review") {
        setInspectMode(true);
      }

      updateSliderVisual();
      applyFiltersAndRender();

      const openIdParam = (params.get("id") || "").trim().toUpperCase();
      if (openIdParam && state.itemById && state.itemById.has(openIdParam)) {
        openDetailModal(openIdParam);
      }

      const wsParam = params.get("workspace");
      const candParam = (params.get("cand") || "").trim().toUpperCase();
      if (wsParam === "candidates" || wsParam === "quarantined" || wsParam === "excluded" || wsParam === "terms") {
        setWorkspaceMode("corpus", wsParam);
        if (candParam && (wsParam === "candidates" || wsParam === "quarantined")) {
          const listSrc = wsParam === "quarantined"
            ? (state.corpusAudit && state.corpusAudit.quarantined_ambiguous) || []
            : (state.corpusAudit && state.corpusAudit.candidates) || [];
          state.candidateListContext = listSrc.map((c) => c.pdb_id);
          if (state.candidateListContext.includes(candParam)) {
            openCandidateDetailModal(candParam, wsParam);
          }
        }
      } else if (state.workspaceMode === "corpus") {
        setWorkspaceMode("corpus", state.wsTab);
      }
    } catch (err) {
      $("loading-banner").innerHTML = `<span style="color:#f87171">Error loading dataset: ${escapeHtml(err.message)}</span>`;
    }
  }

  init();
})();
