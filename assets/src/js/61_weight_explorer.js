/* ═══════════════════════════════════════════════════════════════════════════
       -  §  WEIGHT EXPLORER   (right panel button #wx-open-btn → #wx-panel)
       -     Re-scores every organism live from its TASS inputs as the user
       -     drags the TASS weights. Mirrors compute_tass_score
       -     (bin/optimize_weights.py) + the mask / rescue penalties and the
       -     monotone rollup floor in bin/match_paths.py:
       -        core  = Σ w_k · x_k   (breadth, MinHash, gini, disparity, HMP,
       -                               MapQ, K2 disparity, DIAMOND identity;
       -                               the w_k always sum to 1)
       -              + abundance_confidence_weight · abundance_confidence
       -              + plasmid_bonus_weight · plasmid_score
       -        TASS  = clamp(core) ^ (1 − (1 − score_power) · score_power_scale)
       -                · mask_penalty · rescue_penalty            (× 100)
       -        Species / Genus rows: max(own score, best child)  (rollup floor)
       -     Inputs come from each row's hidden "TASS Inputs" column
       -     (make_report._tass_inputs / 27_file_upload._tassInputs). Older
       -     reports lack it and get a rebuild note instead.
       -
       -     The panel has three views: docked beside the right panel, a
       -     floating window (drag the header, resize from the corner) and
       -     full screen. Geometry and view are remembered (localStorage).
       -
       -     "Apply to whole report" (on by default; takes effect once the
       -     weights differ from as run) swaps "TASS Score" (and the roll-up
       -     "Species TASS" / "Genus TASS") in DATA for the re-weighted values,
       -     like the adaptive-TASS switch (56_adaptive_tass.js): every tab,
       -     filter, cutoff check and export follows, the cutoffs stay as they
       -     are, and a banner pill shows while it is on. The pipeline values
       -     are kept per row (non-enumerable __wxOrig), put back on revert and
       -     while a session file is written (29_session_state.js). wxEnsure()
       -     runs at the top of every redraw(); it holds off (pipeline values)
       -     while adaptive TASS is the report's score, and ticking Apply while
       -     adaptive is in use switches the report back to TASS (default).
       -
       -     In-silico suite (45_tab_insilico.js): wxInsilSuite() hands the tab
       -     a re-scored copy (TP/FP/FN/F1, breakdown, series, LoD, recommended
       -     cutoff) while re-weighting is applied, from the per-dataset TASS
       -     inputs make_report.build_insilico_suite saves. The truth sets stay
       -     as built. The panel always shows the F1 change against the truth
       -     (table + histograms) for the weights on the sliders.
═══════════════════════════════════════════════════════════════════════════ */
const WX_CORE = [
  { k: "breadth_weight", f: "b", label: "Breadth", tip: "breadth_log_score: how much of the genome is covered" },
  {
    k: "minhash_weight",
    f: "m",
    label: "MinHash",
    tip: "minhash_reduction: k-mer containment of the reads in the reference",
  },
  {
    k: "gini_weight",
    f: "g",
    label: "Gini (evenness)",
    tip: "gini_coefficient score: how evenly reads spread over the genome",
  },
  { k: "disparity_weight", f: "d", label: "Disparity", tip: "disparity: reads vs. other organisms in the sample" },
  { k: "hmp_weight", f: "h", label: "HMP", tip: "hmp_percentile: abundance vs. healthy HMP samples of this body site" },
  { k: "mapq_score", f: "q", label: "MapQ", tip: "mapq_score: mapping quality", more: true },
  {
    k: "k2_disparity_score_weight",
    f: "k",
    label: "K2 disparity",
    tip: "k2_disparity_score: Kraken2 support",
    more: true,
  },
  {
    k: "diamond_identity",
    f: "i",
    label: "DIAMOND identity",
    tip: "protein identity (--use_diamond runs)",
    more: true,
  },
];
const WX_EXTRA = [
  {
    k: "abundance_confidence_weight",
    label: "Abundance conf.",
    min: 0,
    max: 1,
    step: 0.01,
    tip: "Added on top of the core weights: weight × abundance_confidence.",
  },
  {
    k: "plasmid_bonus_weight",
    label: "Plasmid bonus",
    min: 0,
    max: 0.5,
    step: 0.005,
    tip: "Added on top of the core weights: weight × plasmid_score.",
  },
  {
    k: "score_power",
    label: "Score power",
    min: 0.1,
    max: 1.5,
    step: 0.01,
    tip: "Exponent on the summed score (scaled per organism by its share of reads in its ANI / genus group). Below 1 lifts low scores; 1 = off.",
  },
];
// match_paths.py _WEIGHT_DEFAULTS, for samples whose metadata carries no weights
const WX_DEFAULT_W = { breadth_weight: 0.27, minhash_weight: 0.31, gini_weight: 0.42, score_power: 0.7 };
const WX_PAL = ["#4e79a7", "#f28e2b", "#59a14f", "#b07aa1", "#edc948", "#76b7b2", "#ff9da7", "#9c755f"];
const WX_COLORS = { both: "#2f9e44", none: "#adb5bd", gained: "#1c7ed6", lost: "#e03131" };
const WX_STATUS_LABEL = {
  both: "Passes (both)",
  none: "Below cutoff (both)",
  gained: "Newly passes",
  lost: "Newly fails",
};
const WX_SWAP = "__wxOrig"; // per-row pipeline TASS fields while re-weighting is applied
const WX_SWAP_COLS = ["TASS Score", "Species TASS", "Genus TASS"];
const WX_LS = "taxtriage:wxPanel"; // view + geometry

const WX = {
  built: false,
  open: false,
  view: "dock", // "dock" | "float" | "full"
  dockW: 480,
  float: null, // {left, top, width, height}
  mode: "asrun", // "asrun" = each sample scored with its own weights; "custom" = one shared set
  base: "asrun", // the Start-from option the sliders came from
  w: {}, // core weights (sum 1)
  x: { abundance_confidence_weight: 0, plasmid_bonus_weight: 0, score_power: 1 },
  locks: new Set(),
  showMore: false,
  applied: true, // "Apply to whole report" is on (default)
  swapped: false, // DATA currently carries re-weighted values
  dirty: false, // weights changed since the last write into DATA
  swapRef: null,
  swapLen: -1,
  applyTimer: null,
  note: "",
  raf: null,
  last: null,
  qt: null,
  plot: null,
  sets: [],
  topId: null,
  sortCol: "absd",
  sortAsc: false,
  comp: null,
  memo: null,
  hiddenOrgs: new Set(),
  orgRank: "Organism",
  orgQuery: "",
  ver: 0, // bumped on every write into / restore of DATA (suite cache key)
  insilCache: null,
  insilSvgs: null,
};

/* ── weights helpers ─────────────────────────────────────────────────────── */
function _wxSampleWeights(sample) {
  const m = (typeof SAMPLE_META !== "undefined" && SAMPLE_META[sample]) || {};
  const w = m.weights && typeof m.weights === "object" ? m.weights : null;
  return w || WX_DEFAULT_W;
}
// Full weight set (core normalised to sum 1, as match_paths does) for scoring.
function _wxNormSet(w) {
  const out = {};
  let t = 0;
  WX_CORE.forEach((c) => {
    const v = Math.max(0, +w[c.k] || 0);
    out[c.k] = v;
    t += v;
  });
  WX_CORE.forEach((c) => (out[c.k] = t > 0 ? out[c.k] / t : 0));
  out.abundance_confidence_weight = Math.max(0, +w.abundance_confidence_weight || 0);
  out.plasmid_bonus_weight = Math.max(0, +w.plasmid_bonus_weight || 0);
  out.score_power = w.score_power != null && +w.score_power > 0 ? +w.score_power : 1;
  out.abundance_gate = !!w.abundance_gate;
  out.tass_mode = w.tass_mode || "additive";
  return out;
}
function _wxCustomSet() {
  return _wxNormSet(Object.assign({}, WX.w, WX.x));
}
// Distinct weight sets among the report's samples → "Start from" options.
function _wxWeightSets() {
  const sets = new Map();
  const samples = typeof SAMPLE_META !== "undefined" ? Object.keys(SAMPLE_META) : [];
  samples.forEach((s) => {
    const w = _wxNormSet(_wxSampleWeights(s));
    const sig = JSON.stringify(
      [...WX_CORE.map((c) => w[c.k]), w.abundance_confidence_weight, w.plasmid_bonus_weight, w.score_power].map(
        (v) => +(+v).toFixed(4),
      ),
    );
    const m = SAMPLE_META[s] || {};
    const lab = [m.sample_type || "unknown", m.platform || ""].filter(Boolean).join(" · ");
    if (!sets.has(sig)) sets.set(sig, { id: "set" + sets.size, w, labels: new Set(), samples: [] });
    const e = sets.get(sig);
    e.labels.add(lab);
    e.samples.push(s);
  });
  return [...sets.values()].map((e) => ({
    id: e.id,
    w: e.w,
    samples: e.samples,
    label: `${[...e.labels].join(", ")} (${e.samples.length} sample${e.samples.length === 1 ? "" : "s"})`,
  }));
}
// Pipeline (default) TASS of a row, whatever the report currently shows.
function _wxPipelineTass(r) {
  const o = r[WX_SWAP];
  if (o && "TASS Score" in o) return parseFloat(o["TASS Score"]);
  if (typeof ttTassDefault === "function") return ttTassDefault(r);
  return parseFloat(r["TASS Score"]);
}

/* ── scoring (mirror of compute_tass_score + penalties) ──────────────────── */
function _wxScoreOwn(x, W) {
  // x: TASS Inputs, W: normalised set. Returns 0–100.
  const cl = (v) => (v < 0 ? 0 : v > 1 ? 1 : v);
  let v;
  if (W.tass_mode === "penalized") {
    const core =
      W.breadth_weight * (x.b - 0.5) +
      W.minhash_weight * (x.m - 0.5) +
      W.gini_weight * (x.g - 0.5) +
      W.disparity_weight * (x.d - 0.5) +
      W.hmp_weight * (x.h - 0.5) +
      (W.mapq_score > 0 ? W.mapq_score * (x.q - 0.5) : 0) +
      (W.k2_disparity_score_weight > 0 ? W.k2_disparity_score_weight * (x.k - 0.5) : 0) +
      (W.diamond_identity > 0 ? W.diamond_identity * (x.i - 0.5) : 0);
    v = 0.5 + core;
    if (W.abundance_confidence_weight > 0) {
      const sc = 1 - W.abundance_confidence_weight + W.abundance_confidence_weight * x.a;
      v = 0.5 + (v - 0.5) * sc;
    }
    if (x.p > 0 && W.plasmid_bonus_weight > 0) {
      const q =
        W.breadth_weight * x.b +
        W.minhash_weight * x.m +
        W.gini_weight * x.g +
        W.disparity_weight * x.d +
        W.hmp_weight * x.h;
      v += x.p * W.plasmid_bonus_weight * (q < 0.15 ? Math.min(1, q / 0.15) : 1);
    }
    if (W.abundance_gate) v = 0.5 + (v - 0.5) * x.a;
    v = cl(v);
  } else {
    v = 0;
    for (let j = 0; j < WX_CORE.length; j++) v += W[WX_CORE[j].k] * (x[WX_CORE[j].f] || 0);
    v += W.abundance_confidence_weight * (x.a || 0);
    if (x.p > 0 && W.plasmid_bonus_weight > 0) v += x.p * W.plasmid_bonus_weight;
    if (W.abundance_gate) v *= x.a || 0;
    const sp = W.score_power;
    if (sp !== 1 && sp > 0) {
      const s = x.s == null ? 1 : x.s;
      v = Math.pow(cl(v), 1 - (1 - sp) * s);
    }
    v = cl(v);
  }
  v *= x.mk == null ? 1 : x.mk;
  v *= x.r == null ? 1 : x.r;
  return Math.round(cl(v) * 100 * 10000) / 10000;
}

/* ── compiled scoring engine ─────────────────────────────────────────────
   Re-scoring 35k rows by walking objects (TASS Inputs per row, string-keyed
   maps for the rollup floor, a Map per call) took ~80 ms and ran 2-3 times per
   update. The rows' inputs are flattened once into typed arrays (rebuilt only
   when DATA changes), parent links for the floor and the roll-up columns are
   precomputed as indices, and each weight set is scored once (memo) and shared
   by the report write and the panel. A re-score is then one tight loop. */
const WX_F = ["b", "m", "g", "d", "h", "q", "k", "i", "a", "p", "s", "mk", "r"];
const WX_NF = WX_F.length;
function _wxCompile() {
  if (WX.comp && WX.comp.data === DATA && WX.comp.len === DATA.length) return WX.comp;
  const rows = [];
  for (const r of DATA) if (r && r["TASS Inputs"]) rows.push(r);
  const n = rows.length;
  const X = new Float64Array(n * WX_NF);
  const lvl = new Int8Array(n);
  const smp = new Int32Array(n);
  const samples = [],
    sIdx = new Map();
  const idx = new Map();
  const dflt = { s: 1, mk: 1, r: 1 };
  const spKey = new Map(), // sample \u0001 taxid  -> species row
    spName = new Map(), // sample \u0002 name   -> species row
    geName = new Map(); // sample \u0002 name   -> genus row
  for (let i = 0; i < n; i++) {
    const r = rows[i],
      x = r["TASS Inputs"];
    idx.set(r, i);
    for (let j = 0; j < WX_NF; j++) {
      const v = x[WX_F[j]];
      X[i * WX_NF + j] = v == null ? dflt[WX_F[j]] || 0 : +v || 0;
    }
    const s = r["Specimen ID"];
    let si = sIdx.get(s);
    if (si === undefined) {
      si = samples.length;
      sIdx.set(s, si);
      samples.push(s);
    }
    smp[i] = si;
    const L = r["Level"] || "Strain";
    lvl[i] = L === "Genus" ? 2 : L === "Species" ? 1 : 0;
    if (lvl[i] === 1) {
      spKey.set(s + "\u0001" + (r["Taxonomic ID #"] || ""), i);
      spName.set(s + "\u0002" + (r["Detected Organism"] || ""), i);
    } else if (lvl[i] === 2) geName.set(s + "\u0002" + (r["Detected Organism"] || ""), i);
  }
  // parent links: spFloor = species the strain floors (by Subkey), spCol = species
  // whose score the strain's "Species TASS" shows (Subkey, else Species Name),
  // ge = genus row for strain / species rows (Genus Name, else Genus)
  const spFloor = new Int32Array(n).fill(-1),
    spCol = new Int32Array(n).fill(-1),
    ge = new Int32Array(n).fill(-1);
  for (let i = 0; i < n; i++) {
    const r = rows[i],
      s = r["Specimen ID"];
    if (lvl[i] === 0) {
      const a = spKey.get(s + "\u0001" + (r["Subkey"] || ""));
      if (a !== undefined) spFloor[i] = a;
      const b = a !== undefined ? a : spName.get(s + "\u0002" + (r["Species Name"] || ""));
      if (b !== undefined) spCol[i] = b;
    }
    if (lvl[i] !== 2) {
      const g = geName.get(s + "\u0002" + (r["Genus Name"] || r["Genus"] || ""));
      if (g !== undefined) ge[i] = g;
    }
  }
  WX.comp = {
    data: DATA,
    len: DATA.length,
    rows,
    n,
    X,
    lvl,
    smp,
    samples,
    idx,
    spFloor,
    spCol,
    ge,
    ver: (WX.comp ? WX.comp.ver : 0) + 1,
  };
  WX.memo = {};
  return WX.comp;
}
function _wxSetSig(W) {
  return W
    ? WX_CORE.map((c) => W[c.k].toFixed(6)).join(",") +
        "|" +
        [
          W.abundance_confidence_weight,
          W.plasmid_bonus_weight,
          W.score_power,
          W.abundance_gate ? 1 : 0,
          W.tass_mode,
        ].join(",")
    : "asrun";
}
// Float64Array of scores (0-100) aligned with comp.rows; W null = as-run weights.
function _wxScores(W) {
  const C = _wxCompile();
  const sig = _wxSetSig(W);
  const memo = WX.memo || (WX.memo = {});
  const slot = W ? "custom" : "asrun";
  if (memo[slot] && memo[slot].sig === sig && memo[slot].ver === C.ver) return memo[slot].arr;
  const n = C.n,
    X = C.X,
    out = new Float64Array(n);
  // per-sample weight sets (as run) or the one shared set
  const sets = W ? null : C.samples.map((s) => _wxNormSet(_wxSampleWeights(s)));
  const NC = WX_CORE.length;
  const wv = new Float64Array(NC);
  let cur = null;
  const load = (S) => {
    for (let j = 0; j < NC; j++) wv[j] = S[WX_CORE[j].k];
    cur = S;
  };
  if (W) load(W);
  const fcol = WX_CORE.map((c) => WX_F.indexOf(c.f));
  const iA = WX_F.indexOf("a"),
    iP = WX_F.indexOf("p"),
    iS = WX_F.indexOf("s"),
    iMk = WX_F.indexOf("mk"),
    iR = WX_F.indexOf("r");
  for (let i = 0; i < n; i++) {
    const S = W || sets[C.smp[i]];
    if (S !== cur) load(S);
    let v;
    if (S.tass_mode === "penalized") v = _wxScoreOwn(C.rows[i]["TASS Inputs"], S);
    else {
      const o = i * WX_NF;
      v = 0;
      for (let j = 0; j < NC; j++) v += wv[j] * X[o + fcol[j]];
      v += S.abundance_confidence_weight * X[o + iA];
      const p = X[o + iP];
      if (p > 0 && S.plasmid_bonus_weight > 0) v += p * S.plasmid_bonus_weight;
      if (S.abundance_gate) v *= X[o + iA];
      const sp = S.score_power;
      if (sp !== 1 && sp > 0) {
        v = v < 0 ? 0 : v > 1 ? 1 : v;
        v = Math.pow(v, 1 - (1 - sp) * X[o + iS]);
      }
      v = v < 0 ? 0 : v > 1 ? 1 : v;
      v *= X[o + iMk] * X[o + iR];
      v = v < 0 ? 0 : v > 1 ? 1 : v;
      v = Math.round(v * 1000000) / 10000;
    }
    out[i] = v;
  }
  // monotone rollup floor: species >= best strain, then genus >= best species / strain
  for (let i = 0; i < n; i++) {
    const p = C.spFloor[i];
    if (p >= 0 && out[i] > out[p]) out[p] = out[i];
  }
  for (let i = 0; i < n; i++) {
    const g = C.ge[i];
    if (g >= 0 && out[i] > out[g]) out[g] = out[i];
  }
  memo[slot] = { sig, ver: C.ver, arr: out };
  return out;
}
function _wxScoreOfRow(arr, r) {
  const i = WX.comp ? WX.comp.idx.get(r) : undefined;
  return i === undefined ? undefined : arr[i];
}

/* ── report-wide swap (DATA) ─────────────────────────────────────────────── */
function _wxRestoreRows() {
  if (typeof DATA === "undefined") return;
  for (const r of DATA) {
    const o = r && r[WX_SWAP];
    if (!o) continue;
    WX_SWAP_COLS.forEach((c) => {
      if (c in o) r[c] = o[c];
    });
    delete r[WX_SWAP];
  }
  WX.swapped = false;
}
function _wxWriteRows() {
  const C = _wxCompile();
  const v = _wxScores(_wxCustomSet());
  const rows = C.rows;
  const near = (a, b) => Math.abs(parseFloat(a) - parseFloat(b)) < 1e-6;
  for (let i = 0; i < C.n; i++) {
    const r = rows[i];
    let o = r[WX_SWAP];
    if (!o) {
      o = {};
      WX_SWAP_COLS.forEach((c) => {
        if (c in r) o[c] = r[c];
      });
      // Non-enumerable: never shown as a column, never serialised.
      Object.defineProperty(r, WX_SWAP, { value: o, writable: true, configurable: true, enumerable: false });
    }
    const L = C.lvl[i];
    r["TASS Score"] = v[i];
    let spV = null;
    if ("Species TASS" in o) {
      if (L !== 0) spV = v[i];
      else {
        const p = C.spCol[i];
        // no species row: the pipeline fell back to the row's own TASS
        spV = p >= 0 ? v[p] : near(o["Species TASS"], o["TASS Score"]) ? v[i] : o["Species TASS"];
      }
      r["Species TASS"] = spV;
    }
    if ("Genus TASS" in o) {
      let gV;
      if (L === 2) gV = v[i];
      else {
        const p = C.ge[i];
        if (p >= 0) gV = v[p];
        else if (spV != null && near(o["Genus TASS"], o["Species TASS"])) gV = spV;
        else if (near(o["Genus TASS"], o["TASS Score"])) gV = v[i];
        else gV = o["Genus TASS"];
      }
      r["Genus TASS"] = gV;
    }
  }
  WX.swapped = true;
}
/** Make DATA carry the scores the explorer is set to apply. Cheap when nothing
 *  changed; called at the top of every redraw() (21_compare_coverages.js). */
function _wxAdaptiveOn() {
  return typeof _ttAdaptScoreVal !== "undefined" && _ttAdaptScoreVal === "adaptive";
}
/** True while the report carries re-weighted TASS. */
function wxLive() {
  return WX.applied && WX.mode === "custom" && !_wxAdaptiveOn();
}
function wxEnsure() {
  if (typeof DATA === "undefined") return;
  // While adaptive TASS is the report's score, re-weighting holds off.
  const want = wxLive();
  let changed = false;
  if (!want) {
    if (WX.swapped) {
      _wxRestoreRows();
      changed = true;
    }
  } else if (WX.dirty || !WX.swapped || WX.swapRef !== DATA || WX.swapLen !== DATA.length) {
    _wxWriteRows();
    changed = true;
  }
  if (changed) WX.ver++;
  WX.dirty = false;
  WX.swapRef = DATA;
  WX.swapLen = DATA.length;
  if (changed) {
    if (typeof _invalidateFilterCache === "function") _invalidateFilterCache();
    // positive-control index (55_controls.js) caches TASS by DATA size
    if (typeof _ttPcCache !== "undefined" && _ttPcCache) _ttPcCache.key = null;
  }
  _wxSyncPill();
}
/** Put the pipeline values back (e.g. while a session file is written). */
function wxSuspend() {
  if (!WX.swapped) return false;
  _wxRestoreRows();
  return true;
}
function wxResume() {
  WX.dirty = true;
  wxEnsure();
}
// Session state (29_session_state.js)
function wxCaptureConfig() {
  return {
    applied: WX.applied,
    mode: WX.mode,
    base: WX.base,
    weights: Object.assign({}, WX.w),
    extra: Object.assign({}, WX.x),
    hiddenOrgs: [...WX.hiddenOrgs],
    orgRank: WX.orgRank,
  };
}
function wxLoadConfig(cfg) {
  if (!cfg || typeof cfg !== "object") {
    WX.applied = true; // default: on (only bites once the weights differ from as run)
  } else {
    WX.mode = cfg.mode === "custom" ? "custom" : "asrun";
    WX.base = cfg.base || WX.mode;
    if (cfg.weights) WX_CORE.forEach((c) => (WX.w[c.k] = +cfg.weights[c.k] || 0));
    if (cfg.extra) WX_EXTRA.forEach((e) => cfg.extra[e.k] != null && (WX.x[e.k] = +cfg.extra[e.k]));
    WX.applied = cfg.applied !== false;
    WX.hiddenOrgs = new Set(Array.isArray(cfg.hiddenOrgs) ? cfg.hiddenOrgs : []);
    if (cfg.orgRank) WX.orgRank = cfg.orgRank;
    WX.userSet = true;
  }
  WX.dirty = true;
  wxEnsure();
  if (WX.built) {
    const sel = document.getElementById("wx-start");
    if (sel) sel.value = WX.mode === "asrun" ? "asrun" : WX.base;
    _wxSyncSliders();
    _wxSyncApplyUi();
    _wxSchedule();
  }
}
// Called at the end of every redraw(): the panel follows filters / cutoffs.
function _wxReleaseFloor() {
  const f = document.getElementById("wx-scroll-floor");
  if (f) f.style.height = "0px";
  WX.floorSH = 0;
  WX.floorTop = null;
  if (WX.floorObs) WX.floorObs.disconnect();
  WX.floorObs = null;
}
function wxOnRedraw() {
  if (!WX.inStable) _wxReleaseFloor(); // a filter / tab change: the page may resize again
  _wxSyncPill();
  if (WX.open) _wxSchedule();
}

// Pushing new scores into the report redraws the active tab. Done naively on
// every slider pause, the Summary tab re-rendered mid-drag, briefly shrank, and
// the page scroll clamped and jumped. So: (1) while a slider is held, the report
// updates at most every WX_APPLY_MS (leading + trailing), with the final values
// applied on release; (2) every update keeps the scroll position of the report
// and of the active tab's scroll boxes, and holds the tab's height until the new
// content has laid out, so nothing visibly moves except the numbers.
const WX_APPLY_MS = 450;
function _wxQueueApply(now) {
  if (!WX.applied) return;
  clearTimeout(WX.applyTimer);
  WX.applyTimer = null;
  if (now) return _wxApplyNow();
  // big reports take longer to redraw: space updates to ~2.5x the last redraw
  const every = Math.max(WX_APPLY_MS, 2.5 * (WX.lastRedrawMs || 0));
  const wait = Math.max(0, every - (Date.now() - (WX.lastApply || 0)));
  if (wait === 0) _wxApplyNow();
  else WX.applyTimer = setTimeout(_wxApplyNow, wait);
}
function _wxApplyNow() {
  clearTimeout(WX.applyTimer);
  WX.applyTimer = null;
  WX.lastApply = Date.now();
  WX.dirty = true;
  if (typeof redraw !== "function") return wxEnsure();
  _wxStableRedraw();
}
function _wxFloorEl(host) {
  let f = document.getElementById("wx-scroll-floor");
  if (!f) {
    f = document.createElement("div");
    f.id = "wx-scroll-floor";
    f.setAttribute("aria-hidden", "true");
    f.style.cssText = "height:0;pointer-events:none";
  }
  if (f.parentNode !== host || host.lastElementChild !== f) host.appendChild(f);
  return f;
}
// Sections that finish rendering after redraw() returns (lazy charts) can still
// change the height: keep the spacer fitted, and the scroll where it was, until
// the floor is released.
function _wxFitFloor(host, floor) {
  if (!floor || !(WX.floorSH > 0)) return;
  const contentH = host.scrollHeight - floor.offsetHeight;
  floor.style.height = Math.max(0, WX.floorSH - contentH) + "px";
}
function _wxWatchFloor(host, floor) {
  if (WX.floorObs || typeof ResizeObserver === "undefined") return;
  WX.floorObs = new ResizeObserver(() => {
    if (!(WX.floorSH > 0)) return;
    const t = WX.floorTop;
    _wxFitFloor(host, floor);
    if (t != null && host.scrollTop !== t) host.scrollTop = t;
  });
  [...host.children].forEach((c) => c !== floor && WX.floorObs.observe(c));
  if (!host.__wxScrollHook) {
    host.__wxScrollHook = true;
    // the user's own scrolling moves the remembered position with it
    host.addEventListener(
      "scroll",
      () => {
        if (WX.floorSH > 0 && !WX.inStable) WX.floorTop = host.scrollTop;
      },
      { passive: true },
    );
  }
}
// opts.floor false: keep scroll positions only (used when the docked width changes).
function _wxStableRedraw(opts) {
  const useFloor = !(opts && opts.floor === false);
  const host = document.getElementById("content");
  const saved = [];
  let floor = null;
  if (host) {
    saved.push([host, host.scrollTop, host.scrollLeft]);
    // scrolled boxes inside the active tab (wide tables, chart wrappers)
    const pane = host.querySelector(".pane.active") || host;
    pane.querySelectorAll("div,table,tbody").forEach((el) => {
      if (el.scrollTop || el.scrollLeft) saved.push([el, el.scrollTop, el.scrollLeft]);
    });
    if (useFloor) {
      // Hold the scroll area's height: sections re-rendering, or rows dropping
      // below the cutoff, would otherwise shorten the page and clamp the scroll.
      // The floor only grows while the explorer drives the report; it goes when
      // the panel closes or anything else redraws (a filter, a tab switch).
      floor = _wxFloorEl(host);
      const contentH = host.scrollHeight - floor.offsetHeight;
      WX.floorSH = Math.max(WX.floorSH || 0, contentH);
      // full height during the redraw: nothing can clamp the scroll mid-render
      floor.style.height = WX.floorSH + "px";
      _wxWatchFloor(host, floor);
    }
  }
  if (host && useFloor) WX.floorTop = host.scrollTop;
  WX.inStable = true;
  const t0 = performance.now();
  try {
    redraw();
  } finally {
    WX.inStable = false;
    WX.lastRedrawMs = performance.now() - t0;
    const fit = () => {
      if (!floor) return;
      if (floor.parentNode !== host || host.lastElementChild !== floor) host.appendChild(floor);
      _wxFitFloor(host, floor);
    };
    const restore = () => {
      fit();
      saved.forEach(([el, t, l]) => {
        if (el.isConnected) {
          if (el.scrollTop !== t) el.scrollTop = t;
          if (el.scrollLeft !== l) el.scrollLeft = l;
        }
      });
    };
    restore();
    requestAnimationFrame(() => {
      restore();
      requestAnimationFrame(restore);
    });
  }
}
function _wxSetApplied(on) {
  if (on && _wxAdaptiveOn()) {
    // one alternative report-wide score at a time: back to TASS (default) first
    _ttAdaptScoreVal = "default";
    if (typeof ttAdaptEnsure === "function") ttAdaptEnsure();
    if (typeof ttAdaptRefreshPanel === "function") ttAdaptRefreshPanel();
    WX.note = "Adaptive TASS was switched back to TASS (default): the explorer re-weights the default score.";
  } else WX.note = "";
  WX.applied = !!on;
  if (on && WX.mode !== "custom") {
    WX.note = (WX.note ? WX.note + " " : "") + "Drag a weight or pick a shared set to change the report's scores.";
  }
  _wxSyncApplyUi();
  _wxQueueApply(true);
}
function _wxSyncApplyUi() {
  const ad = _wxAdaptiveOn();
  const cb = document.getElementById("wx-apply");
  if (cb) cb.checked = WX.applied && !ad;
  const note = document.getElementById("wx-apply-note");
  const msg = ad
    ? "Adaptive TASS is the report's score, so these weights are a preview only. Tick Apply to switch the report back to TASS (default) and use them."
    : WX.note || "";
  if (note) {
    note.textContent = msg;
    note.hidden = !msg;
  }
  const panel = document.getElementById("wx-panel");
  if (panel) panel.classList.toggle("wx-is-applied", WX.applied);
  _wxSyncPill();
}
function _wxSyncPill() {
  const live = wxLive();
  const pill = document.getElementById("banner-wx");
  if (pill) pill.hidden = !live;
  const st = document.getElementById("wx-open-state");
  if (st) st.hidden = !live;
  if (document.body) document.body.classList.toggle("tt-wx-applied", live);
}

/* ── linked sliders: moving one rescales the others so the core sums to 1 ─ */
function _wxSetCore(key, val) {
  const keys = WX_CORE.map((c) => c.k);
  const locked = keys.filter((k) => k !== key && WX.locks.has(k));
  const free = keys.filter((k) => k !== key && !WX.locks.has(k));
  const L = locked.reduce((a, k) => a + (WX.w[k] || 0), 0);
  let v = Math.min(Math.max(0, val), Math.max(0, 1 - L));
  if (!free.length) v = Math.max(0, 1 - L); // nothing else can absorb the change
  const rest = Math.max(0, 1 - L - v);
  const F = free.reduce((a, k) => a + (WX.w[k] || 0), 0);
  free.forEach((k) => (WX.w[k] = F > 1e-12 ? ((WX.w[k] || 0) / F) * rest : rest / free.length));
  WX.w[key] = v;
}
function _wxLoadSet(set) {
  WX_CORE.forEach((c) => (WX.w[c.k] = set[c.k] || 0));
  WX_EXTRA.forEach((e) => (WX.x[e.k] = set[e.k] != null ? set[e.k] : e.k === "score_power" ? 1 : 0));
}

/* ── panel shell: dock / float / full ────────────────────────────────────── */
function _wxLoadGeom() {
  try {
    const g = JSON.parse(localStorage.getItem(WX_LS) || "{}");
    if (["dock", "float", "full"].includes(g.view)) WX.view = g.view;
    if (+g.dockW >= 320) WX.dockW = +g.dockW;
    if (g.float && +g.float.width > 0) WX.float = g.float;
  } catch (e) {}
}
function _wxSaveGeom() {
  try {
    localStorage.setItem(WX_LS, JSON.stringify({ view: WX.view, dockW: WX.dockW, float: WX.float }));
  } catch (e) {}
}
function _wxPanelEl() {
  let p = document.getElementById("wx-panel");
  if (p) return p;
  _wxLoadGeom();
  const bd = document.createElement("div");
  bd.id = "wx-backdrop";
  bd.hidden = true;
  bd.addEventListener("click", () => wxClose());
  document.body.appendChild(bd);
  p = document.createElement("div");
  p.id = "wx-panel";
  p.setAttribute("role", "dialog");
  p.setAttribute("aria-label", "Weight Explorer");
  p.hidden = true;
  p.innerHTML = `
    <div class="wx-dock-grip" title="Drag to resize"></div>
    <div class="wx-head">
      <div class="wx-title"><i class="fas fa-weight-hanging" aria-hidden="true"></i> Weight Explorer</div>
      <label class="wx-apply" title="Use the re-weighted TASS in every tab, table, filter, cutoff check and export (cutoffs stay the same). Updates live as you drag.">
        <input type="checkbox" id="wx-apply" /> Apply to whole report
      </label>
      <div class="wx-views" role="group" aria-label="Panel view">
        <button type="button" data-view="dock" title="Dock beside the right panel"><i class="fas fa-table-columns"></i></button>
        <button type="button" data-view="float" title="Detach as a window you can drag and resize"><i class="fas fa-window-restore"></i></button>
        <button type="button" data-view="full" title="Full screen"><i class="fas fa-expand"></i></button>
        <button type="button" class="wx-x" title="Close (re-weighting stays applied until you revert it)" aria-label="Close">×</button>
      </div>
    </div>
    <div class="wx-apply-note" id="wx-apply-note" hidden></div>
    <div class="wx-body"><div id="wx-root"></div></div>`;
  document.body.appendChild(p);

  p.querySelectorAll("[data-view]").forEach((b) => b.addEventListener("click", () => _wxSetView(b.dataset.view)));
  p.querySelector(".wx-x").addEventListener("click", () => wxClose());
  p.querySelector("#wx-apply").addEventListener("change", (e) => _wxSetApplied(e.target.checked));
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && WX.open && WX.view === "full") wxClose();
  });

  // float: drag by the header
  const head = p.querySelector(".wx-head");
  head.addEventListener("mousedown", (e) => {
    if (WX.view !== "float" || e.target.closest("button,input,label,select")) return;
    const r = p.getBoundingClientRect();
    const d = { dx: e.clientX - r.left, dy: e.clientY - r.top };
    document.body.classList.add("wx-dragging");
    const mv = (ev) => {
      const left = Math.min(Math.max(0, ev.clientX - d.dx), window.innerWidth - 120);
      const top = Math.min(Math.max(0, ev.clientY - d.dy), window.innerHeight - 40);
      p.style.left = left + "px";
      p.style.top = top + "px";
    };
    const up = () => {
      document.removeEventListener("mousemove", mv);
      document.removeEventListener("mouseup", up);
      document.body.classList.remove("wx-dragging");
      _wxStoreFloat();
    };
    document.addEventListener("mousemove", mv);
    document.addEventListener("mouseup", up);
    e.preventDefault();
  });
  // dock: drag the left edge to resize
  p.querySelector(".wx-dock-grip").addEventListener("mousedown", (e) => {
    if (WX.view !== "dock") return;
    const startX = e.clientX,
      startW = p.offsetWidth;
    document.body.classList.add("wx-dragging");
    const mv = (ev) => {
      WX.dockW = Math.max(320, Math.min(Math.floor(window.innerWidth * 0.75), startW + (startX - ev.clientX)));
      p.style.width = WX.dockW + "px";
    };
    const up = () => {
      document.removeEventListener("mousemove", mv);
      document.removeEventListener("mouseup", up);
      document.body.classList.remove("wx-dragging");
      _wxSaveGeom();
      _wxReserve();
    };
    document.addEventListener("mousemove", mv);
    document.addEventListener("mouseup", up);
    e.preventDefault();
  });
  // layout follows the panel's own width; float size is remembered
  if (typeof ResizeObserver !== "undefined") {
    let t = null;
    new ResizeObserver(() => {
      p.classList.toggle("wx-narrow", p.clientWidth < 760);
      clearTimeout(t);
      t = setTimeout(() => {
        if (WX.view === "float" && WX.open) _wxStoreFloat();
        if (WX.open && WX.last) _wxSchedule();
      }, 120);
    }).observe(p);
    const sb = document.getElementById("sidebar");
    if (sb) new ResizeObserver(() => WX.open && WX.view === "dock" && _wxPlace()).observe(sb);
  }
  window.addEventListener("resize", () => WX.open && _wxPlace());
  return p;
}
function _wxStoreFloat() {
  const p = document.getElementById("wx-panel");
  if (!p || WX.view !== "float") return;
  const r = p.getBoundingClientRect();
  WX.float = {
    left: Math.round(r.left),
    top: Math.round(r.top),
    width: Math.round(r.width),
    height: Math.round(r.height),
  };
  _wxSaveGeom();
}
function _wxPlace() {
  const p = document.getElementById("wx-panel");
  if (!p) return;
  p.classList.remove("wx-view-dock", "wx-view-float", "wx-view-full");
  p.classList.add("wx-view-" + WX.view);
  ["left", "top", "right", "bottom", "width", "height"].forEach((k) => (p.style[k] = ""));
  const bd = document.getElementById("wx-backdrop");
  if (bd) bd.hidden = !(WX.open && WX.view === "full");
  p.querySelectorAll("[data-view]").forEach((b) => b.classList.toggle("on", b.dataset.view === WX.view));
  const vw = window.innerWidth,
    vh = window.innerHeight;
  if (WX.view === "dock") {
    // attached to the left edge of the right panel, so its cutoff sliders stay usable
    const sb = document.getElementById("sidebar");
    const r = sb && sb.offsetParent !== null ? sb.getBoundingClientRect() : null;
    const right = r && r.width > 0 ? Math.max(0, vw - r.left) : 0;
    const top = r && r.width > 0 ? Math.max(0, r.top) : 0;
    const w = Math.min(WX.dockW, Math.max(320, vw - right - 40));
    p.style.right = right + "px";
    p.style.top = top + "px";
    p.style.bottom = "0px";
    p.style.width = w + "px";
  } else if (WX.view === "float") {
    const f = WX.float || { width: Math.min(820, vw - 80), height: Math.min(640, vh - 80) };
    const width = Math.min(Math.max(360, f.width), vw - 20),
      height = Math.min(Math.max(260, f.height), vh - 20);
    const left = f.left != null ? Math.min(Math.max(0, f.left), vw - 120) : Math.max(10, vw - width - 40);
    const top = f.top != null ? Math.min(Math.max(0, f.top), vh - 40) : 60;
    Object.assign(p.style, { left: left + "px", top: top + "px", width: width + "px", height: height + "px" });
  }
  document.body.classList.toggle("wx-open", WX.open);
  _wxReserve();
}
// Docked: make room for the panel instead of covering the report (the Summary
// table's TASS column sat under it). Charts re-fit to the narrower content.
function _wxReserve() {
  const p = document.getElementById("wx-panel");
  const docked = WX.open && WX.view === "dock" && p && !p.hidden;
  const w = docked ? Math.round(p.getBoundingClientRect().width) : 0;
  if (w === WX.reserved) return;
  WX.reserved = w;
  document.body.classList.toggle("wx-docked", docked);
  document.documentElement.style.setProperty("--wx-dock-w", w + "px");
  clearTimeout(WX.reserveTimer);
  WX.reserveTimer = setTimeout(() => {
    if (typeof redraw === "function") _wxStableRedraw({ floor: false });
  }, 160);
}
function _wxSetView(v) {
  WX.view = ["dock", "float", "full"].includes(v) ? v : "dock";
  _wxSaveGeom();
  _wxPlace();
  _wxSchedule();
}
function wxOpen(view) {
  const p = _wxPanelEl();
  if (view) WX.view = view;
  const root = p.querySelector("#wx-root");
  if (!WX.built) _wxBuild(root);
  WX.open = true;
  p.hidden = false;
  _wxPlace();
  _wxSyncApplyUi();
  const btn = document.getElementById("wx-open-btn");
  if (btn) btn.classList.add("on");
  _wxSchedule();
}
function wxClose() {
  const p = document.getElementById("wx-panel");
  WX.open = false;
  if (p) p.hidden = true;
  const bd = document.getElementById("wx-backdrop");
  if (bd) bd.hidden = true;
  document.body.classList.remove("wx-open");
  _wxReleaseFloor();
  _wxReserve();
  const btn = document.getElementById("wx-open-btn");
  if (btn) btn.classList.remove("on");
  if (typeof hideTip === "function") hideTip();
}
function wxToggle() {
  if (WX.open) wxClose();
  else wxOpen();
}

/* ── panel content ───────────────────────────────────────────────────────── */
function _wxBuild(root) {
  root.innerHTML = `
    <div class="wx-layout">
      <div class="wx-controls" id="wx-controls">
        <div class="wx-ctl-top">
          <select id="wx-start" aria-label="Start from" title="Start from: as run, or one shared weight set"></select>
          <span class="wx-mode" id="wx-mode"></span>
          <span class="wx-ctl-btns">
            <button type="button" id="wx-reset" title="Score every sample with the weights it was run with (also takes re-weighting out of the report)">As run</button>
            <button type="button" id="wx-equal" title="Equal core weights over breadth, MinHash, gini and disparity">Equalize</button>
            <button type="button" id="wx-copy" title="Copy these weights as a best_weights block for --thresholds_json">Copy JSON</button>
            <button type="button" id="wx-collapse" title="Hide / show the sliders" aria-expanded="true">▴</button>
          </span>
        </div>
        <div class="wx-ctl-body">
          <div class="wx-share" id="wx-share"></div>
          <div class="wx-group-title">Core weights <span>· sum to 1 · 🔒 holds one</span>
            <button type="button" class="wx-link" id="wx-more">Show MapQ / K2 / DIAMOND</button></div>
          <div id="wx-core" class="wx-slider-grid"></div>
          <div class="wx-group-title">Added on top</div>
          <div id="wx-extra" class="wx-slider-grid"></div>
          <textarea id="wx-json" class="hidden" readonly></textarea>
        </div>
      </div>
      <div class="wx-results">
        <div class="wx-kpis" id="wx-kpis"></div>
        <div class="wx-note" id="wx-fidelity"></div>
        <div class="wx-plot-wrap" id="wx-plot-wrap"><canvas id="wx-canvas"></canvas></div>
        <div class="wx-legend-row"><div class="wx-legend" id="wx-legend"></div>
          <button type="button" class="wx-svg-btn wx-org-btn" id="wx-org-btn" title="Choose which organisms the scatter, cards and movers table show (this panel only)" aria-haspopup="dialog"><i class="fas fa-filter"></i> Organisms <span id="wx-org-count"></span></button>
          <button type="button" class="wx-svg-btn" id="wx-svg-scatter" title="Download this scatter as SVG"><i class="fas fa-download"></i> SVG</button></div>
        <div id="wx-org-pop" class="wx-org-pop" hidden role="dialog" aria-label="Organisms shown in the Weight Explorer plots"></div>
        <div class="wx-group-title" style="margin-top:0.8em">Biggest movers <span>· click a column to sort</span></div>
        <div class="wx-table-wrap"><table class="wx-table" id="wx-table"></table></div>
        <div id="wx-insil"></div>
      </div>
    </div>`;

  const sel = root.querySelector("#wx-start");
  const sets = _wxWeightSets();
  WX.sets = sets;
  sel.innerHTML =
    `<option value="asrun">As run — each sample's own weights</option>` +
    sets.map((s) => `<option value="${s.id}">Shared: ${_wxEsc(s.label)}</option>`).join("") +
    `<option value="equal">Shared: equal core weights</option>`;
  sel.addEventListener("change", () => {
    const v = sel.value;
    if (v === "asrun") return _wxReset();
    WX.mode = "custom";
    WX.base = v;
    if (v === "equal") _wxEqual(true);
    else _wxLoadSet((sets.find((s) => s.id === v) || {}).w || _wxNormSet(WX_DEFAULT_W));
    _wxChanged();
  });

  root.querySelector("#wx-core").innerHTML = WX_CORE.map(
    (c) => `
      <div class="wx-slider${c.more ? " wx-more hidden" : ""}" data-k="${c.k}" title="${_wxEsc(c.tip)}">
        <label><i class="wx-sw" style="background:${WX_PAL[WX_CORE.indexOf(c)]}"></i>${c.label}</label>
        <input type="range" min="0" max="1" step="0.005" data-core="${c.k}" aria-label="${c.label} weight" />
        <input type="number" min="0" max="1" step="0.01" data-core-num="${c.k}" aria-label="${c.label} weight value" />
        <button type="button" class="wx-lock" data-lock="${
          c.k
        }" title="Lock this weight" aria-pressed="false">🔓</button>
      </div>`,
  ).join("");
  root.querySelector("#wx-extra").innerHTML = WX_EXTRA.map(
    (e) => `
      <div class="wx-slider" title="${_wxEsc(e.tip)}">
        <label>${e.label}</label>
        <input type="range" min="${e.min}" max="${e.max}" step="${e.step}" data-extra="${e.k}" aria-label="${
          e.label
        }" />
        <input type="number" min="${e.min}" max="${e.max}" step="${e.step}" data-extra-num="${e.k}" aria-label="${
          e.label
        } value" />
        <span class="wx-lock-spacer"></span>
      </div>`,
  ).join("");

  const toCustom = () => {
    if (WX.mode !== "custom") {
      WX.mode = "custom";
      sel.value = WX.base === "asrun" ? WX.topId || "equal" : WX.base;
      if (WX.base === "asrun") WX.base = sel.value;
    }
  };
  root.querySelectorAll("[data-core],[data-core-num]").forEach((inp) => {
    inp.addEventListener("input", () => {
      const k = inp.dataset.core || inp.dataset.coreNum;
      const v = parseFloat(inp.value);
      if (isNaN(v)) return;
      toCustom();
      _wxSetCore(k, v);
      _wxChanged(inp);
    });
    inp.addEventListener("change", () => _wxQueueApply(true)); // slider released: settle now
  });
  root.querySelectorAll("[data-extra],[data-extra-num]").forEach((inp) => {
    inp.addEventListener("input", () => {
      const k = inp.dataset.extra || inp.dataset.extraNum;
      const v = parseFloat(inp.value);
      if (isNaN(v)) return;
      toCustom();
      const e = WX_EXTRA.find((q) => q.k === k);
      WX.x[k] = Math.min(e.max, Math.max(e.min, v));
      _wxChanged(inp);
    });
    inp.addEventListener("change", () => _wxQueueApply(true));
  });
  root.querySelectorAll("[data-lock]").forEach((b) =>
    b.addEventListener("click", () => {
      const k = b.dataset.lock;
      if (WX.locks.has(k)) WX.locks.delete(k);
      else WX.locks.add(k);
      _wxSyncSliders();
    }),
  );
  root.querySelector("#wx-more").addEventListener("click", (ev) => {
    WX.showMore = !WX.showMore;
    root.querySelectorAll(".wx-more").forEach((el) => el.classList.toggle("hidden", !WX.showMore));
    ev.target.textContent = WX.showMore ? "Hide MapQ / K2 / DIAMOND" : "Show MapQ / K2 / DIAMOND";
  });
  root.querySelector("#wx-reset").addEventListener("click", () => _wxReset());
  root.querySelector("#wx-equal").addEventListener("click", () => {
    _wxEqual(false);
    sel.value = "equal";
    _wxChanged();
  });
  root.querySelector("#wx-copy").addEventListener("click", _wxCopy);
  root.querySelector("#wx-collapse").addEventListener("click", (ev) => {
    const c = root.querySelector("#wx-controls");
    const shut = c.classList.toggle("collapsed");
    ev.target.textContent = shut ? "▾" : "▴";
    ev.target.setAttribute("aria-expanded", shut ? "false" : "true");
  });

  root.querySelector("#wx-org-btn").addEventListener("click", (e) => {
    e.stopPropagation();
    _wxOrgToggle();
  });
  root
    .querySelector("#wx-svg-scatter")
    .addEventListener("click", () => _wxSaveSvg(_wxScatterSvg(), "weight_explorer_scatter"));
  root.querySelector("#wx-insil").addEventListener("click", (e) => {
    const b = e.target.closest("[data-svg]");
    if (!b) return;
    const txt = (WX.insilSvgs || {})[b.dataset.svg];
    if (txt) _wxSaveSvg(txt, "weight_explorer_" + b.dataset.svg);
  });
  const cv = root.querySelector("#wx-canvas");
  cv.addEventListener("mousemove", _wxHover);
  cv.addEventListener("mouseleave", () => typeof hideTip === "function" && hideTip());

  WX.built = true;
  if (WX.userSet) {
    // a loaded session already set the weights
    const top = sets.slice().sort((a, b) => b.samples.length - a.samples.length)[0];
    WX.topId = top ? top.id : null;
    sel.value =
      WX.mode === "asrun" ? "asrun" : sets.some((s) => s.id === WX.base) || WX.base === "equal" ? WX.base : "equal";
    _wxSyncSliders();
  } else _wxReset(true);
}
function _wxChanged(except) {
  WX.userSet = true;
  _wxSyncSliders(except);
  _wxSchedule();
  _wxQueueApply(false);
  _wxSyncPill();
}

function _wxEqual(keepMode) {
  if (!keepMode) WX.mode = "custom";
  WX.base = "equal";
  WX.locks.clear();
  const main = ["breadth_weight", "minhash_weight", "gini_weight", "disparity_weight"];
  WX_CORE.forEach((c) => (WX.w[c.k] = main.includes(c.k) ? 1 / main.length : 0));
  WX.x = { abundance_confidence_weight: 0, plasmid_bonus_weight: 0, score_power: 1 };
}
function _wxReset(silent) {
  WX.mode = "asrun";
  WX.base = "asrun";
  WX.locks.clear();
  // Sliders show the most common set; scoring uses each sample's own.
  const sets = WX.sets || [];
  const top = sets.slice().sort((a, b) => b.samples.length - a.samples.length)[0];
  WX.topId = top ? top.id : null;
  _wxLoadSet(top ? top.w : _wxNormSet(WX_DEFAULT_W));
  const sel = document.getElementById("wx-start");
  if (sel) sel.value = "asrun";
  _wxSyncSliders();
  if (silent !== true) {
    _wxSchedule();
    _wxQueueApply(true); // as run = the pipeline's scores: takes re-weighting out of DATA
    _wxSyncPill();
  }
}

function _wxSyncSliders(except) {
  const root = document.getElementById("wx-root");
  if (!root) return;
  WX_CORE.forEach((c) => {
    const v = WX.w[c.k] || 0;
    const r = root.querySelector(`[data-core="${c.k}"]`);
    const n = root.querySelector(`[data-core-num="${c.k}"]`);
    if (r && r !== except) r.value = v;
    if (n && n !== except) n.value = (+v).toFixed(3);
    const lk = root.querySelector(`[data-lock="${c.k}"]`);
    if (lk) {
      const on = WX.locks.has(c.k);
      lk.textContent = on ? "🔒" : "🔓";
      lk.setAttribute("aria-pressed", on ? "true" : "false");
      lk.classList.toggle("on", on);
    }
    // a weight that is in use but hidden under "more" forces the section open
    if (c.more && v > 0.0005 && !WX.showMore) {
      WX.showMore = true;
      root.querySelectorAll(".wx-more").forEach((el) => el.classList.remove("hidden"));
      const b = root.querySelector("#wx-more");
      if (b) b.textContent = "Hide MapQ / K2 / DIAMOND";
    }
  });
  WX_EXTRA.forEach((e) => {
    const v = WX.x[e.k];
    const r = root.querySelector(`[data-extra="${e.k}"]`);
    const n = root.querySelector(`[data-extra-num="${e.k}"]`);
    if (r && r !== except) r.value = v;
    if (n && n !== except) n.value = (+v).toFixed(3);
  });
  const modeEl = document.getElementById("wx-mode");
  if (modeEl) {
    modeEl.innerHTML =
      WX.mode === "asrun"
        ? `<span class="wx-pill" title="Each sample is scored with the weights it was run with (sample type × platform). Drag any slider to score every sample with one shared set.">As run</span>`
        : `<span class="wx-pill on" title="Every sample is scored with the set below">Shared weights</span>`;
    const a = document.getElementById("wx-mode-reset");
    if (a)
      a.addEventListener("click", (ev) => {
        ev.preventDefault();
        _wxReset();
      });
  }
  _wxShareBar();
}

// Stacked bar of the core weights, so the trade-off is visible at a glance.
function _wxShareBar() {
  const el = document.getElementById("wx-share");
  if (!el) return;
  const pal = WX_PAL;
  el.innerHTML =
    `<div class="wx-share-bar">` +
    WX_CORE.map((c, i) => {
      const v = WX.w[c.k] || 0;
      return v > 0.0005
        ? `<span style="width:${(v * 100).toFixed(2)}%;background:${pal[i]}" title="${c.label}: ${(v * 100).toFixed(
            1,
          )}%"></span>`
        : "";
    }).join("") +
    `</div>`;
}

function _wxSchedule() {
  if (WX.raf) return;
  WX.raf = requestAnimationFrame(() => {
    WX.raf = null;
    _wxRun();
  });
}

/* ── compute + render ────────────────────────────────────────────────────── */
function _wxRun() {
  const root = document.getElementById("wx-root");
  if (!root || !WX.open || typeof DATA === "undefined") return;
  const fd = filteredData({ ignoreThreshold: true });
  const allRows = fd.filter((r) => r["TASS Inputs"]);
  WX.orgRows = allRows; // the organism picker lists these
  const hid = WX.hiddenOrgs;
  const rows = hid.size ? allRows.filter((r) => !hid.has(r["Detected Organism"] || "")) : allRows;
  _wxOrgCount(allRows, rows);
  if (WX.orgPopOpen) _wxOrgList();
  const kpi = document.getElementById("wx-kpis");
  if (allRows.length && !rows.length) {
    kpi.innerHTML = "";
    document.getElementById(
      "wx-fidelity",
    ).innerHTML = `Every organism is hidden from these plots. Open <b>Organisms</b> (under the scatter) and click the ones to compare.`;
    WX.last = { pts: [], thr: null };
    _wxClearPlot();
    _wxDrawLegend();
    document.getElementById("wx-table").innerHTML = "";
    return;
  }
  if (!rows.length) {
    kpi.innerHTML = "";
    document.getElementById("wx-fidelity").innerHTML = fd.length
      ? `This report was built before per-organism TASS inputs were saved, so it can't be re-scored here. Rebuild it with this version of TaxTriage (or drop the <code>.paths.json</code> files onto the report) to use the Weight Explorer.`
      : "No detections match the current filters.";
    _wxClearPlot();
    document.getElementById("wx-table").innerHTML = "";
    return;
  }
  // one scoring per weight set, shared with the report write (memoised)
  const C = _wxCompile();
  const asArr = _wxScores(null);
  const nwArr = WX.mode === "asrun" ? asArr : _wxScores(_wxCustomSet());
  const resc = (r, v) => (typeof _rescaleVal === "function" ? _rescaleVal(r, v) : v);
  const pts = [];
  let nFid = 0,
    passA = 0,
    passN = 0,
    gained = 0,
    lost = 0,
    sumAbs = 0;
  const thrSeen = new Set();
  for (const r of rows) {
    // Reference = the pipeline's TASS (default), whatever the report shows now.
    const rep = resc(r, _wxPipelineTass(r));
    const ix = C.idx.get(r);
    const a = ix === undefined ? rep : asArr[ix];
    const n = ix === undefined ? a : nwArr[ix];
    const thr = typeof thresholdForRow === "function" ? thresholdForRow(r) : 0;
    thrSeen.add(thr);
    if (Math.abs(a - rep) <= 0.5) nFid++;
    const pa = rep >= thr,
      pn = n >= thr;
    if (pa) passA++;
    if (pn) passN++;
    const st = pa && pn ? "both" : !pa && !pn ? "none" : pn ? "gained" : "lost";
    if (st === "gained") gained++;
    if (st === "lost") lost++;
    sumAbs += Math.abs(n - rep);
    pts.push({ r, rep, n, d: n - rep, thr, st });
  }
  WX.last = { pts, thr: thrSeen.size === 1 ? [...thrSeen][0] : null };

  const tile = (label, value, note, cls) =>
    `<div class="wx-kpi ${cls || ""}"><div class="wx-kpi-l">${label}</div><div class="wx-kpi-v">${value}</div>${
      note ? `<div class="wx-kpi-n">${note}</div>` : ""
    }</div>`;
  const dPass = passN - passA;
  kpi.innerHTML =
    tile("Detections scored", rows.length.toLocaleString(), (fd[0] && fd[0]["Level"]) || "Strain") +
    tile(
      "Pass cutoff",
      `${passA.toLocaleString()} → ${passN.toLocaleString()}`,
      dPass === 0 ? "no change" : (dPass > 0 ? "+" : "") + dPass,
      dPass > 0 ? "up" : dPass < 0 ? "down" : "",
    ) +
    tile("Newly pass", gained.toLocaleString(), "", gained ? "up" : "") +
    tile("Newly fail", lost.toLocaleString(), "", lost ? "down" : "") +
    tile("Mean |Δ TASS|", (sumAbs / rows.length).toFixed(2), "points (0–100)");

  const fidPct = (100 * nFid) / rows.length;
  const fidEl = document.getElementById("wx-fidelity");
  fidEl.className = "wx-note" + (fidPct < 95 ? " warn" : "");
  const live = wxLive();
  fidEl.innerHTML =
    `Check: re-scoring with each sample's as-run weights reproduces the pipeline's TASS (±0.5) for <b>${fidPct.toFixed(
      1,
    )}%</b> of these ${rows.length.toLocaleString()} rows.` +
    (fidPct < 95
      ? ` The rest moved after scoring (for example controls or a later rescale), so their new values are approximate.`
      : "") +
    ` Cutoffs follow the right panel's TASS cutoff${
      thrSeen.size > 1 ? "s (per sample type)" : ` (${[...thrSeen][0]})`
    }. ` +
    (live
      ? `<b>Applied:</b> the rest of the report uses these scores.`
      : WX.mode === "custom"
      ? `The rest of the report keeps the pipeline's scores — tick <b>Apply to whole report</b> to use these.`
      : `Drag a weight: with <b>Apply to whole report</b> on, every tab follows.`);

  _wxDrawPlot();
  _wxDrawLegend();
  _wxDrawTable();
  // the in-silico section re-scores the whole suite: settle it, don't redo it every frame
  clearTimeout(WX.insilTimer);
  WX.insilTimer = setTimeout(_wxDrawInsil, 140);
}

function _wxClearPlot() {
  const cv = document.getElementById("wx-canvas");
  if (cv) cv.getContext("2d").clearRect(0, 0, cv.width, cv.height);
  WX.qt = null;
}

function _wxDrawPlot() {
  const wrap = document.getElementById("wx-plot-wrap");
  const cv = document.getElementById("wx-canvas");
  if (!wrap || !cv || !WX.last) return;
  const W = Math.max(260, wrap.clientWidth || 600),
    H = WX.view === "full" ? 440 : WX.view === "float" ? 340 : 300;
  const dpr = window.devicePixelRatio || 1;
  cv.width = W * dpr;
  cv.height = H * dpr;
  cv.style.width = W + "px";
  cv.style.height = H + "px";
  const ctx = cv.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, H);
  const m = { l: 52, r: 14, t: 12, b: 42 };
  const iw = W - m.l - m.r,
    ih = H - m.t - m.b;
  const X = (v) => m.l + (Math.max(0, Math.min(100, v)) / 100) * iw;
  const Y = (v) => m.t + ih - (Math.max(0, Math.min(100, v)) / 100) * ih;
  WX.plot = { X, Y };

  ctx.font = "11px system-ui, -apple-system, Segoe UI, sans-serif";
  ctx.strokeStyle = "#e9ecef";
  ctx.fillStyle = "#6c757d";
  ctx.lineWidth = 1;
  for (let t = 0; t <= 100; t += 20) {
    ctx.beginPath();
    ctx.moveTo(X(t), m.t);
    ctx.lineTo(X(t), m.t + ih);
    ctx.moveTo(m.l, Y(t));
    ctx.lineTo(m.l + iw, Y(t));
    ctx.stroke();
    ctx.textAlign = "center";
    ctx.fillText(String(t), X(t), m.t + ih + 14);
    ctx.textAlign = "right";
    ctx.fillText(String(t), m.l - 6, Y(t) + 4);
  }
  ctx.fillStyle = "#495057";
  ctx.textAlign = "center";
  ctx.fillText("Pipeline TASS", m.l + iw / 2, H - 6);
  ctx.save();
  ctx.translate(13, m.t + ih / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText("TASS with these weights", 0, 0);
  ctx.restore();
  ctx.strokeStyle = "#ced4da";
  ctx.setLineDash([4, 4]);
  ctx.beginPath();
  ctx.moveTo(X(0), Y(0));
  ctx.lineTo(X(100), Y(100));
  ctx.stroke();
  if (WX.last.thr != null && WX.last.thr > 0) {
    ctx.strokeStyle = "#f08c00";
    ctx.beginPath();
    ctx.moveTo(X(WX.last.thr), m.t);
    ctx.lineTo(X(WX.last.thr), m.t + ih);
    ctx.moveTo(m.l, Y(WX.last.thr));
    ctx.lineTo(m.l + iw, Y(WX.last.thr));
    ctx.stroke();
  }
  ctx.setLineDash([]);
  const order = { none: 0, both: 1, gained: 2, lost: 3 };
  const pts = WX.last.pts.slice().sort((a, b) => order[a.st] - order[b.st]);
  const rad = pts.length > 4000 ? 2 : 3.2;
  for (const p of pts) {
    ctx.globalAlpha = p.st === "none" ? 0.45 : 0.85;
    ctx.fillStyle = WX_COLORS[p.st];
    ctx.beginPath();
    ctx.arc(X(p.rep), Y(p.n), p.st === "gained" || p.st === "lost" ? rad + 1 : rad, 0, Math.PI * 2);
    ctx.fill();
  }
  ctx.globalAlpha = 1;
  WX.qt =
    typeof d3 !== "undefined"
      ? d3
          .quadtree()
          .x((p) => X(p.rep))
          .y((p) => Y(p.n))
          .addAll(WX.last.pts)
      : null;
}

function _wxHover(ev) {
  if (!WX.qt || typeof showTip !== "function") return;
  const rect = ev.target.getBoundingClientRect();
  const p = WX.qt.find(ev.clientX - rect.left, ev.clientY - rect.top, 10);
  if (!p) return hideTip();
  const r = p.r;
  const x = r["TASS Inputs"] || {};
  const f = (v) => (v == null ? "–" : (+v).toFixed(3));
  showTip(
    `<b>${_wxEsc(r["Detected Organism"])}</b><br><span style="color:#ccc">${_wxEsc(r["Specimen ID"])} · ${_wxEsc(
      r["Level"] || "Strain",
    )}</span><br>` +
      `TASS ${p.rep.toFixed(1)} → <b>${p.n.toFixed(1)}</b> (${p.d >= 0 ? "+" : ""}${p.d.toFixed(1)}) · cutoff ${
        p.thr
      }<br>` +
      `<span style="color:${WX_COLORS[p.st]}">${WX_STATUS_LABEL[p.st]}</span><br>` +
      `<span style="font-size:0.85em;color:#ccc">breadth ${f(x.b)} · MinHash ${f(x.m)} · gini ${f(x.g)} · disparity ${f(
        x.d,
      )} · HMP ${f(x.h)}` +
      (x.p ? ` · plasmid ${f(x.p)}` : "") +
      (x.mk != null && x.mk < 1 ? ` · mask ×${f(x.mk)}` : "") +
      (x.r != null && x.r < 1 ? ` · rescue ×${f(x.r)}` : "") +
      `</span>`,
    ev,
  );
}

function _wxDrawLegend() {
  const el = document.getElementById("wx-legend");
  if (!el || !WX.last) return;
  const cnt = { both: 0, none: 0, gained: 0, lost: 0 };
  WX.last.pts.forEach((p) => cnt[p.st]++);
  el.innerHTML =
    ["gained", "lost", "both", "none"]
      .map(
        (k) =>
          `<span><i style="background:${WX_COLORS[k]}"></i>${WX_STATUS_LABEL[k]} (${cnt[k].toLocaleString()})</span>`,
      )
      .join("") +
    (WX.last.thr != null && WX.last.thr > 0 ? `<span><i class="line"></i>Cutoff ${WX.last.thr}</span>` : "");
}

function _wxDrawTable() {
  const tb = document.getElementById("wx-table");
  if (!tb || !WX.last) return;
  const cols = [
    ["org", "Organism"],
    ["sample", "Sample"],
    ["rep", "Pipeline"],
    ["n", "New"],
    ["d", "Δ"],
    ["st", "Status"],
  ];
  const key = {
    org: (p) => (p.r["Detected Organism"] || "").toLowerCase(),
    sample: (p) => (p.r["Specimen ID"] || "").toLowerCase(),
    rep: (p) => p.rep,
    n: (p) => p.n,
    d: (p) => p.d,
    absd: (p) => Math.abs(p.d),
    st: (p) => ({ gained: 0, lost: 1, both: 2, none: 3 })[p.st],
  }[WX.sortCol];
  const dir = WX.sortAsc ? 1 : -1;
  const pts = WX.last.pts
    .filter((p) => WX.sortCol !== "absd" || Math.abs(p.d) >= 0.05)
    .sort((a, b) => {
      const x = key(a),
        y = key(b);
      return x < y ? -dir : x > y ? dir : 0;
    })
    .slice(0, 40);
  tb.innerHTML =
    `<thead><tr>${cols
      .map(
        ([k, l]) =>
          `<th data-sort="${k}" class="${
            WX.sortCol === k || (k === "d" && WX.sortCol === "absd") ? (WX.sortAsc ? "sort-asc" : "sort-desc") : ""
          }">${l}</th>`,
      )
      .join("")}</tr></thead><tbody>` +
    (pts.length
      ? pts
          .map(
            (p) =>
              `<tr><td>${_wxEsc(p.r["Detected Organism"])}</td><td>${_wxEsc(
                p.r["Specimen ID"],
              )}</td><td class="num">${p.rep.toFixed(1)}</td><td class="num"><b>${p.n.toFixed(1)}</b></td>` +
              `<td class="num" style="color:${p.d > 0 ? WX_COLORS.gained : p.d < 0 ? WX_COLORS.lost : "#6c757d"}">${
                p.d >= 0 ? "+" : ""
              }${p.d.toFixed(1)}</td>` +
              `<td><span class="wx-dot" style="background:${WX_COLORS[p.st]}"></span>${
                WX_STATUS_LABEL[p.st]
              }</td></tr>`,
          )
          .join("")
      : `<tr><td colspan="6" style="color:#6c757d">No score changes yet — drag a weight.</td></tr>`) +
    `</tbody>`;
  tb.querySelectorAll("th[data-sort]").forEach((th) =>
    th.addEventListener("click", () => {
      const k = th.dataset.sort;
      if (WX.sortCol === k) WX.sortAsc = !WX.sortAsc;
      else {
        WX.sortCol = k;
        WX.sortAsc = k === "org" || k === "sample" || k === "st";
      }
      _wxDrawTable();
    }),
  );
}

function _wxCopy() {
  const S = _wxCustomSet();
  const r6 = (v) => +(+v).toFixed(6);
  const bw = {
    breadth_weight: r6(S.breadth_weight),
    minhash_weight: r6(S.minhash_weight),
    gini_weight: r6(S.gini_weight),
    disparity_weight: r6(S.disparity_weight),
    hmp_weight: r6(S.hmp_weight),
    plasmid_bonus_weight: r6(S.plasmid_bonus_weight),
    abundance_confidence_weight: r6(S.abundance_confidence_weight),
    score_power: r6(S.score_power),
  };
  const extra = ["mapq_score", "k2_disparity_score_weight", "diamond_identity"].filter((k) => S[k] > 0);
  const out = {
    "all|all": { sampletype: "all", platform: "all", best_weights: bw },
    _note:
      "From the report's Weight Explorer. Rename the key to <sampletype>|<platform> and add 'groups' cutoffs as needed; use with --thresholds_json." +
      (extra.length
        ? ` Also set on the command line (not read from the JSON): ${extra.map((k) => k + "=" + r6(S[k])).join(", ")}.`
        : ""),
  };
  const txt = JSON.stringify(out, null, 2);
  const ta = document.getElementById("wx-json");
  const btn = document.getElementById("wx-copy");
  const done = (ok) => {
    btn.textContent = ok ? "Copied ✓" : "Copy weights JSON";
    if (!ok && ta) {
      ta.value = txt;
      ta.classList.remove("hidden");
      ta.select();
    }
    setTimeout(() => (btn.textContent = "Copy weights JSON"), 1600);
  };
  if (navigator.clipboard && navigator.clipboard.writeText)
    navigator.clipboard.writeText(txt).then(
      () => done(true),
      () => done(false),
    );
  else done(false);
}

function _wxEsc(s) {
  return String(s == null ? "" : s).replace(
    /[&<>"']/g,
    (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c],
  );
}

/* ── organism picker (this panel's plots only) ───────────────────────────
   Lists every organism under the current filters, or groups them by a rank
   (species, genus, family, …) so a whole group, e.g. every Escherichia or every
   Orthopoxvirus, is shown / hidden in one click. Hidden organisms drop out of
   the KPI cards, scatter, movers table and the scatter SVG; the report and the
   in-silico section are unaffected. Hidden = by organism name. */
const WX_RANKS = [
  ["Organism", (r) => r["Detected Organism"]],
  ["Species", (r) => r["Species Name"] || ((r["Level"] || "Strain") !== "Genus" ? r["Detected Organism"] : "")],
  ["Genus", (r) => r["Genus"] || r["Genus Name"]],
  ["Family", (r) => r["Family"]],
  ["Order", (r) => r["Order"]],
  ["Class", (r) => r["Class"]],
  ["Phylum", (r) => r["Phylum"]],
];
function _wxOrgCount(all, shown) {
  const el = document.getElementById("wx-org-count");
  if (!el) return;
  const tot = new Set(all.map((r) => r["Detected Organism"] || "")).size;
  const vis = new Set(shown.map((r) => r["Detected Organism"] || "")).size;
  el.textContent = WX.hiddenOrgs.size ? `${vis}/${tot}` : "";
  const b = document.getElementById("wx-org-btn");
  if (b) b.classList.toggle("on", WX.hiddenOrgs.size > 0);
}
function _wxOrgToggle(force) {
  const pop = document.getElementById("wx-org-pop");
  if (!pop) return;
  const open = force != null ? force : pop.hidden;
  WX.orgPopOpen = open;
  pop.hidden = !open;
  if (!open) return;
  if (!pop.dataset.built) {
    pop.dataset.built = "1";
    pop.innerHTML =
      `<div class="wx-org-head"><b>Organisms in these plots</b><button type="button" class="wx-org-x" aria-label="Close">×</button></div>` +
      `<div class="wx-org-ctl"><label>Group by <select class="wx-org-rank">${WX_RANKS.map(
        ([k]) => `<option>${k}</option>`,
      ).join("")}</select></label>` +
      `<input type="search" class="wx-org-q" placeholder="Search…" aria-label="Search organisms" /></div>` +
      `<div class="wx-org-btns"><button type="button" data-act="show">Show all</button><button type="button" data-act="hide">Hide all</button><span class="wx-org-sum"></span></div>` +
      `<div class="wx-org-list" role="listbox" aria-multiselectable="true"></div>` +
      `<div class="wx-org-foot">Hide all, then click the organisms or groups to compare. Only this panel's cards, scatter and movers table follow.</div>`;
    pop.addEventListener("click", (e) => e.stopPropagation());
    pop.querySelector(".wx-org-x").addEventListener("click", () => _wxOrgToggle(false));
    const rank = pop.querySelector(".wx-org-rank");
    rank.value = WX.orgRank;
    rank.addEventListener("change", () => {
      WX.orgRank = rank.value;
      _wxOrgList(true);
    });
    const q = pop.querySelector(".wx-org-q");
    q.value = WX.orgQuery;
    q.addEventListener("input", () => {
      WX.orgQuery = q.value;
      _wxOrgList(true);
    });
    pop.querySelectorAll("[data-act]").forEach((b) =>
      b.addEventListener("click", () => {
        const show = b.dataset.act === "show";
        const listed = WX.orgListCache || [];
        const filtered = (WX.orgQuery || "").trim() !== "";
        if (!filtered) {
          // everything (not just what is listed)
          if (show) WX.hiddenOrgs.clear();
          else (WX.orgRows || []).forEach((r) => WX.hiddenOrgs.add(r["Detected Organism"] || ""));
        } else listed.forEach((g) => g.orgs.forEach((o) => (show ? WX.hiddenOrgs.delete(o) : WX.hiddenOrgs.add(o))));
        _wxOrgChanged();
      }),
    );
    pop.querySelector(".wx-org-list").addEventListener("click", (e) => {
      const it = e.target.closest(".wx-org-item");
      if (!it) return;
      const g = (WX.orgListCache || [])[+it.dataset.i];
      if (!g) return;
      const allShown = [...g.orgs].every((o) => !WX.hiddenOrgs.has(o));
      g.orgs.forEach((o) => (allShown ? WX.hiddenOrgs.add(o) : WX.hiddenOrgs.delete(o)));
      _wxOrgChanged();
    });
    document.addEventListener("click", (e) => {
      if (!WX.orgPopOpen) return;
      if (e.target.closest && (e.target.closest("#wx-org-pop") || e.target.closest("#wx-org-btn"))) return;
      _wxOrgToggle(false);
    });
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && WX.orgPopOpen) {
        e.stopPropagation();
        _wxOrgToggle(false);
      }
    });
  }
  _wxOrgList(true);
  const q = pop.querySelector(".wx-org-q");
  if (q) q.focus();
}
function _wxOrgChanged() {
  _wxOrgList();
  _wxSchedule();
}
// Render the list; keeps the list's scroll unless the grouping / search changed.
function _wxOrgList(resetScroll) {
  const pop = document.getElementById("wx-org-pop");
  if (!pop || pop.hidden) return;
  const list = pop.querySelector(".wx-org-list");
  const keep = resetScroll ? 0 : list.scrollTop;
  const rankFn = (WX_RANKS.find(([k]) => k === WX.orgRank) || WX_RANKS[0])[1];
  const isOrg = WX.orgRank === "Organism";
  const groups = new Map();
  for (const r of WX.orgRows || []) {
    const org = r["Detected Organism"] || "";
    const key = isOrg ? org : rankFn(r) || "(unassigned)";
    let g = groups.get(key);
    if (!g) groups.set(key, (g = { key, orgs: new Set(), n: 0 }));
    g.orgs.add(org);
    g.n++;
  }
  const q = (WX.orgQuery || "").trim().toLowerCase();
  let arr = [...groups.values()];
  if (q)
    arr = arr.filter(
      (g) => g.key.toLowerCase().includes(q) || (!isOrg && [...g.orgs].some((o) => o.toLowerCase().includes(q))),
    );
  arr.sort((a, b) => b.n - a.n || a.key.localeCompare(b.key));
  const CAP = 400;
  WX.orgListCache = arr;
  const hid = WX.hiddenOrgs;
  list.innerHTML =
    arr
      .slice(0, CAP)
      .map((g, i) => {
        let on = 0;
        g.orgs.forEach((o) => !hid.has(o) && on++);
        const st = on === g.orgs.size ? "all" : on === 0 ? "none" : "some";
        const meta = isOrg ? `${g.n}` : `${g.orgs.size} org · ${g.n}`;
        const tip = isOrg
          ? ""
          : ` title="${_wxEsc([...g.orgs].slice(0, 25).join("\n") + (g.orgs.size > 25 ? "\n…" : ""))}"`;
        return `<div class="wx-org-item ${st}" data-i="${i}" role="option" aria-selected="${
          st !== "none"
        }"${tip}><span class="wx-org-box"></span><span class="wx-org-nm">${_wxEsc(
          g.key,
        )}</span><span class="wx-org-ct">${meta}</span></div>`;
      })
      .join("") +
    (arr.length > CAP ? `<div class="wx-org-more">${arr.length - CAP} more — type to narrow</div>` : "") +
    (arr.length ? "" : `<div class="wx-org-more">Nothing matches.</div>`);
  list.scrollTop = keep;
  const tot = new Set((WX.orgRows || []).map((r) => r["Detected Organism"] || "")).size;
  let shown = 0;
  new Set((WX.orgRows || []).map((r) => r["Detected Organism"] || "")).forEach((o) => !hid.has(o) && shown++);
  pop.querySelector(".wx-org-sum").textContent = `${shown} of ${tot} organisms shown`;
  const filtered = q !== "";
  pop.querySelector('[data-act="show"]').textContent = filtered ? "Show listed" : "Show all";
  pop.querySelector('[data-act="hide"]').textContent = filtered ? "Hide listed" : "Hide all";
}

/* ── in-silico suite re-scoring ─────────────────────────────────────────── */
function _wxInsilBase() {
  const s = typeof INSILICO_SUITE !== "undefined" ? INSILICO_SUITE : (window.HEATMAP_BOOT || {}).insilico_suite;
  return s && s.enabled && Array.isArray(s.groups) && s.groups.length ? s : null;
}
function _wxInsilHasInputs(suite) {
  return !!(suite && suite.groups.some((g) => (g.datasets || []).some((d) => d.tass_inputs)));
}
// One organism at the suite's level: own score, floored by its strains (Species).
function _wxScoreInp(inp, W) {
  let v = _wxScoreOwn(inp, W);
  if (Array.isArray(inp.kids)) for (const k of inp.kids) v = Math.max(v, _wxScoreOwn(k, W));
  return v;
}
function _wxF1(p, r) {
  return p + r > 0 ? (2 * p * r) / (p + r) : 0;
}
// Port of make_report._sweep_cutoff: the F1-maximising cutoff over spiked vs matrix.
function _wxSweep(dsObs, ctlObs, spiked, bg) {
  if (!dsObs.length || !spiked.size) return null;
  const curve = [];
  for (let i = 0; i <= 200; i++) {
    const thr = i * 0.5;
    let tp = 0,
      fp = 0,
      fn = 0;
    for (const d of dsObs) {
      for (const t of d.want) d.obs[t] >= thr ? tp++ : fn++;
      for (const t in d.obs) if (d.obs[t] >= thr && !d.want.has(t) && !bg.has(t)) fp++;
    }
    for (const c of ctlObs) for (const t in c) if (c[t] >= thr && spiked.has(t)) fp++;
    const pr = tp + fp ? tp / (tp + fp) : 0,
      rc = tp + fn ? tp / (tp + fn) : 0;
    curve.push({
      threshold: thr,
      tp,
      fp,
      fn,
      precision: +pr.toFixed(4),
      recall: +rc.toFixed(4),
      f1: +_wxF1(pr, rc).toFixed(4),
    });
  }
  const best = Math.max(...curve.map((r) => r.f1));
  if (best <= 0) return null;
  const runs = [];
  let cur = [];
  for (const r of curve) {
    if (r.f1 === best) cur.push(r);
    else if (cur.length) {
      runs.push(cur);
      cur = [];
    }
  }
  if (cur.length) runs.push(cur);
  const wide = runs.reduce((a, b) => (b.length > a.length ? b : a));
  const b = wide[Math.floor(wide.length / 2)];
  return {
    threshold: b.threshold,
    f1: b.f1,
    precision: b.precision,
    recall: b.recall,
    tp: b.tp,
    fp: b.fp,
    fn: b.fn,
    plateau: [wide[0].threshold, wide[wide.length - 1].threshold],
    curve,
  };
}
// Deep copy of the suite re-scored with weight set W (null = each dataset's own
// weights, i.e. as run). Truth sets, background and cutoffs stay as built.
function _wxInsilRescore(suite, W) {
  // The copy leaves the (large) inputs behind; they are read from `suite`.
  const out = JSON.parse(JSON.stringify(suite, (k, v) => (k === "tass_inputs" ? undefined : v)));
  out.groups.forEach((g, gi) => {
    const spike = g.series_kind === "spikein";
    const thr = +g.detection_threshold || +(suite.params || {}).detection_threshold || 0;
    const bg = new Set(g.background_tids || []);
    const spiked = new Set(g.spiked_tids || []);
    const newT = new Map(); // dataset id -> {tid: tass}
    const dsObs = [],
      ctlObs = [];
    (g.datasets || []).forEach((d, di) => {
      const Wd = W || _wxNormSet(d.weights || WX_DEFAULT_W);
      const oldT = {};
      (d.breakdown || []).forEach((r) => (oldT[String(r[0])] = +r[3] || 0));
      const T = {};
      const inp = suite.groups[gi].datasets[di].tass_inputs || {};
      Object.keys(inp).forEach((t) => (T[t] = _wxScoreInp(inp[t], Wd)));
      Object.keys(oldT).forEach((t) => {
        if (!(t in T)) T[t] = oldT[t]; // no inputs: keep the built score
      });
      newT.set(d.id, T);
      (d.breakdown || []).forEach((r) => (r[3] = Math.round((T[String(r[0])] ?? +r[3]) * 100) / 100));
      // each dataset was called at its own cutoff (best_cutoffs of its sample)
      const dthr = d.cutoff != null ? +d.cutoff : thr;
      const det = new Set(Object.keys(T).filter((t) => T[t] >= dthr));
      const want = new Set(d.expected_tids || []);
      let tp = 0,
        fp = 0,
        fn = 0;
      want.forEach((t) => (det.has(t) ? tp++ : fn++));
      if (spike) {
        det.forEach((t) => {
          if (!want.has(t) && !bg.has(t)) fp++;
        });
        if (d.is_control) {
          det.forEach((t) => spiked.has(t) && fp++);
          ctlObs.push(T);
        } else if (want.size) dsObs.push({ want, obs: T });
      } else det.forEach((t) => !want.has(t) && fp++);
      d._pipe = {
        tp: d.tp,
        fp: d.fp,
        fn: d.fn,
        precision: d.precision,
        recall: d.recall,
        f1: d.f1,
        n_detected: d.n_detected,
      };
      const pr = tp + fp ? tp / (tp + fp) : 0,
        rc = tp + fn ? tp / (tp + fn) : 0;
      Object.assign(d, {
        tp,
        fp,
        fn,
        n_detected: det.size,
        precision: +pr.toFixed(4),
        recall: +rc.toFixed(4),
        f1: +_wxF1(pr, rc).toFixed(4),
      });
    });
    // organism series: per-replicate TASS → detection, LoD
    const byCount = new Map();
    (g.datasets || []).forEach((d) => {
      const k = +d.target_count;
      if (!byCount.has(k)) byCount.set(k, []);
      byCount.get(k).push(d);
    });
    byCount.forEach((l) => l.sort((a, b) => (a.replicate || 0) - (b.replicate || 0)));
    (g.organisms || []).forEach((o) => {
      let lod = null;
      (o.series || []).forEach((p) => {
        const reps = byCount.get(+p.count) || [];
        if (!reps.length) return;
        const tv = reps.map((d) => Math.round(((newT.get(d.id) || {})[o.taxid] || 0) * 100) / 100);
        const hits = tv.filter((v, i) => v >= (reps[i].cutoff != null ? +reps[i].cutoff : thr)).length;
        p.tass_reps = tv;
        p.tass = Math.round((tv.reduce((a, b) => a + b, 0) / tv.length) * 100) / 100;
        p.detection_rate = Math.round((hits / tv.length) * 1000) / 1000;
        p.detected = p.detection_rate >= 0.5;
        if (p.detected && lod === null && !(spike && +p.count === 0)) lod = p.count;
      });
      o.lod_count = lod;
    });
    (g.background_profile || []).forEach((b) => {
      const T = newT.get(g.control_dataset) || {};
      if (b.taxid in T) {
        b.tass = Math.round(T[b.taxid] * 100) / 100;
        const cd = (g.datasets || []).find((d) => d.id === g.control_dataset);
        b.passes = b.tass >= (cd && cd.cutoff != null ? +cd.cutoff : thr);
      }
    });
    if (spike && g.recommended_cutoff !== undefined) {
      g._pipe_recommended = g.recommended_cutoff;
      g.recommended_cutoff = _wxSweep(dsObs, ctlObs, spiked, bg);
    }
  });
  out._wx = true;
  return out;
}
/** The suite the In-Silico tab (and its exports / badges) should use: re-scored
 *  while re-weighting is applied, else the suite as built. */
function wxInsilSuite(suite) {
  if (!suite || !wxLive() || !_wxInsilHasInputs(suite)) return suite;
  if (WX.insilCache && WX.insilCache.src === suite && WX.insilCache.ver === WX.ver) return WX.insilCache.out;
  const out = _wxInsilRescore(suite, _wxCustomSet());
  WX.insilCache = { src: suite, ver: WX.ver, out };
  return out;
}

/* ── panel: F1 change against the in-silico truth ───────────────────────── */
function _wxDrawInsil() {
  const host = document.getElementById("wx-insil");
  if (!host) return;
  const suite = _wxInsilBase();
  if (!suite) {
    host.innerHTML = "";
    return;
  }
  if (!_wxInsilHasInputs(suite)) {
    host.innerHTML =
      `<div class="wx-group-title" style="margin-top:1em">In-silico truth</div>` +
      `<div class="wx-note">This report's in-silico suite was built before TASS inputs were saved with it. Rebuild the report to see how these weights change the true / false calls.</div>`;
    return;
  }
  const neu = _wxInsilRescore(suite, WX.mode === "asrun" ? null : _wxCustomSet());
  // totals + per (group, level) rows
  let tp0 = 0,
    fp0 = 0,
    fn0 = 0,
    tp1 = 0,
    fp1 = 0,
    fn1 = 0;
  const dF1 = [];
  const rows = [];
  const dTrue = [],
    dFalse = [];
  neu.groups.forEach((g, gi) => {
    const g0 = suite.groups[gi];
    const spike = g.series_kind === "spikein";
    const bg = new Set(g.background_tids || []);
    const spiked = new Set(g.spiked_tids || []);
    const lv = new Map();
    g.datasets.forEach((d, di) => {
      const p = d._pipe;
      tp0 += p.tp;
      fp0 += p.fp;
      fn0 += p.fn;
      tp1 += d.tp;
      fp1 += d.fp;
      fn1 += d.fn;
      dF1.push(d.f1 - p.f1);
      const k = +d.target_count;
      if (!lv.has(k)) lv.set(k, { count: k, n: 0, f0: 0, f1: 0, dtp: 0, dfp: 0, dfn: 0, ctl: d.is_control });
      const a = lv.get(k);
      a.n++;
      a.f0 += p.f1;
      a.f1 += d.f1;
      a.dtp += d.tp - p.tp;
      a.dfp += d.fp - p.fp;
      a.dfn += d.fn - p.fn;
      // ΔTASS of true vs false organisms in this dataset
      const old = {};
      (g0.datasets[di].breakdown || []).forEach((r) => (old[String(r[0])] = +r[3] || 0));
      const nw = {};
      (d.breakdown || []).forEach((r) => (nw[String(r[0])] = +r[3] || 0));
      const want = new Set(d.expected_tids || []);
      Object.keys(nw).forEach((t) => {
        const o = old[t] || 0,
          n = nw[t];
        if (!o && !n) return;
        if (want.has(t)) dTrue.push(n - o);
        else if (spike && d.is_control) {
          if (spiked.has(t)) dFalse.push(n - o);
        } else if (!(spike && bg.has(t))) dFalse.push(n - o);
      });
    });
    const name = g.parent + " · " + (g.platform || "") + (spike ? " · spike-in" : "");
    rows.push({ head: name, rec0: g._pipe_recommended, rec1: spike ? g.recommended_cutoff : undefined });
    [...lv.values()].sort((a, b) => a.count - b.count).forEach((a) => rows.push(a));
  });
  const P = (tp, fp) => (tp + fp ? tp / (tp + fp) : 0),
    R = (tp, fn) => (tp + fn ? tp / (tp + fn) : 0);
  const F0 = _wxF1(P(tp0, fp0), R(tp0, fn0)),
    F1n = _wxF1(P(tp1, fp1), R(tp1, fn1));
  const sg = (v, d) => {
    const dd = d == null ? 3 : d;
    const r = +Math.abs(v).toFixed(dd);
    return (r === 0 ? "±" : v > 0 ? "+" : "−") + r.toFixed(dd);
  };
  const cls = (v) => (v > 1e-9 ? "up" : v < -1e-9 ? "down" : "");
  const tile = (l, v, n, c) =>
    `<div class="wx-kpi ${c || ""}"><div class="wx-kpi-l">${l}</div><div class="wx-kpi-v">${v}</div>${
      n ? `<div class="wx-kpi-n">${n}</div>` : ""
    }</div>`;

  WX.insilSvgs = {
    f1_change_histogram: _wxHistSvg([{ vals: dF1, color: "#4527a0", label: "datasets" }], {
      lo: -1,
      hi: 1,
      step: 0.05,
      title: "Δ F1 per simulated dataset",
      xlab: "F1 change (new − pipeline)",
    }),
    tass_change_true_false: _wxHistSvg(
      [
        { vals: dTrue, color: WX_COLORS.both, label: "true (expected)" },
        { vals: dFalse, color: WX_COLORS.lost, label: "false (not expected)" },
      ],
      { lo: -50, hi: 50, step: 5, title: "Δ TASS of true vs false organisms", xlab: "TASS change (new − pipeline)" },
    ),
  };
  const fN = (v) => v.toFixed(2);
  const tbody = rows
    .map((r) =>
      r.head
        ? `<tr class="wx-insil-head"><td colspan="7">${_wxEsc(r.head)}${
            r.rec1 !== undefined
              ? ` <span>· recommended cutoff ${r.rec0 ? r.rec0.threshold.toFixed(1) : "—"} → <b>${
                  r.rec1 ? r.rec1.threshold.toFixed(1) : "—"
                }</b></span>`
              : ""
          }</td></tr>`
        : `<tr><td>${r.ctl ? "blank (0)" : r.count.toLocaleString()}${
            r.n > 1 ? ` <span class="wx-muted">×${r.n}</span>` : ""
          }</td>` +
          `<td class="num">${fN(r.f0 / r.n)}</td><td class="num"><b>${fN(r.f1 / r.n)}</b></td>` +
          `<td class="num ${cls(r.f1 - r.f0)}">${sg((r.f1 - r.f0) / r.n, 2)}</td>` +
          `<td class="num ${cls(r.dtp)}">${sg(r.dtp, 0)}</td><td class="num ${cls(-r.dfp)}">${sg(
            r.dfp,
            0,
          )}</td><td class="num ${cls(-r.dfn)}">${sg(r.dfn, 0)}</td></tr>`,
    )
    .join("");
  host.innerHTML =
    `<div class="wx-group-title" style="margin-top:1.1em">In-silico truth <span>· simulated datasets scored against what was simulated / spiked, at each series' build cutoff</span></div>` +
    `<div class="wx-kpis">` +
    tile("F1 (all datasets)", `${F0.toFixed(3)} → ${F1n.toFixed(3)}`, sg(F1n - F0), cls(F1n - F0)) +
    tile("True positives", `${tp0} → ${tp1}`, sg(tp1 - tp0, 0), cls(tp1 - tp0)) +
    tile("False positives", `${fp0} → ${fp1}`, sg(fp1 - fp0, 0), cls(fp0 - fp1)) +
    tile("False negatives", `${fn0} → ${fn1}`, sg(fn1 - fn0, 0), cls(fn0 - fn1)) +
    `</div>` +
    `<div class="wx-insil-charts">` +
    `<div class="wx-insil-chart">${WX.insilSvgs.f1_change_histogram}<button type="button" class="wx-svg-btn" data-svg="f1_change_histogram"><i class="fas fa-download"></i> SVG</button></div>` +
    `<div class="wx-insil-chart">${WX.insilSvgs.tass_change_true_false}<button type="button" class="wx-svg-btn" data-svg="tass_change_true_false"><i class="fas fa-download"></i> SVG</button></div>` +
    `</div>` +
    `<div class="wx-table-wrap"><table class="wx-table"><thead><tr><th>Level</th><th>F1 pipeline</th><th>F1 new</th><th>Δ F1</th><th>Δ TP</th><th>Δ FP</th><th>Δ FN</th></tr></thead><tbody>${tbody}</tbody></table></div>` +
    `<div class="wx-note" style="margin-top:.35em">${
      wxLive()
        ? "Applied: the In-Silico tab shows these re-scored calls."
        : "Preview: the In-Silico tab shows the pipeline's calls until re-weighting is applied."
    } Truth sets stay as built (dilution: organisms passing at full depth; spike-in: what was spiked).</div>`;
}

// Histogram (one or two overlaid series) as a standalone SVG string.
function _wxHistSvg(series, o) {
  const W = 420,
    H = 244,
    m = { l: 40, r: 10, t: 42, b: 40 };
  const iw = W - m.l - m.r,
    ih = H - m.t - m.b;
  const nb = Math.round((o.hi - o.lo) / o.step);
  const counts = series.map((s) => {
    const c = new Array(nb).fill(0);
    s.vals.forEach((v) => {
      // exact zero sits in its own (centre) bin; extremes clamp into the end bins
      let i = Math.floor((v - o.lo) / o.step + 1e-9);
      c[Math.max(0, Math.min(nb - 1, i))]++;
    });
    return c;
  });
  const max = Math.max(1, ...counts.flat());
  const X = (v) => m.l + ((v - o.lo) / (o.hi - o.lo)) * iw;
  const Y = (n) => m.t + ih - (n / max) * ih;
  const bw = iw / nb;
  let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="system-ui,-apple-system,Segoe UI,sans-serif" font-size="10">`;
  s += `<rect width="${W}" height="${H}" fill="#fff"/>`;
  s += `<text x="${m.l}" y="14" font-size="11.5" font-weight="600" fill="#333">${_wxEsc(o.title)}</text>`;
  [0, 0.5, 1].forEach((f) => {
    const n = Math.round(max * f),
      y = Y(n);
    s += `<line x1="${m.l}" x2="${m.l + iw}" y1="${y.toFixed(1)}" y2="${y.toFixed(1)}" stroke="#eee"/>`;
    s += `<text x="${m.l - 5}" y="${(y + 3).toFixed(1)}" text-anchor="end" fill="#777">${n}</text>`;
  });
  const k = series.length;
  counts.forEach((c, si) => {
    c.forEach((n, i) => {
      if (!n) return;
      const x = m.l + i * bw + (si * bw) / k + 0.5;
      s += `<rect x="${x.toFixed(1)}" y="${Y(n).toFixed(1)}" width="${Math.max(1, bw / k - 1).toFixed(1)}" height="${(
        m.t +
        ih -
        Y(n)
      ).toFixed(1)}" fill="${series[si].color}" opacity="0.85"><title>${series[si].label}: ${n} in [${(
        o.lo +
        i * o.step
      ).toFixed(2)}, ${(o.lo + (i + 1) * o.step).toFixed(2)})</title></rect>`;
    });
  });
  s += `<line x1="${X(0).toFixed(1)}" x2="${X(0).toFixed(1)}" y1="${m.t}" y2="${
    m.t + ih
  }" stroke="#495057" stroke-dasharray="3 3"/>`;
  s += `<line x1="${m.l}" x2="${m.l + iw}" y1="${m.t + ih}" y2="${m.t + ih}" stroke="#bbb"/>`;
  [o.lo, (o.lo + 0) / 2, 0, o.hi / 2, o.hi].forEach((v) => {
    s += `<text x="${X(v).toFixed(1)}" y="${m.t + ih + 13}" text-anchor="middle" fill="#666">${
      v > 0 ? "+" : ""
    }${+v.toFixed(2)}</text>`;
  });
  s += `<text x="${m.l + iw / 2}" y="${H - 6}" text-anchor="middle" fill="#555">${_wxEsc(o.xlab)}</text>`;
  // legend on its own line under the title
  let lx = m.l;
  series.forEach((sr) => {
    const lab = `${sr.label} (${sr.vals.length})`;
    s += `<rect x="${lx}" y="21" width="9" height="9" fill="${sr.color}"/><text x="${
      lx + 12
    }" y="29" fill="#444">${_wxEsc(lab)}</text>`;
    lx += Math.round(lab.length * 5.6 + 26);
  });
  return s + `</svg>`;
}

// The canvas scatter as a standalone SVG.
function _wxScatterSvg() {
  const pts = (WX.last && WX.last.pts) || [];
  const W = 640,
    H = 460,
    m = { l: 56, r: 16, t: 34, b: 46 };
  const iw = W - m.l - m.r,
    ih = H - m.t - m.b;
  const X = (v) => m.l + (Math.max(0, Math.min(100, v)) / 100) * iw;
  const Y = (v) => m.t + ih - (Math.max(0, Math.min(100, v)) / 100) * ih;
  let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="system-ui,-apple-system,Segoe UI,sans-serif" font-size="11">`;
  s += `<rect width="${W}" height="${H}" fill="#fff"/>`;
  s += `<text x="${m.l}" y="18" font-size="13" font-weight="600" fill="#333">Weight Explorer: pipeline vs re-weighted TASS</text>`;
  for (let t = 0; t <= 100; t += 20) {
    s += `<line x1="${X(t)}" x2="${X(t)}" y1="${m.t}" y2="${m.t + ih}" stroke="#e9ecef"/><line x1="${m.l}" x2="${
      m.l + iw
    }" y1="${Y(t)}" y2="${Y(t)}" stroke="#e9ecef"/>`;
    s += `<text x="${X(t)}" y="${m.t + ih + 15}" text-anchor="middle" fill="#6c757d">${t}</text><text x="${
      m.l - 7
    }" y="${Y(t) + 4}" text-anchor="end" fill="#6c757d">${t}</text>`;
  }
  s += `<line x1="${X(0)}" y1="${Y(0)}" x2="${X(100)}" y2="${Y(100)}" stroke="#ced4da" stroke-dasharray="4 4"/>`;
  const thr = WX.last && WX.last.thr;
  if (thr != null && thr > 0)
    s += `<line x1="${X(thr)}" x2="${X(thr)}" y1="${m.t}" y2="${
      m.t + ih
    }" stroke="#f08c00" stroke-dasharray="4 4"/><line x1="${m.l}" x2="${m.l + iw}" y1="${Y(thr)}" y2="${Y(
      thr,
    )}" stroke="#f08c00" stroke-dasharray="4 4"/>`;
  const order = { none: 0, both: 1, gained: 2, lost: 3 };
  pts
    .slice()
    .sort((a, b) => order[a.st] - order[b.st])
    .forEach((p) => {
      s += `<circle cx="${X(p.rep).toFixed(1)}" cy="${Y(p.n).toFixed(1)}" r="${
        p.st === "gained" || p.st === "lost" ? 4.2 : 3.2
      }" fill="${WX_COLORS[p.st]}" opacity="${p.st === "none" ? 0.45 : 0.85}"><title>${_wxEsc(
        p.r["Detected Organism"],
      )} · ${_wxEsc(p.r["Specimen ID"])}: ${p.rep.toFixed(1)} → ${p.n.toFixed(1)}</title></circle>`;
    });
  s += `<text x="${m.l + iw / 2}" y="${H - 8}" text-anchor="middle" fill="#495057">Pipeline TASS</text>`;
  s += `<text transform="translate(16 ${
    m.t + ih / 2
  }) rotate(-90)" text-anchor="middle" fill="#495057">TASS with these weights</text>`;
  const W8 =
    WX.mode === "asrun"
      ? "as run (each sample's own weights)"
      : WX_CORE.filter((c) => (WX.w[c.k] || 0) > 0.0005)
          .map((c) => `${c.label} ${(WX.w[c.k] * 100).toFixed(0)}%`)
          .join(", ") + ` · power ${(+WX.x.score_power).toFixed(2)}`;
  s += `<text x="${m.l + iw}" y="18" text-anchor="end" font-size="10" fill="#777">${_wxEsc(W8)}</text>`;
  return s + `</svg>`;
}
function _wxSaveSvg(txt, name) {
  if (!txt) return;
  if (typeof _downloadText === "function") _downloadText(txt, name + ".svg", "image/svg+xml;charset=utf-8");
  else {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([txt], { type: "image/svg+xml" }));
    a.download = name + ".svg";
    a.click();
  }
}

/* ── wiring ──────────────────────────────────────────────────────────────── */
(function () {
  const btn = document.getElementById("wx-open-btn");
  if (btn) btn.addEventListener("click", wxToggle);
  const pill = document.getElementById("banner-wx");
  if (pill) {
    pill.addEventListener("click", () => wxOpen());
    pill.addEventListener("keydown", (e) => {
      if (e.key === "Enter" || e.key === " ") {
        e.preventDefault();
        wxOpen();
      }
    });
  }
})();
