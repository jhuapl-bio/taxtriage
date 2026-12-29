/* Append every element of `src` to `dst` without spreading.
   `dst.push(...src)` passes one argument per element and every JS engine caps
   the argument count (V8 ~125k), so a large src throws
   "RangeError: Maximum call stack size exceeded". Pushing in chunks keeps the
   argument list bounded regardless of how big the dataset gets. */
function _ttPushAll(dst, src) {
  if (!dst || !src || !src.length) return dst;
  const CHUNK = 4096;
  for (let i = 0; i < src.length; i += CHUNK) {
    dst.push.apply(dst, src.slice(i, i + CHUNK));
  }
  return dst;
}

/* Array-safe Math.max / Math.min.
   Spreading an array into Math.max passes one argument per element, and every
   JS engine caps the argument count (V8 throws "RangeError: Maximum call stack
   size exceeded" between ~50k and ~125k), which killed whole tabs on large
   multi-sample reports. These fold instead of spreading, so no array size can
   overflow the argument list.
   Semantics deliberately mirror Math.max/Math.min: -Infinity / +Infinity for an
   empty array, ToNumber coercion, and NaN propagation. */
function _ttMax(arr) {
  if (!arr) return -Infinity;
  let m = -Infinity;
  for (let i = 0; i < arr.length; i++) {
    const v = Number(arr[i]);
    if (Number.isNaN(v)) return NaN;
    if (v > m) m = v;
  }
  return m;
}
function _ttMin(arr) {
  if (!arr) return Infinity;
  let m = Infinity;
  for (let i = 0; i < arr.length; i++) {
    const v = Number(arr[i]);
    if (Number.isNaN(v)) return NaN;
    if (v < m) m = v;
  }
  return m;
}

const BOOT = window.HEATMAP_BOOT || {};
/* Microbial categories. Organisms not in the pathogen sheet are "Uncategorized";
   so is any blank or unrecognised value, including the legacy "Unknown" written
   before 2026-11. Mirrors bin/microbial_category.py. */
const UNCATEGORIZED = "Uncategorized";
const _MICROBIAL_CATEGORY_ALIASES = {
  primary: "Primary",
  "primary (sterile)": "Primary",
  opportunistic: "Opportunistic",
  potential: "Potential",
  commensal: "Commensal",
  uncategorized: UNCATEGORIZED,
};
function canonMicrobialCategory(c) {
  const s = c == null ? "" : String(c).trim().toLowerCase();
  return _MICROBIAL_CATEGORY_ALIASES[s] || UNCATEGORIZED;
}
(BOOT.records || []).forEach((r) => {
  if (r && typeof r === "object") r["Microbial Category"] = canonMicrobialCategory(r["Microbial Category"]);
});
let DATA = BOOT.records || [];
let ALL_COLS = (BOOT.all_cols || []).filter(
  (c) =>
    c !== "High ANI Matches" &&
    c !== "ANI Annotated" &&
    c !== "HMP Ref Key" &&
    c !== "TASS Inputs" &&
    c !== "NCBI Image" &&
    c !== "In ODR",
);
// Analysis-only fields carried per-record (ANI list + capability flag, the
// Weight Explorer's TASS inputs) that must never be exposed as detections-table columns.
// "In ODR" (does the PDF list it? — 62_odr_view.js) is a row flag, not a column.
const _NON_DISPLAY_COLS = new Set([
  "High ANI Matches",
  "ANI Annotated",
  "HMP Ref Key",
  "TASS Inputs",
  "NCBI Image",
  "In ODR",
]);
let NUMERIC = new Set(BOOT.numeric_cols || []);
let SAMPLE_META = BOOT.sample_meta || {};
const PROT = BOOT.prot_data || {};
let HAS_PROT = BOOT.has_prot || false;
const PROT_HIDDEN_PROPS = new Set();
// ── Property categorisation ─────────────────────────────────────────────────
// A hit's Property comes from one of two shapes:
//   • merged XLSX  — a small controlled vocabulary ("Virulence Factor",
//     "Antibiotic Resistance", "Drug Target", "Transporter")
//   • standalone annotate_report — the raw BVBRC/VFDB vocabulary, hundreds of
//     values ("Adherence", "Toxin;Pore-forming", "efflux pump conferring
//     antibiotic resistance", …)
// Source is the more reliable signal, so try it first and fall back to keywords.
// Every category is shown by default (VF, AMR, Transporter, Drug Target and
// anything unrecognised); each stays toggleable in the chart legend and the
// "VF/AMR only" shortcut narrows back to PROT_VFAMR_CATEGORIES. Host hits
// (Homo sapiens) are hidden separately — see protHitIsHost / PROT_SHOW_HOST.
const PROT_SOURCE_CATEGORY = {
  vfdb: "vf",
  victors: "vf",
  patric_vf: "vf",
  patricvf: "vf",
  card: "amr",
  ncbiamr: "amr",
  resfinder: "amr",
  argannot: "amr",
  amrfinder: "amr",
  megares: "amr",
  tcdb: "transporter",
  drugbank: "drug_target",
};
const PROT_DEFAULT_VISIBLE_CATEGORIES = new Set(["vf", "amr", "transporter", "drug_target", "other"]);
// What the "VF/AMR only" shortcut buttons narrow the view to.
const PROT_VFAMR_CATEGORIES = new Set(["vf", "amr"]);
/** Classify one hit row (or a bare property string) into a coarse category. */
function protPropCategory(prop, row) {
  const src = String((row && (row.Source || row.source)) || "")
    .trim()
    .toLowerCase()
    .replace(/[\s-]+/g, "_");
  if (PROT_SOURCE_CATEGORY[src]) return PROT_SOURCE_CATEGORY[src];
  const p = String(prop || "").toLowerCase();
  if (!p) return "other";
  // AMR before VF: "efflux pump conferring antibiotic resistance" is AMR, and
  // the antibiotics columns are a strong positive signal on their own.
  if (/resist|antibiotic|antimicrobial|\bamr\b|beta-lactam|efflux pump/.test(p)) return "amr";
  if (
    row &&
    (String(row["Antibiotics Class"] || row.antibiotics_class || "").trim() ||
      String(row["Antibiotics"] || row.antibiotics || "").trim())
  )
    return "amr";
  if (/drug target/.test(p)) return "drug_target";
  if (/transporter/.test(p)) return "transporter";
  if (
    /virulence|toxin|adhes|adherence|invasion|fimbri|flagell|capsule|secretion|immune|iron uptake|siderophore|biofilm|motility|intracellular|exoenzyme|protease|endotoxin|enterotoxin|phagocytosis|antiphagocytosis|host|pathogen|mimicry|evasion/.test(
      p,
    )
  )
    return "vf";
  return "other";
}
/** True if this property should be visible when the report first opens. */
function protPropVisibleByDefault(prop, row) {
  return PROT_DEFAULT_VISIBLE_CATEGORIES.has(protPropCategory(prop, row));
}
/** True if this property belongs to the "VF/AMR only" shortcut set. */
function protPropIsVfAmr(prop, row) {
  return PROT_VFAMR_CATEGORIES.has(protPropCategory(prop, row));
}

// ── Host (Homo sapiens) hits ────────────────────────────────────────────────
// DrugBank / TCDB annotate plenty of human proteins (residual host reads), and
// they swamp the VF/AMR views once Drug Target / Transporter are shown. They
// start hidden; the "Show Homo sapiens hits" toggle on the VF/AMR tab flips
// PROT_SHOW_HOST, which every VF/AMR surface (tab table, both charts, Summary
// chips and the Summary annotation filter) honours via _protHitPassesUiFilters.
const PROT_HOST_SPECIES_TAXIDS = new Set(["9606"]);
let PROT_SHOW_HOST = false;
function protHitIsHost(r) {
  if (!r) return false;
  const t = r.taxids || r._taxids;
  if (t && typeof t === "object") {
    if (
      PROT_HOST_SPECIES_TAXIDS.has(String(t.species_taxid || "")) ||
      PROT_HOST_SPECIES_TAXIDS.has(String(t.taxon_id || ""))
    )
      return true;
  }
  if (PROT_HOST_SPECIES_TAXIDS.has(String(r["Species Taxid"] || "").trim())) return true;
  const names = [r["Species"], r["species"], r["Reference Organism"], r["Organism"]];
  for (const n of names) {
    if (/^\s*homo sapiens\b/i.test(String(n || ""))) return true;
  }
  return false;
}
// Guard so the default category visibility is applied exactly once per dataset. Without
// it every redraw would clobber the user's own legend clicks.
let PROT_HIDDEN_DEFAULTS_APPLIED = false;
function _resetProtHiddenDefaults() {
  PROT_HIDDEN_DEFAULTS_APPLIED = false;
  PROT_HIDDEN_PROPS.clear();
}
// Which PROT keys actually hold VF/AMR annotation. "sample_overview" is the TASS
// organism table — create_report.py emits it for every run even when annotation
// was disabled or matched nothing — so it must never count towards HAS_PROT, or
// the VF/AMR tab unhides itself and renders three empty panels.
const PROT_ANNOTATION_KEYS = ["genus_summary", "per_gene_hits", "amr_genes", "genus_by_property"];
function hasProtAnnotations(prot) {
  const p = prot || PROT || {};
  return PROT_ANNOTATION_KEYS.some((k) => Array.isArray(p[k]) && p[k].length > 0);
}
// Reference-free novelty payload from NOVELTY_COLLECT (per-sample summary + candidate taxa).
const NOVELTY = BOOT.novelty || { samples: {} };
const NOVELTY_DL = BOOT.novelty_downloads || [];
let HAS_NOVELTY = BOOT.has_novelty || false;
// Pathogen reference lookups (assets/pathogen_sheet.csv) used to flag listed
// pathogens that have NO reference alignment but DO appear in novelty candidates
// (pre-stamped server-side as candidate.pathogen) or in VF/AMR hits (matched here
// by species/genus name). Shape: {by_taxid:{}, by_name:{}, by_genus:{}}.
const PATHO = BOOT.pathogens || { by_taxid: {}, by_name: {}, by_genus: {} };
const HAS_PATHO = !!BOOT.has_pathogens;

// In-silico subsampling suite (spike-in / dilution-series). Present only when the
// run enabled --sim_subsample. Shape: {enabled, params:{...}, groups:[{parent,
// platform, mode, counts, datasets:[...], organisms:[{series, lod_count, ...}]}]}.
const INSILICO_SUITE = BOOT.insilico_suite || null;
let HAS_INSILICO = !!(BOOT.has_insilico_suite && INSILICO_SUITE && INSILICO_SUITE.enabled);

// Which backend produced the novelty results (mmseqs2 | kaiju | bracken). Prefer the
// top-level field; fall back to any sample's summary.classifier for older feeds.
function _noveltyClassifier() {
  let c = (NOVELTY && NOVELTY.classifier) || "";
  if (!c && NOVELTY && NOVELTY.samples) {
    for (const s of Object.values(NOVELTY.samples)) {
      const cc = s && s.summary && s.summary.classifier;
      if (cc) {
        c = cc;
        break;
      }
    }
  }
  return String(c || "").toLowerCase();
}
// Gene mode (default on; off under --disable_gene): the query fed to the backend was
// Pyrodigal-predicted genes, not whole de novo contigs. Read the top-level flag, falling
// back to any sample summary.
function _novGeneMode() {
  if (NOVELTY && NOVELTY.gene_mode != null) return !!+NOVELTY.gene_mode;
  if (NOVELTY && NOVELTY.samples) {
    for (const s of Object.values(NOVELTY.samples)) {
      const g = s && s.summary && s.summary.gene_mode;
      if (g != null && g !== "") return !!+g;
    }
  }
  return false;
}
// Per-backend display label + one-line method description for the Novelty tab.
const _NOVELTY_METHODS = {
  mmseqs2: {
    label: "MMseqs2",
    short: "MMseqs",
    desc: "translated-search LCA (mmseqs taxonomy) on the de novo contigs — open-set, reports a best-hit %identity tail.",
  },
  kaiju: {
    label: "Kaiju",
    short: "Kaiju",
    desc: "greedy translated search (Kaiju) on the de novo contigs — open-set; no per-hit %identity, so the low-identity tail component is 0.",
  },
  bracken: {
    label: "Kraken2 + Bracken",
    short: "Bracken",
    desc: "k-mer classification (Kraken2) with Bracken abundance re-estimation on the de novo contigs — closed-set; counts are weighted per taxon.",
  },
};
function _noveltyMethodInfo() {
  const c = _noveltyClassifier();
  const info = _NOVELTY_METHODS[c] || { label: c ? c : "—", short: c ? c : "novelty", desc: "" };
  // In gene mode the query is Pyrodigal-predicted genes, not whole contigs — reflect that in
  // the method blurb so the description matches the count unit shown elsewhere on the tab.
  if (_novGeneMode() && info.desc) {
    return Object.assign({}, info, {
      desc: info.desc.replace(/the de novo contigs/g, "Pyrodigal-predicted genes (de novo contigs → ORFs)"),
    });
  }
  return info;
}
// Short, capitalized backend label used inline across the Novelty tab (column headers,
// bucket names, tooltips) so everything tracks the active --novelty mode instead of
// always reading "mmseqs". Falls back to "novelty" when no classifier is known.
function _novClsShort() {
  return _noveltyMethodInfo().short || "novelty";
}
// Lowercase form for mid-sentence prose ("placed by kaiju", "X kaiju-only").
function _novClsLc() {
  return _novClsShort().toLowerCase();
}
// The unit label for what the novelty classifier counted: "reads" for bracken (which
// classifies reads directly via Kraken2 k-mers); otherwise "genes" by default (Pyrodigal-
// predicted genes), or "contigs" under --disable_gene (kaiju/mmseqs2 on de novo contigs).
function _novUnit() {
  const c = _noveltyClassifier();
  if (c === "bracken") return "reads";
  return _novGeneMode() ? "genes" : "contigs";
}
function _novUnitCap() {
  const u = _novUnit();
  return u.charAt(0).toUpperCase() + u.slice(1);
}
// Short abbreviation for tight UI spaces ("ctgs" / "genes" → "seqs", "reads" → "rds").
function _novUnitShort() {
  const u = _novUnit();
  if (u === "contigs") return "ctgs";
  if (u === "genes") return "seqs";
  return "rds";
}
let CONTIG_DATA = BOOT.contig_data || []; // [{sample, organism, taxon_id, contigs, depth_histogram}]
// Decode any base64-encoded breadth histograms baked into the BOOT data.
// (Uploaded JSON entries are decoded later via _decodeBreadthHist in _extractContigs.)
CONTIG_DATA.forEach(function (cd) {
  var bh = cd.breadth_histogram;
  if (bh && bh.b64 && !bh.bins) {
    try {
      var raw = atob(bh.b64);
      bh.bins = Array.from({ length: raw.length }, function (_, i) {
        return raw.charCodeAt(i);
      });
    } catch (e) {}
  }
});
// best_cutoffs.subkey.best_threshold — stored as 0–100
const BEST_TASS_THRESH = ((BOOT.best_cutoffs || {}).subkey || {}).best_threshold;
// ── Run metadata ───────────────────────────────────────────────────────
const RUN_META = BOOT.run_metadata_records || []; // [{sample_name, run_id, latitude, longitude, ...}]
const HAS_GEO = BOOT.has_geo || false;

// ── Multi-value metadata normalization ──────────────────────────────────
// Some metadata fields (e.g. host_disease) pack a comma-separated list of
// values into one cell — "runny stool, cramps, cold-like symptoms". Split
// those into arrays so the aggregation/comparison code (which already
// handles arrays) counts each value separately instead of treating the
// whole string as a single group. Idempotent: arrays and empties pass
// through unchanged, so it is safe to run on boot data, uploaded records,
// and re-loaded saved states alike.
const _MULTI_VALUE_META_FIELDS = ["host_disease"];
function _splitMultiMetaValue(v) {
  if (v == null) return v;
  if (Array.isArray(v)) return v.map((s) => String(s).trim()).filter(Boolean);
  const s = String(v).trim();
  if (s === "") return v;
  if (s.indexOf(",") === -1) return s; // single value — keep as a plain string
  return s
    .split(",")
    .map((p) => p.trim())
    .filter(Boolean);
}
function _normalizeMetaRecord(rec) {
  if (!rec || typeof rec !== "object") return rec;
  _MULTI_VALUE_META_FIELDS.forEach((f) => {
    if (f in rec) rec[f] = _splitMultiMetaValue(rec[f]);
  });
  return rec;
}
RUN_META.forEach(_normalizeMetaRecord);

// ── User annotations ────────────────────────────────────────────────────
// Captures metadata the user types directly into the report (rather than
// via the init samplesheet or an uploaded CSV). Two surfaces:
//   • rowCols / rowData  — custom columns + per-row values added to the
//     main detection table (keyed by `${Specimen ID}||${Detected Organism}||${Taxonomic ID #}`).
//   • metaCols           — custom columns added to the Run Metadata grid
//     (the values themselves live on the RUN_META records so they export
//     and persist with the rest of the metadata).
// The whole object is serialized into the exported state (see ttExportState)
// and restored on load, so edits survive a save → reload round-trip.
const TT_ANNOT =
  BOOT.annotations && typeof BOOT.annotations === "object"
    ? {
        rowCols: BOOT.annotations.rowCols || [],
        rowData: BOOT.annotations.rowData || {},
        metaCols: BOOT.annotations.metaCols || [],
        hiddenCols: BOOT.annotations.hiddenCols || [],
      }
    : { rowCols: [], rowData: {}, metaCols: [], hiddenCols: [] };

// Mirror stored row annotations back onto the live DATA rows so that the
// existing sort / filter / DOM-based table export paths see them as plain
// column values. Safe to call repeatedly (after every merge / redraw).
function _ttApplyRowAnnotations() {
  if (!Array.isArray(DATA) || !TT_ANNOT.rowCols.length) return;
  DATA.forEach((r) => {
    // Same stable key as _tblRowKey() — inlined so this stays self-contained.
    const k = `${r["Specimen ID"]}||${r["Detected Organism"]}||${r["Taxonomic ID #"]}`;
    const a = TT_ANNOT.rowData[k];
    TT_ANNOT.rowCols.forEach((col) => {
      if (a && a[col] != null) r[col] = a[col];
      else if (r[col] == null) r[col] = "";
    });
  });
}
