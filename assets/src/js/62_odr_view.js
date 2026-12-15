/* ═══════════════════════════════════════════════════════════════════════════
       -  §  PDF (ODR) VIEW + MICROBIAL CATEGORY SELECT
       -
       -     PDF (ODR) view — one sidebar switch that limits every tab to the
       -     organisms the Organism Discovery Report (the per-sample PDF) lists.
       -     The PDF is deliberately short: Primary pathogens (plus any category
       -     the run enabled with --show_commensals / --show_potentials /
       -     --show_opportunistic / --show_unidentified) that pass the sample's
       -     confidence cutoff. In the Strain view it shows the PDF's exact
       -     rows: a species' strains that pass on their own TASS, a single one
       -     standing in for its species, else the species summary row above
       -     them — never the species-level record itself (e.g. "Pseudomonas
       -     aeruginosa" next to "… PA1"). Decided at BUILD time by the same
       -     Python the PDF uses (bin/odr_selection.py) and carried on each
       -     record as "ODR Row" / "In ODR", so the two can't drift.
       -
       -     While the view is on, the PDF's own rules replace the Microbial
       -     Category selection and the TASS cutoff sliders (those controls are
       -     dimmed); search, sample visibility, kingdom, molecular type, High
       -     Consequence and the QC views still narrow it.
       -
       -     Records without an "In ODR" flag (added in the browser from an
       -     upload, or a report built before the flag existed) are matched with
       -     a JS mirror of the same rules — see _odrFallbackSample().
       -
       -     Microbial Category — a select box (same pattern as Kingdom / Domain)
       -     whose panel is a plain checkbox list: there are only five
       -     categories, so there is no search box. Nothing checked = every
       -     category. ttMcSelected() (02_utilities.js) is the one reader every
       -     view uses.
═══════════════════════════════════════════════════════════════════════════ */

/* ── ODR configuration baked in by make_report.py (BOOT.odr) ───────────── */
function _odrConfig() {
  const o = (typeof BOOT !== "undefined" && BOOT && BOOT.odr) || {};
  return {
    categories: Array.isArray(o.categories) && o.categories.length ? o.categories : ["Primary"],
    minConf: o.min_conf != null && !isNaN(parseFloat(o.min_conf)) ? parseFloat(o.min_conf) : null,
  };
}

/** Is the PDF (ODR) view on? Also keeps the dimmed-controls state in step
 *  with the checkbox, which session restore sets without firing "change". */
function ttOdrActive() {
  const el = document.getElementById("filter-odr");
  const on = !!(el && el.checked);
  if (document.body && document.body.classList.contains("odr-view") !== on) _odrSyncUi(on);
  return on;
}
/** Fingerprint for filteredData()'s cache. */
function ttOdrFilterKey() {
  return ttOdrActive() ? "odr:1" : "";
}

/* ── Fallback for records without the build-time flags ─────────────────────
   make_report.py stamps two flags on every record (bin/odr_selection.py):
     "ODR Row" — the PDF draws a row for exactly this record (a strain row,
                 or a species summary row);
     "In ODR"  — this record or anything under it is drawn (Species / Genus
                 views filter on this).
   Records without them (browser uploads, reports built before the flags)
   get both from this JS mirror of odr_listed_rows(), run per sample over the
   flat records. It follows the same steps, with two approximations: sample
   types are matched by name (no full body-site normaliser) and a genus row
   is matched to its strains by genus name. */
const _ODR_TYPE_CONF = {
  sterile: 10,
  blood: 10,
  csf: 10,
  stool: 50,
  oral: 45,
  nasal: 45,
  skin: 55,
  wound: 55,
  vaginal: 50,
};
const _ODR_DEFAULT_CONF = 50;
const _ODR_STERILE_NAMES = new Set([
  "sterile",
  "normally sterile",
  "sterile site",
  "sterile fluid",
  "clean",
  "peritoneal",
  "peritoneum",
  "ascites",
  "pleural fluid",
  "pericardial",
  "pericardium",
  "synovial fluid",
]);

/** The PDF's confidence cutoff for one sample (get_sample_min_conf). */
function ttOdrMinConf(sample) {
  const cfg = _odrConfig();
  if (cfg.minConf != null) return cfg.minConf;
  const m = (typeof SAMPLE_META !== "undefined" && SAMPLE_META && SAMPLE_META[sample]) || {};
  const bc = m.best_cutoffs || {};
  const pref = m.preferred_granularity || "subkey";
  for (const lvl of [pref, "subkey", "key", "toplevelkey"]) {
    const t = (bc[lvl] || {}).best_threshold;
    if (t != null && !isNaN(parseFloat(t))) return parseFloat(t);
  }
  const st = String(m.sample_type || "")
    .trim()
    .toLowerCase();
  return _ODR_TYPE_CONF[st] != null ? _ODR_TYPE_CONF[st] : _ODR_DEFAULT_CONF;
}

const _odrFallbackMemo = new WeakMap(); // record → { drawn, listed }

function _odrFallbackSample(sample) {
  const rows = DATA.filter((r) => r && r["Specimen ID"] === sample);
  const thr = ttOdrMinConf(sample);
  const cats = _odrConfig().categories;
  const tassOf = (r) => {
    const v = parseFloat(r["TASS Score"]);
    // create_report rescales a 0–1 TASS to 0–100 before comparing.
    return isNaN(v) ? 0 : v <= 1 ? v * 100 : v;
  };
  const include = (r) => {
    const cat = r["Microbial Category"] || UNCATEGORIZED;
    const st = String(r["Sample Type"] || "")
      .trim()
      .toLowerCase();
    if (_ODR_STERILE_NAMES.has(st) && (r["IsAnnotated"] === "Yes" || cat === "Primary")) return true;
    return cats.includes(cat);
  };
  const reads = (r) => (parseFloat(r["# Reads Aligned"]) || 0) >= 1;
  const passes = (r) => tassOf(r) >= thr;
  const shows = (r) => include(r) && reads(r) && passes(r);

  const bySk = new Map(); // subkey → { species, strains }
  for (const r of rows) {
    const lvl = r["Level"] || "Strain";
    if (lvl === "Genus") continue;
    const sk = String(r["Subkey"] != null && r["Subkey"] !== "" ? r["Subkey"] : r["Taxonomic ID #"]);
    if (!bySk.has(sk)) bySk.set(sk, { species: null, strains: [] });
    if (lvl === "Species") bySk.get(sk).species = r;
    else bySk.get(sk).strains.push(r);
  }
  const drawn = new Set();
  for (const [sk, g] of bySk) {
    if (!g.species) {
      // No species summary record: the subkey node is itself the leaf.
      for (const r of g.strains) if (shows(r)) drawn.add(r);
      continue;
    }
    const sp = g.species;
    const spShows = shows(sp);
    // get_qualifying_strains: own pass, or promotion through the species.
    const anyQualifies =
      g.strains.some((r) => shows(r)) || (spShows && g.strains.some((r) => include(r) && reads(r)));
    if (!anyQualifies) continue;
    // subkey_display_rows: own-TASS strains, never the species-level record.
    const visible = g.strains.filter((r) => shows(r) && String(r["Taxonomic ID #"]) !== sk);
    if (!spShows && !visible.length) continue;
    if (visible.length === 1) drawn.add(visible[0]);
    else {
      drawn.add(sp);
      visible.forEach((r) => drawn.add(r));
    }
  }
  const drawnGenera = new Set();
  for (const r of drawn) if (r["Genus"]) drawnGenera.add(String(r["Genus"]));
  for (const r of rows) {
    if (_odrFallbackMemo.has(r)) continue;
    const lvl = r["Level"] || "Strain";
    let listed = drawn.has(r);
    if (!listed && lvl === "Species") {
      const sk = String(r["Subkey"] || r["Taxonomic ID #"]);
      listed = (bySk.get(sk) || { strains: [] }).strains.some((s) => drawn.has(s));
    } else if (!listed && lvl === "Genus") {
      listed = drawnGenera.has(String(r["Genus"] || r["Detected Organism"] || ""));
    }
    _odrFallbackMemo.set(r, { drawn: drawn.has(r), listed });
  }
}

function _odrFlags(r) {
  let v = _odrFallbackMemo.get(r);
  if (!v) {
    _odrFallbackSample(r["Specimen ID"]);
    v = _odrFallbackMemo.get(r) || { drawn: false, listed: false };
  }
  return v;
}
const _odrBool = (v) => (typeof v === "boolean" ? v : isTruthy(v));

/** Does the ODR PDF draw a row for exactly this record? */
function ttOdrRowDrawn(r) {
  if (!r) return false;
  if (r["ODR Row"] != null) return _odrBool(r["ODR Row"]);
  return _odrFlags(r).drawn;
}
/** Is this record, or anything under it, drawn in the ODR PDF? */
function ttOdrRowListed(r) {
  if (!r) return false;
  if (r["In ODR"] != null && r["ODR Row"] != null) return _odrBool(r["In ODR"]);
  return _odrFlags(r).listed;
}
/** The PDF (ODR) view's row test for the current view level: Strain view
 *  shows exactly the PDF's rows (strain rows + species summary rows);
 *  Species / Genus views show every taxon with a drawn row under it. */
function ttOdrRowVisible(r, viewLevel) {
  return viewLevel === "Strain" ? ttOdrRowDrawn(r) : ttOdrRowListed(r);
}

/* ── UI ──────────────────────────────────────────────────────────────────── */
function _odrSyncUi(on) {
  document.body.classList.toggle("odr-view", on);
  // A control that can't change the view while it's on shouldn't look live.
  ["filter-mc-btn", "filter-rollup", "filter-pass"].forEach((id) => {
    const el = document.getElementById(id);
    if (el) el.disabled = on;
  });
  if (on) {
    const p = document.getElementById("filter-mc");
    if (p) p.classList.remove("open");
  }
  _odrRenderNote();
}

function _odrRenderNote() {
  const note = document.getElementById("filter-odr-note");
  if (!note) return;
  const on = document.body.classList.contains("odr-view");
  note.hidden = !on;
  if (!on) return;
  const cats = _odrConfig().categories;
  // The PDF's own rows (strain + species summary rows), visible samples only.
  const samples = new Set();
  let n = 0;
  for (const r of DATA) {
    if (sampleHidden[r["Specimen ID"]]) continue;
    if (!ttOdrRowDrawn(r)) continue;
    n++;
    samples.add(r["Specimen ID"]);
  }
  const anyFallback = DATA.some((r) => r && r["ODR Row"] == null);
  note.innerHTML =
    `<b>${n}</b> PDF row${n === 1 ? "" : "s"} in <b>${samples.size}</b> sample${samples.size === 1 ? "" : "s"}` +
    ` · PDF lists ${cats.map((c) => `<span class="odr-cat" style="--c:${_odrCatColor(c)}">${c}</span>`).join(" ")}` +
    `<br><span class="odr-sub">Category &amp; TASS cutoff come from the PDF; other filters still apply.` +
    (anyFallback ? " Uploaded samples are matched with the same rules." : "") +
    `</span>`;
}

function _odrCatColor(c) {
  return typeof _CAT_COLORS !== "undefined" && _CAT_COLORS[c] ? _CAT_COLORS[c] : "#607d8b";
}

/* Microbial Category select box (button + checkbox panel). */
function _mcUpdateBtn() {
  const btn = document.getElementById("filter-mc-btn");
  if (!btn) return;
  const sel = ttMcSelected();
  const lbl = btn.querySelector(".fk-label");
  const badge = btn.querySelector(".fk-badge");
  if (!sel.length) {
    lbl.textContent = "All categories";
    btn.classList.remove("has-sel");
  } else {
    lbl.textContent = sel.length <= 2 ? sel.join(", ") : sel.slice(0, 2).join(", ") + "…";
    badge.textContent = sel.length;
    btn.classList.add("has-sel");
  }
  const panel = document.getElementById("filter-mc");
  btn.setAttribute("aria-expanded", panel && panel.classList.contains("open") ? "true" : "false");
}

(function () {
  const btn = document.getElementById("filter-mc-btn");
  const panel = document.getElementById("filter-mc");
  if (btn && panel) {
    btn.addEventListener("click", (e) => {
      e.stopPropagation();
      panel.classList.toggle("open");
      _mcUpdateBtn();
    });
    document.addEventListener("click", (e) => {
      if (!panel.classList.contains("open")) return;
      if (!btn.contains(e.target) && !panel.contains(e.target)) {
        panel.classList.remove("open");
        _mcUpdateBtn();
      }
    });
    panel.addEventListener("keydown", (e) => {
      if (e.key === "Escape") {
        panel.classList.remove("open");
        _mcUpdateBtn();
        btn.focus();
      }
    });
    // Checkbox changes bubble up to #filter-mc, where 23_filter_listeners.js
    // (redraw) and 12_tab_histogram.js already listen; just refresh the label.
    panel.addEventListener("change", () => {
      _invalidateFilterCache();
      _mcUpdateBtn();
    });
    const all = document.getElementById("filter-mc-all");
    if (all)
      all.addEventListener("click", () => {
        panel.querySelectorAll(".mc-cb").forEach((cb) => (cb.checked = false));
        panel.dispatchEvent(new Event("change", { bubbles: true }));
      });
    _mcUpdateBtn();
  }

  const odr = document.getElementById("filter-odr");
  if (odr) {
    odr.addEventListener("change", () => {
      _odrSyncUi(odr.checked);
      _invalidateFilterCache();
      redraw();
    });
    _odrSyncUi(odr.checked);
  }
})();

/** Called from redraw() (21_compare_coverages.js): sample visibility, uploads
 *  and session restores change the note's counts and the category label. */
function ttOdrRefreshUi() {
  _mcUpdateBtn();
  if (ttOdrActive()) _odrRenderNote();
}
