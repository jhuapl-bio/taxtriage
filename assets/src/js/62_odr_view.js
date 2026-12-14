/* ═══════════════════════════════════════════════════════════════════════════
       -  §  PDF (ODR) VIEW + MICROBIAL CATEGORY SELECT
       -
       -     PDF (ODR) view — one sidebar switch that limits every tab to the
       -     organisms the Organism Discovery Report (the per-sample PDF) lists.
       -     The PDF is deliberately short: Primary pathogens (plus any category
       -     the run enabled with --show_commensals / --show_potentials /
       -     --show_opportunistic / --show_unidentified) that pass the sample's
       -     confidence cutoff on their own TASS or through their species
       -     (subkey) group. Membership is decided at BUILD time by the same
       -     Python the PDF uses (bin/odr_selection.py) and arrives as each
       -     record's "In ODR" flag, so the two can't drift.
       -
       -     While the view is on, the PDF's own rules replace the Microbial
       -     Category selection and the TASS cutoff sliders (those controls are
       -     dimmed); search, sample visibility, kingdom, molecular type, High
       -     Consequence and the QC views still narrow it.
       -
       -     Records without an "In ODR" flag (added in the browser from an
       -     upload, or a report built before the flag existed) are matched with
       -     a JS mirror of the same rules — see _odrFallbackListed().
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

/* ── Fallback for records without an "In ODR" flag ─────────────────────────
   Mirrors bin/odr_selection.py (get_sample_min_conf + should_include_strain +
   get_qualifying_strains) with what a flat record carries. Approximations:
   a strain promoted by its species group is matched on the record's own
   category (the group's category isn't on the record), and sample types are
   matched by name without the full body-site normaliser. */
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

function _odrFallbackListed(r) {
  const cat = r["Microbial Category"] || UNCATEGORIZED;
  const st = String(r["Sample Type"] || "")
    .trim()
    .toLowerCase();
  const sterileAnnotated = _ODR_STERILE_NAMES.has(st) && (r["IsAnnotated"] === "Yes" || cat === "Primary");
  if (!sterileAnnotated && !_odrConfig().categories.includes(cat)) return false;
  if ((parseFloat(r["# Reads Aligned"]) || 0) < 1) return false;
  const thr = ttOdrMinConf(r["Specimen ID"]);
  const own = parseFloat(r["TASS Score"]);
  const sp = parseFloat(r["Species TASS"]);
  // Genus summary rows are never listed by the PDF on their own TASS — only
  // through their strains — so they are judged on the species TASS they carry.
  return (!isNaN(own) && own >= thr && (r["Level"] || "Strain") !== "Genus") || (!isNaN(sp) && sp >= thr);
}

const _odrFallbackMemo = new WeakMap();
/** Does the ODR PDF list this record? Uses the build-time flag when present. */
function ttOdrRowListed(r) {
  if (!r) return false;
  if (typeof r["In ODR"] === "boolean") return r["In ODR"];
  if (r["In ODR"] != null) return isTruthy(r["In ODR"]);
  let v = _odrFallbackMemo.get(r);
  if (v === undefined) {
    v = _odrFallbackListed(r);
    _odrFallbackMemo.set(r, v);
  }
  return v;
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
  // Counted at strain level (the PDF's rows), over visible samples only.
  const samples = new Set();
  let n = 0;
  for (const r of DATA) {
    if ((r["Level"] || "Strain") !== "Strain") continue;
    if (sampleHidden[r["Specimen ID"]]) continue;
    if (!ttOdrRowListed(r)) continue;
    n++;
    samples.add(r["Specimen ID"]);
  }
  const anyFallback = DATA.some((r) => r && r["In ODR"] == null);
  note.innerHTML =
    `<b>${n}</b> detection${n === 1 ? "" : "s"} in <b>${samples.size}</b> sample${samples.size === 1 ? "" : "s"}` +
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
