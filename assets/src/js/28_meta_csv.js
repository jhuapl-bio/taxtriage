/* ═══════════════════════════════════════════════════════════════════════════
       -  §  META CSV
       -     Drag-and-drop metadata injection. Parses CSV/TSV with the
       -     columns: sample (or sample_name), run_id, latitude, longitude,
       -     depth, salinity, collection_time, location. Numeric fields are
       -     coerced. Matched rows merge into existing DATA records by sample.
═══════════════════════════════════════════════════════════════════════════ */
(function () {
  const _META_NUM_FIELDS = new Set(["latitude", "longitude", "depth", "salinity"]);

  // ── Parse a CSV/TSV string → array of objects ────────────────────────
  // Quote-aware ("Baltimore, MD" is one cell); the delimiter is detected.
  function _parseCsvText(text, filename) {
    const cells = _ttHopSplitText(text, filename);
    if (!cells.length) return [];
    const headers = cells[0].map((h) => h.trim().toLowerCase());
    const rows = [];
    for (let i = 1; i < cells.length; i++) {
      if (!cells[i].some((v) => v.trim())) continue;
      const row = {};
      headers.forEach((h, j) => {
        if (h) row[h] = cells[i][j] !== undefined ? cells[i][j].trim() : "";
      });
      rows.push(row);
    }
    return rows;
  }

  /* "Sample ID", "Sample Name" … work as the key column when there is no
     plain sample / sample_name. */
  function _aliasSampleKey(rows) {
    if (!rows.length || "sample" in rows[0] || "sample_name" in rows[0]) return rows;
    const k = ["sample name", "sample id", "sampleid", "sample_id"].find((x) => x in rows[0]);
    if (k)
      rows.forEach((r) => {
        r.sample_name = r[k];
        if (k !== "sample_id") delete r[k];
      });
    return rows;
  }

  // ── Convert a parsed CSV row → a RUN_META record (all columns kept) ──
  function _rowToMetaRecord(row) {
    // Accept "sample" or "sample_name" as the key column; normalize spaces → underscores
    const sampleName = (row["sample"] || row["sample_name"] || "").trim().replace(/\s+/g, "_");
    if (!sampleName) return null;
    const rec = { sample_name: sampleName };
    // Pass through EVERY column (except the sample key itself)
    Object.entries(row).forEach(([k, v]) => {
      if (k === "sample" || k === "sample_name") return;
      const vs = typeof v === "string" ? v.trim() : String(v ?? "").trim();
      if (vs === "" || vs.toLowerCase() === "null" || vs.toLowerCase() === "na") {
        rec[k] = null;
      } else if (_META_NUM_FIELDS.has(k)) {
        const n = parseFloat(vs);
        rec[k] = isNaN(n) ? null : n;
      } else {
        rec[k] = vs;
      }
    });
    return rec;
  }

  // ── Undo log ─────────────────────────────────────────────────────────
  // Every value an import writes to SAMPLE_META / RUN_META, so "Clear metadata"
  // and "Clear uploaded data" put back exactly what they changed. A value the
  // user edited afterwards is left alone. stack: "meta" (sheets) | "data" (results).
  let _undoLog = { meta: [], data: [] };
  const _runRec = (s) => RUN_META.find((r) => r.sample_name === s);
  function _setLogged(stack, store, s, key, val) {
    const obj = store === "run" ? _runRec(s) : SAMPLE_META[s];
    if (!obj) return;
    if (_undoLog[stack]) _undoLog[stack].push({ store, s, key, had: key in obj, prev: obj[key], set: val });
    obj[key] = val;
  }
  window._ttMetaSet = (stack, s, key, val) => _setLogged(stack, "sample", s, key, val);
  window._ttMetaUndo = function (stack) {
    const log = _undoLog[stack] || [];
    const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
    _undoLog[stack] = [];
    for (let i = log.length - 1; i >= 0; i--) {
      const u = log[i];
      if (u.created) {
        // An entry the import added: remove it unless something else needs it.
        if (u.store === "run") {
          const at = RUN_META.findIndex((r) => r.sample_name === u.s);
          if (at >= 0) RUN_META.splice(at, 1);
        } else {
          const used =
            (DATA || []).some((r) => r["Specimen ID"] === u.s) ||
            !!(NOVELTY && NOVELTY.samples && NOVELTY.samples[u.s]) ||
            SAMPLE_META[u.s]?.total_reads > 0;
          if (!used) {
            delete SAMPLE_META[u.s];
            if (BOOT && BOOT.sample_meta) delete BOOT.sample_meta[u.s];
          }
        }
        continue;
      }
      const obj = u.store === "run" ? _runRec(u.s) : SAMPLE_META[u.s];
      if (!obj) continue;
      if (!same(obj[u.key], u.set)) {
        // Overwritten since. If the other kind of import did it, that one must
        // now go back to what was there before this value.
        const later = Object.values(_undoLog)
          .flat()
          .find((x) => x.store === u.store && x.s === u.s && x.key === u.key && same(x.prev, u.set));
        if (later) Object.assign(later, { prev: u.prev, had: u.had });
        continue;
      }
      if (u.had) obj[u.key] = u.prev;
      else delete obj[u.key];
    }
    if (typeof _noteSampleMetaChanged === "function") _noteSampleMetaChanged();
  };
  window._ttMetaUndoRename = (oldName, newName) =>
    Object.values(_undoLog).forEach((log) => log.forEach((u) => u.s === oldName && (u.s = newName)));
  window._ttMetaUndoReset = () => (_undoLog = { meta: [], data: [] });

  // ── Apply an array of RUN_META records into the live globals ─────────
  // fromBoot=true means we're restoring from BOOT (replaces everything)
  // fromBoot=false means an import (merges by sample_name). A blank value never
  // erases one that is there. opts: { stack: "meta" | "data", quiet: no redraw }.
  window._applyMetaRecords = function (newRecords, fromBoot, opts) {
    const { stack = "meta", quiet = false } = opts || {};
    // RUN_META can BE the array passed in (BOOT.run_metadata_records), and it
    // is emptied below: work on a copy of the list.
    newRecords = (newRecords || []).slice();
    // Split comma-packed multi-value fields (e.g. host_disease) into arrays
    // so they are counted per value. Runs on every entry path (boot restore,
    // uploaded JSON, metadata CSV, re-loaded saved state).
    if (typeof _normalizeMetaRecord === "function") newRecords.forEach(_normalizeMetaRecord);
    if (fromBoot) {
      window._ttMetaUndoReset();
      // Full replace: restore to boot state
      RUN_META.length = 0;
      newRecords.forEach((r) => RUN_META.push(r));
      // Restore SAMPLE_META run fields from boot
      Object.assign(SAMPLE_META, BOOT.sample_meta || {});
    } else {
      const blank = (v) => v === null || v === undefined || v === "" || (Array.isArray(v) && !v.length);
      // Merge: upsert by sample_name
      newRecords.forEach((rec) => {
        const s = rec.sample_name;
        if (!s) return;
        if (!_runRec(s)) {
          RUN_META.push({ sample_name: s });
          _undoLog[stack].push({ created: true, store: "run", s });
        }
        if (!SAMPLE_META[s]) {
          SAMPLE_META[s] = { sample_name: s };
          _undoLog[stack].push({ created: true, store: "sample", s });
        }
        const run = _runRec(s);
        Object.entries(rec).forEach(([k, v]) => {
          if (k === "sample_name") return;
          if (blank(v)) {
            if (!(k in run)) _setLogged(stack, "run", s, k, null); // keeps the column
            return;
          }
          _setLogged(stack, "run", s, k, v);
          _setLogged(stack, "sample", s, k, v);
        });
      });
    }
    if (typeof _noteSampleMetaChanged === "function") _noteSampleMetaChanged();
    if (!quiet) window._ttMetaRefreshUi(fromBoot);
  };

  /* Everything on screen that reads the metadata. */
  window._ttMetaRefreshUi = function (fromBoot) {
    // ── Specimen grouping from the uploaded metadata ────────────────────
    // A metadata file commonly carries the `specimen` column that groups a
    // sample's DNA and RNA libraries. That changes how every view aggregates,
    // so the specimen caches have to be dropped and the merge UI re-evaluated
    // here — otherwise the grouping stays invisible and the merge button just
    // opens the "group these manually" dialog on an ungrouped run.
    const _hadGrouping = typeof hasSpecimenGrouping === "function" && hasSpecimenGrouping();
    if (_hadGrouping && typeof _ensureSpecimenColors === "function") _ensureSpecimenColors();

    // The Metadata & Mapping tab is always available now; just keep it shown.
    const rmBtn = document.getElementById("runmeta-tab-btn");
    if (rmBtn) rmBtn.classList.remove("hidden");

    // An uploaded file is the main way arbitrary columns enter the report, so
    // re-profile the groupable columns before anything reads the grouping.
    // metaGrouping.refresh() also drops any active field the new file removed,
    // which keeps a restored session from grouping on a column that is gone.
    if (window.metaGrouping) {
      try {
        window.metaGrouping.refresh();
      } catch (e) {}
    }

    // Rebuild metadata table + update sub-tab enabled states
    _buildRunMetaTable();
    if (typeof _updateMetaSubTabStates === "function") _updateMetaSubTabStates();
    if (typeof _mgSyncGroupBar === "function") _mgSyncGroupBar();

    // Rebuild the map markers if the map was already initialized, then refresh
    // the precise-map view (in the Mapping & Geography sub-tab) if it's open.
    if (_leafletMap && typeof _rebuildMapMarkers === "function") _rebuildMapMarkers();
    if (typeof _geoRedraw === "function") _geoRedraw();

    // Now that the grouping is live, sync the merge bar and — when the file
    // introduced multi-sample specimens the run didn't have before — turn merge
    // on so the effect is immediately visible, mirroring the samplesheet path.
    // Boot / session restore is skipped: those paths run their own init redraw
    // (and specimenMerge.wire() applies the same default), so doing it here
    // would just duplicate an expensive pass before the DOM is ready.
    if (!fromBoot) {
      if (window.specimenMerge) {
        if (_hadGrouping && !specimenMergeEnabled) {
          window.specimenMerge.setEnabled(true); // also redraws
        } else {
          if (typeof window.specimenMerge.refreshBar === "function") window.specimenMerge.refreshBar();
          if (typeof redraw === "function") redraw();
        }
      } else if (typeof redraw === "function") {
        redraw();
      }
    }
  };

  /* Summarise how an uploaded metadata file lined up with the run: how many of
     its rows matched a sample actually present, and how many specimens the
     `specimen` column produced. Surfacing this makes the common failure —
     metadata whose sample ids don't match the run's — visible instead of
     silently producing no grouping. */
  window._metaSpecimenSummary = function (records) {
    const known = new Set();
    if (typeof DATA !== "undefined") DATA.forEach((r) => known.add(String(r["Specimen ID"] || "")));
    Object.keys((typeof SAMPLE_META !== "undefined" && SAMPLE_META) || {}).forEach((k) => known.add(k));
    let matched = 0,
      withSpecimen = 0;
    const specs = new Set();
    (records || []).forEach((rec) => {
      const sn = rec.sample_name;
      if (!sn) return;
      const isKnown = known.has(sn);
      if (isKnown) matched++;
      const sp = typeof specimenOf === "function" ? specimenOf(sn) : sn;
      if (sp && sp !== sn) {
        withSpecimen++;
        if (isKnown) specs.add(sp);
      }
    });
    // Only specimens that actually pool more than one sample are "merged".
    let multi = 0;
    if (typeof specimenGroups === "function") {
      specimenGroups().forEach((members) => {
        if (members.length > 1) multi++;
      });
    }
    return { total: (records || []).length, matched, withSpecimen, specimens: specs.size, multiSpecimens: multi };
  };

  // ── Status helpers ────────────────────────────────────────────────────
  function _setMetaStatus(msg, isError) {
    const el = document.getElementById("meta-upload-status");
    if (el) {
      el.textContent = msg;
      el.style.color = isError ? "#b33" : "#2a7a2a";
    }
  }

  // ── Process a single meta file (CSV, TSV, or XLSX) ───────────────────
  function _processMetaFile(file) {
    return new Promise((resolve, reject) => {
      const name = file.name.toLowerCase();
      const reader = new FileReader();

      if (name.endsWith(".xlsx") || name.endsWith(".xls")) {
        // Parse XLSX — SheetJS is already loaded
        reader.onload = (e) => {
          try {
            if (typeof XLSX === "undefined") throw new Error("SheetJS not loaded");
            const wb = XLSX.read(new Uint8Array(e.target.result), { type: "array" });
            // Use first sheet, or one named "Metadata" / "metadata" if present
            const sheetName = wb.SheetNames.find((n) => /^metadata$/i.test(n)) || wb.SheetNames[0];
            const ws = wb.Sheets[sheetName];
            const rawRows = XLSX.utils.sheet_to_json(ws, { defval: "" });
            // Normalise column names to lowercase
            const rows = rawRows.map((r) => {
              const out = {};
              Object.entries(r).forEach(([k, v]) => {
                out[k.toLowerCase().trim()] = String(v ?? "");
              });
              return out;
            });
            const records = _aliasSampleKey(rows).map(_rowToMetaRecord).filter(Boolean);
            resolve({ records, skipped: rows.length - records.length });
          } catch (err) {
            reject(`${file.name}: ${err.message}`);
          }
        };
        reader.onerror = () => reject(`${file.name}: could not read file`);
        reader.readAsArrayBuffer(file);
      } else {
        // CSV / TSV / TXT
        reader.onload = (e) => {
          try {
            const rows = _parseCsvText(e.target.result, file.name);
            const records = _aliasSampleKey(rows).map(_rowToMetaRecord).filter(Boolean);
            resolve({ records, skipped: rows.length - records.length });
          } catch (err) {
            reject(`${file.name}: ${err.message}`);
          }
        };
        reader.onerror = () => reject(`${file.name}: could not read file`);
        reader.readAsText(file);
      }
    });
  }

  // ── Public handlers ────────────────────────────────────────────────────
  /** File → { records, skipped } (rows without a sample name). Changes nothing. */
  window._ttParseMetaFile = _processMetaFile;

  // Metadata goes through the same check + preview as every other file
  // (66_import_review.js), which also recognises results dropped here.
  window.handleMetaFiles = function (files) {
    const list = Array.from(files || []);
    const inp = document.getElementById("meta-upload-input");
    if (inp) inp.value = "";
    return ttImportReview(list, { hint: "meta" });
  };

  /** Status line after an import: did the sheet line up with the run, and did
   *  its specimen column group anything? */
  window._ttMetaImported = function (files, records) {
    const sum = window._metaSpecimenSummary(records);
    let msg = `✓ ${files.map((e) => e.name).join(", ")}: ${sum.matched} sample(s) matched`;
    if (sum.multiSpecimens) msg += ` · ${sum.multiSpecimens} multi-sample specimen(s) grouped`;
    else if (sum.withSpecimen) msg += ` · specimen column read, but no samples share a specimen`;
    _setMetaStatus(msg, !sum.matched);
    const clearBtn = document.getElementById("meta-clear-btn");
    if (clearBtn) clearBtn.classList.remove("hidden");
  };

  window.handleMetaDrop = function (event) {
    event.preventDefault();
    document.getElementById("meta-upload-zone").classList.remove("drag-over");
    const files = event.dataTransfer.files;
    if (files.length) window.handleMetaFiles(files);
  };

  window.clearMetaData = function () {
    // Put back what the metadata files changed; everything else stays.
    window._ttMetaUndo("meta");
    buildSampleList();
    document.getElementById("banner-sub").textContent = _buildBannerSub();
    window._ttMetaRefreshUi();
    _setMetaStatus("", false);
    const clearBtn = document.getElementById("meta-clear-btn");
    if (clearBtn) clearBtn.classList.add("hidden");
  };
})();

// ── Run Metadata analysis sub-tab state ──────────────────────────────
let _activeMetaSub = null; // "longi" | "geo" | "host" | "ghm" | "net" | "cmp" | "align"

// Heavy report build. Defined as a named function (was an immediately-invoked
// IIFE) so the deferred scheduler below can run it AFTER the loading overlay
// has painted, instead of blocking the first paint synchronously.
function __ttRunInit() {
  // Banner subtitle
  document.getElementById("banner-sub").textContent = _buildBannerSub();

  // Auto-disable passes-threshold filter if it would show nothing
  const passCount = DATA.filter((r) => isTruthy(r["Passes Threshold"])).length;
  if (passCount === 0) {
    const fpEl = document.getElementById("filter-pass");
    if (fpEl) fpEl.checked = false;
  }

  // Sync the View-level dropdown to what the data actually contains.
  _syncViewLevelOptions();

  // Pre-populate min TASS filter from the recommended best_cutoffs threshold.
  // CRITICAL: also push the value into the paired range slider — otherwise the
  // slider knob stays at its HTML default (70) while the number reads e.g. 20,
  // and the very next drag snaps the number to wherever the knob is, which
  // looks like the slider is producing random values.
  {
    const minEl = document.getElementById("filter-min");
    const rangeEl = document.getElementById("filter-min-range");
    if (minEl) {
      const fromBestCutoff = BEST_TASS_THRESH != null && !isNaN(BEST_TASS_THRESH) ? Math.round(BEST_TASS_THRESH) : null;
      if (fromBestCutoff != null) {
        const clamped = Math.max(0, Math.min(100, fromBestCutoff));
        minEl.value = clamped;
        if (rangeEl) rangeEl.value = clamped;
      } else if (rangeEl) {
        // No best_cutoff override — still keep the two controls in sync with whatever
        // the number input was authored with in the HTML.
        rangeEl.value = minEl.value;
      }
    }
  }

  // Show proteins tab only if annotation data present (sample_overview alone is
  // the TASS organism table, not annotation — see hasProtAnnotations in early.js)
  const hasProtData = HAS_PROT && hasProtAnnotations(PROT);
  HAS_PROT = hasProtData;
  const protBtn = document.getElementById("prot-tab-btn");
  if (protBtn) {
    protBtn.classList.toggle("hidden", !hasProtData);
  }

  // Always show histogram tab (shows "no data" message gracefully when empty)
  const histBtn = document.getElementById("hist-tab-btn");
  if (histBtn) histBtn.classList.remove("hidden");

  HAS_NOVELTY = !!(NOVELTY && NOVELTY.samples && Object.keys(NOVELTY.samples).length);
  const noveltyBtn = document.getElementById("novelty-tab-btn");
  if (noveltyBtn) noveltyBtn.classList.toggle("hidden", !HAS_NOVELTY);

  // The Metadata & Mapping tab is ALWAYS available so users can add metadata
  // (including latitude / longitude or country / state) directly in the report
  // even when none was supplied via the samplesheet / CSV.
  const runmetaBtn = document.getElementById("runmeta-tab-btn");
  if (runmetaBtn) runmetaBtn.classList.remove("hidden");

  // Seed the sample QC rules from the pipeline defaults and apply any
  // "hide" actions BEFORE the first sample list / redraw, so the very first
  // paint already reflects them (no flash of unfiltered samples).
  if (typeof ttFlagsInit === "function") ttFlagsInit();
  // Same for the per-organism QC rules (hide gates live in filteredData()).
  if (typeof ttOFlagsInit === "function") ttOFlagsInit();
  // Control samples: hide them now if the report opens with controls hidden.
  if (typeof ttControlsInit === "function") ttControlsInit();

  buildHmValueSel();
  buildSampleList();
  _computeBslLevels(); // inject BSL Level into DATA + ALL_COLS before table is built
  buildTable();
  renderTableHeaders();
  redraw();

  // ── Build Run Metadata table + initialize sub-tab states on load
  // Seed an editable metadata row for every sample by default so the table
  // is populated on load even when the samplesheet supplied no metadata.
  // Only adds rows for samples that don't already have one (existing
  // metadata is preserved).
  if (typeof _ttSeedMetaRowsForAllSamples === "function") _ttSeedMetaRowsForAllSamples();
  _buildRunMetaTable();
  if (typeof _updateMetaSubTabStates === "function") _updateMetaSubTabStates();
  // Auto-fill country / state / location from coordinates for any samples
  // that have lat/long but no geographic origin yet (deferred + no-op when
  // nothing needs filling, so reports without gaps make no network calls).
  if (typeof _ttAutofillGeoFromCoords === "function") {
    setTimeout(() => _ttAutofillGeoFromCoords(), 600);
  }
  _initExportEnhancer();
  // One sidebar Export button; the popup it opens (47_export_data.js) carries
  // both output types — the data tables and the report PDF.
  const exportBtn = document.getElementById("export-btn");
  if (exportBtn) {
    exportBtn.addEventListener("click", () => openExportModal());
    // Hover tooltip — same pattern as info-tip-btn icons
    exportBtn.addEventListener("mouseenter", (ev) => showTip(exportBtn.dataset.tip, ev));
    exportBtn.addEventListener("mousemove", moveTip);
    exportBtn.addEventListener("mouseleave", hideTip);
  }

  // ── Tooltip toggle button ──────────────────────────────────────────
  const _ttBtn = document.getElementById("tooltip-toggle-btn");
  if (_ttBtn) {
    const _updateTtBtn = () => {
      _ttBtn.title = tooltipsEnabled ? "Tooltips on — click to disable" : "Tooltips off — click to enable";
      _ttBtn.setAttribute("aria-label", _ttBtn.title);
      _ttBtn.setAttribute("aria-pressed", String(tooltipsEnabled));
      _ttBtn.querySelector("i").className = tooltipsEnabled ? "fas fa-comment-dots" : "fas fa-comment-slash";
    };
    _updateTtBtn();
    _ttBtn.addEventListener("click", () => {
      tooltipsEnabled = !tooltipsEnabled;
      if (!tooltipsEnabled) hideTip();
      _updateTtBtn();
    });
  }

  // ── Wire up sortable map-panel column headers ──────────────────────
  _initPanelSortHeaders();
}

// ── Deferred init scheduler ───────────────────────────────────────────────
// Paint the loading overlay first, then run the heavy report build on the
// next frame, then fade the overlay out. Deferring this work (instead of
// running it synchronously during parse) lets the browser show the loading
// screen immediately rather than freezing on a blank page.
(function __ttScheduleInit() {
  function __ttHideLoader() {
    var ov = document.getElementById("tt-loading-overlay");
    if (!ov) return;
    ov.classList.add("tt-hide");
    setTimeout(function () {
      if (ov && ov.parentNode) ov.parentNode.removeChild(ov);
    }, 450);
  }
  function run() {
    // Double rAF guarantees the overlay has been painted before the
    // (potentially long) synchronous build begins.
    requestAnimationFrame(function () {
      requestAnimationFrame(function () {
        try {
          __ttRunInit();
          // Report config: re-apply tab visibility (init may have toggled
          // optional tabs) and open on the configured default tab.
          try {
            if (typeof TTAdmin !== "undefined") TTAdmin.afterInit();
          } catch (e2) {
            console.warn("[taxtriage] report config:", e2);
          }
        } catch (e) {
          console.error("[taxtriage] report init failed:", e);
          var msg = document.getElementById("tt-loading-msg");
          if (msg) msg.textContent = "Something went wrong while building the report. See console for details.";
        } finally {
          __ttHideLoader();
        }
      });
    });
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", run, { once: true });
  } else {
    run();
  }
  // Safety net: never leave the overlay stuck if something stalls.
  window.addEventListener("load", function () {
    setTimeout(__ttHideLoader, 8000);
  });
})();
