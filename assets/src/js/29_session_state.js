/* ═══════════════════════════════════════════════════════════════════════════
       -  §  SESSION STATE  (export / import) + GITHUB-PAGES STARTUP DIALOG
       -     ttExportState()      — serialize current data + all UI filters → JSON
       -     ttLoadStateFiles()   — read a state JSON file from <input type=file>
       -     ttLoadState(state)   — apply a parsed state envelope (data + filters)
       -     _ttApplyBoot(boot)   — replace all live data globals from a BOOT-shape
       -     _ttCaptureUi/_ttRestoreUi — snapshot & restore every id'd form control
       -     The GitHub-Pages build (which inlines its dataset as <script
       -     id="BOOTSTRAP">) shows a startup dialog: Demo (default) / Empty /
       -     Upload. Pipeline reports (window.HEATMAP_BOOT) skip it entirely.
═══════════════════════════════════════════════════════════════════════════ */
(function () {
  function _ttSetStateStatus(msg, isError) {
    var el = document.getElementById("state-status");
    if (el) {
      el.textContent = msg;
      el.style.color = isError ? "#b33" : "#2a7a2a";
    }
  }

  // Decode any base64-packed breadth histograms in-place (same as boot).
  function _ttDecodeContigB64(list) {
    (list || []).forEach(function (cd) {
      var bh = cd && cd.breadth_histogram;
      if (bh && bh.b64 && !bh.bins) {
        try {
          var raw = atob(bh.b64);
          bh.bins = Array.from({ length: raw.length }, function (_, i) {
            return raw.charCodeAt(i);
          });
        } catch (e) {}
      }
    });
  }

  function _ttEmptyBoot() {
    return {
      records: [],
      all_cols: [],
      numeric_cols: [],
      sample_meta: {},
      prot_data: {},
      has_prot: false,
      contig_data: [],
      best_cutoffs: {},
      run_metadata_records: [],
      has_geo: false,
      novelty: { samples: {} },
      novelty_downloads: [],
      has_novelty: false,
      annotations: { rowCols: [], rowData: {}, metaCols: [], hiddenCols: [] },
    };
  }

  // Replace every live data global from a BOOT-shaped object, then rebuild
  // the whole UI by reusing the existing clear/restore code paths.
  function _ttApplyBoot(b) {
    b = b || {};
    // Rewrite the BOOT baseline so the well-tested clearUploadedData() /
    // _applyMetaRecords() restore paths rebuild from the *new* data rather
    // than resurrecting the original report.
    // A new dataset: earlier imports have nothing left to undo.
    if (window._clearUploadBuffers) window._clearUploadBuffers();
    BOOT.records = Array.isArray(b.records) ? b.records : [];
    BOOT.all_cols = Array.isArray(b.all_cols) ? b.all_cols : [];
    BOOT.numeric_cols = Array.isArray(b.numeric_cols) ? b.numeric_cols : [];
    BOOT.sample_meta = b.sample_meta || {};
    BOOT.prot_data = b.prot_data || {};
    BOOT.has_prot = !!b.has_prot;
    BOOT.contig_data = Array.isArray(b.contig_data) ? b.contig_data : [];
    BOOT.best_cutoffs = b.best_cutoffs || {};
    BOOT.run_metadata_records = Array.isArray(b.run_metadata_records) ? b.run_metadata_records : [];
    BOOT.has_geo = !!b.has_geo;
    _ttDecodeContigB64(BOOT.contig_data);

    // ── Novelty ────────────────────────────────────────────────────────────
    // NOVELTY / NOVELTY_DL are const bindings from early.js, so they must be
    // emptied IN PLACE rather than reassigned. Skipping this left the previous
    // run's novelty payload live, and _allSampleIds() treats NOVELTY.samples as
    // an authoritative sample source — which is why the sidebar kept showing
    // the demo samples after "Start empty".
    BOOT.novelty = b.novelty && typeof b.novelty === "object" ? b.novelty : { samples: {} };
    BOOT.novelty_downloads = Array.isArray(b.novelty_downloads) ? b.novelty_downloads : [];
    try {
      if (typeof NOVELTY !== "undefined" && NOVELTY && NOVELTY.samples) {
        Object.keys(NOVELTY.samples).forEach(function (k) {
          delete NOVELTY.samples[k];
        });
        Object.assign(NOVELTY.samples, BOOT.novelty.samples || {});
      }
      if (typeof NOVELTY_DL !== "undefined" && Array.isArray(NOVELTY_DL)) {
        NOVELTY_DL.length = 0;
        Array.prototype.push.apply(NOVELTY_DL, BOOT.novelty_downloads);
      }
      HAS_NOVELTY = !!(typeof NOVELTY !== "undefined" && NOVELTY.samples && Object.keys(NOVELTY.samples).length);
      BOOT.has_novelty = HAS_NOVELTY;
      var _novBtn = document.getElementById("novelty-tab-btn");
      if (_novBtn) _novBtn.classList.toggle("hidden", !HAS_NOVELTY);
    } catch (e) {}

    // Per-sample sidebar state is keyed by sample id, so anything left over
    // points at samples that no longer exist.
    try {
      Object.keys(sampleColors || {}).forEach(function (k) {
        delete sampleColors[k];
      });
      Object.keys(sampleHidden || {}).forEach(function (k) {
        delete sampleHidden[k];
      });
      Object.keys(sampleRescale || {}).forEach(function (k) {
        delete sampleRescale[k];
      });
      _sampleOrder = [];
      if (typeof SPECIMEN_OVERRIDE !== "undefined") {
        Object.keys(SPECIMEN_OVERRIDE).forEach(function (k) {
          delete SPECIMEN_OVERRIDE[k];
        });
      }
      if (typeof SPECIMEN_META_RESOLVED !== "undefined") {
        Object.keys(SPECIMEN_META_RESOLVED).forEach(function (k) {
          delete SPECIMEN_META_RESOLVED[k];
        });
      }
      if (typeof watchlist !== "undefined" && watchlist && watchlist.clear) watchlist.clear();
      if (typeof _updateWatchPanel === "function") _updateWatchPanel();
    } catch (e) {}

    // Restore user annotations (detection-row notes + custom metadata cols).
    var _ann = b.annotations && typeof b.annotations === "object" ? b.annotations : {};
    TT_ANNOT.rowCols = Array.isArray(_ann.rowCols) ? _ann.rowCols : [];
    TT_ANNOT.rowData = _ann.rowData && typeof _ann.rowData === "object" ? _ann.rowData : {};
    TT_ANNOT.metaCols = Array.isArray(_ann.metaCols) ? _ann.metaCols : [];
    TT_ANNOT.hiddenCols = Array.isArray(_ann.hiddenCols) ? _ann.hiddenCols : [];

    // Full-replace SAMPLE_META *up front* — before clearUploadedData()'s
    // redraw — so the summary KPIs (% Classified, Total Reads, which read
    // total_reads / total_organism_reads from SAMPLE_META) compute against
    // the new metadata instead of an empty object (which showed "N/A").
    // _applyMetaRecords(...,true) re-applies BOOT.sample_meta afterward
    // (idempotent).
    SAMPLE_META = Object.assign({}, b.sample_meta || {});

    // Re-synthesize the taxonomy hierarchy against the new records.
    try {
      _HIERARCHY_SYNTHESIZED = false;
    } catch (e) {}

    // Detections side: rebuild table/heatmap/etc. from the new BOOT.
    if (window.clearUploadedData) window.clearUploadedData();
    // Metadata side: replace RUN_META (also splits host_disease), refresh
    // map + run-meta tab + sub-tab states.
    if (window._applyMetaRecords) window._applyMetaRecords(BOOT.run_metadata_records || [], true);

    if (typeof _syncViewLevelOptions === "function") _syncViewLevelOptions();
    var histBtn = document.getElementById("hist-tab-btn");
    if (histBtn) histBtn.classList.remove("hidden");
  }
  window._ttApplyBoot = _ttApplyBoot;

  // Snapshot non-form application state. These values cannot be recovered
  // from the DOM controls and must be restored before the first final redraw.
  function _ttCaptureAppState() {
    var app = {};
    try {
      app.specimenMergeEnabled = !!specimenMergeEnabled;
      app.specimenOverride = Object.assign({}, SPECIMEN_OVERRIDE || {});
      app.specimenMetaResolved = Object.assign({}, SPECIMEN_META_RESOLVED || {});
    } catch (e) {}
    try {
      app.sampleOrder = Array.isArray(_sampleOrder) ? _sampleOrder.slice() : [];
      app.sampleHidden = Object.assign({}, sampleHidden || {});
      app.sampleRescale = Object.assign({}, sampleRescale || {});
      app.perTypeTass = Object.assign({}, perTypeTass || {});
      app.sampleListPage = typeof _sampleListPage === "number" ? _sampleListPage : 0;
    } catch (e) {}
    try {
      app.watchlist = Array.from(watchlist || []);
      app.watchFilterMode = watchFilterMode;
    } catch (e) {}
    // Sample QC rules — live edits must survive a save → reload round-trip,
    // otherwise a reloaded session silently reverts to the pipeline defaults.
    try {
      if (typeof ttFlagCaptureConfig === "function") app.sampleFlags = ttFlagCaptureConfig();
    } catch (e) {}
    try {
      if (typeof ttOFlagCaptureConfig === "function") app.organismFlags = ttOFlagCaptureConfig();
    } catch (e) {}
    try {
      if (typeof TT_CONTROLS_VIEW !== "undefined") app.controlsView = TT_CONTROLS_VIEW;
    } catch (e) {}
    try {
      if (typeof ttCtCaptureConfig === "function") app.crossover = ttCtCaptureConfig();
    } catch (e) {}
    try {
      if (typeof ttAdaptCaptureConfig === "function") app.adaptiveTass = ttAdaptCaptureConfig();
    } catch (e) {}
    try {
      if (typeof wxCaptureConfig === "function") app.weightExplorer = wxCaptureConfig();
    } catch (e) {}
    try {
      if (typeof ttDevMode !== "undefined") app.devMode = ttDevMode.on();
    } catch (e) {}
    try {
      if (typeof ttTagStyle !== "undefined") app.tagStyle = ttTagStyle.get();
    } catch (e) {}
    try {
      if (typeof ttCollapseStrains !== "undefined") app.collapseStrains = ttCollapseStrains.get();
    } catch (e) {}
    try {
      if (typeof ttOrganismNames !== "undefined") app.organismNames = ttOrganismNames.get();
    } catch (e) {}
    app.hosts = Array.from(ttHostSel);
    try {
      app.sortCol = sortCol;
      app.sortAsc = sortAsc;
    } catch (e) {}
    // Shared metadata grouping: the selected columns plus the colour/shape
    // assignments, so a reloaded session keeps the same groups in the same
    // colours across the map, the group heatmap and the network.
    try {
      if (window.metaGrouping) app.metaGrouping = window.metaGrouping.capture();
    } catch (e) {}
    // Regions drawn on the map — the shapes, their names and whether they are
    // currently shown / published as a grouping column.
    try {
      if (window.ttMapRegions) app.mapRegions = window.ttMapRegions.capture();
    } catch (e) {}
    return app;
  }

  function _ttReplaceObject(target, source) {
    if (!target) return;
    Object.keys(target).forEach(function (k) {
      delete target[k];
    });
    Object.assign(target, source && typeof source === "object" ? source : {});
  }

  function _ttRestoreAppState(app) {
    app = app && typeof app === "object" ? app : {};
    try {
      _ttReplaceObject(SPECIMEN_OVERRIDE, app.specimenOverride);
      _ttReplaceObject(SPECIMEN_META_RESOLVED, app.specimenMetaResolved);
      specimenMergeEnabled = !!app.specimenMergeEnabled;
    } catch (e) {}
    try {
      _ttReplaceObject(sampleHidden, app.sampleHidden);
      _ttReplaceObject(sampleRescale, app.sampleRescale);
      _ttReplaceObject(perTypeTass, app.perTypeTass);
      _sampleOrder = Array.isArray(app.sampleOrder) ? app.sampleOrder.slice() : [];
      _sampleListPage = Number.isFinite(Number(app.sampleListPage)) ? Math.max(0, Number(app.sampleListPage)) : 0;
    } catch (e) {}
    try {
      watchlist.clear();
      (Array.isArray(app.watchlist) ? app.watchlist : []).forEach(function (k) {
        watchlist.add(k);
      });
      watchFilterMode = typeof app.watchFilterMode === "string" ? app.watchFilterMode : "all";
    } catch (e) {}
    try {
      sortCol = app.sortCol != null ? app.sortCol : null;
      sortAsc = app.sortAsc !== false;
    } catch (e) {}
    // Restore sample QC rules. app.sampleHidden above already carries whatever
    // the rules had hidden at export time, so re-applying here is idempotent —
    // but it re-populates _flagAutoHidden so the rules stay reversible.
    try {
      if (typeof ttFlagLoadConfig === "function") {
        ttFlagLoadConfig(app.sampleFlags || (BOOT && BOOT.sample_flags) || null);
        ttFlagInvalidate();
        ttFlagApplyHide();
        if (typeof ttFlagRenderSummary === "function") ttFlagRenderSummary();
      }
    } catch (e) {}
    try {
      if (typeof ttControlsInit === "function") ttControlsInit(app.controlsView);
    } catch (e) {}
    try {
      // Sessions saved before the crossover check have no block: settings stay as they are.
      if (typeof ttCtLoadConfig === "function") ttCtLoadConfig(app.crossover);
    } catch (e) {}
    try {
      // Sessions saved before the report-wide switch have no block: TASS (default).
      if (typeof ttAdaptLoadConfig === "function") ttAdaptLoadConfig(app.adaptiveTass || { score: "default" });
    } catch (e) {}
    try {
      // Sessions saved before the Weight Explorer have no block: pipeline TASS.
      if (typeof wxLoadConfig === "function") wxLoadConfig(app.weightExplorer || null);
    } catch (e) {}
    try {
      if (typeof ttOFlagLoadConfig === "function") {
        ttOFlagLoadConfig(app.organismFlags || (BOOT && BOOT.organism_flags) || null);
        ttOFlagInvalidate();
        if (typeof ttOFlagRenderSummary === "function") ttOFlagRenderSummary();
      }
    } catch (e) {}
    try {
      // Sessions saved before Dev mode have no value: the switch stays as it is.
      if (typeof ttDevMode !== "undefined" && typeof app.devMode === "boolean") ttDevMode.set(app.devMode);
    } catch (e) {}
    try {
      if (typeof ttTagStyle !== "undefined" && app.tagStyle) ttTagStyle.set(app.tagStyle);
    } catch (e) {}
    try {
      // false = no redraw here: the restore draws everything once at the end.
      if (typeof ttCollapseStrains !== "undefined" && typeof app.collapseStrains === "boolean")
        ttCollapseStrains.set(app.collapseStrains, false);
    } catch (e) {}
    try {
      if (typeof ttOrganismNames !== "undefined") ttOrganismNames.set(app.organismNames, false);
    } catch (e) {}
    // Sessions saved before the host filter have no list: no filter.
    ttHostSel.clear();
    (Array.isArray(app.hosts) ? app.hosts : []).forEach((h) => ttHostSel.add(String(h)));
    // Restore before the first redraw so the map draws with group colours on
    // the very first paint rather than flashing per-sample colours first.
    try {
      if (window.metaGrouping) window.metaGrouping.restore(app.metaGrouping);
    } catch (e) {}
    try {
      if (window.ttMapRegions && app.mapRegions) window.ttMapRegions.restore(app.mapRegions);
    } catch (e) {}
    try {
      if (typeof _invalidateFilterCache === "function") _invalidateFilterCache();
    } catch (e) {}
  }

  // ── Snapshot every id'd form control + sample colors + active tab ──────
  function _ttCaptureUi() {
    var ui = { controls: {}, sampleColors: {}, activeTab: null };
    document.querySelectorAll("input[id], select[id], textarea[id]").forEach(function (el) {
      if (el.type === "file") return;
      if (el.type === "checkbox" || el.type === "radio") ui.controls[el.id] = { checked: el.checked };
      else ui.controls[el.id] = { value: el.value };
    });
    try {
      if (typeof sampleColors !== "undefined" && sampleColors) ui.sampleColors = Object.assign({}, sampleColors);
    } catch (e) {}
    try {
      if (typeof activeTab !== "undefined") ui.activeTab = activeTab;
      if (typeof ttSummaryInner === "function") ui.summaryInner = ttSummaryInner();
    } catch (e) {}
    return ui;
  }

  function _ttRestoreUi(ui) {
    if (!ui) return;
    // Sample colors first so the redraw below uses them.
    try {
      if (ui.sampleColors && typeof sampleColors !== "undefined" && sampleColors) {
        Object.keys(ui.sampleColors).forEach(function (k) {
          sampleColors[k] = ui.sampleColors[k];
        });
      }
    } catch (e) {}
    Object.keys(ui.controls || {}).forEach(function (id) {
      var el = document.getElementById(id);
      if (!el || el.type === "file") return;
      var v = ui.controls[id];
      if (v && Object.prototype.hasOwnProperty.call(v, "checked")) el.checked = v.checked;
      else if (v && v.value !== undefined) el.value = v.value;
    });
    // Keep the TASS min number<->range slider pair in sync.
    var minEl = document.getElementById("filter-min");
    var rangeEl = document.getElementById("filter-min-range");
    if (minEl && rangeEl) rangeEl.value = minEl.value;
    // Rebuild after restoring the samples-per-page/search controls and all
    // non-DOM sample state, so pagination, colors, visibility and grouping
    // are correct on the first rendered frame.
    try {
      if (typeof buildSampleList === "function") buildSampleList();
    } catch (e) {}
    // Re-apply filters / rerender.
    try {
      if (typeof buildTable === "function") buildTable();
    } catch (e) {}
    try {
      if (typeof renderTableHeaders === "function") renderTableHeaders();
    } catch (e) {}
    try {
      if (typeof redraw === "function") redraw();
    } catch (e) {}
    try {
      if (typeof _updateMetaSubTabStates === "function") _updateMetaSubTabStates();
    } catch (e) {}
    // Restore the active tab (only if visible + enabled).
    // The Summary sub-tab first, without leaving the current tab. Sessions saved
    // before Heatmap / Sunburst moved under Summary have no summaryInner.
    try {
      if (ui.summaryInner && typeof ttOpenSummaryInner === "function")
        ttOpenSummaryInner(ui.summaryInner, { tab: false });
    } catch (e) {}
    if (ui.activeTab) {
      var _tabId = typeof ttCanonicalTabId === "function" ? ttCanonicalTabId(ui.activeTab) : ui.activeTab;
      if (typeof ttIsSubTabId === "function" && ttIsSubTabId(_tabId)) {
        // An older session saved on the Heatmap / Sunburst TAB.
        if (typeof ttOpenSummaryInner === "function") ttOpenSummaryInner(_tabId);
      } else {
        var btn = document.querySelector('.tab-btn[data-tab="' + _tabId + '"]');
        if (btn && !btn.classList.contains("hidden") && !btn.classList.contains("tab-disabled")) btn.click();
      }
    }
  }

  // ── Export: full data snapshot + UI filter state → downloadable JSON ──
  window.ttExportState = function () {
    // Records are always saved with TASS (default); the adaptive choice travels
    // in app.adaptiveTass and is re-applied on load (56_adaptive_tass.js).
    var _adSuspended = typeof ttAdaptSuspend === "function" && ttAdaptSuspend();
    // Same for Weight Explorer re-weighting (app.weightExplorer re-applies it).
    var _wxSuspended = typeof wxSuspend === "function" && wxSuspend();
    try {
      var boot = {
        records: Array.isArray(DATA) ? DATA : [],
        all_cols: Array.isArray(ALL_COLS) ? ALL_COLS : [],
        numeric_cols: typeof NUMERIC !== "undefined" && NUMERIC ? Array.from(NUMERIC) : [],
        sample_meta: typeof SAMPLE_META !== "undefined" && SAMPLE_META ? SAMPLE_META : {},
        prot_data: typeof PROT !== "undefined" && PROT ? PROT : {},
        has_prot: !!(typeof HAS_PROT !== "undefined" && HAS_PROT),
        contig_data: Array.isArray(CONTIG_DATA) ? CONTIG_DATA : [],
        best_cutoffs: (BOOT && BOOT.best_cutoffs) || {},
        run_metadata_records: Array.isArray(RUN_META) ? RUN_META : [],
        has_geo:
          Array.isArray(RUN_META) &&
          RUN_META.some(function (r) {
            return r.latitude != null && r.longitude != null;
          }),
        // Novelty payload — _ttApplyBoot() now resets NOVELTY / NOVELTY_DL in
        // place from these keys, so they have to travel with the state file or
        // a reload would come back without any novelty evidence.
        novelty: typeof NOVELTY !== "undefined" && NOVELTY ? NOVELTY : { samples: {} },
        novelty_downloads: typeof NOVELTY_DL !== "undefined" && Array.isArray(NOVELTY_DL) ? NOVELTY_DL : [],
        has_novelty: !!(typeof HAS_NOVELTY !== "undefined" && HAS_NOVELTY),
        // Report config + Admin dialog payload ride along unchanged.
        report_config: (BOOT && BOOT.report_config) || null,
        run_info: (BOOT && BOOT.run_info) || null,
        // User annotations typed into the report (detection-row notes +
        // custom metadata columns). Metadata cell *values* already ride
        // along on run_metadata_records above.
        annotations: {
          rowCols: TT_ANNOT.rowCols.slice(),
          rowData: TT_ANNOT.rowData,
          metaCols: TT_ANNOT.metaCols.slice(),
          hiddenCols: (TT_ANNOT.hiddenCols || []).slice(),
        },
      };
      // Who wrote this file, so a later report can tell what it is reading
      // (60_version_compat.js). version = the envelope format.
      var revs = {};
      Object.keys(boot.sample_meta || {}).forEach(function (s) {
        var r = (boot.sample_meta[s] || {}).workflow_revision;
        if (r && !/^(na|null|none)$/i.test(String(r))) revs[r] = 1;
      });
      var state = {
        __taxtriage_state__: true,
        version: typeof TT_STATE_FORMAT !== "undefined" ? TT_STATE_FORMAT : 3,
        report_format: typeof TT_STATE_FORMAT !== "undefined" ? TT_STATE_FORMAT : 3,
        saved_by: {
          report_pipeline_revision: (BOOT && BOOT.pipeline_revision) || null,
          data_revisions: Object.keys(revs),
        },
        exported_at: new Date().toISOString(),
        boot: boot,
        ui: _ttCaptureUi(),
        app: _ttCaptureAppState(),
      };
      var json;
      try {
        json = JSON.stringify(state);
      } finally {
        if (_adSuspended && typeof ttAdaptResume === "function") ttAdaptResume();
        if (_wxSuspended && typeof wxResume === "function") wxResume();
      }
      var blob = new Blob([json], { type: "application/json" });
      var url = URL.createObjectURL(blob);
      var a = document.createElement("a");
      var stamp = new Date().toISOString().replace(/[:.]/g, "-").slice(0, 19);
      a.href = url;
      a.download = "taxtriage_state_" + stamp + ".json";
      document.body.appendChild(a);
      a.click();
      setTimeout(function () {
        document.body.removeChild(a);
        URL.revokeObjectURL(url);
      }, 0);
      _ttSetStateStatus("✓ State exported (" + boot.records.length + " rows).", false);
    } catch (e) {
      _ttSetStateStatus("Export failed: " + (e && e.message ? e.message : e), true);
    }
  };

  // ── Apply a parsed state envelope (or a bare BOOT-shaped object) ──────
  // Envelope formats: 1 = boot + ui, 2 = + app, 3 = + report_format / saved_by.
  // A bare BOOT object (an older report's data block) is accepted as-is.
  window.ttLoadState = function (state) {
    if (!state || typeof state !== "object") throw new Error("Not a valid state file");
    var boot = state.boot || (Array.isArray(state.records) ? state : null);
    if (!boot) throw new Error("State file has no data payload");
    if (!Array.isArray(boot.records)) throw new Error("State file has no detection records");
    // Older outputs inside the state: same 0–1 scale repair as uploads.
    if (typeof ttCompatFixScales === "function") ttCompatFixScales(boot.records);
    _ttApplyBoot(boot);
    _ttRestoreAppState(state.app);
    if (state.ui) _ttRestoreUi(state.ui);
    else {
      try {
        if (typeof buildSampleList === "function") buildSampleList();
        if (typeof redraw === "function") redraw();
      } catch (e) {}
    }
    try {
      if (window.specimenMerge && typeof window.specimenMerge.refreshBar === "function") {
        window.specimenMerge.refreshBar();
      }
      if (typeof _rebuildMapMarkers === "function") _rebuildMapMarkers();
      if (typeof _buildRunMetaTable === "function") _buildRunMetaTable();
      var bannerSub = document.getElementById("banner-sub");
      if (bannerSub && typeof _buildBannerSub === "function") bannerSub.textContent = _buildBannerSub();
    } catch (e) {}
  };

  // ── Read a state JSON file from the sidebar <input type=file> ─────────
  window.ttLoadStateFiles = function (files) {
    var f = files && files[0];
    if (!f) return;
    _ttSetStateStatus("Loading state…", false);
    var reader = new FileReader();
    var isHtml = /\.html?$/i.test(f.name);
    var fail = function (msg) {
      _ttSetStateStatus("Load failed: " + msg, true);
      if (typeof ttCompatDialog === "function")
        ttCompatDialog([{ name: f.name, kind: "state", version: "unknown", era: "", status: "failed", notes: [msg] }], {
          title: "This file could not be opened",
          lead: "Load State opens a saved report state (.json) or an older TaxTriage interactive report (.html).",
        });
    };
    reader.onload = async function (e) {
      var state;
      try {
        if (isHtml) {
          // An older interactive report: open its embedded data in this report.
          state = typeof ttExtractReportBoot === "function" ? ttExtractReportBoot(e.target.result) : null;
          if (!state || !Array.isArray(state.records))
            return fail(
              "This HTML has no embedded TaxTriage data (a static or pre-interactive report). Upload the run's *.organisms.report.txt or *.paths.json instead.",
            );
        } else {
          state = JSON.parse(e.target.result);
        }
      } catch (err) {
        return fail("Not valid JSON (" + (err && err.message ? err.message : err) + ").");
      }
      // Detections files dropped here by mistake go to the normal upload.
      if (
        state &&
        !state.__taxtriage_state__ &&
        !Array.isArray(state.records) &&
        (Array.isArray(state.organisms) || state.taxtriage_combined === true)
      ) {
        _ttSetStateStatus(f.name + " is a detections file: added through Upload Data instead.", false);
        if (typeof window.handleUploadFiles === "function") window.handleUploadFiles([f]);
        return;
      }
      var fmt = state && state.__taxtriage_state__ ? Number(state.version) || 1 : 0;
      // Everything shown now is replaced: ask first (66_import_review.js).
      if (state && typeof ttImportConfirmState === "function") {
        if (!(await ttImportConfirmState(f.name, state.boot || state))) {
          _ttSetStateStatus("Load cancelled. Nothing changed.", false);
          return;
        }
      }
      var wait =
        typeof ttSlowOverlay === "function" ? ttSlowOverlay("Loading " + f.name + "…") : { done: function () {} };
      if (typeof ttNextPaint === "function") await ttNextPaint();
      var supported = typeof TT_STATE_FORMAT !== "undefined" ? TT_STATE_FORMAT : 3;
      try {
        window.ttLoadState(state);
        wait.done();
      } catch (err) {
        wait.done();
        return fail(
          (err && err.message ? err.message : String(err)) +
            (fmt > supported
              ? " It was saved by a newer report (state format " + fmt + "; this report reads up to " + supported + ")."
              : ""),
        );
      }
      _ttSetStateStatus("✓ " + (isHtml ? "Report data" : "State") + " loaded from " + f.name + ".", false);
      if (typeof ttImportNote === "function") ttImportNote("Loaded " + f.name + ".", "ok");
      // Tell the user when the file is newer than this report, or old.
      var entries = [];
      if (fmt > supported) {
        entries.push({
          name: f.name,
          kind: "state",
          version: "state format " + fmt,
          era: "saved by a newer report",
          status: "newer",
          notes: [
            "Saved by a newer TaxTriage report (state format " +
              fmt +
              "; this one reads up to " +
              supported +
              "). The data loaded; settings this report does not know were skipped.",
            "Open it in a report built by the newer pipeline for everything.",
          ],
        });
      } else if (typeof ttCompatAssess === "function") {
        var boot = state.boot || state;
        var revs = Object.keys(boot.sample_meta || {}).map(function (s) {
          return (boot.sample_meta[s] || {}).workflow_revision;
        });
        if (boot.pipeline_revision) revs.push(boot.pipeline_revision);
        var ce = ttCompatAssess(isHtml ? "report" : "state", { name: f.name, rows: boot.records, revisions: revs });
        if (ce && ce.status !== "ok") entries.push(ce);
      }
      if (entries.length && typeof ttCompatDialog === "function") ttCompatDialog(entries);
    };
    reader.onerror = function () {
      _ttSetStateStatus("Could not read " + f.name, true);
    };
    reader.readAsText(f);
    var inp = document.getElementById("state-load-input");
    if (inp) inp.value = "";
  };

  // ── GitHub-Pages startup dialog: Demo (default) / Empty / Upload ──────
  function _ttShowPagesDialog() {
    if (document.getElementById("tt-pages-overlay")) return;
    var ov = document.createElement("div");
    ov.id = "tt-pages-overlay";
    ov.style.cssText =
      "position:fixed;inset:0;z-index:99999;display:flex;align-items:center;" +
      "justify-content:center;background:rgba(13,40,66,0.55);backdrop-filter:blur(2px)";
    ov.innerHTML =
      '<div role="dialog" aria-modal="true" aria-labelledby="tt-pages-title" ' +
      'style="background:#fff;border-radius:12px;max-width:460px;width:90%;' +
      'box-shadow:0 18px 50px rgba(0,0,0,.35);overflow:hidden;font-family:inherit">' +
      '<div id="tt-pages-title" style="background:#1565c0;color:#fff;padding:14px 18px;' +
      'font-weight:700;font-size:1.05em"><i class="fas fa-vials" style="margin-right:.5em"></i>' +
      "TaxTriage Interactive Report</div>" +
      '<div style="padding:18px;color:#334;line-height:1.5;font-size:.92em">' +
      '<p style="margin:0 0 14px">Choose how to start. You can change the data source at any ' +
      "time from <b>Data</b>, at the top of the right panel.</p>" +
      '<div style="display:flex;flex-direction:column;gap:10px">' +
      '<button id="tt-pages-demo" style="width:100%;padding:.7em;font-size:.95em;border:none;' +
      'border-radius:8px;background:#1565c0;color:#fff;cursor:pointer;font-weight:700">' +
      '<i class="fas fa-flask" style="margin-right:.45em"></i>Load demo data ' +
      '<span style="opacity:.85;font-weight:500">(recommended)</span></button>' +
      '<button id="tt-pages-empty" style="width:100%;padding:.7em;font-size:.92em;' +
      "border:1px solid #b0cce8;border-radius:8px;background:#f5f9ff;color:#1565c0;" +
      'cursor:pointer;font-weight:600"><i class="fas fa-file" style="margin-right:.45em"></i>' +
      "Start empty</button>" +
      '<button id="tt-pages-upload" style="width:100%;padding:.7em;font-size:.92em;' +
      "border:1px solid #b0cce8;border-radius:8px;background:#fff;color:#1565c0;" +
      'cursor:pointer;font-weight:600"><i class="fas fa-upload" style="margin-right:.45em"></i>' +
      "Upload your own data…</button>" +
      "</div></div></div>";
    document.body.appendChild(ov);
    var _closed = false;
    function close() {
      if (_closed) return;
      _closed = true;
      ov.remove();
      document.removeEventListener("keydown", onKey, true);
    }
    // Escape was previously bound to the overlay itself. That only worked
    // while focus stayed inside the dialog, and it was also the ONLY way out
    // whenever the button handler below threw before reaching close().
    // Bind it on the document instead, and always close BEFORE doing any work.
    function onKey(e) {
      if (e.key === "Escape" || e.key === "Esc") close();
    }
    document.addEventListener("keydown", onKey, true);
    // Clicking the backdrop (outside the card) also dismisses.
    ov.addEventListener("click", function (e) {
      if (e.target === ov) close();
    });

    /* Empty the report. The dialog is dismissed FIRST so a throw anywhere in
             the (large) teardown + redraw chain can never leave the modal stuck
             on screen — the old ordering was `_ttApplyBoot(); close();`, which is
             exactly how that happened.

             Everything runs SYNCHRONOUSLY inside the click handler on purpose.
             Deferring it (even by setTimeout 0) drops the browser's transient
             user activation, and without activation Chrome silently ignores the
             programmatic file-input .click() at the end of the upload path —
             which is why "Upload your own data…" appeared to do nothing. */
    function startEmpty(after) {
      close();
      try {
        if (typeof window._emptyAllData === "function") window._emptyAllData();
        else _ttApplyBoot(_ttEmptyBoot());
      } catch (err) {
        if (window.console && console.error) console.error("Start empty failed:", err);
      }
      if (typeof after === "function") {
        try {
          after();
        } catch (e) {
          if (window.console && console.error) console.error("Start empty follow-up failed:", e);
        }
      }
    }

    var demoBtn = document.getElementById("tt-pages-demo");
    var emptyBtn = document.getElementById("tt-pages-empty");
    var upBtn = document.getElementById("tt-pages-upload");
    if (demoBtn)
      demoBtn.addEventListener("click", function () {
        close();
      }); // demo already loaded on boot
    if (emptyBtn)
      emptyBtn.addEventListener("click", function () {
        startEmpty();
      });
    if (upBtn)
      upBtn.addEventListener("click", function () {
        startEmpty(function () {
          var box = document.getElementById("data-io");
          if (box) box.open = true;
          var zone = document.getElementById("upload-zone");
          if (zone && zone.scrollIntoView) zone.scrollIntoView({ behavior: "smooth", block: "center" });
          // Open the picker in the same task as the user's click. The previous
          // 250ms setTimeout meant the call arrived without user activation and
          // Chrome dropped it on the floor, so the button did nothing at all.
          var inp = document.getElementById("file-upload-input");
          if (inp) inp.click();
        });
      });
    setTimeout(function () {
      if (demoBtn) demoBtn.focus();
    }, 30);
  }

  // Only the GitHub-Pages build inlines its dataset as <script id="BOOTSTRAP">.
  // Pipeline reports set window.HEATMAP_BOOT and never carry that element.
  if (document.getElementById("BOOTSTRAP")) {
    if (document.readyState === "complete" || document.readyState === "interactive") {
      setTimeout(_ttShowPagesDialog, 0);
    } else {
      window.addEventListener("DOMContentLoaded", function () {
        setTimeout(_ttShowPagesDialog, 0);
      });
    }
  }
})();
