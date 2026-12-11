/* ═══════════════════════════════════════════════════════════════════════════
       -  §  IN-SILICO SUITE TAB
       -     Renders the spike-in / dilution-series subsampling suite:
       -       (1) a run-parameter provenance panel + suite export controls,
       -       (2) per (parent × platform) group, a per-dataset "expected vs
       -           reality" table (target/observed reads, TP/FP/FN, P/R/F1),
       -       (3) group-level metric charts (performance vs depth, detection
       -           composition vs depth, read recovery vs depth), and
       -       (4) a per-organism dilution-series limit-of-detection view with a
       -           compact expected-vs-observed chart per organism.
       -     Every plot is drawn inside a padded axis frame (own y-axis gutter,
       -     baseline rule, detection strip and x-label band are separate rows,
       -     band width is sized from the widest x label) so nothing overlaps the
       -     marks. Hovering any band/point/row raises the shared report tooltip
       -     with the full per-point statistics.
       -     Data source: BOOT.insilico_suite (built server-side in make_report.py
       -     from the subsample datasets, which each flow through as their own
       -     sample). The tab is hidden unless --sim_subsample was enabled.
═══════════════════════════════════════════════════════════════════════════ */
(function () {
  "use strict";

  var ACCENT = "#4527a0";
  var ACCENT_L = "#b39ddb";
  var GOOD = "#2e7d32";
  var WARN = "#ef6c00";
  var BAD = "#c62828";
  var MUTED = "#777";
  var GRID = "#e9e5f3";
  var REALBLUE = "#0277bd";
  var AXIS = "#bdb6d4";

  // ── DOM helper ────────────────────────────────────────────────────────────
  function el(tag, attrs, children) {
    var e = document.createElement(tag);
    if (attrs) {
      Object.keys(attrs).forEach(function (k) {
        if (k === "style") e.setAttribute("style", attrs[k]);
        else if (k === "class") e.className = attrs[k];
        else if (k === "html") e.innerHTML = attrs[k];
        else e.setAttribute(k, attrs[k]);
      });
    }
    (children || []).forEach(function (c) {
      if (c == null) return;
      e.appendChild(typeof c === "string" ? document.createTextNode(c) : c);
    });
    return e;
  }

  // ── formatting ────────────────────────────────────────────────────────────
  function fmt(n) {
    if (n == null || n === "") return "—";
    if (typeof n === "number") return n.toLocaleString();
    return String(n);
  }

  // Compact count label used on axes ("12.5k", "3M").
  function kfmt(n) {
    if (n == null || n === "" || isNaN(n)) return "—";
    n = +n;
    var a = Math.abs(n);
    if (a >= 1e6) return (n / 1e6).toFixed(a % 1e6 ? 1 : 0) + "M";
    if (a >= 1000) return (n / 1000).toFixed(a % 1000 ? 1 : 0) + "k";
    return String(Math.round(n * 100) / 100);
  }

  function pct(x, d) {
    if (x == null || isNaN(x)) return "—";
    return (x * 100).toFixed(d == null ? 1 : d) + "%";
  }

  function esc(s) {
    return String(s == null ? "" : s).replace(/[&<>"]/g, function (m) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[m];
    });
  }

  function ratio(obs, exp) {
    if (!exp) return null;
    return obs / exp;
  }

  function log2fc(obs, exp) {
    if (!exp || obs == null) return null;
    return Math.log((obs + 0.5) / (exp + 0.5)) / Math.LN2;
  }

  // ── spike-in baseline ─────────────────────────────────────────────────────
  // In a spike-in series every dataset carries the same background, and the
  // background can already hold reads for the spiked organism (and always holds
  // reads for everything else). Recovery must therefore compare the spike with
  // what it ADDED over the level-0 (nothing spiked) control, not with the raw
  // observed count — otherwise a matrix hit makes recovery look > 100 %.
  // Depth series have no such baseline and keep baseline 0.
  function seriesBaseline(series, group) {
    if (!isSpike(group)) return 0;
    var p0 = (series || []).find(function (p) {
      return +p.count === 0;
    });
    return p0 ? +p0.observed_reads || 0 : 0;
  }

  function groupBaseline(group) {
    if (!isSpike(group)) return 0;
    var c0 = (group.datasets || []).filter(function (d) {
      return +d.target_count === 0;
    });
    if (!c0.length) return 0;
    return (
      c0.reduce(function (a, d) {
        return a + (+d.observed_total_reads || 0);
      }, 0) / c0.length
    );
  }

  function hasSpikeControl(group) {
    return (
      isSpike(group) &&
      (group.datasets || []).some(function (d) {
        return +d.target_count === 0;
      })
    );
  }

  // Unit of observed / expected / baseline counts. Spike-in groups count READS
  // (make_report: observed_unit="reads"; expected = spiked records x
  // reads_per_record), so they match the Detections table; the spike LEVEL
  // (x axis, LoD) stays in read_unit (pairs for paired data).
  function obsUnitOf(group) {
    return (group && (group.observed_unit || group.read_unit)) || "reads";
  }
  function rprOf(group) {
    return isSpike(group) ? +(group && group.reads_per_record) || 1 : 1;
  }

  // Recovery of the spike itself: (observed − level-0 baseline) / spiked.
  function spikeRecovery(obs, base, spiked) {
    if (!spiked || obs == null) return null;
    return (obs - (base || 0)) / spiked;
  }

  // Human labels for known param keys (unknown keys are shown verbatim).
  var PARAM_LABELS = {
    mode: "Subsample mode",
    series_counts: "Read-count series",
    replicates: "Replicates (per count)",
    detection_threshold: "Detection TASS cutoff",
    seed: "Random seed",
    sim_nreads: "Master reads (per sample)",
    iss_model: "ISS error model",
    iss_mode: "ISS mode",
    sim_ont_divisor: "ONT read divisor",
    abundance_source: "Abundance source",
    keep_fastq: "Keep subsampled FASTQs",
    sim_subsample_mode: "Subsample mode",
    series_kind: "Series type",
  };

  // The params panel is shared by both kinds of run, so a couple of labels read
  // differently depending on what the series actually varies.
  function suiteIsSpike(suite) {
    return String(((suite || {}).params || {}).series_kind || "").indexOf("spikein") !== -1;
  }

  var PARAM_VALUE_LABELS = {
    series_kind: {
      spikein: "spike-in (fixed background, varying organism load)",
      depth: "dilution (varying sequencing depth)",
      "depth + spikein": "mixed: dilution and spike-in series",
    },
  };

  // ── tooltip plumbing ──────────────────────────────────────────────────────
  // Reuses the report's shared #tooltip (showTip/moveTip/hideTip in
  // 02_utilities.js). Marks carry their rendered HTML in a URI-encoded data-tt
  // attribute; one delegated listener per card raises it.
  function tipAttr(html) {
    return ' data-tt="' + encodeURIComponent(html) + '"';
  }

  function tipBody(title, sub, rows) {
    var h = '<div style="font-weight:700;margin-bottom:2px">' + esc(title) + "</div>";
    if (sub) h += '<div style="font-size:.85em;opacity:.75;margin-bottom:5px">' + esc(sub) + "</div>";
    h += '<table style="border-collapse:collapse;font-size:.9em">';
    rows.forEach(function (r) {
      if (!r) return;
      h +=
        '<tr><td style="padding:1px 9px 1px 0;opacity:.72;white-space:nowrap">' +
        esc(r[0]) +
        '</td><td style="padding:1px 0;font-weight:600;white-space:nowrap">' +
        (r[2] ? r[1] : esc(r[1])) +
        "</td></tr>";
    });
    return h + "</table>";
  }

  function attachTips(root) {
    if (!root || root._insilTips) return;
    root._insilTips = true;
    var find = function (e) {
      var t = e.target;
      if (!t || !t.closest) return null;
      return t.closest("[data-tt]");
    };
    root.addEventListener("mouseover", function (e) {
      var t = find(e);
      if (!t || typeof showTip !== "function") return;
      showTip(decodeURIComponent(t.getAttribute("data-tt")), e);
    });
    root.addEventListener("mousemove", function (e) {
      var t = find(e);
      if (t && typeof moveTip === "function") moveTip(e);
    });
    root.addEventListener("mouseout", function (e) {
      var t = find(e);
      if (t && typeof hideTip === "function") hideTip();
    });
  }

  // Hover affordance for the invisible band hit-areas (inline styles can't do
  // :hover, so one stylesheet is injected once).
  function ensureStyles() {
    if (document.getElementById("insilico-tab-style")) return;
    var s = document.createElement("style");
    s.id = "insilico-tab-style";
    s.textContent =
      ".insil-band{fill:" +
      ACCENT +
      ";opacity:0;cursor:crosshair}" +
      ".insil-band:hover{opacity:.07}" +
      ".insil-click{cursor:pointer}" +
      ".insil-pt{cursor:crosshair}" +
      ".insil-pt:hover{stroke:#000;stroke-width:1.4}" +
      ".insil-row{cursor:crosshair}" +
      ".insil-row:hover{background:#f1ecff !important}" +
      ".insil-scroll{overflow-x:auto;overflow-y:hidden}" +
      ".insil-exp-btn{border:1px solid " +
      ACCENT_L +
      ";background:#fff;color:" +
      ACCENT +
      ";border-radius:6px;padding:.3em .7em;font-size:.8em;font-weight:600;cursor:pointer}" +
      ".insil-exp-btn:hover{background:#f3efff}" +
      ".insil-pick{display:flex;flex-wrap:wrap;align-items:center;gap:.6em;margin:.1em 0 .9em}" +
      ".insil-pick-label{font-size:.85em;font-weight:600;color:#555}" +
      ".insil-pick-note{font-size:.78em;color:" +
      MUTED +
      "}" +
      ".insil-pick-sel{font-size:.85em;padding:.32em .5em;border:1px solid " +
      ACCENT_L +
      ";border-radius:6px;background:#fff;color:#333;max-width:22em}";
    document.head.appendChild(s);
  }

  // ── axis frame ────────────────────────────────────────────────────────────
  // One shared geometry helper so every chart reserves real estate for its axes
  // instead of drawing labels on top of the marks. `extraB` is an extra band
  // between the baseline and the x labels (used for the detection strip).
  function axisFrame(n, labels, opts) {
    opts = opts || {};
    var yLabels = opts.yLabels || [];
    var maxY = yLabels.reduce(function (a, b) {
      return Math.max(a, String(b == null ? "" : b).length);
    }, 1);
    // The left gutter is sized from the widest y tick label (plus room for the
    // rotated axis title when there is one), so the title, the tick labels and
    // the plot area can never land on top of each other.
    var padL = opts.padL == null ? Math.ceil(8 + (opts.yTitle ? 13 : 0) + maxY * 6.2 + 6) : opts.padL;
    var padR = opts.padR == null ? 12 : opts.padR;
    var padT = opts.padT == null ? 14 : opts.padT;
    var plotH = opts.plotH == null ? 150 : opts.plotH;
    var labelH = opts.labelH == null ? 16 : opts.labelH;
    var xTitleH = opts.xTitle ? 13 : 0;
    var extraB = opts.extraB || 0;
    var maxLab = (labels || []).reduce(function (a, b) {
      return Math.max(a, String(b == null ? "" : b).length);
    }, 1);
    // Band is never narrower than the widest x label -> x labels never collide.
    var minBand = Math.max(opts.minBand || 44, maxLab * 6.6 + 12);
    var innerW = Math.max(opts.minInner || 200, n * minBand);
    return {
      padL: padL,
      padR: padR,
      padT: padT,
      plotH: plotH,
      labelH: labelH,
      xTitleH: xTitleH,
      extraB: extraB,
      innerW: innerW,
      W: padL + padR + innerW,
      // Height reserves every row explicitly: plot, detection strip (extraB),
      // x tick labels, x axis title.
      H: padT + plotH + extraB + labelH + xTitleH + 6,
      band: innerW / Math.max(1, n),
      yb: padT + plotH,
    };
  }

  function cx(f, i) {
    return f.padL + f.band * (i + 0.5);
  }

  // Y axis: gridlines + right-aligned labels inside the left gutter.
  function yAxis(f, ticks, labelFn, title) {
    var s = "";
    ticks.forEach(function (t) {
      var y = f.yb - t.p * f.plotH;
      s +=
        '<line x1="' +
        f.padL +
        '" y1="' +
        y.toFixed(1) +
        '" x2="' +
        (f.W - f.padR) +
        '" y2="' +
        y.toFixed(1) +
        '" stroke="' +
        GRID +
        '" stroke-width="1"/>' +
        '<text x="' +
        (f.padL - 6) +
        '" y="' +
        (y + 3).toFixed(1) +
        '" text-anchor="end" font-size="9" fill="' +
        MUTED +
        '">' +
        esc(labelFn(t.v)) +
        "</text>";
    });
    // baseline
    s +=
      '<line x1="' +
      f.padL +
      '" y1="' +
      f.yb +
      '" x2="' +
      (f.W - f.padR) +
      '" y2="' +
      f.yb +
      '" stroke="' +
      AXIS +
      '" stroke-width="1.2"/>' +
      '<line x1="' +
      f.padL +
      '" y1="' +
      f.padT +
      '" x2="' +
      f.padL +
      '" y2="' +
      f.yb +
      '" stroke="' +
      AXIS +
      '" stroke-width="1.2"/>';
    if (title) {
      s +=
        '<text transform="translate(11,' +
        (f.padT + f.plotH / 2) +
        ') rotate(-90)" text-anchor="middle" ' +
        'font-size="9" fill="' +
        MUTED +
        '">' +
        esc(title) +
        "</text>";
    }
    return s;
  }

  // X labels sit in their own band below the baseline (and below `extraB`).
  function xLabels(f, labels, title) {
    var y = f.yb + f.extraB + 13;
    var s = "";
    labels.forEach(function (lab, i) {
      s +=
        '<text x="' +
        cx(f, i).toFixed(1) +
        '" y="' +
        y +
        '" text-anchor="middle" font-size="9" fill="#666">' +
        esc(lab) +
        "</text>";
    });
    if (title) {
      s +=
        '<text x="' +
        (f.padL + f.innerW / 2) +
        '" y="' +
        (y + 12) +
        '" text-anchor="middle" font-size="8.5" fill="#999">' +
        esc(title) +
        "</text>";
    }
    return s;
  }

  function svgOpen(f) {
    return (
      '<svg viewBox="0 0 ' +
      f.W +
      " " +
      f.H +
      '" width="' +
      f.W +
      '" height="' +
      f.H +
      '" role="img" style="display:block">'
    );
  }

  function chartCard(title, hint, svgHtml) {
    var wrap = el("div", {
      class: "chart-wrap",
      style: "position:relative;border:1px solid #eee;border-radius:8px;padding:.55em .65em;background:#fff",
    });
    wrap.appendChild(
      el("div", { class: "chart-title", style: "font-size:.85em;font-weight:600;color:#333;margin-bottom:.15em" }, [
        title,
      ]),
    );
    if (hint) wrap.appendChild(el("div", { style: "font-size:.72em;color:" + MUTED + ";margin-bottom:.3em" }, [hint]));
    wrap.appendChild(el("div", { class: "insil-scroll", html: svgHtml }));
    return wrap;
  }

  function legend(items) {
    return el(
      "div",
      { style: "font-size:.74em;color:" + MUTED + ";margin-top:.3em;display:flex;flex-wrap:wrap;gap:.8em" },
      items.map(function (it) {
        return el("span", {
          html:
            '<span style="display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:4px;vertical-align:-1px;' +
            (it.outline ? "border:1.4px solid " + it.color : "background:" + it.color) +
            '"></span>' +
            esc(it.label),
        });
      }),
    );
  }

  // ── params panel + export toolbar ─────────────────────────────────────────
  function renderParams(suite) {
    var params = suite.params || {};
    var host = document.getElementById("insilico-params-panel");
    if (!host) return;
    host.innerHTML = "";
    host.setAttribute(
      "style",
      "background:#faf9ff;border:1px solid #e6e1f5;border-radius:8px;padding:1em 1.2em;margin-bottom:1.1em",
    );
    var head = el("div", {
      style: "display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:.6em",
    });
    head.appendChild(
      el("div", {
        class: "chart-title",
        html:
          '<i class="fas fa-flask"></i> ' +
          (suiteIsSpike(suite) ? "In-Silico Spike-In" : "In-Silico Subsampling") +
          " — parameters used",
      }),
    );
    head.appendChild(exportBar(suite));
    host.appendChild(head);

    var grid = el("div", {
      style: "display:grid;grid-template-columns:repeat(auto-fill,minmax(230px,1fr));gap:.5em .9em;margin-top:.6em",
    });
    var keys = Object.keys(params);
    var ordered = Object.keys(PARAM_LABELS).filter(function (k) {
      return keys.indexOf(k) !== -1;
    });
    keys.forEach(function (k) {
      if (ordered.indexOf(k) === -1) ordered.push(k);
    });
    if (!ordered.length) {
      grid.appendChild(el("div", { style: "color:" + MUTED }, ["No parameters recorded."]));
    }
    var _spikeParams = suiteIsSpike(suite);
    ordered.forEach(function (k) {
      var v = params[k];
      if (Array.isArray(v)) v = v.join(", ");
      if (typeof v === "boolean") v = v ? "yes" : "no";
      if (PARAM_VALUE_LABELS[k] && PARAM_VALUE_LABELS[k][v] != null) v = PARAM_VALUE_LABELS[k][v];
      var _label = PARAM_LABELS[k] || k;
      if (_spikeParams && k === "series_counts") _label = "Spike levels";
      if (_spikeParams && k === "replicates") _label = "Replicates (per level)";
      if (_spikeParams && k === "detection_threshold") _label = "Detection TASS cutoff (as built)";
      var cell = el("div", {
        style:
          "display:flex;flex-direction:column;padding:.35em .5em;background:#fff;border:1px solid #ece8f7;border-radius:6px",
      });
      cell.appendChild(
        el("span", { style: "font-size:.72em;color:" + MUTED + ";text-transform:uppercase;letter-spacing:.03em" }, [
          _label,
        ]),
      );
      cell.appendChild(
        el("span", { style: "font-size:.95em;font-weight:600;color:#222;margin-top:2px" }, [
          v == null || v === "" ? "—" : String(v),
        ]),
      );
      grid.appendChild(cell);
    });
    host.appendChild(grid);
  }

  // ── export ────────────────────────────────────────────────────────────────
  function dl(text, filename, type) {
    if (typeof _downloadText === "function") {
      _downloadText(text, filename, type);
      return;
    }
    var blob = new Blob([text], { type: type || "text/plain;charset=utf-8" });
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    setTimeout(function () {
      URL.revokeObjectURL(a.href);
      a.remove();
    }, 250);
  }

  function delimEscape(v, d) {
    var s = v == null ? "" : String(v);
    return /["\r\n]/.test(s) || s.indexOf(d) !== -1 ? '"' + s.replace(/"/g, '""') + '"' : s;
  }

  function toDelim(rows, d) {
    return rows
      .map(function (r) {
        return r
          .map(function (v) {
            return delimEscape(v, d);
          })
          .join(d);
      })
      .join("\r\n");
  }

  function paramRows(suite) {
    var p = suite.params || {};
    var rows = [["Parameter", "Value"]];
    Object.keys(p).forEach(function (k) {
      var v = p[k];
      if (Array.isArray(v)) v = v.join(", ");
      rows.push([PARAM_LABELS[k] || k, v == null ? "" : String(v)]);
    });
    return rows;
  }

  function datasetRows(suite) {
    var rows = [
      [
        "Parent",
        "Platform",
        "Mode",
        "Read unit (spike level)",
        "Dataset",
        "Replicate",
        "Target",
        "Actual",
        "Master total",
        "Seed",
        "Observed aligned (observed unit)",
        "Level-0 baseline",
        "Recovery",
        "Detected",
        "TP",
        "FP",
        "FN",
        "Precision",
        "Recall",
        "F1",
      ],
    ];
    (suite.groups || []).forEach(function (g) {
      var gBase = groupBaseline(g);
      (g.datasets || []).forEach(function (d) {
        var rec = spikeRecovery(d.observed_total_reads, gBase, d.actual_count * rprOf(g));
        rows.push([
          g.parent,
          g.platform,
          g.mode,
          g.read_unit || "reads",
          d.id,
          d.replicate,
          d.target_count,
          d.actual_count,
          d.total_master_reads == null ? "" : d.total_master_reads,
          d.seed == null ? "" : d.seed,
          d.observed_total_reads,
          isSpike(g) ? Math.round(gBase * 10) / 10 : "",
          rec == null ? "" : rec.toFixed(4),
          d.n_detected,
          d.tp,
          d.fp,
          d.fn,
          d.precision,
          d.recall,
          d.f1,
        ]);
      });
    });
    return rows;
  }

  function organismRows(suite) {
    var rows = [
      [
        "Parent",
        "Platform",
        "Level",
        "Taxid",
        "Organism",
        "Members",
        "Category",
        "Expected fraction",
        "LoD count",
        "Target count",
        "Expected reads",
        "Observed reads",
        "Level-0 baseline",
        "Recovery",
        "log2 FC",
        "TASS",
        "Detection rate",
        "Detected",
        "Replicates",
      ],
    ];
    (suite.groups || []).forEach(function (g) {
      // Export what is on screen: the rollup the user is looking at.
      rollupOrganisms(g).forEach(function (o) {
        var oBase = seriesBaseline(o.series, g);
        (o.series || []).forEach(function (s) {
          var rec = spikeRecovery(s.observed_reads, oBase, s.expected_reads);
          var lfc = log2fc(Math.max(0, s.observed_reads - oBase), s.expected_reads);
          rows.push([
            g.parent,
            g.platform,
            o.rolled ? "Genus" : g.level || "Strain",
            o.taxid,
            o.name,
            o.members ? o.members.join("; ") : o.name,
            o.category,
            o.expected_fraction,
            o.lod_count == null ? "" : o.lod_count,
            s.count,
            s.expected_reads,
            s.observed_reads,
            isSpike(g) ? oBase : "",
            rec == null ? "" : rec.toFixed(4),
            lfc == null ? "" : lfc.toFixed(3),
            s.tass,
            s.detection_rate,
            s.detected ? "yes" : "no",
            s.n_reps,
          ]);
        });
      });
    });
    return rows;
  }

  function exportSuite(format, suite) {
    var stamp = new Date().toISOString().slice(0, 10);
    var base = "taxtriage-insilico-suite-" + stamp;
    if (format === "json") {
      dl(JSON.stringify(suite, null, 2), base + ".json", "application/json;charset=utf-8");
      return;
    }
    if (format === "xlsx") {
      if (typeof XLSX === "undefined") {
        alert("XLSX export needs the SheetJS library, which this report did not load. Use CSV, TSV or JSON.");
        return;
      }
      var wb = XLSX.utils.book_new();
      XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(paramRows(suite)), "Parameters");
      XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(datasetRows(suite)), "Datasets");
      XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(organismRows(suite)), "Organism series");
      XLSX.writeFile(wb, base + ".xlsx");
      return;
    }
    var d = format === "tsv" ? "\t" : ",";
    var ext = format === "tsv" ? "tsv" : "csv";
    dl(toDelim(datasetRows(suite), d), base + "-datasets." + ext, "text/plain;charset=utf-8");
    // Second file follows a beat later so browsers don't collapse the two
    // programmatic downloads into one.
    setTimeout(function () {
      dl(toDelim(organismRows(suite), d), base + "-organism-series." + ext, "text/plain;charset=utf-8");
    }, 400);
  }

  function exportBar(suite) {
    var bar = el("div", { style: "display:flex;align-items:center;gap:.4em" });
    bar.appendChild(el("span", { style: "font-size:.75em;color:" + MUTED }, ["Export suite:"]));
    [
      ["CSV", "csv", "Datasets + organism series as two CSV files"],
      ["TSV", "tsv", "Datasets + organism series as two TSV files"],
      ["XLSX", "xlsx", "One workbook: Parameters, Datasets, Organism series"],
      ["JSON", "json", "Raw suite payload exactly as the report holds it"],
    ].forEach(function (o) {
      var b = el("button", { type: "button", class: "insil-exp-btn", title: o[2] }, [o[0]]);
      b.addEventListener("click", function () {
        exportSuite(o[1], suite);
      });
      bar.appendChild(b);
    });
    return bar;
  }

  // ── misc UI bits ──────────────────────────────────────────────────────────
  // A group is either a DEPTH series (c<N> = sequencing depth, the subsampling
  // case) or a SPIKE-IN series (c<N> = organism reads mixed into a fixed
  // background). Everything that labels an axis or a column asks here, so the two
  // never get described in each other's terms.
  function isSpike(group) {
    return (group && group.series_kind) === "spikein";
  }

  function xTitleFor(group) {
    var unit = group.read_unit || "reads";
    return isSpike(group) ? "spike-in load (" + unit + " added to the background)" : "target depth (" + unit + ")";
  }

  function xNounFor(group) {
    return isSpike(group) ? "spike-in load" : "depth";
  }

  function pill(txt, color) {
    return el(
      "span",
      {
        style:
          "display:inline-block;padding:1px 7px;border-radius:10px;font-size:.78em;font-weight:600;color:#fff;background:" +
          color,
      },
      [txt],
    );
  }

  function f1Color(f1) {
    if (f1 >= 0.9) return GOOD;
    if (f1 >= 0.6) return WARN;
    return BAD;
  }

  // ── per-dataset table ─────────────────────────────────────────────────────
  function renderDatasetTable(group) {
    var unit = group.read_unit || "reads";
    var wrap = el("div", { style: "position:relative;overflow-x:auto;margin:.4em 0 1em" });
    var t = el("table", {
      style: "border-collapse:collapse;width:100%;font-size:.85em;min-width:720px",
    });
    var spike = isSpike(group);
    var heads = [
      "Dataset (rep)",
      (spike ? "Spiked (target) " : "Target ") + unit,
      (spike ? "Spiked (actual) " : "Actual ") + unit,
      "Observed aligned (" + obsUnitOf(group) + ")",
      spike ? "Spike recovery" : "Recovery",
      "Detected",
      "TP",
      "FP",
      "FN",
      "Precision",
      "Recall",
      "F1",
    ];
    var thead = el("thead");
    var hr = el("tr");
    heads.forEach(function (h) {
      hr.appendChild(
        el(
          "th",
          {
            style:
              "text-align:left;padding:.4em .6em;border-bottom:2px solid " +
              ACCENT +
              ";white-space:nowrap;font-size:.92em;color:#333",
          },
          [h],
        ),
      );
    });
    thead.appendChild(hr);
    t.appendChild(thead);
    var tb = el("tbody");
    var gBase = groupBaseline(group);
    var gHasCtl = hasSpikeControl(group);
    group.datasets.forEach(function (d, i) {
      var rec = spikeRecovery(d.observed_total_reads, gBase, d.actual_count * rprOf(group));
      var tr = el("tr", {
        class: "insil-row",
        style: i % 2 ? "background:#faf9ff" : "",
      });
      tr.setAttribute(
        "data-tt",
        encodeURIComponent(
          tipBody(d.id, group.parent + " · " + group.platform + " · " + group.mode + " · rep " + d.replicate, [
            [spike ? "Spike requested" : "Target depth", fmt(d.target_count) + " " + unit],
            [spike ? "Spike delivered" : "Actual depth", fmt(d.actual_count) + " " + unit],
            d.total_master_reads != null ? ["Master pool", fmt(d.total_master_reads) + " " + unit] : null,
            d.seed != null ? ["Seed", String(d.seed)] : null,
            ["Observed aligned", fmt(d.observed_total_reads) + " " + obsUnitOf(group)],
            spike
              ? [
                  "Level-0 background aligned",
                  gHasCtl ? fmt(Math.round(gBase)) + " " + obsUnitOf(group) : "no level-0 control",
                ]
              : null,
            spike
              ? ["Added over background", fmt(Math.round(d.observed_total_reads - gBase)) + " " + obsUnitOf(group)]
              : null,
            spike && rprOf(group) > 1
              ? ["Spike delivered (reads)", fmt(d.actual_count * rprOf(group)) + " reads"]
              : null,
            [spike ? "Spike recovery (added ÷ spiked)" : "Alignment recovery", rec == null ? "—" : pct(rec)],
            ["Organisms detected", fmt(d.n_detected)],
            ["True positives", String(d.tp)],
            ["False positives", String(d.fp)],
            ["False negatives", String(d.fn)],
            ["Precision", d.precision.toFixed(3)],
            ["Recall", d.recall.toFixed(3)],
            ["F1", '<span style="color:' + f1Color(d.f1) + '">' + d.f1.toFixed(3) + "</span>", true],
            d._pipe
              ? [
                  "Pipeline (as run)",
                  "TP " + d._pipe.tp + " · FP " + d._pipe.fp + " · FN " + d._pipe.fn + " · F1 " + d._pipe.f1.toFixed(3),
                ]
              : null,
          ]),
        ),
      );
      var shortId = "c" + d.target_count + " · r" + d.replicate;
      var cells = [
        el("span", { style: "font-family:monospace;font-size:.92em" }, [shortId]),
        fmt(d.target_count),
        fmt(d.actual_count),
        fmt(d.observed_total_reads),
        rec == null ? "—" : pct(rec, 0),
        fmt(d.n_detected),
        String(d.tp),
        String(d.fp),
        String(d.fn),
        d.precision.toFixed(2),
        d.recall.toFixed(2),
        d._pipe && Math.abs(d.f1 - d._pipe.f1) >= 0.005
          ? el("span", {}, [
              el("span", { style: "font-weight:700;color:" + f1Color(d.f1) }, [d.f1.toFixed(2)]),
              el(
                "span",
                {
                  style: "font-size:.85em;margin-left:.35em;color:" + (d.f1 > d._pipe.f1 ? "#1c7ed6" : "#e03131"),
                  title: "Pipeline F1 " + d._pipe.f1.toFixed(3),
                },
                [(d.f1 > d._pipe.f1 ? "+" : "−") + Math.abs(d.f1 - d._pipe.f1).toFixed(2)],
              ),
            ])
          : el("span", { style: "font-weight:700;color:" + f1Color(d.f1) }, [d.f1.toFixed(2)]),
      ];
      cells.forEach(function (c) {
        tr.appendChild(
          el("td", { style: "padding:.35em .6em;border-bottom:1px solid #eee;white-space:nowrap" }, [
            typeof c === "string" ? document.createTextNode(c) : c,
          ]),
        );
      });
      tb.appendChild(tr);
    });
    t.appendChild(tb);
    wrap.appendChild(t);
    return wrap;
  }

  // ── group-level aggregation across replicates ─────────────────────────────
  function aggByCount(group) {
    var m = {};
    (group.datasets || []).forEach(function (d) {
      var c = d.target_count;
      if (!m[c]) {
        m[c] = {
          count: c,
          n: 0,
          tp: 0,
          fp: 0,
          fn: 0,
          precision: 0,
          recall: 0,
          f1: 0,
          observed: 0,
          actual: 0,
          detected: 0,
          f1s: [],
        };
      }
      var a = m[c];
      a.n++;
      a.tp += d.tp;
      a.fp += d.fp;
      a.fn += d.fn;
      a.precision += d.precision;
      a.recall += d.recall;
      a.f1 += d.f1;
      a.f1s.push(d.f1);
      a.observed += d.observed_total_reads;
      a.actual += d.actual_count;
      a.detected += d.n_detected;
    });
    return Object.keys(m)
      .map(function (k) {
        return m[k];
      })
      .sort(function (a, b) {
        return a.count - b.count;
      })
      .map(function (a) {
        var sd = 0;
        if (a.f1s.length > 1) {
          var mu = a.f1 / a.n;
          sd = Math.sqrt(
            a.f1s.reduce(function (s, v) {
              return s + (v - mu) * (v - mu);
            }, 0) /
              (a.f1s.length - 1),
          );
        }
        return {
          count: a.count,
          n: a.n,
          tp: a.tp / a.n,
          fp: a.fp / a.n,
          fn: a.fn / a.n,
          precision: a.precision / a.n,
          recall: a.recall / a.n,
          f1: a.f1 / a.n,
          f1_sd: sd,
          observed: a.observed / a.n,
          actual: a.actual / a.n,
          detected: a.detected / a.n,
        };
      });
  }

  // Chart 1 — precision / recall / F1 vs sequencing depth.
  function metricChart(agg, group) {
    var labels = agg.map(function (a) {
      return kfmt(a.count);
    });
    var ticks = [0, 0.25, 0.5, 0.75, 1].map(function (v) {
      return { v: v, p: v };
    });
    var yLab = function (v) {
      return (v * 100).toFixed(0) + "%";
    };
    var f = axisFrame(agg.length, labels, {
      plotH: 132,
      yLabels: ticks.map(function (t) {
        return yLab(t.v);
      }),
      yTitle: true,
      xTitle: true,
    });
    var s = svgOpen(f);
    s += yAxis(f, ticks, yLab, "score");
    var seriesDefs = [
      { key: "precision", color: "#1565c0", label: "Precision" },
      { key: "recall", color: "#ef6c00", label: "Recall" },
      { key: "f1", color: ACCENT, label: "F1" },
    ];
    seriesDefs.forEach(function (sd) {
      var pts = agg.map(function (a, i) {
        return [cx(f, i), f.yb - Math.max(0, Math.min(1, a[sd.key])) * f.plotH];
      });
      s +=
        '<polyline fill="none" stroke="' +
        sd.color +
        '" stroke-width="1.8" stroke-linejoin="round" points="' +
        pts
          .map(function (p) {
            return p[0].toFixed(1) + "," + p[1].toFixed(1);
          })
          .join(" ") +
        '"/>';
      pts.forEach(function (p) {
        s +=
          '<circle class="insil-pt" cx="' +
          p[0].toFixed(1) +
          '" cy="' +
          p[1].toFixed(1) +
          '" r="3.2" fill="' +
          sd.color +
          '"/>';
      });
    });
    // band hit-areas last so they sit above the marks
    agg.forEach(function (a, i) {
      var tip = tipBody(
        kfmt(a.count) + " " + (group.read_unit || "reads") + (isSpike(group) ? " spiked" : " deep"),
        group.parent + " · " + group.platform + " · " + a.n + " replicate" + (a.n === 1 ? "" : "s"),
        [
          ["Precision", a.precision.toFixed(3)],
          ["Recall", a.recall.toFixed(3)],
          ["F1 (mean)", a.f1.toFixed(3)],
          a.n > 1 ? ["F1 SD", a.f1_sd.toFixed(3)] : null,
          ["TP / FP / FN", a.tp.toFixed(1) + " / " + a.fp.toFixed(1) + " / " + a.fn.toFixed(1)],
          ["Organisms detected", a.detected.toFixed(1)],
          ["", "Click for per-organism read breakdown"],
        ],
      );
      s +=
        '<rect class="insil-band insil-click" data-count="' +
        a.count +
        '" x="' +
        (f.padL + f.band * i).toFixed(1) +
        '" y="' +
        f.padT +
        '" width="' +
        f.band.toFixed(1) +
        '" height="' +
        (f.plotH + f.extraB) +
        '"' +
        tipAttr(tip) +
        "/>";
    });
    s += xLabels(f, labels, xTitleFor(group));
    s += "</svg>";
    var card = chartCard(
      isSpike(group) ? "Performance vs spike-in load" : "Performance vs depth",
      "Mean across replicates at each " + xNounFor(group) + ".",
      s,
    );
    card.appendChild(
      legend([
        { label: "Precision", color: "#1565c0" },
        { label: "Recall", color: "#ef6c00" },
        { label: "F1", color: ACCENT },
      ]),
    );
    return card;
  }

  // Chart 2 — detection composition (TP / FP / FN) vs depth, stacked.
  function compositionChart(agg, group) {
    var labels = agg.map(function (a) {
      return kfmt(a.count);
    });
    var maxV = 1;
    agg.forEach(function (a) {
      maxV = Math.max(maxV, a.tp + a.fp + a.fn);
    });
    var ticks = [0, 0.5, 1].map(function (p) {
      return { v: maxV * p, p: p };
    });
    var f = axisFrame(agg.length, labels, {
      plotH: 132,
      yLabels: ticks.map(function (t) {
        return kfmt(t.v);
      }),
      yTitle: true,
      xTitle: true,
    });
    var sc = function (v) {
      return (v / maxV) * f.plotH;
    };
    var s = svgOpen(f);
    s += yAxis(
      f,
      ticks,
      function (v) {
        return kfmt(v);
      },
      "organisms",
    );
    var bw = Math.min(26, f.band * 0.5);
    agg.forEach(function (a, i) {
      var x = cx(f, i) - bw / 2;
      var y = f.yb;
      [
        ["tp", GOOD],
        ["fp", BAD],
        ["fn", "#9e9e9e"],
      ].forEach(function (p) {
        var h = sc(a[p[0]]);
        if (h <= 0) return;
        y -= h;
        s +=
          '<rect x="' +
          x.toFixed(1) +
          '" y="' +
          y.toFixed(1) +
          '" width="' +
          bw.toFixed(1) +
          '" height="' +
          h.toFixed(1) +
          '" fill="' +
          p[1] +
          '" opacity=".85"/>';
      });
      var tip = tipBody(kfmt(a.count) + " " + (group.read_unit || "reads"), group.parent + " · " + group.platform, [
        ["True positives", a.tp.toFixed(1)],
        ["False positives", a.fp.toFixed(1)],
        ["False negatives", a.fn.toFixed(1)],
        ["Total detected", a.detected.toFixed(1)],
        ["Precision", a.precision.toFixed(3)],
        ["Recall", a.recall.toFixed(3)],
        ["Replicates", String(a.n)],
        ["", "Click for per-organism read breakdown"],
      ]);
      s +=
        '<rect class="insil-band insil-click" data-count="' +
        a.count +
        '" x="' +
        (f.padL + f.band * i).toFixed(1) +
        '" y="' +
        f.padT +
        '" width="' +
        f.band.toFixed(1) +
        '" height="' +
        f.plotH +
        '"' +
        tipAttr(tip) +
        "/>";
    });
    s += xLabels(f, labels, xTitleFor(group));
    s += "</svg>";
    var card = chartCard(
      isSpike(group) ? "Detection composition vs spike-in load" : "Detection composition vs depth",
      "Mean organism counts per " + xNounFor(group) + ".",
      s,
    );
    card.appendChild(
      legend([
        { label: "True positive", color: GOOD },
        { label: "False positive", color: BAD },
        { label: "False negative (missed)", color: "#9e9e9e" },
      ]),
    );
    return card;
  }

  // Chart 3 — how much of each subsample actually aligned.
  function recoveryChart(agg, group) {
    // Spike amounts are in records (pairs); observed is in reads — scale the
    // spike to reads so the bars and the recovery compare like with like.
    var _r = rprOf(group);
    agg = agg.map(function (a) {
      return Object.assign({}, a, { actual: a.actual * _r });
    });
    var unit = obsUnitOf(group);
    var labels = agg.map(function (a) {
      return kfmt(a.count);
    });
    var maxV = 1;
    agg.forEach(function (a) {
      maxV = Math.max(maxV, a.actual, a.observed);
    });
    var ticks = [0, 0.25, 1].map(function (p) {
      return { v: maxV * p, p: Math.sqrt(p) };
    });
    var f = axisFrame(agg.length, labels, {
      plotH: 132,
      yLabels: ticks.map(function (t) {
        return kfmt(t.v);
      }),
      yTitle: true,
      xTitle: true,
    });
    var sc = function (v) {
      return (Math.sqrt(Math.max(0, v)) / Math.sqrt(maxV)) * f.plotH;
    };
    var s = svgOpen(f);
    s += yAxis(
      f,
      ticks,
      function (v) {
        return kfmt(v);
      },
      unit + " (√ scale)",
    );
    var bw = Math.min(16, f.band * 0.3);
    agg.forEach(function (a, i) {
      var c = cx(f, i);
      var ah = sc(a.actual),
        oh = sc(a.observed);
      s +=
        '<rect x="' +
        (c - bw - 1).toFixed(1) +
        '" y="' +
        (f.yb - ah).toFixed(1) +
        '" width="' +
        bw.toFixed(1) +
        '" height="' +
        ah.toFixed(1) +
        '" fill="none" stroke="' +
        ACCENT +
        '" stroke-width="1.2" rx="1"/>';
      s +=
        '<rect x="' +
        (c + 1).toFixed(1) +
        '" y="' +
        (f.yb - oh).toFixed(1) +
        '" width="' +
        bw.toFixed(1) +
        '" height="' +
        oh.toFixed(1) +
        '" fill="' +
        ACCENT +
        '" opacity=".8" rx="1"/>';
      // aggByCount() already returns per-replicate means.
      var _mObs = a.observed,
        _mAct = a.actual,
        _base = groupBaseline(group);
      var rec = spikeRecovery(_mObs, _base, _mAct);
      var _spk = isSpike(group);
      var tip = tipBody(kfmt(a.count) + " " + (group.read_unit || "reads"), group.parent + " · " + group.platform, [
        [_spk ? "Spiked (mean per rep)" : "Actual in dataset", fmt(Math.round(_mAct)) + " " + unit],
        ["Observed aligned (mean per rep)", fmt(Math.round(_mObs)) + " " + unit],
        _spk ? ["Level-0 background aligned", fmt(Math.round(_base)) + " " + unit] : null,
        [_spk ? "Spike recovery (added ÷ spiked)" : "Recovery", rec == null ? "—" : pct(rec)],
        _spk
          ? ["Spike not recovered", fmt(Math.max(0, Math.round(_mAct - (_mObs - _base)))) + " " + unit]
          : ["Unaligned", fmt(Math.max(0, Math.round(a.actual - a.observed))) + " " + unit],
        ["Replicates", String(a.n)],
        ["", "Click for per-organism read breakdown"],
      ]);
      s +=
        '<rect class="insil-band insil-click" data-count="' +
        a.count +
        '" x="' +
        (f.padL + f.band * i).toFixed(1) +
        '" y="' +
        f.padT +
        '" width="' +
        f.band.toFixed(1) +
        '" height="' +
        f.plotH +
        '"' +
        tipAttr(tip) +
        "/>";
    });
    s += xLabels(f, labels, xTitleFor(group));
    s += "</svg>";
    var card = chartCard(
      isSpike(group) ? "Read recovery vs spike-in load" : "Read recovery vs depth",
      isSpike(group)
        ? "Reads in each dataset (background + spike) vs what aligned to a reference."
        : "How much of each subsample aligned to a reference.",
      s,
    );
    card.appendChild(
      legend([
        { label: "In dataset", color: ACCENT, outline: true },
        { label: "Aligned", color: ACCENT },
      ]),
    );
    return card;
  }

  // ── per-organism read breakdown (click a bar in the run charts) ──────────
  // The run charts summarise each level as counts (TP/FP/FN) and totals. This
  // dialog answers "where did the aligned reads actually go?": every organism
  // in each replicate at that level, its reads and share of the aligned total,
  // and its role. Roles are assigned HERE, against the tab's live cutoff, so
  // they move with the cutoff slider exactly as the LoD curves do.
  var INSIL_SUITE = null; // set by renderGroup; the dialog reads the live cutoff from it

  var BD_ROLES = {
    tp: { color: GOOD, spike: "True positive (spiked, called)", depth: "True positive" },
    missed: { color: WARN, spike: "Spiked, below cutoff", depth: "Expected, below cutoff" },
    fp_blank: { color: "#8e0000", spike: "Spike called in blank (FP)", depth: "False positive" },
    fp: { color: BAD, spike: "False positive", depth: "False positive" },
    background: { color: "#26a69a", spike: "Background (matrix)", depth: "Background" },
    below: { color: "#bdbdbd", spike: "Below cutoff (not called)", depth: "Below cutoff (not called)" },
  };
  var BD_ORDER = ["tp", "missed", "fp_blank", "fp", "background", "below"];

  function bdRole(r, d, group, cutoff) {
    var tid = String(r[0]);
    var called = +r[3] >= cutoff;
    var exp = (d.expected_tids || []).indexOf(tid) >= 0;
    if (isSpike(group)) {
      if (d.is_control) {
        // The blank defines the matrix; the only error possible here is calling
        // something that was spiked elsewhere in the series.
        if (called && (group.spiked_tids || []).indexOf(tid) >= 0) return "fp_blank";
        return "background";
      }
      if (exp) return called ? "tp" : "missed";
      if ((group.background_tids || []).indexOf(tid) >= 0) return "background";
      return called ? "fp" : "below";
    }
    if (exp) return called ? "tp" : "missed";
    return called ? "fp" : "below";
  }

  function closeBreakdown() {
    var m = document.getElementById("insil-bd-modal");
    if (m) m.remove();
    document.removeEventListener("keydown", bdKey);
  }
  function bdKey(e) {
    if (e.key === "Escape") closeBreakdown();
  }

  function openBreakdown(group, count) {
    closeBreakdown();
    var reps = (group.datasets || [])
      .filter(function (d) {
        return +d.target_count === +count;
      })
      .sort(function (a, b) {
        return (a.replicate || 0) - (b.replicate || 0);
      });
    if (!reps.length) return;
    var cutoff = effCutoff(INSIL_SUITE);
    var unit = obsUnitOf(group);
    var mode = isSpike(group) ? "spike" : "depth";
    var cur = 0;

    var back = el("div", {
      id: "insil-bd-modal",
      style:
        "position:fixed;inset:0;background:rgba(0,0,0,.45);z-index:10001;display:flex;" +
        "align-items:center;justify-content:center",
    });
    var card = el("div", {
      role: "dialog",
      "aria-modal": "true",
      "aria-label": "Per-organism read breakdown",
      style:
        "background:#fff;border-radius:10px;width:min(1040px,96vw);max-height:90vh;display:flex;" +
        "flex-direction:column;overflow:hidden;box-shadow:0 10px 32px rgba(0,0,0,.3)",
    });
    back.appendChild(card);
    back.addEventListener("click", function (e) {
      if (e.target === back) closeBreakdown();
    });
    document.addEventListener("keydown", bdKey);

    var head = el("div", {
      style: "padding:.8em 1.1em;border-bottom:1px solid #eee;display:flex;align-items:center;gap:.6em",
    });
    head.appendChild(
      el("div", { style: "font-weight:700;color:" + ACCENT }, [
        group.parent +
          " · " +
          (+count === 0 && isSpike(group)
            ? "level 0 (blank)"
            : kfmt(count) + " " + (group.read_unit || "reads") + (isSpike(group) ? " spiked" : " deep")),
      ]),
    );
    head.appendChild(
      el("span", { style: "font-size:.8em;color:" + MUTED }, [
        "where the aligned " + unit + " went · cutoff TASS " + (+cutoff).toFixed(1),
      ]),
    );
    head.appendChild(el("span", { style: "flex:1" }));
    var dlBtn = el("button", { class: "insil-exp-btn", type: "button" }, ["Download TSV"]);
    head.appendChild(dlBtn);
    var x = el(
      "button",
      {
        type: "button",
        "aria-label": "Close",
        style: "border:0;background:none;font-size:1.5em;line-height:1;color:#888;cursor:pointer",
      },
      ["×"],
    );
    x.addEventListener("click", closeBreakdown);
    head.appendChild(x);
    card.appendChild(head);

    var tabs = el("div", { style: "display:flex;gap:.4em;padding:.6em 1.1em 0;flex-wrap:wrap" });
    var body = el("div", { style: "padding:.7em 1.1em 1em;overflow:auto" });
    if (reps.length > 1) card.appendChild(tabs);
    card.appendChild(body);

    function rowsFor(d) {
      var tot =
        d.observed_total_reads ||
        (d.breakdown || []).reduce(function (s, r) {
          return s + (+r[2] || 0);
        }, 0);
      return (d.breakdown || []).map(function (r) {
        return {
          tid: String(r[0]),
          name: r[1],
          reads: +r[2] || 0,
          tass: +r[3] || 0,
          cat: r[4] || "",
          role: bdRole(r, d, group, cutoff),
          share: tot ? (+r[2] || 0) / tot : 0,
        };
      });
    }

    function draw() {
      var d = reps[cur];
      Array.prototype.forEach.call(tabs.children, function (b, i) {
        b.style.background = i === cur ? "#ede7f6" : "#fff";
        b.style.fontWeight = i === cur ? "700" : "600";
      });
      body.innerHTML = "";
      if (!d.breakdown) {
        body.appendChild(
          el("div", { style: "color:" + MUTED + ";font-size:.9em" }, [
            "This report was built before per-organism breakdowns were recorded. Re-run the report step to see it.",
          ]),
        );
        return;
      }
      var rows = rowsFor(d);
      var tot = rows.reduce(function (s, r) {
        return s + r.reads;
      }, 0);
      var byRole = {};
      rows.forEach(function (r) {
        var b = (byRole[r.role] = byRole[r.role] || { reads: 0, n: 0 });
        b.reads += r.reads;
        b.n += 1;
      });

      body.appendChild(
        el("div", { style: "font-size:.85em;color:#444;margin-bottom:.45em" }, [
          fmt(tot) +
            " " +
            unit +
            " aligned across " +
            rows.length +
            " organism" +
            (rows.length === 1 ? "" : "s") +
            " in " +
            d.id,
        ]),
      );
      // stacked proportion bar
      var bar = el("div", {
        style: "display:flex;height:22px;border-radius:5px;overflow:hidden;background:#f3f3f3;margin-bottom:.45em",
      });
      BD_ORDER.forEach(function (k) {
        var b = byRole[k];
        if (!b || !tot) return;
        var w = (b.reads / tot) * 100;
        bar.appendChild(
          el("div", {
            title: BD_ROLES[k][mode] + ": " + fmt(b.reads) + " " + unit + " (" + w.toFixed(1) + "%)",
            style: "width:" + w + "%;background:" + BD_ROLES[k].color + ";min-width:" + (w > 0 ? "2px" : "0"),
          }),
        );
      });
      body.appendChild(bar);
      var leg = el("div", { style: "display:flex;flex-wrap:wrap;gap:.35em 1.1em;font-size:.8em;margin-bottom:.8em" });
      BD_ORDER.forEach(function (k) {
        var b = byRole[k];
        if (!b) return;
        leg.appendChild(
          el("span", { style: "display:inline-flex;align-items:center;gap:.35em" }, [
            el("span", {
              style: "width:10px;height:10px;border-radius:2px;display:inline-block;background:" + BD_ROLES[k].color,
            }),
            BD_ROLES[k][mode] +
              " — " +
              fmt(b.reads) +
              " (" +
              pct(tot ? b.reads / tot : 0, 1) +
              ", " +
              b.n +
              " org" +
              (b.n === 1 ? "" : "s") +
              ")",
          ]),
        );
      });
      body.appendChild(leg);

      // table
      var h =
        '<table style="border-collapse:collapse;width:100%;font-size:.82em"><thead><tr>' +
        ["Role", "Organism", "Taxid / key", unit + " aligned", "% of aligned", "TASS", "Called", "Category"]
          .map(function (c, i) {
            return (
              '<th style="text-align:' +
              (i >= 3 && i <= 5 ? "right" : "left") +
              ';padding:.35em .5em;border-bottom:2px solid #e6e1f5;color:#555;white-space:nowrap">' +
              esc(c) +
              "</th>"
            );
          })
          .join("") +
        "</tr></thead><tbody>";
      rows.forEach(function (r) {
        var R = BD_ROLES[r.role];
        h +=
          '<tr style="border-bottom:1px solid #f0edf7">' +
          '<td style="padding:.3em .5em;white-space:nowrap"><span style="display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:.4em;background:' +
          R.color +
          '"></span>' +
          esc(R[mode]) +
          "</td>" +
          '<td style="padding:.3em .5em">' +
          esc(r.name) +
          "</td>" +
          '<td style="padding:.3em .5em;color:' +
          MUTED +
          '">' +
          esc(r.tid) +
          "</td>" +
          '<td style="padding:.3em .5em;text-align:right;font-variant-numeric:tabular-nums">' +
          fmt(r.reads) +
          "</td>" +
          '<td style="padding:.3em .5em;text-align:right;font-variant-numeric:tabular-nums">' +
          pct(r.share, 2) +
          "</td>" +
          '<td style="padding:.3em .5em;text-align:right;font-variant-numeric:tabular-nums">' +
          r.tass.toFixed(1) +
          "</td>" +
          '<td style="padding:.3em .5em">' +
          (r.tass >= cutoff ? "yes" : "no") +
          "</td>" +
          '<td style="padding:.3em .5em;color:' +
          MUTED +
          '">' +
          esc(r.cat) +
          "</td></tr>";
      });
      if (!rows.length) {
        h +=
          '<tr><td colspan="8" style="padding:.6em .5em;color:' +
          MUTED +
          '">Nothing aligned in this dataset.</td></tr>';
      }
      body.insertAdjacentHTML("beforeend", h + "</tbody></table>");
      if (isSpike(group) && !d.is_control) {
        body.appendChild(
          el("div", { style: "font-size:.75em;color:" + MUTED + ";margin-top:.6em" }, [
            "Background = organisms also seen in the level-0 blank (the matrix); they are not counted as false positives. " +
              "Reads are " +
              unit +
              " at the report's comparison level, so they can differ slightly from the strain rows elsewhere.",
          ]),
        );
      }
    }

    reps.forEach(function (d, i) {
      var b = el("button", { type: "button", class: "insil-exp-btn" }, ["replicate " + (d.replicate || i + 1)]);
      b.addEventListener("click", function () {
        cur = i;
        draw();
      });
      tabs.appendChild(b);
    });
    dlBtn.addEventListener("click", function () {
      var out = [
        [
          "dataset",
          "replicate",
          "role",
          "organism",
          "taxid",
          unit + "_aligned",
          "share_of_aligned",
          "tass",
          "called",
          "category",
          "cutoff",
        ],
      ];
      reps.forEach(function (d) {
        rowsFor(d).forEach(function (r) {
          out.push([
            d.id,
            d.replicate,
            BD_ROLES[r.role][mode],
            r.name,
            r.tid,
            r.reads,
            r.share.toFixed(6),
            r.tass,
            r.tass >= cutoff ? "yes" : "no",
            r.cat,
            cutoff,
          ]);
        });
      });
      dl(toDelim(out, "\t"), group.parent + "_c" + count + "_read_breakdown.tsv", "text/tab-separated-values");
    });

    draw();
    document.body.appendChild(back);
    x.focus();
  }

  function renderGroupCharts(group) {
    var agg = aggByCount(group);
    if (!agg.length) return null;
    var wrap = el("div", { style: "margin:.2em 0 1.1em" });
    wrap.appendChild(
      el("div", { style: "font-weight:600;color:#333;margin:.2em 0 .5em;font-size:.95em" }, [
        isSpike(group) ? "Run metrics across the spike-in series" : "Run metrics across the dilution series",
      ]),
    );
    var grid = el("div", {
      style: "display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:.8em",
    });
    grid.appendChild(metricChart(agg, group));
    grid.appendChild(compositionChart(agg, group));
    grid.appendChild(recoveryChart(agg, group));
    grid.addEventListener("click", function (e) {
      var t = e.target && e.target.closest ? e.target.closest(".insil-click") : null;
      if (t) openBreakdown(group, t.getAttribute("data-count"));
    });
    wrap.appendChild(grid);
    return wrap;
  }

  // ── detection cutoff ──────────────────────────────────────────────────────
  // The cutoff baked in at build time is best_cutoffs.subkey.best_threshold — the
  // recommendation derived from historical sample-type data, NOT --min_conf. A
  // spike-in run can do better than that: its own LoD curves say where the score
  // separates spike from matrix. INSIL_CUTOFF lets the reader move the cutoff and
  // watch every LoD move with it.
  var INSIL_CUTOFF = null; // null = use the cutoff the report was built with

  function runCutoff(suite) {
    return +((suite || {}).params || {}).detection_threshold || 0;
  }

  function effCutoff(suite) {
    return INSIL_CUTOFF == null ? runCutoff(suite) : INSIL_CUTOFF;
  }

  // Recompute detection and the limit of detection at an arbitrary cutoff, from the
  // per-replicate TASS values the payload carries. Detected = the majority of
  // replicates clear the cutoff, which is the same rule the build used.
  function applyCutoff(o, cutoff) {
    if (!o || !o.series || !o.series.length) return o;
    var lod = null;
    var blankCalled = false;
    var series = o.series.map(function (p) {
      var reps = p.tass_reps && p.tass_reps.length ? p.tass_reps : [p.tass];
      var hits = 0;
      reps.forEach(function (t) {
        if (+t >= cutoff) hits++;
      });
      var rate = reps.length ? hits / reps.length : 0;
      var det = rate >= 0.5;
      // Level 0 is the blank — nothing was spiked into it, so it is NOT a spike
      // level and can never be the limit of detection. Being called there is the
      // opposite of a detection: it means the cutoff cannot separate this organism
      // from the matrix, which is worth saying out loud.
      if (p.count === 0) {
        if (det) blankCalled = true;
      } else if (det && lod === null) {
        lod = p.count;
      }
      var q = {};
      Object.keys(p).forEach(function (k) {
        q[k] = p[k];
      });
      q.detection_rate = Math.round(rate * 1000) / 1000;
      q.detected = det;
      return q;
    });
    var out = {};
    Object.keys(o).forEach(function (k) {
      out[k] = o[k];
    });
    out.series = series;
    out.lod_count = lod;
    out.blank_called = blankCalled;
    return out;
  }

  // Small F1-vs-cutoff curve with the three operating points marked.
  function cutoffCurveChart(rec, suite) {
    var curve = (rec && rec.curve) || [];
    if (!curve.length) return "";
    var f = axisFrame(1, ["0", "100"], {
      plotH: 96,
      minInner: 260,
      yLabels: ["0%", "50%", "100%"],
      yTitle: true,
      xTitle: true,
    });
    var X = function (t) {
      return f.padL + (t / 100) * f.innerW;
    };
    var Y = function (v) {
      return f.yb - Math.max(0, Math.min(1, v)) * f.plotH;
    };
    var s = svgOpen(f);
    s += yAxis(
      f,
      [0, 0.5, 1].map(function (v) {
        return { v: v, p: v };
      }),
      function (v) {
        return (v * 100).toFixed(0) + "%";
      },
      "F1",
    );
    [0, 25, 50, 75, 100].forEach(function (t) {
      s +=
        '<text x="' +
        X(t).toFixed(1) +
        '" y="' +
        (f.yb + 13) +
        '" text-anchor="middle" font-size="9" fill="#666">' +
        t +
        "</text>";
    });
    s +=
      '<text x="' +
      (f.padL + f.innerW / 2) +
      '" y="' +
      (f.yb + 26) +
      '" text-anchor="middle" font-size="8.5" fill="#999">TASS cutoff</text>';
    s +=
      '<polyline fill="none" stroke="' +
      ACCENT +
      '" stroke-width="1.8" points="' +
      curve
        .map(function (r) {
          return X(r.threshold).toFixed(1) + "," + Y(r.f1).toFixed(1);
        })
        .join(" ") +
      '"/>';
    function rule(t, color, label) {
      if (t == null) return "";
      return (
        '<line x1="' +
        X(t).toFixed(1) +
        '" y1="' +
        f.padT +
        '" x2="' +
        X(t).toFixed(1) +
        '" y2="' +
        f.yb +
        '" stroke="' +
        color +
        '" stroke-width="1.4" stroke-dasharray="3 3"/>' +
        '<text x="' +
        (X(t) + 3).toFixed(1) +
        '" y="' +
        (f.padT + 9) +
        '" font-size="8" fill="' +
        color +
        '">' +
        esc(label) +
        "</text>"
      );
    }
    s += rule(runCutoff(suite), MUTED, "run");
    s += rule(rec.threshold, GOOD, "best");
    if (INSIL_CUTOFF != null && INSIL_CUTOFF !== rec.threshold) s += rule(INSIL_CUTOFF, REALBLUE, "current");
    s += "</svg>";
    return s;
  }

  // The cutoff card: where the number came from, what the curves suggest, and a
  // slider that moves every LoD in the tab.
  function renderCutoffCard(suite, group) {
    var rec = group.recommended_cutoff;
    var card = el("div", {
      class: "chart-wrap",
      style:
        "position:relative;border:1px solid #e6e1f5;border-radius:8px;padding:.7em .8em;background:#faf9ff;margin:.4em 0 1em",
    });
    card.appendChild(
      el("div", { class: "chart-title", style: "font-size:.9em;font-weight:600;color:#333" }, ["Detection cutoff"]),
    );

    var grid = el("div", {
      style: "display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:.8em;align-items:start",
    });

    var left = el("div", {});
    var cur = effCutoff(suite);
    var lab = el("div", { style: "font-size:.82em;color:#333;margin-bottom:.3em" });
    lab.innerHTML =
      'In force: <b id="insil-cutoff-val" style="color:' +
      ACCENT +
      '">' +
      cur.toFixed(1) +
      "</b> TASS" +
      (INSIL_CUTOFF == null ? " <span style='color:" + MUTED + "'>(as built)</span>" : "");
    left.appendChild(lab);
    var slider = el("input", {
      type: "range",
      min: "0",
      max: "100",
      step: "0.5",
      value: String(cur),
      style: "width:100%",
    });
    slider.addEventListener("input", function () {
      INSIL_CUTOFF = +slider.value;
      var v = document.getElementById("insil-cutoff-val");
      if (v) v.textContent = INSIL_CUTOFF.toFixed(1);
    });
    slider.addEventListener("change", function () {
      INSIL_CUTOFF = +slider.value;
      window.drawInsilico();
    });
    left.appendChild(slider);
    var btns = el("div", { style: "display:flex;gap:.4em;margin-top:.4em;flex-wrap:wrap" });
    function mkBtn(label, title, fn) {
      var b = el("button", { type: "button", class: "insil-exp-btn", title: title }, [label]);
      b.addEventListener("click", fn);
      return b;
    }
    btns.appendChild(
      mkBtn(
        "Reset to run cutoff",
        "The cutoff the report was built with (best_cutoffs.subkey.best_threshold)",
        function () {
          INSIL_CUTOFF = null;
          window.drawInsilico();
        },
      ),
    );
    if (rec) {
      btns.appendChild(
        mkBtn(
          "Use recommended (" + rec.threshold.toFixed(1) + ")",
          "The cutoff these LoD curves score best at",
          function () {
            INSIL_CUTOFF = rec.threshold;
            window.drawInsilico();
          },
        ),
      );
    }
    left.appendChild(btns);
    left.appendChild(
      el("div", { style: "font-size:.72em;color:" + MUTED + ";margin-top:.4em" }, [
        "Moving this recomputes every organism's detection and limit of detection from the " +
          "per-replicate TASS values. The dataset table and the three run-metric charts above are " +
          "fixed at the build cutoff.",
      ]),
    );
    grid.appendChild(left);

    var right = el("div", {});
    if (rec) {
      right.appendChild(
        el("div", {
          style: "font-size:.82em;color:#333;margin-bottom:.2em",
          html:
            "Recommended by the LoD curves: <b style='color:" +
            GOOD +
            "'>" +
            rec.threshold.toFixed(1) +
            "</b>" +
            (group._pipe_recommended !== undefined
              ? " <span style='color:" +
                MUTED +
                ";font-size:.9em'>(pipeline scores: " +
                (group._pipe_recommended ? group._pipe_recommended.threshold.toFixed(1) : "none") +
                ")</span>"
              : "") +
            " &nbsp;<span style='color:" +
            MUTED +
            ";font-size:.9em'>F1 " +
            rec.f1.toFixed(2) +
            " · P " +
            rec.precision.toFixed(2) +
            " · R " +
            rec.recall.toFixed(2) +
            " · TP " +
            rec.tp +
            " / FP " +
            rec.fp +
            " / FN " +
            rec.fn +
            "</span>",
        }),
      );
      right.appendChild(el("div", { class: "insil-scroll", html: cutoffCurveChart(rec, suite) }));
      right.appendChild(
        el("div", { style: "font-size:.72em;color:" + MUTED + ";margin-top:.2em" }, [
          "Spiked organism called where it was spiked = TP; missed = FN; called in the level-0 " +
            "blank, or a call that is neither spiked nor matrix = FP. Ties resolved to the middle of " +
            "the widest tied run" +
            (rec.plateau ? " (" + rec.plateau[0] + "–" + rec.plateau[1] + ")" : "") +
            ".",
        ]),
      );
    } else {
      right.appendChild(
        el("div", { style: "font-size:.8em;color:" + MUTED }, [
          "No recommendation: this needs a spike-in series with a level-0 background control.",
        ]),
      );
    }
    grid.appendChild(right);
    card.appendChild(grid);
    return card;
  }

  // ── taxonomic rollup ──────────────────────────────────────────────────────
  // The suite is built at ONE level (group.level — Species when available, else
  // Strain). Rolling up to Genus merges every organism sharing a genus into a
  // single series: reads add, TASS takes the strongest member (a genus is as
  // detectable as its best-supported member, not the sum of their scores), and
  // the genus counts as detected at a depth if any member was.
  var INSIL_ROLLUP = "native"; // "native" | "Genus"

  function rollupOrganisms(group) {
    var orgs = group.organisms || [];
    if (INSIL_ROLLUP !== "Genus") return orgs;
    var buckets = {};
    orgs.forEach(function (o) {
      var g = String(o.genus || "").trim();
      // An organism with no genus label stays on its own rather than being
      // silently merged into an "Unknown" bucket with unrelated taxa.
      var key = g ? "g:" + g.toLowerCase() : "t:" + o.taxid;
      if (!buckets[key]) buckets[key] = { genus: g, members: [] };
      buckets[key].members.push(o);
    });
    var out = Object.keys(buckets).map(function (k) {
      var b = buckets[k];
      var ms = b.members;
      if (ms.length === 1 && b.genus) {
        // Single member: keep its real numbers, just relabel to the genus.
        var only = ms[0];
        return {
          taxid: only.taxid,
          name: b.genus,
          category: only.category,
          expected_fraction: only.expected_fraction,
          lod_count: only.lod_count,
          series: only.series,
          rolled: true,
          n_members: 1,
          members: [only.name],
          member_taxids: [only.taxid],
        };
      }
      if (!b.genus) return ms[0];
      // Union the count axis (all members share it, but be defensive).
      var counts = {};
      ms.forEach(function (o) {
        (o.series || []).forEach(function (p) {
          counts[p.count] = 1;
        });
      });
      var cs = Object.keys(counts)
        .map(Number)
        .sort(function (a, b2) {
          return a - b2;
        });
      var lod = null;
      var series = cs.map(function (c) {
        var exp = 0,
          obsr = 0,
          tass = 0,
          dr = 0,
          det = false,
          nreps = 1;
        ms.forEach(function (o) {
          var p = (o.series || []).find(function (q) {
            return q.count === c;
          });
          if (!p) return;
          exp += +p.expected_reads || 0;
          obsr += +p.observed_reads || 0;
          tass = Math.max(tass, +p.tass || 0);
          dr = Math.max(dr, +p.detection_rate || 0);
          det = det || !!p.detected;
          nreps = Math.max(nreps, +p.n_reps || 1);
        });
        if (det && lod === null) lod = c;
        return {
          count: c,
          expected_reads: Math.round(exp * 10) / 10,
          observed_reads: Math.round(obsr * 10) / 10,
          tass: Math.round(tass * 100) / 100,
          detection_rate: Math.round(dr * 1000) / 1000,
          detected: det,
          n_reps: nreps,
        };
      });
      var cats = {};
      ms.forEach(function (o) {
        cats[canonMicrobialCategory(o.category)] = 1;
      });
      var catKeys = Object.keys(cats);
      return {
        taxid: ms
          .map(function (o) {
            return o.taxid;
          })
          .join("+"),
        name: b.genus,
        category: catKeys.length === 1 ? catKeys[0] : catKeys.join(" / "),
        expected_fraction: ms.reduce(function (a, o) {
          return a + (+o.expected_fraction || 0);
        }, 0),
        lod_count: lod,
        series: series,
        rolled: true,
        n_members: ms.length,
        members: ms.map(function (o) {
          return o.name;
        }),
        member_taxids: ms.map(function (o) {
          return o.taxid;
        }),
      };
    });
    out.sort(function (a, b) {
      return (b.expected_fraction || 0) - (a.expected_fraction || 0);
    });
    return out;
  }

  // ── per-organism dilution chart ───────────────────────────────────────────
  // Expected (outline) vs observed (filled) bars over the count series, with a
  // separate detection strip below the baseline and x labels below that. Band
  // width is derived from the widest label, so marks and axis never collide.
  function organismChart(o, group) {
    var series = o.series || [];
    var unit = group.read_unit || "reads"; // spike level / LoD unit
    var ounit = obsUnitOf(group); // observed / expected / baseline unit
    var labels = series.map(function (s) {
      return kfmt(s.count);
    });
    var maxV = 1;
    series.forEach(function (s) {
      maxV = Math.max(maxV, s.expected_reads, s.observed_reads);
    });
    var ticks = [0, 0.25, 1].map(function (p) {
      return { v: maxV * p, p: Math.sqrt(p) };
    });
    var f = axisFrame(series.length, labels, {
      plotH: 92,
      padR: 10,
      padT: 10,
      extraB: 18, // detection strip
      minBand: 46,
      minInner: 170,
      yLabels: ticks.map(function (t) {
        return kfmt(t.v);
      }),
      yTitle: true,
      xTitle: true,
    });
    // sqrt scale keeps small dilutions visible next to large ones
    var sc = function (v) {
      return (Math.sqrt(Math.max(0, v)) / Math.sqrt(maxV)) * f.plotH;
    };
    var s = svgOpen(f);
    s += yAxis(
      f,
      ticks,
      function (v) {
        return kfmt(v);
      },
      ounit + " (√)",
    );
    var dotY = f.yb + f.extraB / 2 + 1;
    var bw = Math.min(16, f.band * 0.3);

    series.forEach(function (pt, i) {
      var c = cx(f, i);
      var eh = sc(pt.expected_reads);
      var oh = sc(pt.observed_reads);
      // expected (outline)
      s +=
        '<rect x="' +
        (c - bw - 1).toFixed(1) +
        '" y="' +
        (f.yb - eh).toFixed(1) +
        '" width="' +
        bw.toFixed(1) +
        '" height="' +
        eh.toFixed(1) +
        '" fill="none" stroke="' +
        ACCENT +
        '" stroke-width="1.2" rx="1"/>';
      // observed (filled, coloured by detection)
      s +=
        '<rect x="' +
        (c + 1).toFixed(1) +
        '" y="' +
        (f.yb - oh).toFixed(1) +
        '" width="' +
        bw.toFixed(1) +
        '" height="' +
        oh.toFixed(1) +
        '" fill="' +
        (pt.detected ? GOOD : BAD) +
        '" opacity=".85" rx="1"/>';
      // detection strip (partial detection across replicates -> amber)
      var dr = pt.detection_rate;
      var dotFill = dr >= 1 ? GOOD : dr > 0 ? WARN : "#e4e4e4";
      var dotStroke = dr > 0 ? (dr >= 1 ? GOOD : WARN) : "#c4c4c4";
      s +=
        '<circle cx="' +
        c.toFixed(1) +
        '" cy="' +
        dotY.toFixed(1) +
        '" r="4" fill="' +
        dotFill +
        '" stroke="' +
        dotStroke +
        '" stroke-width="1"/>';
      // LoD marker
      if (o.lod_count != null && pt.count === o.lod_count) {
        s +=
          '<line x1="' +
          c.toFixed(1) +
          '" y1="' +
          f.padT +
          '" x2="' +
          c.toFixed(1) +
          '" y2="' +
          f.yb +
          '" stroke="' +
          ACCENT +
          '" stroke-width="1" stroke-dasharray="3 3" opacity=".55"/>';
      }
    });

    // hit-areas on top
    var oBase = seriesBaseline(series, group);
    // Matrix level for this organism: an unlabelled dashed guide at the level-0
    // observed count, so the part of each observed bar the background already
    // carried is visible next to the spike (the value is in the tooltip).
    if (oBase > 0) {
      var _by = f.yb - sc(oBase);
      s +=
        '<line x1="' +
        f.padL +
        '" y1="' +
        _by.toFixed(1) +
        '" x2="' +
        (f.padL + f.band * series.length).toFixed(1) +
        '" y2="' +
        _by.toFixed(1) +
        '" stroke="' +
        MUTED +
        '" stroke-width="1" stroke-dasharray="2 3"/>';
    }
    series.forEach(function (pt, i) {
      var rec = spikeRecovery(pt.observed_reads, oBase, pt.expected_reads);
      var lfc = log2fc(Math.max(0, pt.observed_reads - oBase), pt.expected_reads);
      var tip = tipBody(o.name, "taxid " + o.taxid + " · " + kfmt(pt.count) + " " + unit + " target", [
        ["Expected (spiked)", fmt(pt.expected_reads) + " " + ounit],
        ["Observed", fmt(pt.observed_reads) + " " + ounit],
        isSpike(group) ? ["Level-0 background", fmt(oBase) + " " + ounit] : null,
        isSpike(group) && pt.count > 0
          ? ["Added over background", fmt(Math.round((pt.observed_reads - oBase) * 10) / 10) + " " + ounit]
          : null,
        [isSpike(group) ? "Spike recovery" : "Recovery", rec == null ? "—" : pct(rec)],
        ["log2 fold change", lfc == null ? "—" : (lfc > 0 ? "+" : "") + lfc.toFixed(2)],
        ["TASS (mean)", String(pt.tass)],
        ["Detection rate", pct(pt.detection_rate, 0) + " of " + pt.n_reps + " rep" + (pt.n_reps === 1 ? "" : "s")],
        ["Called detected", pt.detected ? "yes" : "no"],
        ["Expected share of pool", pct(o.expected_fraction)],
        ["Limit of detection", o.lod_count == null ? "not reached" : kfmt(o.lod_count) + " " + unit],
      ]);
      s +=
        '<rect class="insil-band" x="' +
        (f.padL + f.band * i).toFixed(1) +
        '" y="' +
        f.padT +
        '" width="' +
        f.band.toFixed(1) +
        '" height="' +
        (f.plotH + f.extraB) +
        '"' +
        tipAttr(tip) +
        "/>";
    });

    s += xLabels(f, labels, xTitleFor(group));
    s += "</svg>";
    return s;
  }

  function renderOrganisms(group, suite) {
    // Resolved up front: the legend below references it before the organism list
    // is built, and `var` hoists the declaration without the value.
    var _cut = effCutoff(suite);
    var wrap = el("div", { style: "margin-top:.3em" });
    var nativeLevel = group.level || "Strain";
    var head = el("div", {
      style:
        "display:flex;flex-wrap:wrap;align-items:baseline;justify-content:space-between;gap:.6em;margin:.2em 0 .5em",
    });
    head.appendChild(
      el("div", { style: "font-weight:600;color:#333;font-size:.95em" }, [
        isSpike(group)
          ? "Per-organism spike-in series — expected vs recovered (limit of detection)"
          : "Per-organism dilution series — expected vs observed (limit of detection)",
      ]),
    );
    // Rollup control: the series is built at one level; Genus merges members.
    var ctl = el("div", { style: "display:flex;align-items:center;gap:.4em;font-size:.8em;color:" + MUTED });
    ctl.appendChild(el("span", {}, ["Level:"]));
    [
      [nativeLevel, "native"],
      ["Genus", "Genus"],
    ].forEach(function (o) {
      var on = INSIL_ROLLUP === o[1];
      var b = el(
        "button",
        {
          type: "button",
          style:
            "border:1px solid " +
            (on ? ACCENT : "#ddd") +
            ";background:" +
            (on ? ACCENT : "#fff") +
            ";color:" +
            (on ? "#fff" : "#555") +
            ";border-radius:6px;padding:.2em .6em;font-size:.95em;" +
            "font-weight:600;cursor:pointer",
          title:
            o[1] === "Genus"
              ? "Merge members of the same genus into one series (reads add, TASS takes the strongest member)"
              : "The level the series was simulated and scored at",
        },
        [o[0]],
      );
      b.addEventListener("click", function () {
        INSIL_ROLLUP = o[1];
        window.drawInsilico();
      });
      ctl.appendChild(b);
    });
    head.appendChild(ctl);
    wrap.appendChild(head);
    wrap.appendChild(
      el("div", {
        style: "font-size:.76em;color:" + MUTED + ";margin-bottom:.6em",
        html:
          '<span style="border:1.2px solid ' +
          ACCENT +
          ';padding:0 6px;border-radius:2px;margin-right:4px">&nbsp;</span>expected &nbsp;&nbsp;' +
          '<span style="background:' +
          GOOD +
          ';color:#fff;padding:0 6px;border-radius:2px;margin-right:4px">obs</span>detected &nbsp;&nbsp;' +
          '<span style="background:' +
          BAD +
          ';color:#fff;padding:0 6px;border-radius:2px;margin-right:4px">obs</span>below threshold &nbsp;&nbsp;' +
          '<span style="display:inline-block;width:9px;height:9px;border-radius:50%;background:' +
          WARN +
          ';margin-right:4px"></span>detected in some replicates &nbsp;&nbsp;' +
          '<span style="color:' +
          ACCENT +
          '">┆</span> limit of detection &nbsp;&nbsp;' +
          '<span style="opacity:.8">hover any ' +
          (isSpike(group) ? "spike level" : "depth") +
          " for full statistics</span>" +
          ' &nbsp;&nbsp;<span style="color:' +
          ACCENT +
          '">detection at TASS &ge; ' +
          _cut.toFixed(1) +
          (INSIL_CUTOFF == null ? "" : " (adjusted)") +
          "</span>",
      }),
    );

    // Apply the live cutoff before anything is drawn, so detection dots, LoD badges
    // and the per-organism charts all move together with the slider.
    var orgs = rollupOrganisms(group).map(function (o) {
      return applyCutoff(o, _cut);
    });
    if (!orgs.length) {
      wrap.appendChild(el("div", { style: "color:" + MUTED }, ["No simulated organisms recovered."]));
      return wrap;
    }
    if (INSIL_ROLLUP === "Genus") {
      wrap.appendChild(
        el("div", { style: "font-size:.76em;color:" + MUTED + ";margin:-.3em 0 .6em" }, [
          "Rolled up from " +
            nativeLevel +
            " to Genus: reads and expected share add across members; " +
            "TASS is the strongest member; the genus counts as detected wherever any member was.",
        ]),
      );
    }
    var grid = el("div", {
      style: "display:grid;grid-template-columns:repeat(auto-fill,minmax(330px,1fr));gap:.9em",
    });
    orgs.forEach(function (o) {
      var card = el("div", {
        class: "chart-wrap",
        style: "position:relative;border:1px solid #eee;border-radius:8px;padding:.6em .7em;background:#fff",
      });
      var head = el("div", {
        class: "chart-title",
        style: "display:flex;justify-content:space-between;align-items:baseline;gap:.5em",
      });
      head.appendChild(el("span", { style: "font-weight:600;color:#222" }, [o.name]));
      var lodTxt =
        o.lod_count == null
          ? "not detected"
          : "LoD " + kfmt(o.lod_count) + " " + (group.read_unit === "read pairs" ? "pr" : "rd");
      head.appendChild(pill(lodTxt, o.lod_count == null ? BAD : ACCENT));
      if (o.blank_called) {
        // Called in the level-0 blank: at this cutoff the score cannot tell this
        // organism's spike from the background, so the LoD beside it is optimistic.
        head.appendChild(pill("in blank", BAD));
      }
      card.appendChild(head);
      var sub =
        (o.rolled && o.n_members > 1
          ? "Genus · " + o.n_members + " members"
          : (o.rolled ? "Genus" : nativeLevel) + " · taxid " + o.taxid) +
        " · " +
        o.category +
        (isSpike(group)
          ? " · spiked " +
            kfmt(o.series && o.series.length ? o.series[0].expected_reads : 0) +
            "–" +
            kfmt(o.series && o.series.length ? o.series[o.series.length - 1].expected_reads : 0) +
            " " +
            (group.read_unit || "reads")
          : " · expected " + (o.expected_fraction * 100).toFixed(1) + "% of pool");
      var subEl = el("div", { style: "font-size:.75em;color:" + MUTED + ";margin:1px 0 4px" }, [sub]);
      if (o.rolled && o.n_members > 1) {
        subEl.setAttribute("style", subEl.getAttribute("style") + ";cursor:help");
        subEl.setAttribute(
          "data-tt",
          encodeURIComponent(
            tipBody(
              o.name,
              "rolled up from " + o.n_members + " " + nativeLevel.toLowerCase() + "-level series",
              o.members.map(function (m, i) {
                return [m, "taxid " + o.member_taxids[i]];
              }),
            ),
          ),
        );
      }
      card.appendChild(subEl);
      card.appendChild(el("div", { class: "insil-scroll", html: organismChart(o, group) }));
      grid.appendChild(card);
    });
    wrap.appendChild(grid);
    return wrap;
  }

  // ── the real samples, against this background ─────────────────────────────
  // A spike-in run analyses the background and its spiked copies. The samples the
  // run is actually about were, until now, absent from this tab entirely — which
  // made the background a control with nothing to control.
  function isDatasetId(id) {
    return /_ss_(consistent|randomized)_c\d+_r\d+$/.test(String(id || ""));
  }

  function realSamples(group) {
    if (typeof DATA === "undefined" || !DATA || !DATA.length) return [];
    var bg = String(group.background_name || group.parent || "");
    // Compare at the level the suite was built at (the matrix profile is keyed
    // by that level's taxids). Mixing in Strain/Genus rows made every rollup
    // row of a matrix organism count as "unique to sample", and let a sample's
    // spiked-organism lookup land on whichever level's row came first.
    var lvl = group.level || "";
    var hasLvl =
      !!lvl &&
      DATA.some(function (r) {
        return r["Level"] === lvl;
      });
    var by = {};
    DATA.forEach(function (r) {
      var sn = r["Specimen ID"];
      if (!sn || isDatasetId(sn)) return;
      if (sn === bg) return; // the background itself is not a sample under test
      if (hasLvl && r["Level"] !== lvl) return;
      if (!by[sn]) by[sn] = [];
      by[sn].push(r);
    });
    return Object.keys(by)
      .sort()
      .map(function (sn) {
        return { sample: sn, rows: by[sn] };
      });
  }

  function renderSamplePanels(group, suite) {
    if (!isSpike(group)) return null;
    var samples = realSamples(group);
    var profile = group.background_profile || [];
    if (!samples.length && !profile.length) return null;

    var cutoff = effCutoff(suite);
    var matrix = {};
    profile.forEach(function (r) {
      matrix[String(r.taxid)] = r;
    });
    var spikedByTid = {};
    (group.organisms || []).forEach(function (o) {
      applyCutoff(o, cutoff).series && (spikedByTid[String(o.taxid)] = applyCutoff(o, cutoff));
    });

    var wrap = el("div", { style: "margin-top:1em" });
    wrap.appendChild(
      el("div", { style: "font-weight:600;color:#333;margin:.2em 0 .5em;font-size:.95em" }, [
        "Real samples vs this background",
      ]),
    );

    // (a) the matrix itself
    var box = el("div", { style: "position:relative;overflow-x:auto;margin-bottom:.9em" });
    var t = el("table", { style: "border-collapse:collapse;width:100%;font-size:.84em;min-width:520px" });
    var unit = group.read_unit || "reads";
    var heads = [
      "Sample",
      "Organisms called",
      "Also in background (matrix)",
      "Unique to sample",
      "Spiked organisms seen",
    ];
    var thead = el("thead"),
      hr = el("tr");
    heads.forEach(function (h) {
      hr.appendChild(
        el(
          "th",
          {
            style:
              "text-align:left;padding:.4em .6em;border-bottom:2px solid " + ACCENT + ";white-space:nowrap;color:#333",
          },
          [h],
        ),
      );
    });
    thead.appendChild(hr);
    t.appendChild(thead);
    var tb = el("tbody");
    if (!samples.length) {
      tb.appendChild(
        el("tr", {}, [
          el("td", { colspan: String(heads.length), style: "padding:.5em .6em;color:" + MUTED }, [
            "No non-background samples in this report.",
          ]),
        ]),
      );
    }
    samples.forEach(function (s2, i) {
      var called = s2.rows.filter(function (r) {
        return (+r["TASS Score"] || 0) >= cutoff;
      });
      var tids = {};
      called.forEach(function (r) {
        tids[String(r["Taxonomic ID #"])] = r;
      });
      var keys = Object.keys(tids);
      var shared = keys.filter(function (k) {
        return matrix[k];
      });
      var uniq = keys.filter(function (k) {
        return !matrix[k];
      });
      var spikedSeen = keys.filter(function (k) {
        return spikedByTid[k];
      });
      var tr = el("tr", { class: "insil-row", style: i % 2 ? "background:#faf9ff" : "" });
      tr.setAttribute(
        "data-tt",
        encodeURIComponent(
          tipBody(s2.sample, "at cutoff " + cutoff.toFixed(1) + " · matrix = the level-0 background control", [
            ["Organisms called", String(keys.length)],
            ["Shared with matrix", String(shared.length)],
            ["Unique to this sample", String(uniq.length)],
            [
              "Spiked organisms present",
              spikedSeen.length
                ? spikedSeen
                    .map(function (k) {
                      return spikedByTid[k].name;
                    })
                    .join(", ")
                : "none",
            ],
          ]),
        ),
      );
      [
        s2.sample,
        String(keys.length),
        String(shared.length),
        String(uniq.length),
        spikedSeen.length
          ? spikedSeen
              .map(function (k) {
                return spikedByTid[k].name;
              })
              .join(", ")
          : "—",
      ].forEach(function (c) {
        tr.appendChild(el("td", { style: "padding:.35em .6em;border-bottom:1px solid #eee;white-space:nowrap" }, [c]));
      });
      tb.appendChild(tr);
    });
    t.appendChild(tb);
    box.appendChild(t);
    wrap.appendChild(box);

    // (b) every spiked organism, per sample, against the LoD
    var spikedList = Object.keys(spikedByTid);
    if (samples.length && spikedList.length) {
      wrap.appendChild(
        el("div", { style: "font-weight:600;color:#333;margin:.2em 0 .4em;font-size:.9em" }, [
          "Spiked organisms in the real samples, against the limit of detection",
        ]),
      );
      var box2 = el("div", { style: "position:relative;overflow-x:auto" });
      var t2 = el("table", { style: "border-collapse:collapse;width:100%;font-size:.84em;min-width:600px" });
      var h2 = [
        "Sample",
        "Spiked organism",
        "Reads here (" + obsUnitOf(group) + ")",
        "TASS",
        "LoD (" + unit + " spiked)",
        "Verdict",
      ];
      var th2 = el("thead"),
        hr2 = el("tr");
      h2.forEach(function (h) {
        hr2.appendChild(
          el(
            "th",
            {
              style:
                "text-align:left;padding:.4em .6em;border-bottom:2px solid " +
                ACCENT +
                ";white-space:nowrap;color:#333",
            },
            [h],
          ),
        );
      });
      th2.appendChild(hr2);
      t2.appendChild(th2);
      var tb2 = el("tbody"),
        n = 0;
      samples.forEach(function (s2) {
        // Same unit as the series' observed counts (reads for spike-in groups).
        var paired = obsUnitOf(group) === "read pairs";
        spikedList.forEach(function (tid) {
          var o = spikedByTid[tid];
          var row = s2.rows.find(function (r) {
            return String(r["Taxonomic ID #"]) === tid;
          });
          var reads = row ? Math.round((+row["# Reads Aligned"] || 0) / (paired ? 2 : 1)) : 0;
          var tass = row ? +row["TASS Score"] || 0 : 0;
          // Where the series says this many reads sits on the spike axis.
          var equiv = null,
            pts = (o.series || []).slice().sort(function (a, b) {
              return a.count - b.count;
            });
          for (var i = 0; i < pts.length - 1 && equiv === null; i++) {
            if (reads >= pts[i].observed_reads && reads <= pts[i + 1].observed_reads) {
              var dy = pts[i + 1].observed_reads - pts[i].observed_reads;
              var tt = dy ? (reads - pts[i].observed_reads) / dy : 0;
              equiv = pts[i].count + tt * (pts[i + 1].count - pts[i].count);
            }
          }
          if (equiv === null && pts.length) {
            var lo = pts[0],
              hi = pts[pts.length - 1];
            equiv =
              reads <= lo.observed_reads
                ? lo.observed_reads
                  ? lo.count * (reads / lo.observed_reads)
                  : 0
                : hi.observed_reads
                ? hi.count * (reads / hi.observed_reads)
                : 0;
          }
          var v, color;
          if (!row || reads <= 0) {
            v = "not detected";
            color = MUTED;
          } else if (o.lod_count == null) {
            v = "no LoD at this cutoff";
            color = WARN;
          } else if (tass < cutoff) {
            v = "below cutoff";
            color = BAD;
          } else if (equiv != null && equiv >= o.lod_count) {
            v = "above LoD" + (o.lod_count ? " (" + (equiv / o.lod_count).toFixed(1) + "×)" : "");
            color = GOOD;
          } else {
            v = "below LoD";
            color = BAD;
          }
          var tr = el("tr", { class: "insil-row", style: n % 2 ? "background:#faf9ff" : "" });
          n++;
          tr.setAttribute(
            "data-tt",
            encodeURIComponent(
              tipBody(o.name, s2.sample + " · cutoff " + cutoff.toFixed(1), [
                ["Reads here", fmt(reads) + " " + obsUnitOf(group)],
                ["TASS", tass ? tass.toFixed(1) : "—"],
                ["Equivalent spike level", equiv == null ? "—" : fmt(Math.round(equiv)) + " " + unit],
                [
                  "Limit of detection",
                  o.lod_count == null ? "not reached in the series" : fmt(o.lod_count) + " " + unit,
                ],
              ]),
            ),
          );
          [
            s2.sample,
            o.name,
            fmt(reads),
            tass ? tass.toFixed(1) : "—",
            o.lod_count == null ? "—" : fmt(o.lod_count),
          ].forEach(function (c) {
            tr.appendChild(
              el("td", { style: "padding:.35em .6em;border-bottom:1px solid #eee;white-space:nowrap" }, [c]),
            );
          });
          tr.appendChild(
            el(
              "td",
              {
                style:
                  "padding:.35em .6em;border-bottom:1px solid #eee;white-space:nowrap;font-weight:600;color:" + color,
              },
              [v],
            ),
          );
          tb2.appendChild(tr);
        });
      });
      t2.appendChild(tb2);
      box2.appendChild(t2);
      wrap.appendChild(box2);
    }

    // (c) the matrix contents
    if (profile.length) {
      var det = el("details", { style: "margin-top:.7em" });
      det.appendChild(
        el("summary", { style: "cursor:pointer;font-size:.85em;color:" + ACCENT + ";font-weight:600" }, [
          "Background matrix — " + profile.length + " organism(s) in the level-0 control",
        ]),
      );
      var box3 = el("div", { style: "position:relative;overflow-x:auto;margin-top:.4em" });
      var t3 = el("table", { style: "border-collapse:collapse;width:100%;font-size:.82em;min-width:420px" });
      t3.appendChild(
        el("thead", {
          html:
            "<tr>" +
            ["Organism", "Taxid", "Reads (" + obsUnitOf(group) + ")", "TASS"]
              .map(function (h) {
                return (
                  '<th style="text-align:left;padding:.35em .6em;border-bottom:2px solid ' +
                  ACCENT +
                  ';white-space:nowrap;color:#333">' +
                  esc(h) +
                  "</th>"
                );
              })
              .join("") +
            "</tr>",
        }),
      );
      var tb3 = el("tbody");
      profile.forEach(function (r, i) {
        tb3.appendChild(
          el("tr", {
            style: i % 2 ? "background:#faf9ff" : "",
            html: [r.name, r.taxid, fmt(r.reads), (+r.tass).toFixed(1)]
              .map(function (c) {
                return (
                  '<td style="padding:.3em .6em;border-bottom:1px solid #eee;white-space:nowrap">' +
                  esc(String(c)) +
                  "</td>"
                );
              })
              .join(""),
          }),
        );
      });
      t3.appendChild(tb3);
      box3.appendChild(t3);
      det.appendChild(box3);
      wrap.appendChild(det);
    }
    return wrap;
  }

  // ── group ─────────────────────────────────────────────────────────────────
  function renderGroup(group, suite) {
    INSIL_SUITE = suite;
    var box = el("div", {
      style: "border:1px solid #e6e1f5;border-radius:10px;padding:1em 1.1em;margin-bottom:1.2em;background:#fff",
    });
    var plat =
      group.platform === "iss"
        ? "InSilicoSeq (Illumina)"
        : group.platform === "nanosim"
        ? "NanoSim (ONT)"
        : group.platform === "background"
        ? "Natural background (real reads)"
        : group.platform;
    var isBg = group.platform === "background" || group.source === "background";
    var head = el("div", { style: "display:flex;flex-wrap:wrap;align-items:center;gap:.6em;margin-bottom:.4em" });
    head.appendChild(el("span", { style: "font-size:1.05em;font-weight:700;color:" + ACCENT }, [group.parent]));
    head.appendChild(pill(plat, isBg ? "#00695c" : "#5c6bc0"));
    head.appendChild(pill(group.mode, group.mode === "consistent" ? "#00897b" : "#8e24aa"));
    if (isSpike(group)) {
      head.appendChild(pill("spike-in series", "#ad1457"));
    }
    head.appendChild(
      el("span", { style: "font-size:.8em;color:" + MUTED }, [
        group.n_datasets +
          " datasets · " +
          (isSpike(group) ? "spike levels " : "counts ") +
          group.counts
            .map(function (c) {
              return kfmt(c);
            })
            .join(", ") +
          " " +
          (group.read_unit || "reads") +
          (isSpike(group) && group.background_reads
            ? " · fixed background " +
              kfmt(group.background_reads) +
              " " +
              (group.read_unit || "reads") +
              (group.background_name ? " (" + group.background_name + ")" : "")
            : ""),
      ]),
    );
    box.appendChild(head);
    box.appendChild(renderDatasetTable(group));
    var charts = renderGroupCharts(group);
    if (charts) box.appendChild(charts);
    if (isSpike(group)) box.appendChild(renderCutoffCard(suite, group));
    box.appendChild(renderOrganisms(group, suite));
    var panels = renderSamplePanels(group, suite);
    if (panels) box.appendChild(panels);
    attachTips(box);
    return box;
  }

  /* ── series picker ────────────────────────────────────────────────────────
     One group per parent sample, each with a dataset table, three charts, an
     organism panel and per-dataset panels. That is a screen and a half of
     content; at 20+ samples the tab became a scroll marathon where comparing
     two series meant paging past eighteen others.

     So the groups are chosen from a searchable dropdown instead of all being
     poured onto the page. The control is the shared ttMultiSelect used by the
     group legends and the Longitudinal organism picker, so it looks and behaves
     the way pickers do elsewhere in the report: one line high whatever the run
     size, type to filter, All / None, and more than one series can be ticked
     when two are worth seeing side by side.

     Selection lives here (not in the payload) and survives tab switches and
     redraws; it is re-validated against the current suite on every draw so a
     newly dropped dataset cannot leave a stale key selected.
  ─────────────────────────────────────────────────────────────────────────── */
  var INSIL_SEL = null; // Set of group keys, or null before the first draw

  // Parent alone is not unique: the same sample can have an ISS series and a
  // NanoSim one, and a consistent and a randomized run of each.
  // The key travels through a data-key attribute, so it must survive HTML
  // round-tripping — no control characters.
  var KEY_SEP = " :: ";
  function groupKey(g) {
    return [g.parent, g.platform, g.mode].join(KEY_SEP);
  }

  function groupLabel(g) {
    var plat =
      g.platform === "iss"
        ? "ISS"
        : g.platform === "nanosim"
        ? "NanoSim"
        : g.platform === "background"
        ? "background"
        : g.platform;
    // Only qualify the name when the parent alone would be ambiguous — with one
    // series per sample (the common case) the label stays just the sample id.
    return { name: String(g.parent), qualifier: plat + " · " + g.mode };
  }

  function needsQualifier(groups) {
    var seen = {};
    for (var i = 0; i < groups.length; i++) {
      var p = String(groups[i].parent);
      if (seen[p]) return true;
      seen[p] = 1;
    }
    return false;
  }

  // Default: show everything when there is little of it, otherwise the first
  // series only — the whole point at 20+ samples is not to render 20 groups.
  function defaultSelection(groups) {
    var keys = groups.map(groupKey);
    return new Set(groups.length <= 3 ? keys : keys.slice(0, 1));
  }

  function selectedGroups(suite) {
    var groups = (suite && suite.groups) || [];
    if (!groups.length) return [];
    var valid = new Set(groups.map(groupKey));
    if (INSIL_SEL) {
      // Drop keys that no longer exist (a different file was loaded). Going from
      // "some keys" to "none" means every selection was stale, so fall back to the
      // default — but an empty set the reader asked for (None) is left alone.
      var had = INSIL_SEL.size;
      INSIL_SEL = new Set(
        Array.from(INSIL_SEL).filter(function (k) {
          return valid.has(k);
        }),
      );
      if (had && !INSIL_SEL.size) INSIL_SEL = null;
    }
    if (!INSIL_SEL) INSIL_SEL = defaultSelection(groups);
    return groups.filter(function (g) {
      return INSIL_SEL.has(groupKey(g));
    });
  }

  function renderSelectedGroups(suite, groupsHost) {
    groupsHost.innerHTML = "";
    var sel = selectedGroups(suite);
    if (!sel.length) {
      groupsHost.appendChild(
        el("div", { style: "padding:1.6em;color:" + MUTED + ";font-size:.9em" }, [
          "No series selected — pick one from the dropdown above.",
        ]),
      );
      return;
    }
    sel.forEach(function (g) {
      groupsHost.appendChild(renderGroup(g, suite));
    });
  }

  // Native <select> fallback for the (unexpected) case where the shared
  // multi-select module is not on the page. Single-select, no search, but the
  // tab stays usable instead of dumping every group on the reader.
  function renderNativePicker(host, groups, suite, groupsHost) {
    var qualify = needsQualifier(groups);
    var sel = el("select", { class: "insil-pick-sel", "aria-label": "Series to show" });
    groups.forEach(function (g) {
      var l = groupLabel(g);
      var opt = document.createElement("option");
      opt.value = groupKey(g);
      opt.textContent = l.name + (qualify ? " (" + l.qualifier + ")" : "");
      opt.selected = INSIL_SEL && INSIL_SEL.has(groupKey(g));
      sel.appendChild(opt);
    });
    sel.addEventListener("change", function () {
      INSIL_SEL = new Set([sel.value]);
      renderSelectedGroups(suite, groupsHost);
    });
    host.appendChild(el("span", { class: "insil-pick-label" }, ["Series"]));
    host.appendChild(sel);
  }

  function renderPicker(suite, groupsHost) {
    var groups = (suite && suite.groups) || [];
    var host = document.getElementById("insilico-group-picker");
    if (!host) {
      host = el("div", { id: "insilico-group-picker", class: "insil-pick" });
      groupsHost.parentNode.insertBefore(host, groupsHost);
    }
    host.className = "insil-pick";
    host.innerHTML = "";
    // One series is not a choice — don't spend a control on it.
    if (groups.length < 2) {
      host.style.display = "none";
      return;
    }
    host.style.display = "";
    selectedGroups(suite); // initialise/validate INSIL_SEL before reading it

    if (!window.ttMultiSelect || typeof window.ttMultiSelect.render !== "function") {
      renderNativePicker(host, groups, suite, groupsHost);
      return;
    }

    var qualify = needsQualifier(groups);
    host.appendChild(el("span", { class: "insil-pick-label" }, ["Series"]));
    var msHost = el("div", { id: "insilico-series-ms" });
    host.appendChild(msHost);
    var note = el("span", { class: "insil-pick-note" }, [""]);
    host.appendChild(note);

    function paint() {
      var items = groups.map(function (g) {
        var l = groupLabel(g);
        return {
          key: groupKey(g),
          label: l.name + (qualify ? "  (" + l.qualifier + ")" : ""),
          title: l.name + " — " + l.qualifier + " · " + g.n_datasets + " datasets",
          count: g.n_datasets,
          checked: INSIL_SEL.has(groupKey(g)),
        };
      });
      window.ttMultiSelect.render(msHost, {
        key: "insilico-series",
        icon: "fa-flask",
        placeholder: "Search samples…",
        title: "Choose which in-silico series to show",
        summary: function (n, total) {
          return n === 1 ? String(Array.from(INSIL_SEL)[0]).split(KEY_SEP)[0] : n + " of " + total + " series";
        },
        items: items,
        onToggle: function (key, checked) {
          if (checked) INSIL_SEL.add(key);
          else INSIL_SEL.delete(key);
          paint();
          renderSelectedGroups(suite, groupsHost);
        },
        onAll: function () {
          INSIL_SEL = new Set(groups.map(groupKey));
          paint();
          renderSelectedGroups(suite, groupsHost);
        },
        onNone: function () {
          INSIL_SEL = new Set();
          paint();
          renderSelectedGroups(suite, groupsHost);
        },
      });
      note.textContent =
        INSIL_SEL.size === groups.length
          ? "showing every series"
          : INSIL_SEL.size + " of " + groups.length + " series shown";
    }
    paint();
  }

  // ── entry point ───────────────────────────────────────────────────────────
  // Shared with 46_insilico_compare.js so a Detections row can be matched
  // against a genus-rolled series with exactly the same maths.
  window.insilicoRollupOrganisms = function (group, mode) {
    var prev = INSIL_ROLLUP;
    INSIL_ROLLUP = mode || "native";
    try {
      return rollupOrganisms(group);
    } finally {
      INSIL_ROLLUP = prev;
    }
  };

  // Weight Explorer (61_weight_explorer.js) note: shown while the suite is re-scored.
  function renderWxNote(suite, groupsHost) {
    var note = document.getElementById("insilico-wx-note");
    if (!suite || !suite._wx) {
      if (note) note.remove();
      return;
    }
    if (!note) {
      note = el("div", { id: "insilico-wx-note" });
      groupsHost.parentNode.insertBefore(note, groupsHost);
    }
    note.innerHTML =
      '<i class="fas fa-weight-hanging"></i> <b>Re-weighted TASS.</b> Every dataset below is re-scored with the ' +
      "Weight Explorer's weights: detections, TP / FP / FN, precision / recall / F1 (pipeline value on hover, " +
      "change beside F1), limits of detection and the recommended cutoff. The truth sets are as built. " +
      '<a href="#" class="insil-wx-open">Open the Weight Explorer</a>';
    var a = note.querySelector(".insil-wx-open");
    if (a)
      a.addEventListener("click", function (e) {
        e.preventDefault();
        if (typeof wxOpen === "function") wxOpen();
      });
  }

  window.drawInsilico = function drawInsilico() {
    var suite = typeof INSILICO_SUITE !== "undefined" ? INSILICO_SUITE : (window.HEATMAP_BOOT || {}).insilico_suite;
    // re-scored copy while Weight Explorer re-weighting is applied (61_weight_explorer.js)
    if (typeof wxInsilSuite === "function") suite = wxInsilSuite(suite);
    var groupsHost = document.getElementById("insilico-groups");
    var emptyHost = document.getElementById("insilico-empty");
    if (!groupsHost) return;
    if (!suite || !suite.enabled || !(suite.groups && suite.groups.length)) {
      groupsHost.innerHTML = "";
      var gp = document.getElementById("insilico-group-picker");
      if (gp) gp.style.display = "none";
      var pp = document.getElementById("insilico-params-panel");
      if (pp) pp.innerHTML = "";
      if (emptyHost) emptyHost.style.display = "";
      return;
    }
    ensureStyles();
    if (emptyHost) emptyHost.style.display = "none";
    renderWxNote(suite, groupsHost);
    renderParams(suite);
    renderPicker(suite, groupsHost);
    renderSelectedGroups(suite, groupsHost);
  };

  // Reveal the tab when subsample data is present (BOOT is already parsed by the
  // time this end-of-body script runs).
  function _unhideInsilicoTab() {
    var has = typeof HAS_INSILICO !== "undefined" ? HAS_INSILICO : !!(window.HEATMAP_BOOT || {}).has_insilico_suite;
    var btn = document.getElementById("insilico-tab-btn");
    if (btn) btn.classList.toggle("hidden", !has);
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", _unhideInsilicoTab);
  } else {
    _unhideInsilicoTab();
  }
})();
