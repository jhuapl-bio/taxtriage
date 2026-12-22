/* ═══════════════════════════════════════════════════════════════════════════
       -  §  TAB: HEATMAP            (data-tab="heatmap"  —  the default tab)
       -     drawHeatmap()  →  D3 heatmap grid. Rows are organisms grouped /
       -     labelled by the chosen taxonomy rank, columns are samples.
       -     Reads filter UI: rank, value column, color scale, search/min TASS.
       -     Performance: uses an orgRepRow Map to avoid O(N²) fd.find() scans
       -     during sort + label rendering.
═══════════════════════════════════════════════════════════════════════════ */
function drawHeatmap() {
  const wrap = document.getElementById("heatmap-svg-wrap");
  wrap.innerHTML = "";
  const fd = filteredData();
  const col = document.getElementById("hm-value-col").value || "# Reads Aligned";
  // Adaptive TASS (56_adaptive_tass.js, right panel): "adaptive" when the
  // report uses adaptive TASS, "delta" for the change view (adaptive − default).
  // Region masking before/after (53_mask_compare.js, right panel): the
  // unmasked TASS or the change, both on TASS (default); a masking view takes
  // precedence over the report-wide adaptive score, the change views are
  // exclusive.
  const _adMode0 = col === "TASS Score" && typeof ttAdaptMode === "function" ? ttAdaptMode() : "standard";
  const _mcMode =
    _adMode0 !== "delta" && col === "TASS Score" && typeof ttMaskCmpMode === "function" ? ttMaskCmpMode() : "masked";
  const _adMode = _mcMode !== "masked" ? "standard" : _adMode0;
  const _isDelta = _mcMode === "delta" || _adMode === "delta";
  const _val = (r) =>
    _adMode !== "standard" ? ttAdaptValue(r, _adMode) : _mcMode === "masked" ? num(r[col]) : ttMaskCmpValue(r, _mcMode);
  const _colLbl =
    _adMode === "adaptive"
      ? "TASS (adaptive)"
      : _adMode === "delta"
      ? "TASS change (adaptive \u2212 default)"
      : _mcMode === "unmasked"
      ? "TASS (unmasked)"
      : _isDelta
      ? "TASS change (masked \u2212 unmasked)"
      : col;
  const rank =
    (document.getElementById("hm-rank") || document.getElementById("tass-rank") || { value: "Genus" }).value || "Genus";
  const showVals = document.getElementById("hm-show-vals").checked;
  const txtColor = document.getElementById("hm-cell-color").value;

  const samples = _orderedSamples(uniq(fd.map((r) => r["Specimen ID"])).filter(Boolean));

  // Row label = organism name; sort rows by taxonomy rank then organism name
  const rankField = rank === "Species" ? "Detected Organism" : rank;

  // Pre-build organism → representative-row map in a single pass over fd.
  // Previously the sort comparator and the label loops below each called
  // fd.find() per organism — with 14k organisms that's O(N²) ≈ 200M ops
  // and was the dominant cost of drawHeatmap. With the map this becomes
  // a single linear pass + O(1) lookups.
  const orgRepRow = new Map();
  for (let i = 0; i < fd.length; i++) {
    const o = fd[i]["Detected Organism"];
    if (o && !orgRepRow.has(o)) orgRepRow.set(o, fd[i]);
  }
  const organisms = Array.from(orgRepRow.keys()).sort((a, b) => {
    const ga = (orgRepRow.get(a)[rankField] || "") + "";
    const gb = (orgRepRow.get(b)[rankField] || "") + "";
    return ga.localeCompare(gb) || a.localeCompare(b);
  });

  if (!samples.length || !organisms.length) {
    wrap.innerHTML = '<p style="color:#999;padding:1em">No data to display.</p>';
    return;
  }

  // With horizontal scrolling enabled, allow a comfortable minimum cell width
  // so the chart doesn't get cramped — the container will scroll if needed.
  const cellW = Math.max(44, Math.min(80, Math.floor(((wrap.clientWidth || 900) * 0.85) / samples.length)));
  const cellH = 22;
  // Dynamic left margin — must fit organism name AND rank label side by side.
  // Rank label sits at x=-6 (right edge); organism name sits to its left with a
  // small gap. Compute the max combined width across all organisms.
  // Full-label toggle: when on, y-axis organism names are shown in full
  // (margin grows to fit the longest); when off, names longer than
  // _LBL_TRUNC are truncated with an ellipsis + hover-to-reveal.
  const hmFullLabels = !!(document.getElementById("hm-full-labels") || {}).checked;
  const _LBL_TRUNC = 32;
  let _maxLabelWidth = 0;
  organisms.forEach((org) => {
    const r0 = orgRepRow.get(org);
    const rl = (r0 ? r0[rankField] : "") || "";
    const orgChars = hmFullLabels ? org.length : Math.min(_LBL_TRUNC, org.length);
    const rankW = rankField !== "Detected Organism" && rl ? rl.length * 6 + 14 : 6;
    _maxLabelWidth = Math.max(_maxLabelWidth, rankW + orgChars * 6.5);
  });
  const marginL = Math.max(140, _maxLabelWidth + 20);
  const marginT = 110,
    marginR = 90; // wider: 28px for mol-type badge column + original 60 for colorbar
  // Pre-compute rescued status so we can add bottom margin for the legend
  const _anyRescued = fd.some((r) => {
    const _pi = rowPassInfo(r);
    return _pi && _pi.rescued;
  });
  const marginB = 20;
  const W = marginL + samples.length * cellW + marginR;
  const H = marginT + organisms.length * cellH + marginB;

  const svg = d3.select(wrap).append("svg").attr("width", W).attr("height", H);

  const vals = fd.map((r) => _val(r)).filter((v) => (_isDelta ? v !== 0 && isFinite(v) : v > 0));
  const vmax = _isDelta ? Math.max(1, d3.max(vals.map(Math.abs)) || 1) : vals.length ? d3.max(vals) : 1;
  const scaleMode = (document.getElementById("hm-scale") || { value: "linear" }).value;
  let color;
  if (_isDelta) {
    // diverging: red = TASS lost to masking, green = gained
    color = d3.scaleDiverging((t) => d3.interpolateRdYlGn(t)).domain([-vmax, 0, vmax]);
  } else if (scaleMode === "log") {
    color = d3.scaleSequentialLog(d3.interpolateBlues).domain([Math.max(1, d3.min(vals) || 1), Math.max(1, vmax)]);
  } else if (scaleMode === "sqrt") {
    color = d3.scaleSequentialSqrt(d3.interpolateBlues).domain([0, vmax]);
  } else {
    color = d3.scaleSequential(d3.interpolateBlues).domain([0, vmax]);
  }

  const xScale = d3
    .scaleBand()
    .domain(samples)
    .range([marginL, marginL + samples.length * cellW])
    .padding(0.03);
  const yScale = d3
    .scaleBand()
    .domain(organisms)
    .range([marginT, marginT + organisms.length * cellH])
    .padding(0.03);

  // ── Sample QC flags ────────────────────────────────────────────────
  // A flagged sample keeps its column (hiding is a separate, explicit
  // action) but the whole column is washed amber and its header carries a
  // flag glyph, so a suspect sample can never be read as a clean one.
  const _hmFlag = {};
  if (typeof ttFlagStateFor === "function") {
    samples.forEach((sp) => {
      const st = ttFlagStateFor(sp);
      if (st && st.flagged) _hmFlag[sp] = st;
    });
  }
  const _hmAnyFlag = Object.keys(_hmFlag).length > 0;

  // X axis (top)
  const _xAxisG = svg
    .append("g")
    .attr("class", "axis")
    .attr("transform", `translate(0,${marginT})`)
    .call(d3.axisTop(xScale).tickSize(0));
  _xAxisG
    .selectAll("text")
    .attr("transform", "rotate(-45)")
    .style("text-anchor", "start")
    .attr("dx", "0.4em")
    .attr("dy", "-0.2em");
  if (_hmAnyFlag) {
    _xAxisG.selectAll(".tick").each(function (sp) {
      const st = _hmFlag[sp];
      if (!st) return;
      const tick = d3.select(this);
      const label = tick.select("text");
      label.attr("class", "hm-flag-label").text((st.hide ? "\u{1F6AB} " : "\u2691 ") + sp);
      label.append("title").text(ttFlagPlainReasons(sp));
      label
        .style("cursor", "help")
        .on("mouseover", (ev) => showTip(ttFlagTipHTML(sp), ev))
        .on("mousemove", moveTip)
        .on("mouseout", hideTip);
    });
  }

  // Y axis — organism labels with rank prefix
  const yGroup = svg.append("g").attr("class", "axis").attr("transform", `translate(${marginL},0)`);
  // Build high-consequence organism set and mol_type map from filtered data
  const _hcOrgSet = new Set(fd.filter((r) => r["High Consequence"]).map((r) => r["Detected Organism"]));
  const _orgMolType = {};
  fd.forEach((r) => {
    if (r["Mol Type"]) _orgMolType[r["Detected Organism"]] = r["Mol Type"];
  });

  // Right-side mol-type badge group (circle badges after last cell)
  const mtBadgeGroup = svg.append("g").attr("class", "mt-badges");
  const _mtBadgeX = marginL + samples.length * cellW + 10; // 10px gap after last cell

  organisms.forEach((org) => {
    const r0 = orgRepRow.get(org);
    const rankLabel = (r0 ? r0[rankField] : "") || "";
    const isHC = _hcOrgSet.has(org);
    const mt = (_orgMolType[org] || "").toLowerCase();
    const y = yScale(org) + yScale.bandwidth() / 2 + 4;
    // rank label in muted colour
    if (rankField !== "Detected Organism" && rankLabel) {
      yGroup
        .append("text")
        .attr("x", -6)
        .attr("y", y)
        .attr("text-anchor", "end")
        .attr("font-size", 9)
        .attr("fill", "#aaa")
        .text(`[${rankLabel}]`);
    }
    const _nameX = rankField !== "Detected Organism" && rankLabel ? -(rankLabel.length * 6 + 14) : -6;
    const _truncated = !hmFullLabels && org.length > _LBL_TRUNC;
    const orgLabel = _truncated ? org.slice(0, _LBL_TRUNC - 1) + "…" : org;
    const isWatched = r0 ? _isWatched(r0) : false;
    const prefix = (isWatched ? "★ " : "") + (isHC ? "● " : "");
    const _baseFill = isHC ? "#c62828" : isWatched ? "#b8860b" : "#333";
    const _baseWeight = isHC || isWatched ? "600" : "normal";
    const _lbl = yGroup
      .append("text")
      .attr("x", _nameX)
      .attr("y", y)
      .attr("text-anchor", "end")
      .attr("font-size", 11)
      .attr("fill", _baseFill)
      .attr("font-weight", _baseWeight)
      .style("cursor", "pointer")
      // Dotted underline cue signals the name is truncated and can be revealed.
      .style("text-decoration", _truncated ? "underline dotted" : null)
      .text(prefix + orgLabel)
      .on("click", () => {
        if (r0) _toggleWatchKey(_watchKey(r0));
      });
    // Native tooltip fallback: always carries the full organism name + status.
    _lbl
      .append("title")
      .text(
        [
          org,
          isWatched ? "On the follow-up list" : null,
          isHC ? "High Consequence Pathogen" : null,
          mt ? `Mol. type: ${mt.toUpperCase()}` : null,
          "Click to toggle follow-up",
        ]
          .filter(Boolean)
          .join(" | "),
      );
    // Hover: highlight the label and reveal the full name in the styled tooltip.
    _lbl
      .on("mouseover", (ev) => {
        _lbl.attr("fill", "#0b5cad").attr("font-weight", "600");
        showTip(
          `<b>${org}</b>` +
            (rankField !== "Detected Organism" && rankLabel
              ? `<br><span style="color:#888">[${rankLabel}]</span>`
              : "") +
            (_truncated
              ? `<br><span style="color:#888;font-size:0.9em">Full name shown · toggle “Full row labels” to keep it visible</span>`
              : ""),
          ev,
        );
      })
      .on("mousemove", moveTip)
      .on("mouseout", () => {
        _lbl.attr("fill", _baseFill).attr("font-weight", _baseWeight);
        hideTip();
      });

    // Draw circle badge on the right if mol_type is set
    if (mt === "dna" || mt === "rna" || mt === "both") {
      const cy = yScale(org) + yScale.bandwidth() / 2;
      const badgeColor = mt === "dna" ? "#1565c0" : mt === "rna" ? "#6a1b9a" : "#455a64";
      const badgeLetter = mt === "dna" ? "D" : mt === "rna" ? "R" : "D+R";
      const badgeG = mtBadgeGroup
        .append("g")
        .attr("transform", `translate(${_mtBadgeX + 7}, ${cy})`)
        .attr("title", mt === "dna" ? "DNA pathogen" : mt === "rna" ? "RNA pathogen" : "Merged DNA + RNA evidence");
      badgeG
        .append("circle")
        .attr("r", mt === "both" ? 9 : 7)
        .attr("fill", badgeColor)
        .attr("opacity", 0.9);
      badgeG
        .append("text")
        .attr("text-anchor", "middle")
        .attr("dominant-baseline", "central")
        .attr("font-size", mt === "both" ? 5.5 : 7)
        .attr("font-weight", "bold")
        .attr("fill", "#fff")
        .attr("pointer-events", "none")
        .text(badgeLetter);
    }
  });

  // Build lookup
  const lookup = {};
  fd.forEach((r) => {
    const k = `${r["Specimen ID"]}|||${r["Detected Organism"]}`;
    if (!lookup[k] || (_isDelta ? Math.abs(_val(r)) > Math.abs(_val(lookup[k])) : _val(r) > _val(lookup[k])))
      lookup[k] = r;
  });

  organisms.forEach((org) => {
    samples.forEach((sp) => {
      const r = lookup[`${sp}|||${org}`];
      const v = r ? _val(r) : null;
      // Organism QC flag for this cell (48_organism_flags.js).
      const _of = r && typeof ttOFlagStateFor === "function" ? ttOFlagStateFor(r) : null;
      const cell = svg
        .append("rect")
        .attr("x", xScale(sp))
        .attr("y", yScale(org))
        .attr("width", xScale.bandwidth())
        .attr("height", yScale.bandwidth())
        .attr("fill", v !== null && (_isDelta ? v !== 0 : v > 0) ? color(v) : "#f0f0f0")
        .attr("rx", 2);

      cell
        .on("mouseover", (ev) => {
          if (!r) {
            showTip("Not detected", ev);
            return;
          }
          const tass = num(r["TASS Score"]);
          const hc = isTruthy(r["High Consequence"]) ? " 🔴 HC" : "";
          showTip(
            `<b>${org}</b>${hc}<br>Sample: ${sp}<br>${_colLbl}: <b>${
              v !== null ? (_isDelta ? (v > 0 ? "+" : "") + v.toFixed(1) : v.toLocaleString()) : "n/a"
            }</b><br>TASS: ${tass.toFixed(1)} · ${rankLabel(r, rank)}` +
              (typeof ttMaskCmpTipHTML === "function" ? ttMaskCmpTipHTML(r) : "") +
              (typeof ttAdaptTipHTML === "function" ? ttAdaptTipHTML(r) : "") +
              (typeof ttCtTipLineHTML === "function" ? ttCtTipLineHTML(r) : "") +
              (_of
                ? `<br><span style="color:#ffcc80"><i class="fas fa-flag"></i> Organism QC: ${_of.hits
                    .map((h) => _ttOFlagEsc(h.text))
                    .join("; ")}</span>`
                : ""),
            ev,
          );
        })
        .on("mousemove", moveTip)
        .on("mouseout", hideTip);

      if (showVals && v !== null && (_isDelta ? Math.abs(v) >= 0.05 : v > 0)) {
        svg
          .append("text")
          .attr("x", xScale(sp) + xScale.bandwidth() / 2)
          .attr("y", yScale(org) + yScale.bandwidth() / 2 + 4)
          .attr("text-anchor", "middle")
          .attr("fill", _isDelta ? (Math.abs(v) > 0.65 * vmax ? "#fff" : "#222") : txtColor)
          .attr("font-size", 9)
          .text(
            _isDelta
              ? (v > 0 ? "+" : "\u2212") + Math.abs(v).toFixed(Math.abs(v) < 10 ? 1 : 0)
              : v >= 1000
              ? `${(v / 1000).toFixed(1)}k`
              : v.toFixed(0),
          );
      }

      // Rescued-strain marker: top-right corner triangle when the strain
      // is below cutoff but its species/genus rollup passes. Orange =
      // species rescue, purple = genus rescue.
      if (r) {
        const _pi = rowPassInfo(r);
        if (_pi.rescued) {
          const x0 = xScale(sp),
            y0 = yScale(org),
            bw = xScale.bandwidth(),
            s = Math.min(8, bw * 0.32);
          const _rl = _pi.rescueLevel === "species" ? "species" : "genus";
          const _tassNum = +r["TASS Score"];
          const _tassTxt = isFinite(_tassNum) ? _tassNum.toFixed(1) : "n/a";
          svg
            .append("path")
            .attr("d", `M${x0 + bw - s},${y0} L${x0 + bw},${y0} L${x0 + bw},${y0 + s} Z`)
            .attr("fill", _rl === "species" ? "#fb8c00" : "#8e24aa")
            .style("cursor", "help")
            .append("title")
            .text(
              `Rescued strain: this strain's TASS (${_tassTxt}) is below the cutoff, ` +
                `but its ${_rl}-level roll-up passes, so it is kept visible. ` +
                `${_rl === "species" ? "Orange" : "Purple"} corner = ${_rl} rescue. ` +
                `Turn off "Roll up threshold" to hide it.`,
            );
        }
      }
    });
  });

  // ── Organism QC markers ─────────────────────────────────────────────
  // A bottom-left amber corner on each flagged cell (the top-right corner is
  // the rescued-strain marker). Drawn as a separate pass so it sits above the
  // value text; pointer-events off so the cell keeps its own tooltip.
  if (typeof ttOFlagStateFor === "function") {
    const ofG = svg.append("g").attr("class", "hm-oflag").style("pointer-events", "none");
    organisms.forEach((org) => {
      samples.forEach((sp) => {
        const r = lookup[`${sp}|||${org}`];
        if (!r || !ttOFlagStateFor(r)) return;
        const x0 = xScale(sp),
          y1 = yScale(org) + yScale.bandwidth(),
          s = Math.min(8, xScale.bandwidth() * 0.32);
        ofG
          .append("path")
          .attr("class", "hm-oflag-corner")
          .attr("d", `M${x0},${y1} L${x0 + s},${y1} L${x0},${y1 - s} Z`);
      });
    });
  }

  // ── Crossover check corners (59_contamination.js; top-left) ──────
  if (typeof ttCtHeatmapMarks === "function") ttCtHeatmapMarks(svg, organisms, samples, lookup, xScale, yScale);

  // ── Flagged-sample column marker ───────────────────────────────────
  // Deliberately an OUTLINE plus a solid cap, not a translucent wash: the
  // cell fill is the data here, and tinting a column would change every value
  // the reader sees in it. Drawn after the cells (an underlay would sit behind
  // the opaque cell rects) with pointer-events off, so each cell keeps its own
  // hover tooltip. The cap keeps the marker findable once a long organism list
  // has scrolled the header out of view.
  if (_hmAnyFlag) {
    const flagG = svg.append("g").attr("class", "hm-flag-cols").style("pointer-events", "none");
    samples.forEach((sp) => {
      const st = _hmFlag[sp];
      if (!st) return;
      const cls = "hm-flag-col" + (st.hide ? " hides" : "");
      flagG
        .append("rect")
        .attr("class", cls + " hm-flag-outline")
        .attr("x", xScale(sp) - 1.5)
        .attr("y", marginT - 4)
        .attr("width", xScale.bandwidth() + 3)
        .attr("height", organisms.length * cellH + 4)
        .attr("rx", 2);
      flagG
        .append("rect")
        .attr("class", cls + " hm-flag-cap")
        .attr("x", xScale(sp) - 1.5)
        .attr("y", marginT - 4)
        .attr("width", xScale.bandwidth() + 3)
        .attr("height", 4);
    });
  }

  // Colour bar
  const cbW = 12,
    cbH = Math.min(160, H - marginT - marginB);
  const cbX = W - marginR + 10 + 30, // +30 to clear the mol-type badge column (28px wide)
    cbY = marginT;
  const cbGrad = svg
    .append("defs")
    .append("linearGradient")
    .attr("id", "cb-grad")
    .attr("x1", "0%")
    .attr("y1", "100%")
    .attr("x2", "0%")
    .attr("y2", "0%");
  d3.range(0, 1.01, 0.1).forEach((t) => {
    cbGrad
      .append("stop")
      .attr("offset", `${t * 100}%`)
      .attr("stop-color", color(_isDelta ? -vmax + 2 * t * vmax : t * vmax));
  });
  svg
    .append("rect")
    .attr("x", cbX)
    .attr("y", cbY)
    .attr("width", cbW)
    .attr("height", cbH)
    .style("fill", "url(#cb-grad)")
    .attr("rx", 2);
  svg
    .append("text")
    .attr("x", cbX + cbW / 2)
    .attr("y", cbY - 4)
    .attr("text-anchor", "middle")
    .attr("font-size", 10)
    .text(_isDelta ? "+" + vmax.toFixed(0) : vmax.toFixed(0));
  svg
    .append("text")
    .attr("x", cbX + cbW / 2)
    .attr("y", cbY + cbH + 12)
    .attr("text-anchor", "middle")
    .attr("font-size", 10)
    .text(_isDelta ? "\u2212" + vmax.toFixed(0) : "0");

  svg
    .append("text")
    .attr("transform", `translate(${cbX + cbW + 12},${cbY + cbH / 2}) rotate(90)`)
    .attr("text-anchor", "middle")
    .attr("font-size", 9)
    .attr("fill", "#666")
    .text(
      _adMode === "delta"
        ? "TASS change (adaptive \u2212 default)"
        : _adMode === "adaptive"
        ? `Adaptive TASS \u00b7 ${scaleMode}`
        : _isDelta
        ? "TASS change from masking"
        : _mcMode === "unmasked"
        ? `Unmasked TASS \u00b7 ${scaleMode}`
        : `Scale: ${scaleMode}`,
    );

  // ── Frozen axes (spreadsheet-style) ────────────────────────────────
  // #heatmap-svg-wrap scrolls in BOTH directions, and on every scroll event
  // the two axis groups are re-translated by the current scroll offset so
  // they stay pinned: the sample header rides down the page, the organism
  // labels ride right. That keeps you oriented in a 14k-row heatmap without
  // scrolling back to the origin to find out which column you're reading.
  //
  // Each group gets an opaque backing rect (inserted first, so it sits behind
  // the group's own ticks/labels) and is raised above the cell layer — the
  // header last, so it owns the top-left corner where the two overlap.
  // data-tt-sticky-base carries the un-scrolled transform: the export cloner
  // restores it, so a plot exported mid-scroll isn't drawn with skewed axes.
  const _yBaseTf = `translate(${marginL},0)`;
  const _xBaseTf = `translate(0,${marginT})`;
  yGroup
    .insert("rect", ":first-child")
    .attr("x", -marginL)
    .attr("y", 0)
    .attr("width", marginL)
    .attr("height", H)
    .attr("fill", "#fff");
  yGroup
    .append("line")
    .attr("x1", -1)
    .attr("y1", 0)
    .attr("x2", -1)
    .attr("y2", H)
    .attr("stroke", "#e2e8f0")
    .attr("stroke-width", 1);
  _xAxisG
    .insert("rect", ":first-child")
    .attr("x", 0)
    .attr("y", -marginT)
    .attr("width", W)
    .attr("height", marginT)
    .attr("fill", "#fff");
  _xAxisG
    .append("line")
    .attr("x1", 0)
    .attr("y1", 0)
    .attr("x2", W)
    .attr("y2", 0)
    .attr("stroke", "#e2e8f0")
    .attr("stroke-width", 1);
  yGroup.attr("data-tt-sticky-base", _yBaseTf).raise();
  _xAxisG.attr("data-tt-sticky-base", _xBaseTf).raise();

  // "Back to start" — appears once you're away from the origin, snaps both
  // axes home in one click. Absolutely positioned children of a scroll
  // container are laid out against its padding box, so it is re-translated
  // by the scroll offset on each event to stay parked in the corner.
  let _homeBtn = wrap.querySelector(":scope > .hm-jump-home");
  if (!_homeBtn) {
    _homeBtn = document.createElement("button");
    _homeBtn.type = "button";
    _homeBtn.className = "hm-jump-home";
    _homeBtn.title = "Back to the first sample / first organism (Home)";
    _homeBtn.innerHTML = "\u21F1 Start";
    _homeBtn.addEventListener("click", (e) => {
      e.stopPropagation();
      wrap.scrollTo({ top: 0, left: 0, behavior: "smooth" });
    });
    wrap.appendChild(_homeBtn);
  }

  const _applyFreeze = () => {
    const sx = wrap.scrollLeft || 0,
      sy = wrap.scrollTop || 0;
    yGroup.attr("transform", `translate(${marginL + sx},0)`);
    _xAxisG.attr("transform", `translate(0,${marginT + sy})`);
    _homeBtn.style.transform = `translate(${sx}px, ${sy}px)`;
    _homeBtn.classList.toggle("show", sx > 40 || sy > 40);
  };
  // One listener per wrap, replaced on redraw so repeated draws don't stack.
  if (wrap._ttFreezeHandler) wrap.removeEventListener("scroll", wrap._ttFreezeHandler);
  wrap._ttFreezeHandler = _applyFreeze;
  wrap.addEventListener("scroll", _applyFreeze, { passive: true });
  if (!wrap._ttHomeKey) {
    wrap._ttHomeKey = true;
    wrap.setAttribute("tabindex", "0");
    wrap.addEventListener("keydown", (ev) => {
      if (ev.key === "Home" && !ev.target.closest("input, select, textarea")) {
        ev.preventDefault();
        wrap.scrollTo({ top: 0, left: 0, behavior: "smooth" });
      }
    });
  }
  wrap.scrollTop = 0;
  wrap.scrollLeft = 0;
  _applyFreeze();

  // Legends live in one sticky bar pinned to the bottom-left of the scroll
  // port, so they stay readable instead of hiding below thousands of rows.
  const _legendBar = document.createElement("div");
  _legendBar.className = "hm-legend-bar";

  // Sample QC legend — same placement rationale as the rescued-strain
  // legend below: HTML under the SVG, so it can never overlap the plot.
  if (_hmAnyFlag) {
    const nFlag = Object.keys(_hmFlag).length;
    const fgDiv = document.createElement("div");
    fgDiv.style.cssText =
      "display:flex;align-items:center;gap:12px;padding:5px 8px 2px;font-size:0.76em;color:#555;flex-wrap:wrap;";
    fgDiv.innerHTML =
      "<span style='font-weight:600;color:#8a5300;'>\u2691 Sample QC:</span>" +
      `<span style='color:#666;'>${nFlag} flagged sample${nFlag === 1 ? "" : "s"} \u2014 ` +
      "outlined column, hover the header for the reason</span>" +
      "<span style='color:#888;font-style:italic;'>edit the rules in the right panel \u2192 Sample QC / Flags (Dev mode)</span>";
    _legendBar.appendChild(fgDiv);
  }

  // Rescued-strain legend — rendered as HTML below the SVG so it can
  // never overlap the chart axes or cells regardless of chart dimensions.
  if (_anyRescued) {
    const lgDiv = document.createElement("div");
    lgDiv.style.cssText =
      "display:flex;align-items:center;gap:12px;padding:5px 8px 2px;" + "font-size:0.76em;color:#555;flex-wrap:wrap;";
    lgDiv.innerHTML =
      "<span style='font-weight:600;color:#444;'>Rescued strains:</span>" +
      "<span style='display:flex;align-items:center;gap:4px;'>" +
      "<svg width='10' height='10' style='flex-shrink:0'>" +
      "<path d='M0,0 L10,0 L10,10 Z' fill='#fb8c00'/>" +
      "</svg>" +
      "<span style='color:#666;'>species roll-up</span>" +
      "</span>" +
      "<span style='display:flex;align-items:center;gap:4px;'>" +
      "<svg width='10' height='10' style='flex-shrink:0'>" +
      "<path d='M0,0 L10,0 L10,10 Z' fill='#8e24aa'/>" +
      "</svg>" +
      "<span style='color:#666;'>genus roll-up</span>" +
      "</span>";
    _legendBar.appendChild(lgDiv);
  }

  if (_legendBar.childNodes.length) wrap.appendChild(_legendBar);
}
