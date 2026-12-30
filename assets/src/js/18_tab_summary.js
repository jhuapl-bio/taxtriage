/* ═══════════════════════════════════════════════════════════════════════════
       -  §  TAB: SUMMARY            (data-tab="summary"  —  the default tab)
       -     drawSummary() — overall run overview. Mirrors the high-level
       -     features of the ODR PDF: run-level KPIs, the highest-TASS / high-
       -     consequence detections, a cross-sample genera comparison bar chart,
       -     and (only when protein/VF-AMR annotation is enabled) an annotation
       -     summary. All derived client-side from the same filteredData() view
       -     every other tab uses, so it respects the sidebar filters.
═══════════════════════════════════════════════════════════════════════════ */
function _fmtInt(n) {
  n = Math.round(num(n));
  return n.toLocaleString();
}
// Scientific-notation for large counts (>= 1e5); returns {short, full}.
function _fmtBig(n) {
  n = num(n);
  const full = Math.round(n).toLocaleString();
  if (n >= 1e5) {
    // e.g. 1.23e7 — superscript-free, compact
    const exp = Math.floor(Math.log10(n));
    const mant = n / Math.pow(10, exp);
    return { short: `${mant.toFixed(2)}×10${_sup(exp)}`, full };
  }
  return { short: full, full };
}
// Bytes -> "38.4 MB" (decimal units, like file managers / sequencers report).
function _fmtBytes(n) {
  n = num(n);
  if (!(n > 0)) return "—";
  const u = ["B", "kB", "MB", "GB", "TB", "PB"];
  const i = Math.min(u.length - 1, Math.floor(Math.log10(n) / 3));
  const v = n / Math.pow(1000, i);
  return `${v >= 100 || i === 0 ? v.toFixed(0) : v.toFixed(1)} ${u[i]}`;
}
// Base pairs -> "52.3 Mbp".
function _fmtBp(n) {
  n = num(n);
  if (!(n > 0)) return "—";
  const u = ["bp", "kbp", "Mbp", "Gbp", "Tbp"];
  const i = Math.min(u.length - 1, Math.floor(Math.log10(n) / 3));
  const v = n / Math.pow(1000, i);
  return `${v >= 100 || i === 0 ? v.toFixed(0) : v.toFixed(1)} ${u[i]}`;
}
// "a" when every value formats the same, else "min–max".
function _fmtRange(vals, fmt) {
  const ok = vals.filter((v) => num(v) > 0);
  if (!ok.length) return "—";
  const lo = fmt(_ttMin(ok)),
    hi = fmt(_ttMax(ok));
  return lo === hi ? lo : `${lo}\u2013${hi}`;
}
// Input data / reference size cards (match_paths metadata.input_data and
// metadata.reference_db). Whole-run and filter-blind, like Total Reads.
function _sizeKpis() {
  const meta = SAMPLE_META || {};
  const names = Object.keys(meta);
  const inp = names.map((sn) => ({ sn, ...((meta[sn] || {}).input_data || {}) }));
  const ref = names.map((sn) => ({ sn, ...((meta[sn] || {}).reference_db || {}) }));
  const inBytes = inp.reduce((s, d) => s + (num(d.bytes) || 0), 0);
  const inKnown = inp.filter((d) => num(d.bytes) > 0).length;
  const nFiles = inp.reduce((s, d) => s + (Array.isArray(d.files) ? d.files.length : 0), 0);
  const refKnown = ref.filter((d) => num(d.bp) > 0);
  const refBytes = _fmtRange(
    refKnown.map((d) => d.bytes),
    _fmtBytes,
  );
  const td = (t, c) => `<td style="padding:2px 8px 2px 0;white-space:nowrap;${c || ""}">${t}</td>`;
  const hdr = (cols) =>
    `<tr style="color:#888;font-size:0.78em">${cols
      .map((c) => `<td style="padding-right:8px">${c}</td>`)
      .join("")}</tr>`;
  const inTip =
    `<b style="color:#90caf9">Input data size</b><br>` +
    `<span style="color:#aaa;font-size:0.85em">Read files as supplied (before trimming / host removal), summed over every sample in the run.</span>` +
    `<table style="margin-top:5px;border-collapse:collapse">${hdr(["Sample", "Size", "Reads", "Files"])}` +
    inp
      .map(
        (d) =>
          `<tr>${td(d.sn, "color:#e0e0e0")}${td(_fmtBytes(d.bytes), "color:#90caf9;text-align:right")}` +
          `${td(_fmtBig(num(d.reads) || num((meta[d.sn] || {}).total_reads)).short, "text-align:right")}` +
          `${td(Array.isArray(d.files) ? d.files.join(", ") : "not recorded", "color:#aaa")}</tr>`,
      )
      .join("") +
    `</table>`;
  const refTip =
    `<b style="color:#90caf9">Reference database size</b><br>` +
    `<span style="color:#aaa;font-size:0.85em">The references each sample's reads were aligned to (from the BAM header; FASTA size on disk).</span>` +
    `<table style="margin-top:5px;border-collapse:collapse">${hdr(["Sample", "Length", "Sequences", "FASTA"])}` +
    ref
      .map(
        (d) =>
          `<tr>${td(d.sn, "color:#e0e0e0")}${td(_fmtBp(d.bp), "color:#90caf9;text-align:right")}` +
          `${td(num(d.sequences) > 0 ? _fmtInt(d.sequences) : "—", "text-align:right")}` +
          `${td(
            num(d.bytes) > 0 ? `${_fmtBytes(d.bytes)}${Array.isArray(d.files) ? " · " + d.files.join(", ") : ""}` : "—",
            "color:#aaa",
          )}</tr>`,
      )
      .join("") +
    `</table>`;
  const seqs = _fmtRange(
    refKnown.map((d) => d.sequences),
    (v) => _fmtInt(v),
  );
  return {
    cards: [
      {
        label: "Input Data",
        value: inKnown ? _fmtBytes(inBytes) : "—",
        full: inKnown ? `${_fmtInt(inBytes)} bytes` : "",
        sub: inKnown
          ? `${_fmtInt(nFiles)} read file${nFiles === 1 ? "" : "s"}${
              inKnown < names.length ? ` (${inKnown}/${names.length} samples)` : ""
            }`
          : "not recorded",
        tipId: "kpi-tip-input",
      },
      {
        label: "Reference DB",
        value: refKnown.length
          ? _fmtRange(
              refKnown.map((d) => d.bp),
              _fmtBp,
            )
          : "—",
        sub: refKnown.length ? `${seqs} sequences${refBytes !== "—" ? ` · ${refBytes}` : ""}` : "not recorded",
        tipId: "kpi-tip-refdb",
      },
    ],
    tips: { "kpi-tip-input": inTip, "kpi-tip-refdb": refTip },
  };
}
function _sup(n) {
  const map = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
  return String(n)
    .split("")
    .map((c) => map[c] || c)
    .join("");
}
function _orgBadges(r) {
  // ● high consequence, Ⓓ/Ⓡ molecule type
  let s = "";
  if (isTruthy(r["High Consequence"])) s += '<span title="High consequence" style="color:#cc0000">●</span> ';
  const mt = String(r["Mol Type"] || "").toLowerCase();
  if (mt === "dna") s += '<span title="DNA" style="color:#1565c0;font-weight:700">Ⓓ</span> ';
  else if (mt === "rna") s += '<span title="RNA" style="color:#6a1b9a;font-weight:700">Ⓡ</span> ';
  else if (mt === "both")
    s +=
      '<span title="Merged DNA + RNA evidence" style="color:#1565c0;font-weight:700">Ⓓ</span><span title="Merged DNA + RNA evidence" style="color:#6a1b9a;font-weight:700">Ⓡ</span> ';
  return s;
}

// External link to the NCBI Taxonomy page for a detection row's taxon id.
function _ncbiLink(r) {
  const tid = String(r["Taxonomic ID #"] || "").trim();
  if (!tid || !/^\d+$/.test(tid)) return "";
  const url = `https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=${tid}`;
  return (
    ` <a href="${url}" target="_blank" rel="noopener" class="ncbi-link" title="View taxon ${tid} on NCBI"` +
    ` onclick="event.stopPropagation()"><i class="fas fa-up-right-from-square"></i></a>`
  );
}

// Keyword chips for a detection row, drawn from category/status, flags,
// taxonomy, and BSL level.
function _rowKeywords(r) {
  const chips = [];
  const cat = r["Microbial Category"];
  if (cat && cat !== UNCATEGORIZED) chips.push({ t: cat, c: "kw-cat" });
  const status = r["Status"];
  if (status) chips.push({ t: status, c: "" });
  const annClass = r["Ann Class"];
  if (annClass) chips.push({ t: annClass, c: "" });
  if (isTruthy(r["High Consequence"])) chips.push({ t: "high-consequence", c: "kw-hc" });
  if (isTruthy(r["IsAnnotated"])) chips.push({ t: "annotated", c: "kw-annot" });
  if (_orgHasAmr(r)) chips.push({ t: "AMR", c: "kw-amr" });
  const mt = String(r["Mol Type"] || "").toLowerCase();
  if (mt === "dna" || mt === "rna") chips.push({ t: mt.toUpperCase(), c: "" });
  else if (mt === "both") chips.push({ t: "DNA + RNA", c: "" });
  const genus = r["Genus"];
  if (genus) chips.push({ t: genus, c: "" });
  const fam = r["Family"];
  if (fam && fam !== genus) chips.push({ t: fam, c: "" });
  const bsl = r["BSL Level"];
  if (bsl) chips.push({ t: bsl, c: "kw-bsl" });
  return chips.map((ch) => `<span class="kw-chip ${ch.c}">${String(ch.t)}</span>`).join("");
}

// Build a Map of full CONTIG_DATA entries keyed by sample||organism||taxon.
let _SUM_HIST_MAP = null;
function _histMap() {
  if (_SUM_HIST_MAP) return _SUM_HIST_MAP;
  _SUM_HIST_MAP = new Map();
  (CONTIG_DATA || []).forEach((cd) => {
    const k = `${cd.sample}||${cd.organism}||${cd.taxon_id}`;
    if (cd.depth_histogram || cd.breadth_histogram) _SUM_HIST_MAP.set(k, cd);
  });
  return _SUM_HIST_MAP;
}
function _invalidateSummaryHistMap() {
  _SUM_HIST_MAP = null;
  // Drop the VF/AMR index (and its attached per-sample summary) so uploads /
  // state loads rebuild it against the new protein data instead of serving
  // a stale cache.
  try {
    _VFAMR_INDEX = null;
  } catch (e) {}
}
// Resolve SAMPLE_META for a Summary "sample" row. Ordinarily `sn` is a real
// sample id and SAMPLE_META[sn] just works. When specimen merge is on, `sn`
// is instead the merged specimen NAME (fd rows carry it in "Specimen ID"),
// which SAMPLE_META has no entry for — every per-sample metric (total_reads,
// total_organism_reads, platform) would silently read as 0/undefined,
// producing the "N/A" / NaN% KPI cards. Resolve the row's __mergedFrom member
// samples and sum/union their metadata instead.
function _summaryMetaFor(sn, fd) {
  const row = (fd || []).find((r) => r["Specimen ID"] === sn);
  // A detection row's __mergedFrom contains only members contributing that
  // organism. KPI denominators must instead include every visible library in
  // the specimen, including members with no row for that organism.
  let members =
    typeof specimenMergeEnabled !== "undefined" &&
    specimenMergeEnabled &&
    typeof specimenGroups === "function" &&
    specimenGroups().has(sn)
      ? specimenGroups()
          .get(sn)
          .filter((s) => !sampleHidden[s])
      : row && Array.isArray(row.__mergedFrom) && row.__mergedFrom.length
      ? row.__mergedFrom
      : [sn];
  if (!members.length) members = [sn];
  if (members.length <= 1) return SAMPLE_META[members[0]] || {};
  let total_reads = 0,
    total_organism_reads = 0;
  const platforms = new Set();
  members.forEach((m) => {
    const mm = SAMPLE_META[m] || {};
    total_reads += parseFloat(mm.total_reads) || 0;
    total_organism_reads += parseFloat(mm.total_organism_reads) || 0;
    if (mm.platform && mm.platform !== "unknown") platforms.add(mm.platform);
  });
  return { total_reads, total_organism_reads, platform: Array.from(platforms).join(" + ") };
}
const _DEPTH_BINS = ["0x", "1-5x", "5-10x", "10-50x", ">50x"];
const _DEPTH_COLORS = ["#dee2e6", "#a5d8ff", "#74c0fc", "#4dabf7", "#1c7ed6"];
// Resolve the CONTIG_DATA entry (and a real sample||org||taxon key) for a
// summary row. A merged-specimen row carries the specimen NAME in "Specimen
// ID", which is not a CONTIG_DATA sample, so the direct lookup misses. In that
// case we fall back to the row's member samples (__mergedFrom) and pick the
// entry with the widest breadth of coverage — that keeps CONTIG_DATA keyed by
// the original sample while still lighting up the sparkline / hover / jump for
// merged rows. Returns { cd, key }; key is always resolvable by the Histogram
// tab (it points at a genuine member sample when merged).
function _histResolve(r) {
  const map = _histMap();
  const org = r["Detected Organism"];
  const tax = r["Taxonomic ID #"];
  const direct = `${r["Specimen ID"]}||${org}||${tax}`;
  if (map.has(direct)) return { cd: map.get(direct), key: direct };
  const members = Array.isArray(r.__mergedFrom) ? r.__mergedFrom : [];
  let best = null,
    bestKey = direct,
    bestScore = -Infinity;
  members.forEach((s) => {
    const k = `${s}||${org}||${tax}`;
    const cd = map.get(k);
    if (!cd) return;
    const bh = cd.breadth_histogram;
    const score =
      bh && Array.isArray(bh.bins) && bh.bins.length ? bh.bins.reduce((a, v) => a + num(v), 0) / bh.bins.length : 0;
    if (score > bestScore) {
      bestScore = score;
      best = cd;
      bestKey = k;
    }
  });
  return { cd: best, key: bestKey };
}
// Whole-genome breadth % from a breadth histogram. Prefers the exact
// breadth_pct recorded on a combined-union entry; otherwise weights each bin's
// % covered by its real length (the last bin may be short).
function _breadthPctFromBins(bh) {
  if (!bh) return null;
  if (bh.breadth_pct != null) return num(bh.breadth_pct);
  if (!Array.isArray(bh.bins) || !bh.bins.length) return null;
  const binSz = bh.bin_size || 0,
    totLen = bh.total_len || 0;
  if (binSz && totLen) {
    let cov = 0;
    for (let b = 0; b < bh.bins.length; b++) {
      const blo = b * binSz,
        bhi = Math.min((b + 1) * binSz, totLen);
      cov += (num(bh.bins[b]) / 100) * Math.max(0, bhi - blo);
    }
    return totLen > 0 ? (cov / totLen) * 100 : null;
  }
  return bh.bins.reduce((a, v) => a + num(v), 0) / bh.bins.length;
}

// Coverage resolution for a Summary row's sparkline + breadth column. For a
// merged specimen with 2+ contributing member samples we build the COMBINED
// coverage (exact positional union when the report carries covered_intervals,
// else per-bin max) so the column reflects the specimen as a whole rather than
// its single strongest library. Returns:
//   { cd, jumpSample, unionPct, combined, exact }
function _histResolveCombined(r) {
  const base = _histResolve(r);
  const jump = (base.key || "").split("||")[0];
  const members = Array.isArray(r.__mergedFrom) ? r.__mergedFrom : null;
  if (!members || members.length < 2 || typeof _covCombineCds !== "function") {
    return { cd: base.cd, jumpSample: jump, unionPct: null, combined: false, exact: false };
  }
  const org = r["Detected Organism"],
    tax = r["Taxonomic ID #"];
  const map = _histMap();
  const memberCds = members.map((s) => ({ sample: s, cd: map.get(`${s}||${org}||${tax}`) })).filter((x) => x.cd);
  if (memberCds.length < 2) {
    return { cd: base.cd, jumpSample: jump, unionPct: null, combined: false, exact: false };
  }
  const syn = _covCombineCds(memberCds);
  if (!syn || !syn.breadth_histogram) {
    return { cd: base.cd, jumpSample: jump, unionPct: null, combined: false, exact: false };
  }
  return {
    cd: syn,
    jumpSample: jump,
    unionPct: _breadthPctFromBins(syn.breadth_histogram),
    combined: true,
    exact: !!syn.__exactUnion,
  };
}
function _histFor(r) {
  return _histResolve(r).cd;
}
// Per-position coverage profile from a CONTIG_DATA entry's breadth histogram.
// Returns an array of 0–100 % values (one per genomic bin), or null.
function _posBins(cd) {
  const bh = cd && cd.breadth_histogram;
  if (bh && Array.isArray(bh.bins) && bh.bins.length) return bh.bins.map((v) => num(v));
  return null;
}
// Sparkline: per-position coverage profile when available, else depth-bin bars.
// Mostly-masked organisms (>= 50 % not scored, or Histograms → Breadth set to
// "Scored regions only"): profile the scored bases only, like the Histograms tab.
function _sparkScored(cd) {
  const bh = cd && cd.breadth_histogram;
  const sc = typeof ttScoredHist === "function" ? ttScoredHist(bh) : null;
  if (!sc) return null;
  const scope = (document.getElementById("hist-breadth-scope") || {}).value || "auto";
  if (scope === "full") return null;
  const mp = typeof ttMaskPct === "function" ? ttMaskPct(bh) : null;
  return scope === "scored" || (mp !== null && mp >= 50) ? sc._bins : null;
}
function _sparkHtml(cd) {
  const _scBins = _sparkScored(cd);
  const pos = _scBins ? _scBins.map((v) => num(v)) : _posBins(cd);
  if (pos && pos.length) {
    // Downsample to ~24 columns for a compact inline profile.
    const N = 24;
    const step = Math.max(1, Math.ceil(pos.length / N));
    // Region mask: columns mostly NOT scored are drawn grey over a hatched
    // underline so the masked share is visible at a glance.
    const mb = !_scBins && typeof ttMaskBins === "function" ? ttMaskBins(cd.breadth_histogram) : null;
    const mask = mb && mb.length === pos.length ? mb : null;
    const cols = [];
    for (let i = 0; i < pos.length; i += step) {
      const seg = pos.slice(i, i + step);
      const mseg = mask ? mask.slice(i, i + step) : null;
      cols.push({
        v: seg.reduce((s, v) => s + v, 0) / seg.length,
        m: mseg ? mseg.reduce((s, v) => s + v, 0) / mseg.length : 0,
      });
    }
    return (
      `<span class="spark spark-pos${mask ? " spark-masked" : ""}${_scBins ? " spark-scored" : ""}">` +
      cols
        .map(({ v, m }) => {
          const h = Math.max(1, Math.round((Math.min(100, v) / 100) * 16));
          const off = m >= 50;
          const c = off ? (v > 0 ? "#a5a5ae" : "#d6d6dc") : v >= 50 ? "#1c7ed6" : v > 0 ? "#74c0fc" : "#dee2e6";
          const ul = mask ? (m >= 50 ? "#8d8d96" : m > 0 ? "#c4c4cc" : "#4f8fd6") : null;
          return `<i style="height:${h}px;background:${c}${ul ? `;box-shadow:0 2px 0 ${ul}` : ""}"></i>`;
        })
        .join("") +
      "</span>"
    );
  }
  const hist = (cd && cd.depth_histogram) || {};
  const vals = _DEPTH_BINS.map((b) => num(hist[b]));
  const max = Math.max(1, ...vals);
  return (
    '<span class="spark">' +
    vals
      .map(
        (v, i) => `<i style="height:${Math.max(2, Math.round((v / max) * 16))}px;background:${_DEPTH_COLORS[i]}"></i>`,
      )
      .join("") +
    "</span>"
  );
}
// Hatched overlay of the NOT-scored bins (region masking) for the hover preview.
function _previewMaskSvg(cd, n, W, H) {
  const bh = cd && cd.breadth_histogram;
  const mb = typeof ttMaskBins === "function" ? ttMaskBins(bh) : null;
  if (!mb || mb.length !== n) return "";
  let out =
    `<defs><pattern id="pv-hatch" patternUnits="userSpaceOnUse" width="5" height="5" patternTransform="rotate(45)">` +
    `<rect width="5" height="5" fill="#e4e4e8"></rect><line x1="0" y1="0" x2="0" y2="5" stroke="#9a9aa1" stroke-width="1.8"></line></pattern></defs>`;
  const bw = W / Math.max(1, n - 1);
  for (let i = 0; i < n; ) {
    let j = i;
    const on = mb[i] >= 50;
    while (j + 1 < n && mb[j + 1] >= 50 === on) j++;
    if (on) {
      const x0 = Math.max(0, (i / Math.max(1, n - 1)) * W - bw / 2);
      const x1 = Math.min(W, (j / Math.max(1, n - 1)) * W + bw / 2);
      out += `<rect x="${x0.toFixed(1)}" y="0" width="${Math.max(1, x1 - x0).toFixed(
        1,
      )}" height="${H}" fill="url(#pv-hatch)" opacity="0.8"></rect>`;
    }
    i = j + 1;
  }
  return out;
}
function _previewScoredNote(cd) {
  const p = typeof ttMaskPct === "function" ? ttMaskPct(cd && cd.breadth_histogram) : null;
  return `<text x="90" y="66" font-size="7" text-anchor="middle" fill="#7a4f0e">scored regions only${
    p !== null ? ` (${ttFmtMaskPct(p)} of genome not scored)` : ""
  }</text>`;
}
function _previewMaskNote(cd) {
  const bh = cd && cd.breadth_histogram;
  const p = typeof ttMaskPct === "function" ? ttMaskPct(bh) : null;
  if (p === null) return "";
  const W = 180;
  return `<text x="${W / 2}" y="${(56 + 10).toFixed(
    0,
  )}" font-size="7" text-anchor="middle" fill="#6b6b73">hatched = not scored (${ttFmtMaskPct(p)} of genome)</text>`;
}
function _histPreviewHtml(r, cd) {
  const _scB = _sparkScored(cd);
  const pos = _scB ? _scB.map((v) => num(v)) : _posBins(cd);
  const head = `<b><i>${r["Detected Organism"]}</i></b><br><span style="color:#aaa">${r["Specimen ID"]}</span><br>`;
  if (pos && pos.length) {
    const W = 180,
      H = 56;
    const n = pos.length;
    const path = pos
      .map((v, i) => {
        const x = (i / Math.max(1, n - 1)) * W;
        const y = H - (Math.min(100, v) / 100) * H;
        return `${i === 0 ? "M" : "L"}${x.toFixed(1)},${y.toFixed(1)}`;
      })
      .join(" ");
    const area = `${path} L${W},${H} L0,${H} Z`;
    const bh = cd && cd.breadth_histogram;
    const binSzBp = (bh && bh.bin_size) || 0;
    const binSzFmt =
      binSzBp >= 1e6
        ? (binSzBp / 1e6).toFixed(2) + " Mb"
        : binSzBp >= 1e3
        ? (binSzBp / 1e3).toFixed(1) + " kb"
        : binSzBp + " bp";
    return (
      head +
      `<span style="color:#aaa;font-size:0.85em">% of each bin with ≥1× coverage · Y: 0–100%</span><br>` +
      `<svg width="${W}" height="${H + 12}">` +
      `<line x1="0" y1="0" x2="0" y2="${H}" stroke="#ccc" stroke-width="0.8"></line>` +
      `<text x="2" y="7" font-size="6" fill="#999">100%</text>` +
      `<text x="2" y="${H - 1}" font-size="6" fill="#999">0%</text>` +
      (_scB ? "" : _previewMaskSvg(cd, n, W, H)) +
      `<path d="${area}" fill="#d0ebff"></path>` +
      `<path d="${path}" fill="none" stroke="#1c7ed6" stroke-width="1"></path>` +
      `<text x="0" y="${H + 10}" font-size="7" fill="#666">start</text>` +
      (_scB ? _previewScoredNote(cd) : _previewMaskNote(cd)) +
      `<text x="${W}" y="${H + 10}" font-size="7" text-anchor="end" fill="#666">end</text>` +
      `</svg>` +
      `<div style="color:#777;font-size:0.72em;margin-top:3px;line-height:1.4">Genomic coverage based on the percent of each bin with at least 1× coverage across the reference genome.${
        binSzBp ? ` Bin size for this genome: <b>${binSzFmt}</b>.` : ""
      } Bin sizes vary by genome (~0.3 kb – ~70 kb); viral genomes typically have much smaller bins than bacterial, which can significantly affect histogram appearance.</div>` +
      `<span style="color:#888;font-size:0.78em">↗ click to open in Histogram tab</span>`
    );
  }
  const hist = (cd && cd.depth_histogram) || {};
  const vals = _DEPTH_BINS.map((b) => num(hist[b]));
  const max = Math.max(1, ...vals);
  const bw = 24,
    gap = 4,
    H = 60;
  let bars = "";
  vals.forEach((v, i) => {
    const h = Math.max(1, Math.round((v / max) * H));
    const x = i * (bw + gap);
    bars +=
      `<rect x="${x}" y="${H - h}" width="${bw}" height="${h}" fill="${_DEPTH_COLORS[i]}"></rect>` +
      `<text x="${x + bw / 2}" y="${H + 10}" font-size="7" text-anchor="middle" fill="#666">${_DEPTH_BINS[i]}</text>`;
  });
  return (
    head +
    `<span style="color:#aaa;font-size:0.85em">coverage-depth distribution (positions)</span><br>` +
    `<svg width="${(bw + gap) * 5}" height="${H + 14}">${bars}</svg>` +
    `<br><span style="color:#888;font-size:0.78em">↗ click to open in Histogram tab</span>`
  );
}

// Jump to the Histogram tab and pre-select a given organism + sample.
function _jumpToHistogram(organism, taxonId, sample) {
  const btn = document.getElementById("hist-tab-btn") || document.querySelector('.tab-btn[data-tab="histogram"]');
  if (!btn || btn.classList.contains("hidden")) return;
  btn.click();
  setTimeout(() => {
    const orgSel = document.getElementById("hist-org-sel");
    const sampleSel = document.getElementById("hist-sample-sel");
    const orgKey = `${organism}||${taxonId}`;
    if (orgSel && Array.from(orgSel.options).some((o) => o.value === orgKey)) {
      orgSel.value = orgKey;
      orgSel.dispatchEvent(new Event("change", { bubbles: true }));
    }
    setTimeout(() => {
      if (sampleSel && sample && Array.from(sampleSel.options).some((o) => o.value === sample)) {
        sampleSel.value = sample;
        sampleSel.dispatchEvent(new Event("change", { bubbles: true }));
      }
      if (window.drawHistogram) window.drawHistogram();
    }, 40);
  }, 60);
}

// Summary detection-table state
// Group-by-Sample is on by default, so default-sort by sample for clean grouping.
let _sumSortCol = "Specimen ID";
let _sumSortAsc = true;
let _sumPage = 0;
const _sumPinned = new Set();
function _sumPageSize() {
  const sel = document.getElementById("summary-page-size");
  return sel ? parseInt(sel.value) || 0 : 25;
}
function _sumRowKey(r) {
  return `${r["Specimen ID"]}||${r["Detected Organism"]}||${r["Taxonomic ID #"]}`;
}

function drawSummary() {
  const fd = filteredData();
  const samples = uniq(fd.map((r) => r["Specimen ID"] || "")).filter(Boolean);

  // ── KPI cards ──────────────────────────────────────────────────────
  const totalInput = samples.reduce((s, sn) => s + (parseFloat(_summaryMetaFor(sn, fd).total_reads) || 0), 0);
  // Whole-run input reads are deliberately independent of every report
  // filter, sample visibility, and specimen grouping. SAMPLE_META has one
  // entry per raw library, so summing it counts aligned + unaligned reads
  // exactly once even when the displayed rows have been merged.
  const totalInputUnfiltered = Object.keys(SAMPLE_META || {}).reduce(
    (s, sn) => s + (parseFloat((SAMPLE_META[sn] || {}).total_reads) || 0),
    0,
  );
  // Aligned reads must reflect what's actually shown in the (filtered / merged)
  // table below — e.g. searching "severe acute*" should sum only the matching
  // rows' "# Reads Aligned", and merging specimens should show the merged
  // row's already-summed total. SAMPLE_META's total_organism_reads is a
  // whole-sample, filter-blind figure and was overriding both of those cases,
  // so it's no longer used here.
  const totalOrg = fd.reduce((s, r) => s + num(r["# Reads Aligned"]), 0);
  let pctClass = totalInput > 0 ? ((totalOrg / totalInput) * 100).toFixed(1) + "%" : "N/A";
  if (pctClass === "0.0%" && totalOrg > 0) pctClass = "<0.1%";

  const uniqOrgs = new Set(fd.map((r) => r["Taxonomic ID #"] || "").filter(Boolean)).size;
  const uniqGenera = new Set(fd.map((r) => r["Genus"]).filter(Boolean)).size;
  const hcCount = new Set(
    fd.filter((r) => isTruthy(r["High Consequence"])).map((r) => r["Taxonomic ID #"] || r["Detected Organism"]),
  ).size;
  const platforms = uniq(samples.map((sn) => _summaryMetaFor(sn, fd).platform).filter((p) => p && p !== "unknown"));
  // Applied TASS cutoffs — per sample type when available, otherwise global fallback.
  const _kpiTypes = _tassTypeList();
  const _globalFallback = parseFloat((document.getElementById("filter-min") || {}).value) || 0;
  const _recCut = BEST_TASS_THRESH != null && !isNaN(BEST_TASS_THRESH) ? Number(BEST_TASS_THRESH) : null;
  let cutVal, cutSub, _typeVals;
  if (_kpiTypes.length > 0) {
    _typeVals = _kpiTypes.map((t) => ({
      type: t,
      applied: perTypeTass[t] != null ? perTypeTass[t] : _globalFallback,
      def: _defaultTassForType(t),
    }));
    const _appliedVals = _typeVals.map((tv) => tv.applied);
    const _allSame = _appliedVals.every((v) => v === _appliedVals[0]);
    if (_allSame) {
      cutVal = _appliedVals[0].toFixed(1);
      cutSub = _kpiTypes.length === 1 ? _kpiTypes[0] : "all types";
    } else {
      const _mn = _ttMin(_appliedVals),
        _mx = _ttMax(_appliedVals);
      cutVal = `${_mn.toFixed(0)}\u2013${_mx.toFixed(0)}`;
      cutSub = "by sample type";
    }
  } else {
    _typeVals = null;
    const appliedCut = _globalFallback;
    cutVal = appliedCut > 0 ? appliedCut.toFixed(1) : _recCut != null ? _recCut.toFixed(1) : "—";
    cutSub = _recCut != null ? `recommended ${_recCut.toFixed(1)}` : "applied filter";
  }

  const aReads = _fmtBig(totalOrg);
  const allReads = _fmtBig(totalInputUnfiltered);
  // Count unique taxa at the strain level (or the lowest level available).
  // DATA stacks Strain/Species/Genus rollup rows for the same organism
  // (sharing "Subkey"), and multiple distinct strains of one species share
  // that same Species/Genus proxy row (see _synthesizeHierarchy in
  // 23_filter_listeners.js) — so collapsing to one row per (Specimen, Subkey)
  // undercounts whenever a species has >1 strain in a sample. Instead: count
  // every Strain-level row's own taxid (never collapsed), and only fall back
  // to a Species/Genus taxid for a (Specimen, Subkey) group that has no
  // Strain-level row at all. This guarantees the total is never lower than
  // any Strain-level "Organisms" count derived from a subset of DATA.
  const _strainGroupKeys = new Set();
  for (const r of DATA) {
    if ((r["Level"] || "Strain") === "Strain") {
      _strainGroupKeys.add((r["Specimen ID"] || "") + "||" + (r["Subkey"] || r["Taxonomic ID #"] || ""));
    }
  }
  const _fallbackLevelRank = { Species: 2, Genus: 1 };
  const _fallbackTaxidByGroup = new Map();
  const _strainTaxids = new Set();
  for (const r of DATA) {
    const lvl = r["Level"] || "Strain";
    if (lvl === "Strain") {
      _strainTaxids.add(r["Taxonomic ID #"] || "");
      continue;
    }
    const gk = (r["Specimen ID"] || "") + "||" + (r["Subkey"] || r["Taxonomic ID #"] || "");
    if (_strainGroupKeys.has(gk)) continue; // covered by a Strain row already
    const rank = _fallbackLevelRank[lvl] || 0;
    const cur = _fallbackTaxidByGroup.get(gk);
    if (!cur || rank > cur.rank) {
      _fallbackTaxidByGroup.set(gk, { rank, taxid: r["Taxonomic ID #"] || "" });
    }
  }
  const total_taxa_notfilter = new Set(
    [..._strainTaxids, ...Array.from(_fallbackTaxidByGroup.values()).map((g) => g.taxid)].filter(Boolean),
  ).size;
  const _sizes = _sizeKpis();
  const cards = [
    {
      label: "Samples",
      value: samples.length,
      sub: platforms.length ? platforms.join(", ") : "",
      tipId: "kpi-tip-samples",
    },
    {
      label: "Total Reads",
      value: allReads.short,
      full: allReads.full,
      sub: "aligned + unaligned, without filters",
      tipId: "kpi-tip-reads",
    },
    ..._sizes.cards,
    {
      label: "% Classified",
      value: pctClass,
      sub: aReads.short + " aligned",
      subFull: aReads.full,
      tipId: "kpi-tip-pct",
    },
    // Organisms, genera and high-consequence counts share one card so the
    // KPI row stays a single line on typical screen widths.
    {
      label: "Detections",
      combo: [
        {
          key: "Organisms",
          value: _fmtInt(uniqOrgs),
          note: `of ${_fmtInt(total_taxa_notfilter)}`,
          title: `${_fmtInt(uniqOrgs)} organisms passing the filters, out of ${_fmtInt(
            total_taxa_notfilter,
          )} in the run`,
        },
        { key: "Genera", value: _fmtInt(uniqGenera), title: "Unique genera passing the filters" },
        {
          key: "High Consequence",
          value: _fmtInt(hcCount),
          hc: true,
          title: hcCount > 0 ? "" : "No flagged high-consequence pathogens",
        },
      ],
    },
    { label: "TASS Cutoff", value: cutVal, sub: cutSub, tipId: "kpi-tip-tass" },
  ];
  //  No Sample QC card here: flag state lives in the right panel (Sample QC /
  //  Flags) and on the sample rows / badges themselves. A KPI tile repeated it
  //  at the top of every Summary view, which is one place too many.
  const hcColor = hcCount > 0 ? "#c62828" : "#1565c0";
  const kpiRow = document.getElementById("summary-kpi-row");
  const infoIcon = `<i class="fas fa-circle-info" style="font-size:0.7em;opacity:0.45;margin-left:4px;vertical-align:middle"></i>`;
  const _comboCard = (c) =>
    `<div class="kpi-card kpi-combo${hcCount > 0 ? " kpi-combo-hc" : ""}">` +
    `<div class="kpi-label">${c.label}</div>` +
    c.combo
      .map(
        (it) =>
          `<div class="kpi-combo-row${it.hc ? " kpi-hc-row" + (hcCount > 0 ? " kpi-hc" : "") : ""}"${
            it.title ? ` title="${it.title}"` : ""
          }>` +
          `<span class="kpi-combo-key">${it.key}${it.hc && hcCount > 0 ? infoIcon : ""}</span>` +
          `<span class="kpi-combo-val"${it.hc ? ` style="color:${hcColor}"` : ""}>${it.value}` +
          (it.note ? `<span class="kpi-combo-note">${it.note}</span>` : "") +
          `</span></div>`,
      )
      .join("") +
    `</div>`;
  kpiRow.innerHTML = cards
    .map((c) =>
      c.combo
        ? _comboCard(c)
        : `<div class="kpi-card"${c.tipId ? ` id="${c.tipId}" style="cursor:help"` : ""}>` +
          `<div class="kpi-label">${c.label}${c.tipId || c.label === "High Consequence" ? infoIcon : ""}</div>` +
          `<div class="kpi-value"${c.full ? ` title="${c.full}"` : ""}>${c.value}</div>` +
          (c.sub ? `<div class="kpi-sub"${c.subFull ? ` title="${c.subFull}"` : ""}>${c.sub}</div>` : "") +
          (c.sub2 ? `<div class="kpi-sub"${c.sub2Full ? ` title="${c.sub2Full}"` : ""}>${c.sub2}</div>` : "") +
          `</div>`,
    )
    .join("");

  // High-consequence KPI hover (the HC row of the Detections card): keep this compact so it cannot cover the
  // top of the summary page when many samples have flagged detections.
  const hcCard = kpiRow.querySelector(".kpi-hc");
  if (hcCard) {
    const byOrg = new Map();
    const hcSamples = new Set();
    fd.filter((r) => isTruthy(r["High Consequence"])).forEach((r) => {
      const org = r["Detected Organism"] || r["Taxonomic ID #"] || "Unknown";
      if (!byOrg.has(org)) byOrg.set(org, { samples: new Set(), maxTass: 0 });
      const entry = byOrg.get(org);
      if (r["Specimen ID"]) {
        entry.samples.add(r["Specimen ID"]);
        hcSamples.add(r["Specimen ID"]);
      }
      const tass = parseFloat(r["TASS Score"]) || 0;
      if (tass > entry.maxTass) entry.maxTass = tass;
    });
    // Sort organisms by descending sample count
    const orgRows = Array.from(byOrg.entries())
      .sort((a, b) => b[1].samples.size - a[1].samples.size)
      .map(
        ([org, entry]) =>
          `<tr>` +
          `<td style="text-align:right;padding-right:6px;font-weight:600;color:#ffb3b3">${entry.samples.size}</td>` +
          `<td style="text-align:left;padding-right:10px">${org}</td>` +
          `<td style="text-align:right;color:#ffd580;font-weight:600;white-space:nowrap">${
            entry.maxTass > 0 ? entry.maxTass.toFixed(1) : "—"
          }</td>` +
          `</tr>`,
      )
      .join("");
    const tip =
      `<b style="color:#ffb3b3">High-consequence detections</b><br>` +
      `<span style="font-size:0.85em;color:#ccc">${_fmtInt(byOrg.size)} unique organism${
        byOrg.size === 1 ? "" : "s"
      } &nbsp;·&nbsp; ${_fmtInt(hcSamples.size)} sample${hcSamples.size === 1 ? "" : "s"}</span>` +
      `<table style="margin-top:6px;border-collapse:collapse;width:100%">` +
      `<tr style="color:#aaa;font-size:0.8em"><td style="text-align:right;padding-right:6px"># Samples</td><td style="padding-right:10px">Organism</td><td style="text-align:right">Max TASS</td></tr>` +
      orgRows +
      `</table>`;
    hcCard.style.cursor = "help";
    hcCard.addEventListener("mouseover", (ev) => showTip(tip, ev));
    hcCard.addEventListener("mousemove", moveTip);
    hcCard.addEventListener("mouseout", hideTip);
  }

  // ── KPI tooltips: Samples ──────────────────────────────────────────
  const sampCard = document.getElementById("kpi-tip-samples");
  if (sampCard) {
    const sampRows = samples
      .map((sn) => {
        const m = _summaryMetaFor(sn, fd);
        const reads = m.total_reads ? _fmtBig(m.total_reads).short : "—";
        const plat = m.platform && m.platform !== "unknown" ? m.platform : "";
        return (
          `<tr><td style="padding:2px 8px 2px 0;white-space:nowrap;color:#e0e0e0">${sn}</td>` +
          `<td style="padding:2px 8px 2px 0;text-align:right;color:#90caf9">${reads}</td>` +
          `<td style="padding:2px 0;color:#aaa;font-size:0.85em">${plat}</td></tr>`
        );
      })
      .join("");
    const sampTip =
      `<b style="color:#90caf9">Samples in view</b> <span style="color:#aaa;font-size:0.85em">(${samples.length})</span><br>` +
      `<table style="margin-top:5px;border-collapse:collapse">` +
      `<tr style="color:#888;font-size:0.78em"><td style="padding-right:8px">Name</td><td style="padding-right:8px;text-align:right">Reads</td><td>Platform</td></tr>` +
      sampRows +
      `</table>`;
    sampCard.addEventListener("mouseover", (ev) => showTip(sampTip, ev));
    sampCard.addEventListener("mousemove", moveTip);
    sampCard.addEventListener("mouseout", hideTip);
  }

  // ── KPI tooltips: Input Data / Reference DB ────────────────────────
  Object.entries(_sizes.tips).forEach(([id, html]) => {
    const card = document.getElementById(id);
    if (!card) return;
    card.addEventListener("mouseover", (ev) => showTip(html, ev));
    card.addEventListener("mousemove", moveTip);
    card.addEventListener("mouseout", hideTip);
  });

  // ── KPI tooltips: Total Reads ──────────────────────────────────────
  const readsCard = document.getElementById("kpi-tip-reads");
  if (readsCard) {
    const rRows = samples
      .map((sn) => {
        const r = fd.filter((row) => row["Specimen ID"] === sn).reduce((s, row) => s + num(row["# Reads Aligned"]), 0);
        const pct = totalOrg > 0 ? ((r / totalOrg) * 100).toFixed(1) + "%" : "—";
        return (
          `<tr><td style="padding:2px 8px 2px 0;white-space:nowrap;color:#e0e0e0">${sn}</td>` +
          `<td style="padding:2px 4px;text-align:right;color:#90caf9">${_fmtBig(r).short}</td>` +
          `<td style="padding:2px 0;color:#aaa;text-align:right">${pct}</td></tr>`
        );
      })
      .join("");
    const readsTip =
      `<b style="color:#90caf9">Reads aligned in the filtered view</b><br>` +
      `<span style="color:#aaa;font-size:0.85em">Sum of the Reads column for the rows currently shown: ${aReads.full}</span><br>` +
      `<span style="color:#aaa;font-size:0.85em">Whole-run input reads (aligned + unaligned, no filters): ${allReads.full}</span><br>` +
      `<table style="margin-top:5px;border-collapse:collapse">` +
      `<tr style="color:#888;font-size:0.78em"><td style="padding-right:8px">Sample</td><td style="padding-right:4px;text-align:right">Aligned</td><td style="text-align:right">Share</td></tr>` +
      rRows +
      `</table>`;
    readsCard.addEventListener("mouseover", (ev) => showTip(readsTip, ev));
    readsCard.addEventListener("mousemove", moveTip);
    readsCard.addEventListener("mouseout", hideTip);
  }

  // ── KPI tooltips: % Classified ─────────────────────────────────────
  const pctCard = document.getElementById("kpi-tip-pct");
  if (pctCard) {
    const pctRows = samples
      .map((sn) => {
        const inp = parseFloat(_summaryMetaFor(sn, fd).total_reads) || 0;
        // Aligned reads for just this sample's rows in the currently
        // filtered/merged table — mirrors the headline totalOrg above,
        // rather than the sample's whole-run (filter-blind) total.
        const aln = fd.filter((r) => r["Specimen ID"] === sn).reduce((s, r) => s + num(r["# Reads Aligned"]), 0);
        const p = inp > 0 ? ((aln / inp) * 100).toFixed(1) + "%" : "—";
        return (
          `<tr><td style="padding:2px 8px 2px 0;white-space:nowrap;color:#e0e0e0">${sn}</td>` +
          `<td style="padding:2px 4px;text-align:right;color:#90caf9">${p}</td>` +
          `<td style="padding:2px 0;color:#aaa;text-align:right;font-size:0.85em">${_fmtBig(aln).short} / ${
            _fmtBig(inp).short
          }</td></tr>`
        );
      })
      .join("");
    const pctTip =
      `<b style="color:#90caf9">% Classified</b><br>` +
      `<span style="color:#aaa;font-size:0.85em">Reads assigned to any organism ÷ total input reads</span><br>` +
      `<table style="margin-top:5px;border-collapse:collapse">` +
      `<tr style="color:#888;font-size:0.78em"><td style="padding-right:8px">Sample</td><td style="padding-right:4px;text-align:right">% Class.</td><td style="text-align:right">Aligned / Total</td></tr>` +
      pctRows +
      `</table>`;
    pctCard.addEventListener("mouseover", (ev) => showTip(pctTip, ev));
    pctCard.addEventListener("mousemove", moveTip);
    pctCard.addEventListener("mouseout", hideTip);
  }

  // ── KPI tooltips: TASS Cutoff ──────────────────────────────────────
  const tassCard = document.getElementById("kpi-tip-tass");
  if (tassCard) {
    let tassTip =
      `<b style="color:#90caf9">TASS Cutoff</b><br>` +
      `<span style="color:#ccc;font-size:0.88em">Threat Agnostic Sentinel Surveillance (TASS) score cutoff.<br>` +
      `Detections below this score are hidden across all tabs.</span><br><br>`;
    if (_typeVals && _typeVals.length > 0) {
      tassTip +=
        `<table style="border-collapse:collapse;font-size:0.88em;width:100%">` +
        `<tr>` +
        `<th style="color:#90caf9;font-weight:500;text-align:left;padding-bottom:4px;padding-right:12px">Type</th>` +
        `<th style="color:#90caf9;font-weight:500;text-align:right;padding-bottom:4px;padding-right:12px">Applied</th>` +
        `<th style="color:#90caf9;font-weight:500;text-align:right;padding-bottom:4px">Default</th>` +
        `</tr>` +
        _typeVals
          .map((tv) => {
            const changed = Math.round(tv.applied) !== Math.round(tv.def);
            return (
              `<tr>` +
              `<td style="color:#fff;text-transform:capitalize;padding-right:12px;padding-bottom:2px">${tv.type}</td>` +
              `<td style="color:${
                changed ? "#ffb74d" : "#a5d6a7"
              };font-weight:700;text-align:right;padding-right:12px">${tv.applied.toFixed(0)}</td>` +
              `<td style="color:#78909c;text-align:right">${tv.def.toFixed(0)}</td>` +
              `</tr>`
            );
          })
          .join("") +
        `</table>` +
        `<div style="margin-top:6px;font-size:0.78em;color:#607d8b">Orange = modified from default · Green = at default</div>`;
    } else {
      tassTip +=
        `<table style="border-collapse:collapse;font-size:0.88em">` +
        `<tr><td style="color:#aaa;padding-right:8px">Applied cutoff</td><td style="color:#fff;font-weight:700">${cutVal}</td></tr>` +
        (_recCut != null
          ? `<tr><td style="color:#aaa;padding-right:8px">Recommended</td><td style="color:#90caf9;font-weight:700">${_recCut.toFixed(
              1,
            )}</td></tr>`
          : "") +
        `</table>`;
    }
    tassCard.addEventListener("mouseover", (ev) => showTip(tassTip, ev));
    tassCard.addEventListener("mousemove", moveTip);
    tassCard.addEventListener("mouseout", hideTip);
  }

  // ── Detections table (sortable / paginated / groupable) ────────────
  _renderSummaryTable(fd);

  // ── Genera comparison stacked bar chart ────────────────────────────
  _drawSummaryGenera(fd, samples);

  // ── Annotation summary (only if protein/VF-AMR enabled) ────────────
  _drawSummaryAnnotation(fd);

  // ── Cross-sample organism analysis (aggregate / PCA / co-occurrence)
  _drawCrossSample(fd, samples);
}

const _SUM_COLS = [
  {
    key: "Detected Organism",
    label: "Organism",
    align: "left",
    tip: "<b>Organism</b><br>Detected organism name for this row at the current view level (Strain/Species/Genus).<br><br><span style='color:#ccc'>Includes badges for risk/level/rescue context. Click row to pin for comparison.<br>Grey line: the organism's other names (scientific, common, equivalent, from NCBI Taxonomy) when it has any; hover it to see them all. <i class='fas fa-image'></i> = a reference picture. Choose which comes first under <b>Names</b> above the table.</span>",
  },
  {
    key: "TASS Score",
    label: "TASS",
    align: "right",
    num: true,
    tip:
      TT_TASS_TIP +
      "<br><br><span style='color:#ccc'>This is the primary score used by the cutoff filter. Rows below cutoff are hidden unless rescued by rollup logic or VF/AMR exceptions. For region-masked samples this is the masked score; hover a value to see the TASS before masking.</span>",
  },
  {
    key: "_spark",
    label: "Breadth of Coverage",
    align: "center",
    nosort: true,
    tip: "<b>Breadth of Coverage</b><br>Mini coverage sparkline for this detection. It summarizes where reads cover the reference genome (position-based breadth).<br><br><span style='color:#ccc'>Hover the sparkline for quick distribution context. Click it to jump to the Histogram tab for full detail.</span>",
  },
  {
    key: "Specimen ID",
    label: "Sample",
    align: "left",
    tip: "<b>Sample</b><br>Specimen identifier this detection belongs to.<br><br><span style='color:#ccc'>Use with grouping and filters to compare organisms within or across samples.</span>",
  },
  {
    key: "Microbial Category",
    label: "Category",
    align: "left",
    tip: "<b>Category</b><br>Microbial category assigned to the detection (for triage/risk grouping).<br><br><span style='color:#ccc'>Useful for narrowing views to clinically relevant classes.</span>",
  },
  {
    key: "Potential Hosts",
    label: "Host",
    align: "left",
    host: true,
    tip: "<b>Host</b><br>Potential hosts of the organism, as listed by NCBI Taxonomy.<br><br><span style='color:#ccc'>General knowledge about the organism, not a finding in this sample. NCBI lists hosts for viruses mostly: <b>—</b> means not listed, not that there is no host. Filter by host in the right panel.</span>",
  },
  {
    key: "_rescue",
    label: "Rescue",
    align: "center",
    nosort: true,
    tip: "<b>Rescue</b><br>Shows whether a row passes on its own or is kept via rollup.<br><br><span style='color:#ccc'><b>pass</b>: row TASS passes cutoff.<br><b>↑ species / ↑ genus</b>: row TASS is below cutoff, but parent Species/Genus TASS passes.<br><b>below</b>: no rescue at current threshold.</span>",
  },
  {
    key: "_vfamr",
    label: "VF / AMR",
    align: "center",
    nosort: true,
    tip: "<b>VF / AMR</b><br>Presence/count summary of virulence-factor and antimicrobial-resistance gene hits linked to this detection's genus/sample context.<br><br><span style='color:#ccc'>Hover cells to see gene details. Click to jump to the VF/AMR view filtered to the relevant genus.</span>",
  },
  {
    key: "_novelty",
    label: "Novelty",
    align: "center",
    nosort: true,
    tip: "<b>Novelty</b><br>Indicates whether this organism's genus or species has reference-free novelty signal in the same sample, based on the Novelty tab classifier.<br><br><span style='color:#ccc'><b>● gen</b>: genus-level novelty candidate detected.<br><b>● sp</b>: species-level novelty candidate detected.<br><b>—</b>: no novelty signal for this lineage.<br><br>Matched by name (taxid when available). Open the Novelty tab for full details.</span>",
  },
  {
    key: "% Reads",
    label: "% Reads",
    align: "right",
    num: true,
    tip: "<b>% Reads</b><br>Percent of reads in the sample attributed to this detection row.<br><br><span style='color:#ccc'>Higher values indicate larger representation in that sample.</span>",
  },
  {
    key: "__hmpSortZ",
    label: "Healthy (HMP)",
    align: "center",
    num: true,
    hmp: true,
    tip: "<b>Healthy (HMP)</b><br>How this organism's abundance compares with healthy subjects at the same body site (HMP reference distributions) — the outlier information shown in the ODR PDF.<br><br><span style='color:#ccc'>Grey bar: healthy 5–95% range, box = interquartile range, tick = median (log scale). Dot: this sample's % reads — <b style='color:#2b8a3e'>green</b> within the healthy range (row faded, ◆ n (p%) marker), <b style='color:#e8590c'>orange</b> elevated (z ≥ threshold), <b style='color:#ff6b6b'>red</b> never seen in healthy subjects (<i>new</i>). <b style='color:#ff6b6b'>sterile site</b>: blood / plasma / WB / CSF-type samples, where no organism is expected in health (HMP has no distribution). Sort orders by z-score. Hover a cell for the full distribution.</span>",
  },
  {
    key: "# Reads Aligned",
    label: "Reads",
    align: "right",
    num: true,
    tip: "<b>Reads</b><br>Absolute read count aligned/assigned to this row.<br><br><span style='color:#ccc'>Pair with % Reads to compare abundance across different sequencing depths.</span>",
  },
  {
    key: "Breadth %",
    label: "Breadth %",
    align: "right",
    num: true,
    tip: "<b>Breadth %</b><br>Percent of the reference breadth covered by reads for this row.<br><br><span style='color:#ccc'>Higher breadth generally increases confidence that the organism signal is real. In a masked sample it is the breadth of the <b>scored</b> bases only (see Not scored %).</span>",
  },
  {
    key: "Masked bp %",
    label: "Not scored %",
    align: "right",
    num: true,
    mask: true,
    tip: "<b>Not scored %</b><br>Region masking: the share of this organism's genome that was <b>not considered</b> for TASS — masked bases (--mask_bed / --mask_fasta / --fcs) or, in target mode (--mask_products, target BEDs), everything outside the targets.<br><br><span style='color:#ccc'>Breadth %, depth and Gini are computed over the remaining bases. The bar shows the masked share; the hover gives bp and masked reads. Shown only when a sample in the report was masked.</span>",
  },
  {
    key: "Sample Type",
    label: "Sample Type",
    align: "left",
    tip: "<b>Sample Type</b><br>Body site / specimen-type metadata for the sample.<br><br><span style='color:#ccc'>Can change applied TASS cutoff when per-type thresholds are enabled.</span>",
  },
  {
    key: "_kw",
    label: "Keywords",
    align: "left",
    nosort: true,
    tip: "<b>Keywords</b><br>Quick tags extracted from organism metadata and annotations (e.g., AMR, virulence, respiratory).<br><br><span style='color:#ccc'>A rapid scan aid for triage and communication.</span>",
  },
];

// "Not scored %" cell: share of the genome left out of scoring by region
// masking, as a number + a small bar; the hover gives bp and masked reads.
function _maskCellHTML(r) {
  const v = r["Masked bp %"];
  if (v === null || v === undefined || v === "") return '<td style="text-align:right;color:#ccc">—</td>';
  const pct = Math.max(0, Math.min(100, num(v)));
  const full = num(r["Full Genome Length (bp)"]);
  const mbp = num(r["Masked bp"]);
  const mr = num(r["Masked Reads"]);
  const mrp = num(r["Masked Reads %"]);
  const tip =
    `${pct.toFixed(2)}% of the genome not considered` +
    (full > 0 ? ` (${_fmtInt(mbp)} of ${_fmtInt(full)} bp; ${_fmtInt(Math.max(0, full - mbp))} bp scored)` : "") +
    (mr > 0 || mrp > 0 ? `. ${_fmtInt(mr)} reads (${mrp.toFixed(1)}%) fell in that space and were not scored.` : ".");
  return (
    `<td style="text-align:right;white-space:nowrap" title="${tip.replace(/"/g, "&quot;")}">` +
    `${ttFmtMaskPct(pct).replace("%", "")}` +
    `<span style="display:inline-block;width:34px;height:6px;margin-left:4px;vertical-align:middle;background:#eceae4;border-radius:2px;overflow:hidden">` +
    `<span style="display:block;height:100%;width:${pct.toFixed(1)}%;background:#9a9aa1"></span></span></td>`
  );
}

function _summaryRescueCellHTML(row, rowKey) {
  const pi = rowPassInfo(row);
  if (!pi || isNaN(pi.strain)) return '<span style="color:#adb5bd">-</span>';

  const strainTxt = isNaN(pi.strain) ? "?" : pi.strain.toFixed(1);
  const speciesTxt = isNaN(pi.species) ? "?" : pi.species.toFixed(1);
  const genusTxt = isNaN(pi.genus) ? "?" : pi.genus.toFixed(1);
  const rkAttr = rowKey ? ` data-rk="${String(rowKey).replace(/"/g, "&quot;")}"` : "";

  if (pi.rescued && pi.rescueLevel === "genus") {
    return `<span class="sum-rescue-chip"${rkAttr} style="display:inline-block;font-size:9px;font-weight:700;padding:0 5px;border-radius:10px;line-height:1.5;background:#f3e5f5;color:#6a1b9a;cursor:help"
            title="Rescued at genus level: row TASS ${strainTxt} is below cutoff ${pi.thr}, but Genus TASS ${genusTxt} passes. Species TASS ${speciesTxt}.">&#x2191; genus</span>`;
  }
  if (pi.rescued) {
    return `<span class="sum-rescue-chip"${rkAttr} style="display:inline-block;font-size:9px;font-weight:700;padding:0 5px;border-radius:10px;line-height:1.5;background:#ffe0b2;color:#c2410c;cursor:help"
            title="Rescued at species level: row TASS ${strainTxt} is below cutoff ${pi.thr}, but Species TASS ${speciesTxt} passes. Genus TASS ${genusTxt}.">&#x2191; species</span>`;
  }
  if (pi.strainPass) {
    return `<span class="sum-rescue-chip"${rkAttr} style="display:inline-block;font-size:9px;font-weight:700;padding:0 5px;border-radius:10px;line-height:1.5;background:#e8f5e9;color:#2e7d32;cursor:help"
            title="Passes on own evidence: row TASS ${strainTxt} is at or above cutoff ${pi.thr}.">pass</span>`;
  }
  return `<span class="sum-rescue-chip"${rkAttr} style="display:inline-block;font-size:9px;font-weight:700;padding:0 5px;border-radius:10px;line-height:1.5;background:#ffebee;color:#c62828;cursor:help"
          title="Below cutoff: row TASS ${strainTxt}, cutoff ${pi.thr}. Species TASS ${speciesTxt}; Genus TASS ${genusTxt}.">below</span>`;
}

function _summaryRescueTipHTML(row) {
  const pi = rowPassInfo(row);
  if (!pi || isNaN(pi.strain)) return null;

  const sName = row["Specimen ID"] || "";
  const org = row["Detected Organism"] || "Unknown";
  const lvl = row["Level"] || "Strain";
  const taxid = row["Taxonomic ID #"] || "";
  const strain = isNaN(pi.strain) ? 0 : pi.strain;
  const species = isNaN(pi.species) ? 0 : pi.species;
  const genus = isNaN(pi.genus) ? 0 : pi.genus;
  const status = pi.rescued
    ? `Rescued by ${pi.rescueLevel}`
    : pi.strainPass
    ? "Passes on own evidence"
    : "Below cutoff";
  const statusColor = pi.rescued ? "#c2410c" : pi.strainPass ? "#2e7d32" : "#c62828";
  const maxDen = Math.max(1, pi.thr, strain, species, genus);
  const bar = (v, color) =>
    `<span style="display:inline-block;width:64px;height:6px;background:#eceff1;border-radius:3px;overflow:hidden;vertical-align:middle;margin-left:6px"><span style="display:inline-block;height:100%;width:${Math.min(
      100,
      (Math.max(0, v) / maxDen) * 100,
    ).toFixed(1)}%;background:${color}"></span></span>`;

  let html =
    `<div style="font-weight:700;margin-bottom:4px;color:#90caf9">Rescue Summary</div>` +
    `<div style="margin-bottom:5px"><i>${_novEsc(org)}</i><br><span style="color:#b0bec5">${_novEsc(
      sName,
    )}</span><span style="color:#90a4ae"> · ${_novEsc(lvl)}${
      taxid ? ` · taxid ${_novEsc(String(taxid))}` : ""
    }</span></div>` +
    `<div style="font-size:0.9em;margin-bottom:6px"><b style="color:${statusColor}">${status}</b> · cutoff <b>${pi.thr.toFixed(
      1,
    )}</b></div>` +
    `<table style="border-collapse:collapse;font-size:0.82em;width:100%">` +
    `<tr><td style="padding:1px 8px 1px 0;color:#ffd580">Strain</td><td style="padding:1px 0;text-align:right">${strain.toFixed(
      1,
    )}${bar(strain, "#1971c2")}</td></tr>` +
    `<tr><td style="padding:1px 8px 1px 0;color:#ffd580">Species</td><td style="padding:1px 0;text-align:right">${species.toFixed(
      1,
    )}${bar(species, "#c2410c")}</td></tr>` +
    `<tr><td style="padding:1px 8px 1px 0;color:#ffd580">Genus</td><td style="padding:1px 0;text-align:right">${genus.toFixed(
      1,
    )}${bar(genus, "#6a1b9a")}</td></tr>` +
    `</table>`;

  // Row-linked novelty context (per relevant genus), so values differ per row.
  const genusNameRaw = (row["Genus Name"] || row["Genus"] || "").trim();
  const genusKey = genusNameRaw.toLowerCase();
  if (genusKey) {
    const closed = _novClosedGenus(sName) || {};
    const c = closed[genusKey] || null;
    const cand = (
      ((_novSamples()[sName] || {}).candidates || []).filter((x) => (x.rank || "").toLowerCase() === "genus") || []
    ).find((x) => ((x.name || "").trim().toLowerCase() || "") === genusKey);
    const bucket =
      c && cand ? "Both" : c ? "Aligned only" : cand ? `${_novClsShort()} only` : "No genus novelty evidence";
    const bucketColor = c && cand ? "#1864ab" : c ? "#d9480f" : cand ? "#2b8a3e" : "#9e9e9e";
    const cReads = c ? +c.reads || 0 : 0;
    const cPct = c ? +c.pct || 0 : 0;
    const mmReads = cand ? +cand.reads || 0 : 0;
    const mmFracS = cand ? (+cand.frac_of_sample || 0) * 100 : 0;
    const mmFracHr = cand ? (+cand.frac_of_highrank || 0) * 100 : 0;
    html +=
      `<div style="margin-top:6px;padding-top:6px;border-top:1px solid rgba(255,255,255,0.16)">` +
      `<div style="font-weight:700;color:#90caf9;margin-bottom:3px">Row-linked Genus Context</div>` +
      `<div style="font-size:0.8em;color:#cfd8dc;margin-bottom:3px"><i>${_novEsc(
        genusNameRaw,
      )}</i> · <b style="color:${bucketColor}">${_novEsc(bucket)}</b></div>` +
      `<table style="border-collapse:collapse;font-size:0.8em;width:100%">` +
      `<tr><td style="padding:1px 8px 1px 0;color:#90caf9">Aligned reads</td><td style="text-align:right">${
        c ? cReads.toLocaleString() : "-"
      }</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#90caf9">Aligned % reads</td><td style="text-align:right">${
        c ? cPct.toFixed(3) + "%" : "-"
      }</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#f59f00">${_novEsc(
        _novClsShort(),
      )} ${_novUnit()}</td><td style="text-align:right">${cand ? mmReads.toLocaleString() : "-"}</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#f59f00">${_novEsc(
        _novClsShort(),
      )} % of ${_novUnit()}</td><td style="text-align:right">${cand ? mmFracS.toFixed(3) + "%" : "-"}</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#f59f00">${_novEsc(
        _novClsShort(),
      )} % genus+ pool</td><td style="text-align:right">${cand ? mmFracHr.toFixed(1) + "%" : "-"}</td></tr>` +
      `</table>` +
      `</div>`;
  }

  const ns = _novSamples();
  const nSm = (ns && ns[sName] && ns[sName].summary) || null;
  if (nSm && typeof _novMcFractions === "function") {
    const fr = _novMcFractions(nSm);
    const pct = (x) => `${((x || 0) * 100).toFixed(1)}%`;
    html +=
      `<div style="margin-top:6px;padding-top:6px;border-top:1px solid rgba(255,255,255,0.16)">` +
      `<div style="font-weight:700;color:#90caf9;margin-bottom:3px">Sample-level Method Split</div>` +
      `<table style="border-collapse:collapse;font-size:0.8em;width:100%">` +
      `<tr><td style="padding:1px 8px 1px 0;color:#90caf9">Aligned</td><td style="text-align:right">${pct(
        fr.align,
      )}</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#2f9e44">${_novEsc(
        _novClsShort(),
      )} (all)</td><td style="text-align:right">${pct((fr.mmSp || 0) + (fr.mmHr || 0))}</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#f59f00">${_novEsc(
        _novClsShort(),
      )} genus+</td><td style="text-align:right">${pct(fr.mmHr)}</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#9e9e9e">Kraken2 only</td><td style="text-align:right">${pct(
        fr.k2only,
      )}</td></tr>` +
      `<tr><td style="padding:1px 8px 1px 0;color:#b71c1c">Dark matter</td><td style="text-align:right">${pct(
        fr.dark,
      )}</td></tr>` +
      `</table>` +
      `</div>`;
  }
  return html;
}

/** Share of `part` in `whole` as text; a small share is never rounded to 0 % or 100 %. */
function _fmtShare(part, whole) {
  const p = (part / whole) * 100;
  if (p > 0 && p < 0.1) return "<0.1%";
  if (p < 100 && p > 99.9) return ">99.9%";
  return p === 0 || p === 100 ? `${p}%` : `${p.toFixed(1)}%`;
}
/** Read counts beside the sample name in a group row. Whole-sample numbers, so
    they do not change with the filters. "Classified" = aligned to an organism, as
    in the % Classified card; the last share uses the Total Reads card's number.
    Empty when the sample has no input read count (e.g. a plain table upload). */
function _sampleReadStatsHTML(sample, fd) {
  const m = _summaryMetaFor(sample, fd);
  const total = parseFloat(m.total_reads) || 0;
  if (!total) return "";
  const all = Object.values(SAMPLE_META || {}).reduce((s, x) => s + (parseFloat((x || {}).total_reads) || 0), 0);
  const cls = parseFloat(m.total_organism_reads != null ? m.total_organism_reads : m.aligned_reads);
  const known = !isNaN(cls);
  const classified = Math.min(cls, total);
  const line = (label, n, of) =>
    `<tr><td style="padding:1px 12px 1px 0">${label}</td><td style="text-align:right">${_fmtInt(n)}</td>` +
    `<td style="padding-left:10px;text-align:right;color:#90caf9">${of ? _fmtShare(n, of) : ""}</td></tr>`;
  const tip =
    `<b style="color:#90caf9">Reads in ${ttAttrEsc(sample)}</b><table class="fam-tass-tbl">` +
    line("Total input reads", total) +
    (known ? line("Classified", classified, total) + line("Unclassified", total - classified, total) : "") +
    line("All reads in this report", all) +
    `</table><div style="max-width:320px;color:#ccc;font-size:0.9em">Classified = aligned to an organism's reference. ` +
    `Unclassified = every other input read, for example host or unknown. Whole sample: filters ` +
    `and cutoffs do not change these numbers. "All reads" counts every sample in the report, hidden ones and ` +
    `controls too.</div>`;
  return (
    `<span class="grp-stats" data-fam-tip="${ttAttrEsc(tip)}"><b>${_fmtInt(total)}</b> reads` +
    (known
      ? ` · <b>${_fmtShare(classified, total)}</b> classified · <b>${_fmtShare(
          total - classified,
          total,
        )}</b> unclassified`
      : "") +
    ` · <b>${_fmtShare(total, all)}</b> of all reads in report</span>`
  );
}

function _renderSummaryTable(fd) {
  if (typeof ttOrganismNames !== "undefined") ttOrganismNames.sync(); // uploads can bring names
  const wrap = document.getElementById("summary-top-wrap");
  // Append faded below-cutoff rows that carry VF/AMR hits (toggle-gated).
  const _belowExtra = _belowCutoffExtraRows();
  if (_belowExtra.length) fd = fd.concat(_belowExtra);
  // Append faded sub-threshold (aligned) + no-alignment novelty rows (toggle-gated).
  const _novSubExtra = _noveltySubThresholdExtraRows();
  if (_novSubExtra.length) fd = fd.concat(_novSubExtra);
  // Append indicator rows for samples with VF/AMR hits but no detection rows.
  const _vfOnlySum = _vfamrOnlySampleRows(fd);
  if (_vfOnlySum.length) fd = fd.concat(_vfOnlySum);
  // Append "there are also hits for organisms not in this table" rows for
  // samples that DO have detections (the no-detection case is handled above).
  const _vfExtraSum = _vfamrExtraSampleRows(fd);
  if (_vfExtraSum.length) fd = fd.concat(_vfExtraSum);
  // Append novelty-only indicator rows for samples with novelty genus evidence.
  const _novOnlySum = _noveltyOnlySampleRows(fd);
  if (_novOnlySum.length) fd = fd.concat(_novOnlySum);
  // ...and the compact "novelty signal for genera not in this table" rows.
  const _novExtraSum = _noveltyExtraSampleRows(fd);
  if (_novExtraSum.length) fd = fd.concat(_novExtraSum);
  // Append empty-sample indicator rows for samples with no detections at all.
  const _emptyOnlySum = _emptyOnlySampleRows(fd);
  if (_emptyOnlySum.length) fd = fd.concat(_emptyOnlySum);
  // "Annotation hits" filter: keep only detection rows carrying a hit in the
  // chosen category. VF/AMR indicator rows stay (they ARE annotation hits);
  // novelty / empty-sample indicator rows go.
  fd = _applySumAnnotFilter(fd);
  // Show rollup hint only when rescued rows are actually present
  const _sumRollupHint = document.getElementById("sum-rollup-hint");
  if (_sumRollupHint) {
    const _hasRescued =
      ROLLUP_PASS &&
      fd.some((r) => {
        const p = rowPassInfo(r);
        return p && p.rescued;
      });
    _sumRollupHint.style.display = _hasRescued ? "" : "none";
  }
  // Legend: show all three badges when rollup on; single current-level badge when off
  const _legendRollup = document.getElementById("sum-level-legend-rollup");
  const _legendSimple = document.getElementById("sum-level-legend-simple");
  if (_legendRollup) _legendRollup.style.display = ROLLUP_PASS ? "" : "none";
  if (_legendSimple) {
    _legendSimple.style.display = ROLLUP_PASS ? "none" : "";
    if (!ROLLUP_PASS) {
      const _vl = document.getElementById("view-level")?.value || "Strain";
      const _lvlStyles = {
        Strain: ["#e3f2fd", "#1565c0"],
        Species: ["#f3e5f5", "#6a1b9a"],
        Genus: ["#e8f5e9", "#2e7d32"],
      };
      const _ls = _lvlStyles[_vl] || ["#f5f5f5", "#555"];
      _legendSimple.innerHTML = `<span style="display:inline-block;font-size:9px;font-weight:700;padding:0 4px;border-radius:3px;vertical-align:middle;line-height:1.5;background:${_ls[0]};color:${_ls[1]};border:1px solid ${_ls[1]}44">${_vl}</span> = taxonomic level of the row`;
    }
  }
  if (!fd.length) {
    wrap.innerHTML = '<p style="color:#888;padding:1em">No organisms match the current filters.</p>';
    _updateSummaryPager(0, 0, 0, 0);
    return;
  }
  const grouped = document.getElementById("summary-group-sample")?.checked;
  const _sumViewLevel = document.getElementById("view-level")?.value || "Strain";
  // Region-masking column only when some row in the report was masked
  const _anyMasked = (typeof DATA !== "undefined" ? DATA : fd).some(
    (r) => r && r["Masked bp %"] !== null && r["Masked bp %"] !== undefined && r["Masked bp %"] !== "",
  );
  const _anyHosts = ttAnyHosts();
  const _visSumCols = _SUM_COLS.filter(
    (c) =>
      !(c.key === "_spark" && _sumViewLevel !== "Strain") &&
      !(c.key === "_vfamr" && !HAS_PROT) &&
      !(c.key === "_novelty" && !HAS_NOVELTY) &&
      !(c.hmp && !(typeof ttHmpAvailable === "function" && ttHmpAvailable())) &&
      !(c.mask && !_anyMasked) &&
      !(c.host && !_anyHosts),
  );
  const _showHmpCol = _visSumCols.some((c) => c.hmp);

  // Sort
  let rows = [...fd];
  const col = _sumSortCol;
  const isNum = (_SUM_COLS.find((c) => c.key === col) || {}).num;
  const cmp = (a, b) => {
    if (isNum) {
      const d = num(a[col]) - num(b[col]);
      return _sumSortAsc ? d : -d;
    }
    const d = String(ttSortVal(a, col) || "").localeCompare(String(ttSortVal(b, col) || ""));
    return _sumSortAsc ? d : -d;
  };
  const _sumGrpIdx = _sampleOrGroupIndexMap();
  rows.sort((a, b) => {
    // When grouping, order groups by _sampleOrder (right-panel order), then sort within.
    if (grouped) {
      const sia = String(a["Specimen ID"] || "");
      const sib = String(b["Specimen ID"] || "");
      const ia = _sumGrpIdx[sia] !== undefined ? _sumGrpIdx[sia] : 9999;
      const ib = _sumGrpIdx[sib] !== undefined ? _sumGrpIdx[sib] : 9999;
      if (ia !== ib) return ia - ib;
      if (col !== "Specimen ID") return cmp(a, b);
      return num(b["TASS Score"]) - num(a["TASS Score"]);
    }
    return cmp(a, b);
  });

  // Pull each "other organisms" row to the end of its sample group, after the
  // sort has scattered them. Plain reassignment — _placeVfamrExtraRows returns
  // the SAME array when there is nothing to move, so clearing `rows` in place
  // and re-pushing emptied both references and blanked the whole table.
  rows = _placeVfamrExtraRows(ttFamilyOrder(rows), grouped);

  // Pagination over the (optionally grouped) row list
  const pageSize = _sumPageSize();
  const total = rows.length;
  const pages = pageSize > 0 ? Math.max(1, Math.ceil(total / pageSize)) : 1;
  _sumPage = Math.max(0, Math.min(_sumPage, pages - 1));
  const start = pageSize > 0 ? _sumPage * pageSize : 0;
  const end = pageSize > 0 ? Math.min(start + pageSize, total) : total;
  const slice = rows.slice(start, end);

  // Header
  let html = "<table><thead><tr>";
  _visSumCols.forEach((c) => {
    const sortable = !c.nosort;
    const ind = c.key === _sumSortCol ? `<span class="sort-ind">${_sumSortAsc ? "▲" : "▼"}</span>` : "";
    const tipAttr = c.tip ? ` data-sum-tip="${String(c.tip).replace(/"/g, "&quot;")}"` : "";
    const titleAttr = c.tip ? ` title="${String(c.label).replace(/"/g, "&quot;")} column details"` : "";
    html += `<th class="${sortable ? "sortable" : ""}" data-col="${c.key}"${tipAttr}${titleAttr} style="text-align:${
      c.align
    }">${c.label}${ind}</th>`;
  });
  html += "</tr></thead><tbody>";

  let lastSample = null;
  slice.forEach((r) => {
    if (grouped && r["Specimen ID"] !== lastSample) {
      lastSample = r["Specimen ID"];
      const _grpSwatchColor = sampleColors[lastSample] || "#90a4ae";
      const _mergedBadge = typeof _mergedSampleBadgeHTML === "function" ? _mergedSampleBadgeHTML(r) : "";
      const _flagBadge = typeof _flagBadgeHTML === "function" ? _flagBadgeHTML(r) : "";
      const _flagSt = typeof ttFlagStateFor === "function" ? ttFlagStateFor(r) : null;
      const _flagCls =
        _flagSt && _flagSt.flagged ? " flagged-sample" + (_flagSt.hide ? " flag-hidden-sample" : "") : "";
      html += `<tr class="grp-row${_flagCls}"><td colspan="${
        _visSumCols.length
      }"> <span style="display:inline-block;width:10px;height:10px;border-radius:2px;background:${_grpSwatchColor};vertical-align:middle;margin:0 5px 1px 0;border:1px solid rgba(0,0,0,0.18);flex-shrink:0"></span>${lastSample}${_mergedBadge}${_flagBadge}${_sampleReadStatsHTML(
        lastSample,
        fd,
      )}</td></tr>`;
    }
    // VF/AMR-only indicator row (sample has no passing detections).
    if (r.__vfamrOnly) {
      html +=
        `<tr class="vfamr-only-row" data-vfamr-sample="${String(r["Specimen ID"]).replace(/"/g, "&quot;")}">` +
        `<td colspan="${_visSumCols.length}">${_vfamrOnlyMessageHTML(r["Specimen ID"], r.__vfamr)}</td></tr>`;
      return;
    }
    // "Other organisms also have VF/AMR hits" row (sample IS in the table).
    if (r.__vfamrExtra) {
      html +=
        `<tr class="vfamr-extra-row" data-vfamr-extra-sample="${String(r["Specimen ID"]).replace(/"/g, "&quot;")}">` +
        `<td colspan="${_visSumCols.length}">${_vfamrExtraMessageHTML(r["Specimen ID"], r.__vfamrExtra)}</td></tr>`;
      return;
    }
    // "Novelty signal for genera not in this table" row.
    if (r.__noveltyExtra) {
      html +=
        `<tr class="novelty-extra-row" data-novelty-extra-sample="${String(r["Specimen ID"]).replace(
          /"/g,
          "&quot;",
        )}">` +
        `<td colspan="${_visSumCols.length}">${_noveltyExtraMessageHTML(r["Specimen ID"], r.__noveltyExtra)}</td></tr>`;
      return;
    }
    // Novelty-only indicator row (sample has no passing detections).
    if (r.__noveltyOnly) {
      html +=
        `<tr class="novelty-only-row" data-novelty-sample="${String(r["Specimen ID"]).replace(/"/g, "&quot;")}">` +
        `<td colspan="${_visSumCols.length}">${_noveltyOnlyMessageHTML(r["Specimen ID"], r.__novelty)}</td></tr>`;
      return;
    }
    // Empty-sample indicator row (no detections and no VF/AMR or novelty evidence).
    if (r.__emptyOnly) {
      html +=
        `<tr class="empty-only-row" data-empty-sample="${String(r["Specimen ID"]).replace(/"/g, "&quot;")}">` +
        `<td colspan="${_visSumCols.length}">${_emptyOnlyMessageHTML(r["Specimen ID"], r.__emptyMeta)}</td></tr>`;
      return;
    }
    const cat = r["Microbial Category"] || UNCATEGORIZED;
    const cc = _CAT_COLORS[cat] || "#555";
    const hc = isTruthy(r["High Consequence"]);
    const key = _sumRowKey(r);
    const _histRes = _histResolveCombined(r);
    const hist = _histRes.cd;
    const _pi_s = rowPassInfo(r);
    const _rescued_s = _pi_s && _pi_s.rescued;
    const _rescueBadge = _rescued_s
      ? `<span class="rescue-tag" style="display:inline-block;margin-left:5px;font-size:9px;font-weight:700;` +
        `padding:0 4px;border-radius:3px;vertical-align:middle;line-height:1.5;` +
        `background:#ffe0b2;color:#c2410c;" ` +
        `title="Strain TASS ${_pi_s.strain.toFixed(1)} is below the cutoff (${
          _pi_s.thr
        }) but kept visible because its ${_pi_s.rescueLevel} aggregation passes. ` +
        `Turn off &quot;Roll up threshold&quot; to hide it.">&#x2191; ${_pi_s.rescueLevel}</span>`
      : "";
    const _oflagBadge = typeof _orgFlagBadgeHTML === "function" ? _orgFlagBadgeHTML(r) : "";
    html +=
      `<tr data-key="${key}" class="${hc ? "hc-row" : ""}${_oflagBadge ? " org-flagged" : ""}${
        _rescued_s ? " rescued-row" : ""
      }${r.__belowCutoffVFAMR ? " below-cutoff-row" : ""}${r.__belowCutoffAligned ? " below-cutoff-aligned-row" : ""}${
        r.__noveltyNoAlign ? " novelty-noalign-row" : ""
      }${_sumPinned.has(key) ? " row-pinned" : ""}${
        typeof ttHmpRowClass === "function" && ttHmpRowClass(r) ? " " + ttHmpRowClass(r) : ""
      }">` +
      `<td style="position:relative;padding-right:70px;padding-left:4px;white-space:nowrap;overflow:hidden;">` +
      `<span style="display:inline-block;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;vertical-align:middle;max-width:100%">${ttFamilyIndentHTML(
        r,
      )}${_orgBadges(r)}<i>${ttOrgMainHTML(r)}</i>${ttRefStrainHTML(r)}${ttTaxidHTML(r)}${ttOrgImageHTML(r)}${_ncbiLink(
        r,
      )}${_oflagBadge}${typeof ttHopBadgesHTML === "function" ? ttHopBadgesHTML(r) : ""}${
        typeof ttCtBadgeHTML === "function" ? ttCtBadgeHTML(r) : ""
      }${typeof ttPosCtlBadgeHTML === "function" ? ttPosCtlBadgeHTML(r) : ""}${
        typeof ttHmpMarkerHTML === "function"
          ? ttHmpMarkerHTML(r).replace('data-hmp-mark="1"', `data-hmp-key="${key}"`)
          : ""
      }${_rescueBadge}${_belowCutoffBadgeHTML(r)}${_subThresholdBadgeHTML(r)}${
        typeof insilicoBadgeHTML === "function" ? insilicoBadgeHTML(r) : ""
      }</span>` +
      // Star sits inline, right after the organism text.
      `${_watchStarHTML(r, true, null, true)}${ttOrgAltHTML(r)}` +
      // Right-anchored group: level badge (flush right), then the pin hint
      // which only appears on hover/pin and shifts the badge left.
      `<span style="position:absolute;right:6px;top:50%;transform:translateY(-50%);display:inline-flex;align-items:center;white-space:nowrap;">${
        ROLLUP_PASS
          ? (function () {
              const _lvl = r["Level"] || "Strain";
              const _s = {
                Strain: ["#e3f2fd", "#1565c0"],
                Species: ["#f3e5f5", "#6a1b9a"],
                Genus: ["#e8f5e9", "#2e7d32"],
              }[_lvl] || ["#f5f5f5", "#555"];
              return `<span style="display:inline-block;font-size:9px;font-weight:700;padding:0 4px;border-radius:3px;line-height:1.5;background:${
                _s[0]
              };color:${_s[1]};border:1px solid ${_s[1]}44" title="${_lvl}-level ${
                _lvl === "Strain" ? "detection" : "aggregate"
              }">${_lvl}</span>`;
            })()
          : ""
      }<span class="row-pin-hint"></span></span></td>` +
      // TASS right after the organism, so it stays in view however narrow the
      // content area is (e.g. with the Weight Explorer docked).
      (function () {
        // Region masking before/after (53_mask_compare.js) and adaptive TASS
        // (56_adaptive_tass.js): hover always, inline value on toggle
        const _mt = [
          typeof ttMaskCmpTitle === "function" ? ttMaskCmpTitle(r) : "",
          typeof ttAdaptTitle === "function" ? ttAdaptTitle(r) : "",
        ]
          .filter(Boolean)
          .join("\n\n");
        return (
          `<td style="text-align:right;white-space:nowrap"${_mt ? ` title="${_esc(_mt)}"` : ""}>` +
          `${num(r["TASS Score"]).toFixed(1)}${
            typeof ttMaskCmpInlineHTML === "function" ? ttMaskCmpInlineHTML(r) : ""
          }${typeof ttAdaptInlineHTML === "function" ? ttAdaptInlineHTML(r) : ""}${ttFamilyTassHTML(r)}</td>`
        );
      })() +
      (_visSumCols.some((c) => c.key === "_spark")
        ? `<td style="text-align:center">${
            hist
              ? `<span class="spark-cell" data-spark="${key}">${_sparkHtml(hist)}</span>`
              : '<span style="color:#ccc">—</span>'
          }</td>`
        : "") +
      `<td>${r["Specimen ID"] || ""}${
        typeof _mergedSampleBadgeHTML === "function" ? _mergedSampleBadgeHTML(r) : ""
      }</td>` +
      `<td><span style="color:${cc};font-weight:600">${cat}</span></td>` +
      (_anyHosts ? `<td style="white-space:nowrap">${ttHostCellHTML(r)}</td>` : "") +
      `<td style="text-align:center">${_summaryRescueCellHTML(r, key)}</td>` +
      (HAS_PROT ? `<td style="text-align:center">${_vfamrCellHTML(r)}</td>` : "") +
      (HAS_NOVELTY ? `<td style="text-align:center">${_noveltyCellHTML(r)}</td>` : "") +
      `<td style="text-align:right">${num(r["% Reads"]).toFixed(2)}</td>` +
      (_showHmpCol ? `<td style="text-align:center">${ttHmpCellHTML(r, key)}</td>` : "") +
      `<td style="text-align:right" title="${_fmtInt(r["# Reads Aligned"])}">${
        _fmtBig(r["# Reads Aligned"]).short
      }</td>` +
      (function () {
        // For a merged specimen, show the COMBINED breadth (exact positional
        // union when available) instead of the strongest single library's
        // value, with a small ∪ marker + tooltip so it's unambiguous.
        const _brd = _histRes.combined && _histRes.unionPct != null ? _histRes.unionPct : num(r["Breadth %"]);
        const _mk = _histRes.combined
          ? `<span title="${
              _histRes.exact
                ? "Exact positional union of breadth across the merged samples"
                : "Combined (per-bin max) breadth across the merged samples"
            }" style="color:#1565c0;font-size:0.82em;margin-left:2px;">∪</span>`
          : "";
        const _scoredMk =
          _anyMasked && num(r["Masked bp %"]) > 0
            ? `<span title="Breadth of the scored bases only: ${(100 - num(r["Masked bp %"])).toFixed(
                1,
              )}% of the genome was considered" style="color:#8a6d1a;font-size:0.82em;margin-left:2px;">\u2020</span>`
            : "";
        return `<td style="text-align:right">${_brd.toFixed(1)}${_mk}${_scoredMk}</td>`;
      })() +
      (_anyMasked ? _maskCellHTML(r) : "") +
      `<td>${
        r["Sample Type"] && r["Sample Type"] !== "unknown" ? r["Sample Type"] : '<span style="color:#ccc">—</span>'
      }</td>` +
      `<td>${_rowKeywords(r)}</td>` +
      "</tr>";
  });
  html += "</tbody></table>";
  wrap.innerHTML = html;

  // Wire header sort
  wrap.querySelectorAll("th.sortable").forEach((th) => {
    th.addEventListener("click", () => {
      const c = th.dataset.col;
      if (_sumSortCol === c) _sumSortAsc = !_sumSortAsc;
      else {
        _sumSortCol = c;
        _sumSortAsc = false;
      }
      _sumPage = 0;
      _renderSummaryTable(filteredData());
    });
  });
  // Column help tooltips for key summary headers.
  wrap.querySelectorAll("thead th[data-sum-tip]").forEach((th) => {
    th.style.cursor = "help";
    th.addEventListener("mouseover", (ev) => showTip(th.dataset.sumTip, ev));
    th.addEventListener("mousemove", moveTip);
    th.addEventListener("mouseout", hideTip);
  });
  // Novelty chip hover tooltips in the summary table body.
  wrap.querySelectorAll("tbody span[data-sum-tip]").forEach((el) => {
    el.addEventListener("mouseover", (ev) => showTip(el.dataset.sumTip, ev));
    el.addEventListener("mousemove", moveTip);
    el.addEventListener("mouseout", hideTip);
  });
  // Wire row pin (click) — ignore clicks on the spark, group rows, links, and star icon
  wrap.querySelectorAll("tbody tr[data-key]").forEach((tr) => {
    tr.addEventListener("click", (e) => {
      if (
        e.target.closest(".spark") ||
        e.target.closest("[data-spark]") ||
        e.target.closest("a") ||
        e.target.closest(".watch-star") ||
        e.target.closest(".insilico-badge") ||
        e.target.closest(".vfamr-cell")
      )
        return;
      const k = tr.dataset.key;
      if (_sumPinned.has(k)) {
        _sumPinned.delete(k);
        tr.classList.remove("row-pinned");
      } else {
        _sumPinned.add(k);
        tr.classList.add("row-pinned");
      }
      _updateSumPinBar();
    });
  });
  // Build a key→row lookup from the current page slice so we can resolve data
  // on hover (shared by the spark wiring and the strain-breakdown tooltip).
  const _sumSliceMap = new Map();
  slice.forEach(function (r) {
    _sumSliceMap.set(_sumRowKey(r), r);
  });
  // HMP healthy-range markers / distribution cells: hover for the full plot.
  if (typeof ttHmpWireTips === "function") {
    ttHmpWireTips(wrap, function (k) {
      return _sumSliceMap.get(k);
    });
  }
  // In-silico dilution-series badges: hover for the depth-matched comparison
  // card, click for the full modal. No-op when the run had no --sim_subsample.
  if (typeof wireInsilicoBadges === "function") {
    wireInsilicoBadges(wrap, function (k) {
      return _sumSliceMap.get(k);
    });
  }
  // Wire spark hover preview + click-to-open in Histogram tab. data-spark is the
  // row key, so we resolve back to the actual row and reuse _histResolveCombined
  // — the hover/preview then reflects the SAME combined-union coverage shown in
  // the cell (not a single member library).
  wrap.querySelectorAll("[data-spark]").forEach((sp) => {
    const key = sp.dataset.spark;
    const row = _sumSliceMap.get(key);
    if (!row) return;
    const res = _histResolveCombined(row);
    const cd = res.cd;
    if (!cd) return;
    sp.style.cursor = "pointer";
    sp.addEventListener("mouseover", (ev) => showTip(_histPreviewHtml(row, cd), ev));
    sp.addEventListener("mousemove", moveTip);
    sp.addEventListener("mouseout", hideTip);
    sp.addEventListener("click", (e) => {
      e.stopPropagation();
      hideTip();
      _jumpToHistogram(row["Detected Organism"], row["Taxonomic ID #"], res.jumpSample);
    });
  });
  wrap.querySelectorAll("tbody tr[data-key]").forEach(function (tr) {
    // skip group-header rows (they have no data-key — already filtered by selector)
    const _sumR = _sumSliceMap.get(tr.dataset.key);
    if (!_sumR) return;
    const _sumLvl = _sumR["Level"] || "Strain";
    if (_sumLvl !== "Species" && _sumLvl !== "Genus") return;
    const _sumOrgTd = tr.querySelector("td:first-child");
    if (!_sumOrgTd) return;
    _sumOrgTd.style.cursor = "help";
    _sumOrgTd.addEventListener("mouseenter", function (e) {
      const _tipStrains = _getTopStrainsForRow(_sumR);
      if (_tipStrains.length) {
        const _tipHtml = _strainTooltipHtml(_tipStrains, _sumLvl, _sumR["Detected Organism"]);
        if (_tipHtml) showTip(_tipHtml, e);
      }
    });
    _sumOrgTd.addEventListener("mousemove", moveTip);
    _sumOrgTd.addEventListener("mouseleave", hideTip);
  });

  // Rescue badge hover: compact rescue diagnostics + trimmed novelty-style split.
  wrap.querySelectorAll(".sum-rescue-chip[data-rk]").forEach(function (chip) {
    const _r = _sumSliceMap.get(chip.getAttribute("data-rk"));
    if (!_r) return;
    chip.addEventListener("mouseover", function (ev) {
      const tip = _summaryRescueTipHTML(_r);
      if (tip) showTip(tip, ev);
    });
    chip.addEventListener("mousemove", moveTip);
    chip.addEventListener("mouseout", hideTip);
  });

  // VF / AMR cell: hover → gene-list tooltip, click → jump to VF/AMR tab
  // filtered by the row's genus.
  wrap.querySelectorAll("tbody tr[data-key] .vfamr-cell[data-vfamr]").forEach(function (cell) {
    const tr = cell.closest("tr[data-key]");
    const _vfR = tr ? _sumSliceMap.get(tr.dataset.key) : null;
    if (!_vfR) return;
    cell.addEventListener("mouseover", function (ev) {
      ev.stopPropagation();
      const tip = _vfamrTip(_vfR);
      if (tip) showTip(tip, ev);
    });
    cell.addEventListener("mousemove", moveTip);
    cell.addEventListener("mouseout", hideTip);
    cell.addEventListener("click", function (e) {
      e.stopPropagation();
      hideTip();
      const g = cell.dataset.vfamrGenus || _vfR["Genus"] || "";
      const org = cell.dataset.vfamrOrganism || _vfR["Detected Organism"] || "";
      // Scope the jump to this row's sample — the click came from one specific
      // detection, so showing every sample's hits would be a superset.
      const smp = _vfR["Specimen ID"] || "";
      // Re-resolve through _vfamrForRow — the same call that built the tooltip —
      // and hand the VF/AMR tab the key it matched on. Re-deriving the filter
      // from the organism name here is what used to break: the chip can resolve
      // by species taxid, by genus, or by the two-token prefix of the detected
      // name, and only one of those is the organism string this row displays.
      const _v = typeof _vfamrForRow === "function" ? _vfamrForRow(_vfR) : null;
      if (_v && _v.match) {
        // Say which level the filter is at: a genus-level match shows the whole
        // genus's hits, which is a much looser set than the row implies.
        const _lbl = (org || g) + (_v.level === "genus" ? " (genus-level)" : "");
        _jumpToProteins(g, "", smp, { match: _v.match, label: _lbl });
      } else if (g || org) {
        // No resolved entry (no VF/AMR data at all for this row) — fall back to
        // the old genus text search rather than opening an unfiltered tab.
        _jumpToProteins(g, "", smp);
      }
    });
  });

  // VF/AMR-only indicator rows: hover → gene list, "View VF/AMR" → tab.
  const _vfOnlyMap = new Map();
  slice.forEach((r) => {
    if (r.__vfamrOnly) _vfOnlyMap.set(String(r["Specimen ID"]), r.__vfamr);
  });
  wrap.querySelectorAll("tbody tr.vfamr-only-row[data-vfamr-sample]").forEach((tr) => {
    const smp = tr.getAttribute("data-vfamr-sample");
    const s = _vfOnlyMap.get(smp);
    const msg = tr.querySelector(".vfamr-only-msg");
    if (msg) {
      msg.addEventListener("mouseover", (ev) => showTip(_vfamrOnlyTip(smp, s), ev));
      msg.addEventListener("mousemove", moveTip);
      msg.addEventListener("mouseout", hideTip);
    }
    const lnk = tr.querySelector(".vfamr-only-link");
    if (lnk)
      lnk.addEventListener("click", (e) => {
        e.stopPropagation();
        hideTip();
        _vfamrOnlyOpen(s, smp);
      });
  });

  // "Other organisms with VF/AMR hits" rows: hover → the full organism list,
  // "View →" → the VF/AMR tab (unfiltered, so the hits are actually reachable).
  const _vfExtraMap = new Map();
  slice.forEach((r) => {
    if (r.__vfamrExtra) _vfExtraMap.set(String(r["Specimen ID"]), r.__vfamrExtra);
  });
  wrap.querySelectorAll("tbody tr.vfamr-extra-row[data-vfamr-extra-sample]").forEach((tr) => {
    const smp = tr.getAttribute("data-vfamr-extra-sample");
    const x = _vfExtraMap.get(smp);
    const msg = tr.querySelector(".vfamr-extra-msg");
    if (msg) {
      msg.addEventListener("mouseover", (ev) => showTip(_vfamrExtraTip(smp, x), ev));
      msg.addEventListener("mousemove", moveTip);
      msg.addEventListener("mouseout", hideTip);
    }
    const lnk = tr.querySelector(".vfamr-extra-link");
    if (lnk)
      lnk.addEventListener("click", (e) => {
        e.stopPropagation();
        hideTip();
        if (typeof _openProteinsTab === "function") _openProteinsTab(smp);
      });
  });

  // "Novelty signal for other genera" rows: hover → the genus list + reason.
  const _novExtraMap = new Map();
  slice.forEach((r) => {
    if (r.__noveltyExtra) _novExtraMap.set(String(r["Specimen ID"]), r.__noveltyExtra);
  });
  wrap.querySelectorAll("tbody tr.novelty-extra-row[data-novelty-extra-sample]").forEach((tr) => {
    const smp = tr.getAttribute("data-novelty-extra-sample");
    const x = _novExtraMap.get(smp);
    const msg = tr.querySelector(".novelty-extra-msg");
    if (msg) {
      msg.addEventListener("mouseover", (ev) => showTip(_noveltyExtraTip(smp, x), ev));
      msg.addEventListener("mousemove", moveTip);
      msg.addEventListener("mouseout", hideTip);
    }
  });

  // Novelty-only indicator rows: hover → genus status summary, open novelty.
  const _novOnlyMap = new Map();
  slice.forEach((r) => {
    if (r.__noveltyOnly) _novOnlyMap.set(String(r["Specimen ID"]), r.__novelty);
  });
  wrap.querySelectorAll("tbody tr.novelty-only-row[data-novelty-sample]").forEach((tr) => {
    const smp = tr.getAttribute("data-novelty-sample");
    const s = _novOnlyMap.get(smp);
    const msg = tr.querySelector(".novelty-only-msg");
    if (msg) {
      msg.addEventListener("mouseover", (ev) => showTip(_noveltyOnlyTip(smp, s), ev));
      msg.addEventListener("mousemove", moveTip);
      msg.addEventListener("mouseout", hideTip);
    }
    const lnk = tr.querySelector(".novelty-only-link");
    if (lnk)
      lnk.addEventListener("click", (e) => {
        e.stopPropagation();
        hideTip();
        _noveltyOnlyOpen(smp);
      });
  });

  // Empty-only indicator rows have no interactive tip — nothing to wire.

  _updateSummaryPager(total, start, end, pages);
}

function _updateSummaryPager(total, start, end, pages) {
  const countEl = document.getElementById("summary-row-count");
  if (countEl) {
    if (!total) countEl.textContent = "No rows";
    else if (pages > 1) countEl.textContent = `Rows ${start + 1}–${end} of ${total.toLocaleString()}`;
    else countEl.textContent = `${total.toLocaleString()} row${total !== 1 ? "s" : ""}`;
  }
  const pager = document.getElementById("summary-pager");
  const show = pages > 1;
  if (pager) pager.style.display = show ? "flex" : "none";
  if (show) {
    const lbl = document.getElementById("summary-page-label");
    if (lbl) lbl.textContent = `Page ${_sumPage + 1} of ${pages}`;
    document.getElementById("summary-first").disabled = _sumPage === 0;
    document.getElementById("summary-prev").disabled = _sumPage === 0;
    document.getElementById("summary-next").disabled = _sumPage >= pages - 1;
    document.getElementById("summary-last").disabled = _sumPage >= pages - 1;
  }
}

/* ─── VF / AMR per-organism index (summary-table column) ────────────────
         Builds a memoized lookup of Virulence-Factor (per_gene_hits) and AMR
         (amr_genes) gene hits keyed by BOTH species and genus, so a detection
         row in the summary table can show a compact "n VF · n AMR" cell that
         hovers to the gene list and clicks through to the VF / AMR tab. Mirrors
         the aggregation used by _drawSummaryAnnotation but keyed for fast row
         lookup. Memoized the same way as _AMR_GENERA (built once after load). */
let _VFAMR_INDEX = null;
function _vfamrIndex() {
  // Rebuild when the VF/AMR tab's category / property / %id filters change: the
  // per-row chips count the same hits the VF/AMR tab shows, so a cached all-hits
  // index would report Drug Target / commensal hits the tab is hiding.
  const _key = typeof _protUiFilterKey === "function" ? _protUiFilterKey() : "";
  if (_VFAMR_INDEX && _VFAMR_INDEX._key === _key) return _VFAMR_INDEX;
  const byGenus = new Map();
  const bySpecies = new Map();
  // Taxid-keyed views of the same entries. The Genus/Species columns on a hit
  // hold the annotation DB's reference-organism name split into first token /
  // first two tokens, so "Human respiratory syncytial virus A (strain A2)"
  // indexes as genus "Human" / species "Human respiratory" and no RSV
  // detection can ever match it by name. Every hit also carries real taxids
  // (make_report.py: taxids.{species_taxid,taxon_id,genus_taxid}; the
  // .paths.json upload path: _taxid), and those do match the detection row's
  // "Taxonomic ID #" / "Subkey". Index on them and prefer them when resolving.
  const byTaxid = new Map();
  const byGenusTaxid = new Map();
  // Every entry records the key it is filed under and what kind of key that is.
  // _vfamrForRow() hands that back to the caller as `match`, so the VF/AMR tab
  // can filter on exactly the key the Summary chip resolved on instead of
  // guessing a second time from the organism name.
  const _ensure = (map, key, kind) => {
    if (!map.has(key)) map.set(key, { vf: new Map(), amr: new Map(), cats: {}, samples: new Set(), key, kind });
    return map.get(key);
  };
  // Transporter (TCDB) hits often carry no Gene/Product, so fall back to the
  // accession and then the description — otherwise they were never counted.
  const _lbl = (r) =>
    r["Gene"] ||
    r["Gene Name"] ||
    r.gene_name ||
    r["Product"] ||
    r.product ||
    r["Name"] ||
    r["Antibiotics"] ||
    r["Source ID"] ||
    r["Description"] ||
    "";
  const _pass = typeof _protHitPassesUiFilters === "function" ? _protHitPassesUiFilters : () => true;
  const _add = (rows, kind) => {
    (rows || []).forEach((r) => {
      if (!_pass(r)) return;
      const gn = String(r.Genus || r.genus || "")
        .trim()
        .toLowerCase();
      const sp = String(r.Species || r.species || "")
        .trim()
        .toLowerCase();
      const lbl = _lbl(r);
      const smp = r["Specimen ID"] || r.Sample || r.sample || null;
      // Annotation category (vf / amr / transporter / drug_target / other):
      // drives the per-category chips and the Summary "annotation hit" filter.
      const cat = _vfamrRowCategory(r, kind);
      const stamp = (e) => {
        const m = kind === "amr" ? e.amr : e.vf;
        if (lbl) {
          if (!m.has(lbl)) m.set(lbl, new Set());
          if (smp) m.get(lbl).add(smp);
          const cm = e.cats[cat] || (e.cats[cat] = new Map());
          if (!cm.has(lbl)) cm.set(lbl, new Set());
          if (smp) cm.get(lbl).add(smp);
        }
        if (smp) e.samples.add(smp);
      };
      if (gn) stamp(_ensure(byGenus, gn, "genus"));
      if (sp) stamp(_ensure(bySpecies, sp, "species"));
      if (typeof _protRowTaxids === "function") {
        const tx = _protRowTaxids(r);
        tx.species.forEach((t) => stamp(_ensure(byTaxid, t, "taxid")));
        tx.genus.forEach((t) => stamp(_ensure(byGenusTaxid, t, "genusTaxid")));
      }
    });
  };
  _add(PROT.per_gene_hits, "vf");
  _add(PROT.amr_genes, "amr");
  _VFAMR_INDEX = { byGenus, bySpecies, byTaxid, byGenusTaxid, _key };
  return _VFAMR_INDEX;
}

// Annotation category for one hit row. AMR-sheet rows are always "amr";
// per-gene rows are classified by Source / Property (see protPropCategory).
const _VFAMR_CATS = ["vf", "amr", "transporter", "drug_target", "other"];
const _VFAMR_CAT_META = {
  vf: { short: "VF", label: "Virulence Factors", cls: "vfamr-vf", color: "#e53935" },
  amr: { short: "AMR", label: "AMR Genes", cls: "vfamr-amr", color: "#fb8c00" },
  transporter: { short: "TR", label: "Transporters", cls: "vfamr-tr", color: "#26a69a" },
  drug_target: { short: "DT", label: "Drug Targets", cls: "vfamr-dt", color: "#ab47bc" },
  other: { short: "Other", label: "Other / unclassified", cls: "vfamr-oth", color: "#90a4ae" },
};
function _vfamrRowCategory(r, kind) {
  if (kind === "amr") return "amr";
  const c = typeof protPropCategory === "function" ? protPropCategory(_protRowProp(r), r) : "vf";
  return _VFAMR_CAT_META[c] ? c : "other";
}

// Resolve the best VF/AMR annotation entry for a detection row: prefer a
// species-level match (more specific), fall back to genus-level.
function _vfamrForRow(r) {
  if (!HAS_PROT) return null;
  const idx = _vfamrIndex();
  const org = String(r["Detected Organism"] || "")
    .trim()
    .toLowerCase();
  const gn = String(r["Genus"] || "")
    .trim()
    .toLowerCase();
  // Resolve species-level (exact or "Genus species" first-two-token) and
  // genus-level annotation entries separately, so the tooltip can report
  // how specific this row's match is (species hits out of the genus total).
  let speciesInfo = null;
  // Taxid match first — it is the only key that survives the reference-name
  // parsing above. "Taxonomic ID #" is this row's own (strain/species) taxid,
  // "Subkey" its species-level rollup key.
  const _rowTaxids = [String(r["Taxonomic ID #"] || "").trim(), String(r["Subkey"] || "").trim()].filter(Boolean);
  let taxSpeciesInfo = null;
  let taxGenusInfo = null;
  _rowTaxids.forEach((t) => {
    if (!taxSpeciesInfo && idx.byTaxid && idx.byTaxid.has(t)) taxSpeciesInfo = idx.byTaxid.get(t);
    if (!taxGenusInfo && idx.byGenusTaxid && idx.byGenusTaxid.has(t)) taxGenusInfo = idx.byGenusTaxid.get(t);
  });
  if (org && idx.bySpecies.size) {
    if (idx.bySpecies.has(org)) {
      speciesInfo = idx.bySpecies.get(org);
    } else {
      const two = org.split(/\s+/).slice(0, 2).join(" ");
      if (two && idx.bySpecies.has(two)) speciesInfo = idx.bySpecies.get(two);
    }
  }
  // Taxid beats the parsed name at both levels.
  speciesInfo = taxSpeciesInfo || speciesInfo;
  const genusInfo = taxGenusInfo || (gn && idx.byGenus.has(gn) ? idx.byGenus.get(gn) : null);
  // Prefer the more specific species match; fall back to genus.
  const info = speciesInfo || genusInfo;
  if (!info) return null;
  const level = speciesInfo ? "species" : "genus";
  // Restrict the VF/AMR hits to THIS row's sample so a detection only
  // surfaces genes actually found in that sample — not every sample in
  // which the organism was detected. The index stamps each gene with the
  // set of samples it was seen in (keyed by "Specimen ID" for VF hits and
  // "Sample" for AMR hits, both equal to the detection row's Specimen ID).
  const smp = r["Specimen ID"] || r.Sample || r.sample || null;
  const _filterBySample = (m) => {
    if (!m) return new Map();
    if (smp == null) return m;
    const out = new Map();
    m.forEach((sset, gene) => {
      if (sset.has(smp)) out.set(gene, sset);
    });
    return out;
  };
  const vfMap = _filterBySample(info.vf);
  const amrMap = _filterBySample(info.amr);
  // Per-category gene maps / counts, sample-scoped like vf/amr above.
  const catMaps = {};
  const cats = {};
  _VFAMR_CATS.forEach((c) => {
    const m = _filterBySample(info.cats && info.cats[c]);
    catMaps[c] = m;
    cats[c] = m.size;
  });
  // Sample-scoped VF+AMR totals for the species and genus entries, used to
  // compute the species-specificity percentage shown atop the tooltip.
  const _total = (i) => (i ? _filterBySample(i.vf).size + _filterBySample(i.amr).size : 0);
  const speciesTotal = _total(speciesInfo);
  const genusTotal = _total(genusInfo);
  return {
    info,
    level,
    // How this detection was linked to its hits: {kind, key}. The VF/AMR tab
    // filters on this so the table it opens contains exactly the hits the
    // tooltip just listed — see _protHitMatchesEntry().
    match: info.key ? { kind: info.kind, key: info.key } : null,
    vf: vfMap.size,
    amr: amrMap.size,
    vfMap,
    amrMap,
    cats,
    catMaps,
    speciesTotal,
    genusTotal,
  };
}

// Compact cell shown in the summary table's "VF / AMR" column.
function _vfamrCellHTML(r) {
  const v = _vfamrForRow(r);
  if (!v || (!v.vf && !v.amr)) return '<span style="color:#ccc">—</span>';
  const parts = [];
  _VFAMR_CATS.forEach((c) => {
    const n = v.cats && v.cats[c];
    if (n) parts.push(`<span class="vfamr-chip ${_VFAMR_CAT_META[c].cls}">${n} ${_VFAMR_CAT_META[c].short}</span>`);
  });
  if (!parts.length) return '<span style="color:#ccc">—</span>';
  const lvl = v.level === "species" ? "sp" : "gen";
  // Carry the organism as well as the genus: jumping to the VF/AMR tab filters
  // on the species when we know it, so a click on one row cannot drag in every
  // other member of the genus (or the reference DB's own host organism).
  const _org = String(r["Detected Organism"] || "").replace(/"/g, "&quot;");
  return (
    `<span class="vfamr-cell" data-vfamr="1" data-vfamr-genus="${r["Genus"] || ""}" ` +
    `data-vfamr-organism="${_org}" ` +
    `style="cursor:pointer">${parts.join("")}<span class="vfamr-lvl">${lvl}</span></span>`
  );
}

function _noveltyCellHTML(r) {
  if (!HAS_NOVELTY) return '<span style="color:#ccc">—</span>';
  const sName = r["Specimen ID"] || "";
  const ns = _novSamples();
  const sampleNov = ns[sName] || {};
  const candidates = sampleNov.candidates || [];
  if (!candidates.length) return '<span style="color:#ccc">—</span>';

  // Primary: taxid match (candidates have taxid field).
  const rowTaxid = String(r["Taxonomic ID #"] || "").trim();
  const subkeyTaxid = String(r["Subkey"] || "").trim();

  // Secondary: name match (lowercased).
  const genusNameRaw = (r["Genus Name"] || r["Genus"] || "").trim();
  const speciesNameRaw = (r["Species Name"] || "").trim();
  const genusKey = genusNameRaw.toLowerCase();
  const speciesKey = speciesNameRaw.toLowerCase();

  // Check for species-level novelty candidate.
  const speciesCand = candidates.find((c) => {
    if ((c.rank || "").toLowerCase() !== "species") return false;
    if (rowTaxid && c.taxid && String(c.taxid) === rowTaxid) return true;
    if (subkeyTaxid && c.taxid && String(c.taxid) === subkeyTaxid) return true;
    return speciesKey && (c.name || "").trim().toLowerCase() === speciesKey;
  });

  // Check for genus-level novelty candidate.
  const genusCand = candidates.find((c) => {
    if ((c.rank || "").toLowerCase() !== "genus") return false;
    return genusKey && (c.name || "").trim().toLowerCase() === genusKey;
  });

  if (!speciesCand && !genusCand) return '<span style="color:#ccc">—</span>';

  const lvl = speciesCand ? "sp" : "gen";
  const cand = speciesCand || genusCand;
  const hrFrac =
    cand.frac_of_highrank != null && cand.frac_of_highrank !== "" ? parseFloat(cand.frac_of_highrank) : NaN;
  const sampleFrac = cand.frac_of_sample != null && cand.frac_of_sample !== "" ? parseFloat(cand.frac_of_sample) : NaN;
  const fracPct = !isNaN(hrFrac)
    ? (hrFrac * 100).toFixed(1) + "% of genus+ pool"
    : !isNaN(sampleFrac)
    ? (sampleFrac * 100).toFixed(3) + "% of sample"
    : "";
  const reads = cand.reads ? parseInt(cand.reads).toLocaleString() + ` ${_novUnit()}` : "";
  const tipParts = [
    `<b style="color:#f76707">Novelty signal — ${lvl === "sp" ? "species" : "genus"} level</b>`,
    `<i>${_novEsc(cand.name || genusNameRaw)}</i>`,
    reads && fracPct ? `${reads} · ${fracPct}` : reads || fracPct,
    `<span style="color:#aaa;font-size:0.85em">Classifier: ${_novEsc(_novClsShort())}</span>`,
  ]
    .filter(Boolean)
    .join("<br>");

  return (
    `<span style="display:inline-block;font-size:9px;font-weight:700;padding:0 5px;border-radius:10px;` +
    `line-height:1.5;background:#fff4e6;color:#e8590c;cursor:help" ` +
    `data-sum-tip="${String(tipParts).replace(/"/g, "&quot;")}" ` +
    `title="Novelty ${lvl === "sp" ? "species" : "genus"}-level signal detected">● ${lvl}</span>`
  );
}

// Hover tooltip for a VF/AMR summary cell: lists unique gene names with
// the number of samples each was seen in, split into VF and AMR sections.
function _vfamrTip(r) {
  const v = _vfamrForRow(r);
  if (!v) return "";
  const _section = (heading, m, color) => {
    if (!m || !m.size) return "";
    const items = Array.from(m.entries())
      .map(([n, s]) => [n, s.size])
      .sort((a, b) => b[1] - a[1]);
    let t =
      `<div style="margin-top:5px"><b style="color:${color}">${heading}</b> ` +
      `<span style="color:#aaa;font-size:0.85em">(${items.length})</span>`;
    t += `<table style="border-collapse:collapse;margin-top:2px;font-size:0.86em">`;
    items.slice(0, 10).forEach(([n, c]) => {
      t +=
        `<tr><td style="padding-right:12px;color:#e0e0e0"><i>${n}</i></td>` +
        `<td style="text-align:right;color:#90caf9;white-space:nowrap">${c} sample${c === 1 ? "" : "s"}</td></tr>`;
    });
    if (items.length > 10)
      t += `<tr><td colspan="2" style="color:#aaa;padding-top:2px">…and ${items.length - 10} more</td></tr>`;
    t += `</table></div>`;
    return t;
  };
  const lvlStyle = v.level === "species" ? "background:#f3e5f5;color:#6a1b9a" : "background:#e8f5e9;color:#2e7d32";
  let t =
    `<b>${r["Detected Organism"] || r["Genus"] || ""} — annotation hits</b> ` +
    `<span style="${lvlStyle};padding:0 4px;border-radius:3px;font-size:0.78em">${v.level}-level</span>`;
  // Species-specificity line: what fraction of this genus's VF/AMR hits
  // (in this sample) are assigned at the species level. At genus level
  // there is no species match, so state that explicitly.
  if (v.level === "species" && v.genusTotal > 0) {
    const pct = Math.round((v.speciesTotal / v.genusTotal) * 100);
    t +=
      `<div style="margin-top:3px;font-size:0.86em;color:#90caf9">` +
      `<b>${pct}%</b> species match ` +
      `<span style="color:#aaa">(${v.speciesTotal} of ${v.genusTotal} genus-level hit${
        v.genusTotal === 1 ? "" : "s"
      })</span></div>`;
  } else if (v.level === "genus") {
    t += `<div style="margin-top:3px;font-size:0.86em;color:#ffb74d">No species-level hits found</div>`;
  }
  if (v.catMaps) {
    _VFAMR_CATS.forEach((c) => {
      t += _section(_VFAMR_CAT_META[c].label, v.catMaps[c], _VFAMR_CAT_META[c].color);
    });
  } else {
    t += _section("Virulence Factors", v.vfMap || v.info.vf, "#e53935");
    t += _section("AMR Genes", v.amrMap || v.info.amr, "#fb8c00");
  }
  if (!v.vf && !v.amr) return "";
  t += `<div style="margin-top:6px;color:#90caf9;font-size:0.82em">Click to open in the VF / AMR tab →</div>`;
  return t;
}

// Memoized set of genera (lowercased) that have AMR gene hits anywhere.
let _AMR_GENERA = null;
function _orgHasAmr(r) {
  if (!HAS_PROT) return false;
  if (!_AMR_GENERA) {
    _AMR_GENERA = new Set(
      (PROT.amr_genes || [])
        .map((a) =>
          String(a.Genus || a.genus || "")
            .trim()
            .toLowerCase(),
        )
        .filter(Boolean),
    );
  }
  const g = String(r["Genus"] || "")
    .trim()
    .toLowerCase();
  return g && _AMR_GENERA.has(g);
}

/* ─── Below-cutoff organisms with VF/AMR hits ───────────────────────────
         Returns flagged copies of DATA rows that the TASS cutoff would normally
         hide (they fail the threshold gate at every rolled-up level) BUT for
         which one or more Virulence-Factor / AMR genes were detected for the
         organism's genus IN THE SAME SAMPLE. These are surfaced as faded rows in
         the two detection tables only (Summary → Detections and the Table tab) —
         never injected into filteredData(), so KPIs, charts and the heatmap stay
         restricted to detections that pass the cutoff.

         Requires:  --annotate data present (HAS_PROT) AND the sidebar toggle
         (#filter-below-vfamr) on. Mirrors the base predicates of filteredData()
         so the faded rows honour every active sidebar filter. */
// ── VF/AMR-only samples ──────────────────────────────────────────────────
// Some samples produce NO detection rows at all (nothing passes, and nothing
// is rescued) yet still carry Virulence-Factor / AMR gene hits. Surface that
// as an indicator row so the signal isn't silently lost.
// Summarize VF/AMR gene hits per sample, independent of the detection table.
function _vfamrSampleSummary() {
  if (!HAS_PROT) return {};
  // Memoize on the (already-cached) VF/AMR index object so this O(n) scan of
  // per_gene_hits + amr_genes runs once per dataset instead of on every table
  // render — important for large --annotate reports (e.g. 25 samples / 180 MB).
  // The cache key includes the VF/AMR tab's category / property / %id filter
  // state: this rollup honours those filters now, so it must recompute when
  // they change rather than serving a stale all-hits count.
  const _idx = typeof _vfamrIndex === "function" ? _vfamrIndex() : null;
  const _key = typeof _protUiFilterKey === "function" ? _protUiFilterKey() : "";
  if (_idx && _idx._sampleSummary && _idx._sampleSummaryKey === _key) return _idx._sampleSummary;

  const _pass = typeof _protHitPassesUiFilters === "function" ? _protHitPassesUiFilters : () => true;
  const _cls = typeof _protPathogenClass === "function" ? _protPathogenClass : () => null;
  const out = {};
  const lblOf = (r) =>
    String(
      r["Gene"] || r["Gene Name"] || r.gene_name || r["Product"] || r.product || r["Name"] || r["Antibiotics"] || "",
    ).trim();
  const add = (rows, kind) =>
    (rows || []).forEach((r) => {
      const smp = r["Specimen ID"] || r.Sample || r.sample;
      if (!smp) return;
      if (!_pass(r)) return;
      const o = (out[smp] = out[smp] || {
        vf: 0,
        amr: 0,
        genes: new Set(),
        genera: new Set(),
        // name -> hit count, for pathogen-sheet classes we want to lead with.
        primary: new Map(),
        hc: new Set(),
      });
      if (kind === "amr") o.amr++;
      else o.vf++;
      const lbl = lblOf(r);
      if (lbl) o.genes.add(lbl);
      const gn = String(r.Genus || r.genus || "").trim();
      if (gn) o.genera.add(gn);
      // Primary pathogens are the headline: a single primary hit matters more
      // than hundreds of commensal/host-protein ones, so track them by name.
      if (_cls(r) === "Primary") {
        const p = r.pathogen || r._pathogen || {};
        const nm = String(p.name || r.Species || r.species || gn || "").trim();
        if (nm) o.primary.set(nm, (o.primary.get(nm) || 0) + 1);
        if (p.hc) o.hc.add(nm);
      }
    });
  add(PROT.per_gene_hits, "vf");
  add(PROT.amr_genes, "amr");
  // Drop samples whose hits were entirely filtered away, so they stop producing
  // a "but N VF/AMR hits detected" indicator row with N = 0.
  Object.keys(out).forEach((k) => {
    if (!out[k].vf && !out[k].amr) delete out[k];
  });
  if (_idx) {
    _idx._sampleSummary = out;
    _idx._sampleSummaryKey = _key;
  }
  return out;
}
/* ── VF/AMR hits belonging to organisms that never made it into the table ───
     _vfamrOnlySampleRows() below only fires when a sample has NO passing
     detections at all. The commoner and more misleading case is a sample that
     has one or two passing detections — so it looks fully accounted for — while
     other organisms in the same sample carry VF/AMR hits and are absent from the
     table entirely (no alignment, below the TASS cutoff, filtered out). Nothing
     signalled that, so a primary pathogen with hits but no detection row was
     invisible on this tab.

     Rolled up once per filter state (stashed on the filter-keyed _vfamrIndex, so
     it invalidates for free) into sample -> Map(organism -> {n, cls, hc}). The
     per-render cost is then just a set difference against the visible rows. */
function _vfamrOrgsBySample() {
  const idx = typeof _vfamrIndex === "function" ? _vfamrIndex() : null;
  if (idx && idx._orgsBySample) return idx._orgsBySample;
  const _pass = typeof _protHitPassesUiFilters === "function" ? _protHitPassesUiFilters : () => true;
  const _cls = typeof _protPathogenClass === "function" ? _protPathogenClass : () => null;
  const out = {};
  const add = (rows) =>
    (rows || []).forEach((r) => {
      if (!_pass(r)) return;
      const smp = r["Specimen ID"] || r.Sample || r.sample;
      if (!smp) return;
      const p = r.pathogen || r._pathogen || {};
      const sp = String(r.Species || r.species || "").trim();
      const gn = String(r.Genus || r.genus || "").trim();
      const name = String(p.name || sp || gn || "").trim();
      if (!name) return;
      const m = (out[smp] = out[smp] || new Map());
      let e = m.get(name);
      if (!e) {
        e = { n: 0, cls: _cls(r), hc: !!p.hc, sp: sp.toLowerCase(), gn: gn.toLowerCase() };
        m.set(name, e);
      }
      e.n++;
    });
  add(PROT.per_gene_hits);
  add(PROT.amr_genes);
  if (idx) idx._orgsBySample = out;
  return out;
}
// Primary first — that is the whole point of the signal.
const _VFAMR_CLS_RANK = { Primary: 0, Opportunistic: 1, Potential: 2, Commensal: 3 };
function _vfamrClsRank(c) {
  return _VFAMR_CLS_RANK[c] === undefined ? 4 : _VFAMR_CLS_RANK[c];
}
// Indicator rows for samples that DO appear in the table but have VF/AMR hits
// for organisms that do not.
function _vfamrExtraSampleRows(fdRows) {
  if (!HAS_PROT) return [];
  const orgs = _vfamrOrgsBySample();
  if (!Object.keys(orgs).length) return [];
  // Organism / genus tokens visible in the table, per sample.
  const shown = new Map();
  (fdRows || []).forEach((r) => {
    if (r.__vfamrOnly || r.__noveltyOnly || r.__emptyOnly || r.__vfamrExtra) return;
    const s = String(r["Specimen ID"] || "");
    if (!s) return;
    let set = shown.get(s);
    if (!set) shown.set(s, (set = new Set()));
    const org = String(r["Detected Organism"] || "")
      .trim()
      .toLowerCase();
    if (org) {
      set.add(org);
      set.add(org.split(/\s+/).slice(0, 2).join(" "));
    }
    const g = String(r["Genus"] || "")
      .trim()
      .toLowerCase();
    if (g) set.add(g);
  });
  // Samples that already got the amber "no passing detections" row — that
  // message names its own primary pathogens, so a second line would just repeat
  // it. Every OTHER sample with unrepresented hits gets this row, including
  // samples whose detections were all filtered away (which is precisely when
  // this signal matters most, and where an early `if (!seen.size) return`
  // used to drop it on the floor).
  const covered = new Set((fdRows || []).filter((r) => r.__vfamrOnly).map((r) => String(r["Specimen ID"] || "")));
  const out = [];
  Object.keys(orgs).forEach((smp) => {
    if (sampleHidden[smp]) return;
    if (typeof _isMergedAway === "function" && _isMergedAway(smp)) return;
    if (covered.has(String(smp))) return;
    const seen = shown.get(smp) || new Set();
    const missing = [];
    orgs[smp].forEach((e, name) => {
      const nl = name.toLowerCase();
      const two = nl.split(/\s+/).slice(0, 2).join(" ");
      if (seen.has(nl) || seen.has(two) || (e.sp && seen.has(e.sp)) || (e.gn && seen.has(e.gn))) return;
      missing.push({ name: name, n: e.n, cls: e.cls, hc: e.hc });
    });
    if (!missing.length) return;
    missing.sort((a, b) => _vfamrClsRank(a.cls) - _vfamrClsRank(b.cls) || b.n - a.n);
    out.push({
      "Specimen ID": smp,
      "Detected Organism": "",
      __vfamrExtra: { orgs: missing, hits: missing.reduce((s, m) => s + m.n, 0) },
    });
  });
  return out;
}
/* Keep each compact "also present" row adjacent to the sample it belongs to.
     The table's sort runs on detection columns, which would otherwise scatter
     these synthetic rows through the group. Handles both the VF/AMR and the
     novelty variants, and a sample may have one of each.
     NOTE: returns the input array unchanged when there is nothing to move, so
     callers must reassign rather than mutating in place. */
function _isExtraInfoRow(r) {
  return !!(r.__vfamrExtra || r.__noveltyExtra);
}
function _placeVfamrExtraRows(rows, grouped) {
  if (!rows.some(_isExtraInfoRow)) return rows;
  const extras = rows.filter(_isExtraInfoRow);
  const base = rows.filter((r) => !_isExtraInfoRow(r));
  if (!grouped) return base.concat(extras);
  const bySample = new Map();
  extras.forEach((e) => {
    const k = String(e["Specimen ID"] || "");
    if (!bySample.has(k)) bySample.set(k, []);
    bySample.get(k).push(e);
  });
  const out = [];
  for (let i = 0; i < base.length; i++) {
    out.push(base[i]);
    const s = String(base[i]["Specimen ID"] || "");
    const next = i + 1 < base.length ? String(base[i + 1]["Specimen ID"] || "") : null;
    if (s !== next && bySample.has(s)) {
      bySample.get(s).forEach((e) => out.push(e));
      bySample.delete(s);
    }
  }
  bySample.forEach((list) => list.forEach((e) => out.push(e))); // samples with no base rows
  return out;
}
// Compact one-line message. Deliberately terse: this sits inside an otherwise
// dense table and is context, not a finding.
function _vfamrExtraMessageHTML(sample, x) {
  const esc = (v) =>
    String(v == null ? "" : v)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const orgs = (x && x.orgs) || [];
  if (!orgs.length) return "";
  const nPrimary = orgs.filter((o) => o.cls === "Primary").length;
  const lead = orgs
    .slice(0, 2)
    .map(
      (o) =>
        `<i${o.cls === "Primary" ? ' style="color:#b91c1c;font-weight:600"' : ""}>${esc(o.name)}</i>` +
        (o.hc ? " ⚠" : ""),
    )
    .join(", ");
  const more = orgs.length > 2 ? ` +${orgs.length - 2}` : "";
  return (
    `<span class="vfamr-extra-msg" style="display:inline-flex;align-items:center;gap:.4em;flex-wrap:wrap;cursor:help;font-size:.92em;color:#6b7280">` +
    `<span style="color:${nPrimary ? "#b91c1c" : "#9ca3af"}">◍</span>` +
    `<span>${x.hits.toLocaleString()} VF/AMR hit(s) for ${orgs.length} organism(s) not in this table: ${lead}${more}` +
    (nPrimary ? ` <b style="color:#b91c1c">(${nPrimary} primary)</b>` : "") +
    `</span>` +
    `<button type="button" class="vfamr-extra-link" style="border:1px solid #d1d5db;background:#fff;color:#374151;border-radius:4px;padding:0 6px;cursor:pointer;font-size:.9em;white-space:nowrap">View →</button>` +
    `</span>`
  );
}
function _vfamrExtraTip(sample, x) {
  const esc = (v) =>
    String(v == null ? "" : v)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const orgs = (x && x.orgs) || [];
  const lines = orgs
    .slice(0, 12)
    .map(
      (o) =>
        `<span style="color:${o.cls === "Primary" ? "#ff8787" : "#adb5bd"}">${esc(o.cls || "Unclassified")}</span> ` +
        `<i>${esc(o.name)}</i>${o.hc ? " ⚠" : ""} <span style="color:#868e96">(${o.n})</span>`,
    )
    .join("<br>");
  return (
    `<b>VF/AMR hits with no row in this table</b><br>` +
    `<span style="color:#adb5bd">${esc(sample)} — these organisms have annotation hits but no ` +
    `detection passing the current filters (no alignment, below TASS cutoff, or filtered out).</span><br><br>` +
    lines +
    (orgs.length > 12 ? `<br><span style="color:#868e96">+${orgs.length - 12} more</span>` : "")
  );
}
// Synthetic indicator rows for non-hidden samples that have VF/AMR hits but
// contribute zero rows to the supplied detection list (fdRows).
function _vfamrOnlySampleRows(fdRows) {
  if (!HAS_PROT) return [];
  const summary = _vfamrSampleSummary();
  const ids = Object.keys(summary);
  if (!ids.length) return [];
  const present = new Set((fdRows || []).map((r) => r["Specimen ID"]));
  const txt = (document.getElementById("filter-text") || { value: "" }).value.trim();
  const ic = (document.getElementById("filter-ic") || { checked: true }).checked;
  const scope = (document.getElementById("filter-scope") || {}).value || "both";
  let rx = null;
  if (txt) {
    try {
      rx = new RegExp(txt, ic ? "i" : "");
    } catch (e) {
      rx = null;
    }
  }
  const out = [];
  ids.forEach((smp) => {
    if (sampleHidden[smp]) return;
    if (present.has(smp)) return;
    // Merged-away member samples are represented by their specimen — don't
    // render a stray "no detections" indicator for them.
    if (typeof _isMergedAway === "function" && _isMergedAway(smp)) return;
    // When the user is text-searching organisms, don't surface sample-level
    // indicators (would be noise); for sample/both scope require a name match.
    if (rx && scope === "organism") return;
    if (rx && scope !== "organism" && !rx.test(smp)) return;
    out.push({ "Specimen ID": smp, "Detected Organism": "", __vfamrOnly: true, __vfamr: summary[smp] });
  });
  return out;
}
// Plain-text + HTML for the indicator cell.
function _vfamrOnlyMessageHTML(sample, s) {
  s = s || { vf: 0, amr: 0, genera: new Set() };
  const esc = (x) =>
    String(x == null ? "" : x)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  // Lead with primary pathogens. A single primary hit is the actionable signal;
  // a long genus list dominated by reference-database host organisms (DrugBank
  // targets are human/bovine proteins, so "Homo"/"Bos") buries it.
  const prim = s.primary instanceof Map ? s.primary : new Map();
  const hc = s.hc instanceof Set ? s.hc : new Set();
  let primTxt = "";
  if (prim.size) {
    const ordered = [...prim.entries()].sort((a, b) => b[1] - a[1]);
    const shown = ordered
      .slice(0, 3)
      .map(
        ([nm, n]) =>
          `<i>${esc(nm)}</i>${hc.has(nm) ? ' <span title="High-consequence pathogen">⚠</span>' : ""}` +
          ` <span style="color:#8a6d3b">(${n})</span>`,
      )
      .join(", ");
    primTxt =
      ` · <span style="color:#b91c1c;font-weight:700">primary pathogen${prim.size > 1 ? "s" : ""}:</span> ` +
      `<span style="color:#b91c1c">${shown}${ordered.length > 3 ? ` +${ordered.length - 3}` : ""}</span>`;
  }
  // Genera are secondary context now; drop any already named above and cap hard.
  const gset = s.genera || new Set();
  const primWords = new Set();
  prim.forEach((_, nm) =>
    String(nm)
      .toLowerCase()
      .split(/\s+/)
      .forEach((w) => primWords.add(w)),
  );
  const otherGenera = [...gset].filter((g) => !primWords.has(String(g).toLowerCase()));
  const generaList = otherGenera
    .slice(0, 3)
    .map((g) => `<i>${esc(g)}</i>`)
    .join(", ");
  const generaTxt = generaList
    ? ` · ${prim.size ? "other " : ""}genera: ${generaList}${
        otherGenera.length > 3 ? ` +${otherGenera.length - 3}` : ""
      }`
    : "";
  return (
    `<span class="vfamr-only-msg" style="display:inline-flex;align-items:center;gap:.5em;flex-wrap:wrap;cursor:help">` +
    `<i class="fas fa-dna" style="color:${prim.size ? "#b91c1c" : "#b45309"}"></i>` +
    `<span><b>No passing detections for this sample</b> — but ${s.vf + s.amr} VF/AMR gene hit(s) detected ` +
    `(<span style="color:#6a1b9a;font-weight:600">${s.vf} VF</span>, ` +
    `<span style="color:#c2410c;font-weight:600">${s.amr} AMR</span>)${primTxt}${generaTxt}.</span>` +
    `<button type="button" class="vfamr-only-link" style="margin-left:.3em;border:1px solid #f0c36d;background:#fff;color:#b45309;border-radius:4px;padding:1px 8px;cursor:pointer;font-size:.92em;white-space:nowrap">View VF/AMR →</button>` +
    `</span>` +
    _pathEvidenceHTML(sample)
  );
}
// Hover tooltip listing the genes found for a VF/AMR-only sample.
function _vfamrOnlyTip(sample, s) {
  s = s || { genes: new Set() };
  const esc = (x) =>
    String(x == null ? "" : x)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const genes = [...(s.genes || [])];
  let html = `<b>${esc(sample)}</b><br><span style="color:#9fb0c3">VF/AMR gene hits (${genes.length}):</span>`;
  if (genes.length) {
    html += "<br>" + genes.slice(0, 25).map(esc).join(", ");
    if (genes.length > 25) html += `<br>…and ${genes.length - 25} more`;
  }
  return html;
}
// Open the VF/AMR tab, optionally filtered to one of the sample's genera.
// "View VF/AMR →" on a VF/AMR-only indicator row.
// This used to prefilter the tab to [...s.genera][0] — the first genus in
// insertion order, i.e. whichever genus happened to contribute the most hits.
// That is arbitrary: the whole point of the indicator is that the sample has
// hits worth looking at, and silently narrowing to one genus hides the rest
// (including the primary pathogen, which is rarely the most populous genus —
// host-protein Drug Target hits usually are). Open the tab with no ORGANISM
// prefilter, but scoped to the sample the link belongs to — the indicator row
// is about one sample, so other samples' hits are noise. _clearProtJumpFilter()
// in the tab-switch handler drops the scope on a later direct tab open.
function _vfamrOnlyOpen(s, sample) {
  if (typeof _openProteinsTab === "function") _openProteinsTab(sample);
}

function _sampleCutoffById(sample) {
  const r = (DATA || []).find((x) => (x["Specimen ID"] || x.sample) === sample);
  if (r) return thresholdForRow(r);
  return parseFloat((document.getElementById("filter-min") || { value: 0 }).value) || 0;
}

function _noveltySampleSummary() {
  if (!HAS_NOVELTY) return {};
  const out = {};
  const samples = _novSamples();
  Object.keys(samples || {}).forEach((smp) => {
    const candRows = ((samples[smp] || {}).candidates || []).filter((c) => (c.rank || "").toLowerCase() === "genus");
    const mm = {};
    candRows.forEach((c) => {
      mm[(c.name || "").trim().toLowerCase()] = c;
    });
    const closed = _novClosedGenus(smp) || {};
    const keys = Array.from(new Set([...Object.keys(closed), ...Object.keys(mm)]));
    if (!keys.length) return;

    const thr = _sampleCutoffById(smp);
    let pass = 0,
      below = 0,
      mmOnly = 0;
    const genera = keys
      .map((k) => {
        const c = closed[k] || null;
        const m = mm[k] || null;
        const tass = c ? +c.tass || 0 : NaN;
        const src = c && m ? "both" : c ? "aligned_only" : "mmseqs_only";
        let status = "novelty-only";
        if (c) {
          if (!isNaN(tass) && tass >= thr) {
            status = "pass";
            pass++;
          } else {
            status = "below";
            below++;
          }
        } else {
          mmOnly++;
        }
        return {
          name: (c && c.name) || (m && m.name) || k,
          src,
          status,
          tass: c ? tass : null,
          readsAligned: c ? +c.reads || 0 : 0,
          pctAligned: c ? +c.pct || 0 : 0,
          mmHits: m ? +m.reads || 0 : 0,
          mmFracSample: m ? (+m.frac_of_sample || 0) * 100 : 0,
        };
      })
      .sort((a, b) => {
        const rank = { pass: 3, below: 2, "novelty-only": 1 };
        const d = (rank[b.status] || 0) - (rank[a.status] || 0);
        if (d) return d;
        return (b.tass || 0) - (a.tass || 0);
      });

    const sm = (samples[smp] || {}).summary || {};
    out[smp] = {
      cutoff: thr,
      total: genera.length,
      pass,
      below,
      mmOnly,
      darkPct: (+sm.dark_fraction || 0) * 100,
      genera,
    };
  });
  return out;
}

function _noveltyOnlySampleRows(fdRows) {
  if (!HAS_NOVELTY) return [];
  const summary = _noveltySampleSummary();
  const ids = Object.keys(summary);
  if (!ids.length) return [];
  // Only count real detection rows as "present"; allow synthetic indicator
  // rows (VF/AMR-only, novelty-only) to coexist for the same sample.
  const present = new Set(
    (fdRows || []).filter((r) => !r.__vfamrOnly && !r.__noveltyOnly).map((r) => r["Specimen ID"]),
  );
  const txt = (document.getElementById("filter-text") || { value: "" }).value.trim();
  const ic = (document.getElementById("filter-ic") || { checked: true }).checked;
  const scope = (document.getElementById("filter-scope") || {}).value || "both";
  let rx = null;
  if (txt) {
    try {
      rx = new RegExp(txt, ic ? "i" : "");
    } catch (e) {
      rx = null;
    }
  }
  const out = [];
  ids.forEach((smp) => {
    if (sampleHidden[smp]) return;
    if (present.has(smp)) return;
    if (typeof _isMergedAway === "function" && _isMergedAway(smp)) return;
    if (rx && scope === "organism") return;
    if (rx && scope !== "organism" && !rx.test(smp)) return;
    out.push({ "Specimen ID": smp, "Detected Organism": "", __noveltyOnly: true, __novelty: summary[smp] });
  });
  return out;
}

/* Novelty counterpart to _vfamrExtraSampleRows: genera with a novelty signal
     that have no row in the table for this sample — either they never aligned
     (mmseqs/kaiju-only) or they aligned below the TASS cutoff. _noveltyOnlySampleRows
     above only fires when the sample contributes NO detection rows at all, so a
     sample with one passing organism silently lost its novelty context. */
function _noveltyExtraSampleRows(fdRows) {
  if (!HAS_NOVELTY) return [];
  const summary = _noveltySampleSummary();
  const ids = Object.keys(summary);
  if (!ids.length) return [];
  const covered = new Set((fdRows || []).filter((r) => r.__noveltyOnly).map((r) => String(r["Specimen ID"] || "")));
  const shown = new Map();
  (fdRows || []).forEach((r) => {
    if (_isExtraInfoRow(r) || r.__vfamrOnly || r.__noveltyOnly || r.__emptyOnly) return;
    const s = String(r["Specimen ID"] || "");
    if (!s) return;
    let set = shown.get(s);
    if (!set) shown.set(s, (set = new Set()));
    const org = String(r["Detected Organism"] || "")
      .trim()
      .toLowerCase();
    if (org) {
      set.add(org);
      set.add(org.split(/\s+/)[0]);
    }
    const g = String(r["Genus"] || "")
      .trim()
      .toLowerCase();
    if (g) set.add(g);
  });
  const out = [];
  ids.forEach((smp) => {
    if (sampleHidden[smp]) return;
    if (covered.has(String(smp))) return;
    if (typeof _isMergedAway === "function" && _isMergedAway(smp)) return;
    const seen = shown.get(smp) || new Set();
    const missing = (summary[smp].genera || []).filter((g) => {
      if (g.status === "pass") return false; // has a passing row in the table
      const nl = String(g.name || "")
        .trim()
        .toLowerCase();
      return nl && !seen.has(nl) && !seen.has(nl.split(/\s+/)[0]);
    });
    if (!missing.length) return;
    // Never-aligned genera first — those are the ones no other view will show.
    missing.sort(
      (a, b) =>
        (a.status === "novelty-only" ? 0 : 1) - (b.status === "novelty-only" ? 0 : 1) ||
        (b.mmHits || 0) - (a.mmHits || 0),
    );
    out.push({
      "Specimen ID": smp,
      "Detected Organism": "",
      __noveltyExtra: { genera: missing, nOnly: missing.filter((g) => g.status === "novelty-only").length },
    });
  });
  return out;
}
function _noveltyExtraMessageHTML(sample, x) {
  const esc = (v) =>
    String(v == null ? "" : v)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const g = (x && x.genera) || [];
  if (!g.length) return "";
  const lead = g
    .slice(0, 2)
    .map((o) => `<i>${esc(o.name)}</i>`)
    .join(", ");
  const more = g.length > 2 ? ` +${g.length - 2}` : "";
  return (
    `<span class="novelty-extra-msg" style="display:inline-flex;align-items:center;gap:.4em;flex-wrap:wrap;cursor:help;font-size:.92em;color:#6b7280">` +
    `<span style="color:#e8590c">●</span>` +
    `<span>novelty signal for ${g.length} genus/genera not in this table: ${lead}${more}` +
    (x.nOnly ? ` <b style="color:#e8590c">(${x.nOnly} never aligned)</b>` : "") +
    `</span></span>`
  );
}
function _noveltyExtraTip(sample, x) {
  const esc = (v) =>
    String(v == null ? "" : v)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const g = (x && x.genera) || [];
  const lines = g
    .slice(0, 12)
    .map((o) => {
      const why =
        o.status === "novelty-only"
          ? `<span style="color:#ff922b">no alignment</span>`
          : `<span style="color:#adb5bd">below cutoff${
              o.tass != null && !isNaN(o.tass) ? ` (TASS ${o.tass})` : ""
            }</span>`;
      const n = o.mmHits ? ` <span style="color:#868e96">(${o.mmHits} ${_novUnit()})</span>` : "";
      return `<i>${esc(o.name)}</i> — ${why}${n}`;
    })
    .join("<br>");
  return (
    `<b>Novelty signal with no row in this table</b><br>` +
    `<span style="color:#adb5bd">${esc(sample)} — detected by ${esc(_novClsShort())} but absent from the ` +
    `table (never aligned, or aligned below the TASS cutoff).</span><br><br>` +
    lines +
    (g.length > 12 ? `<br><span style="color:#868e96">+${g.length - 12} more</span>` : "")
  );
}

function _noveltyOnlyMessageHTML(sample, s) {
  s = s || { total: 0, pass: 0, below: 0, mmOnly: 0, darkPct: 0, genera: [] };
  const esc = (x) =>
    String(x == null ? "" : x)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const top = (s.genera || [])
    .slice(0, 4)
    .map((g) => `<i>${esc(g.name)}</i>`)
    .join(", ");
  const topTxt = top
    ? ` · top genera: ${top}${(s.genera || []).length > 4 ? ` +${(s.genera || []).length - 4}` : ""}`
    : "";
  return (
    `<span class="novelty-only-msg" style="display:inline-flex;align-items:center;gap:.5em;flex-wrap:wrap;cursor:help">` +
    `<i class="fas fa-lightbulb" style="color:#3949ab"></i>` +
    `<span><b>No passing detections for this sample</b> — novelty genus evidence in ${s.total} genus(es)` +
    ` (<span style="color:#2e7d32;font-weight:600">${s.pass} pass</span>, ` +
    `<span style="color:#c62828;font-weight:600">${s.below} below</span>, ` +
    `<span style="color:#ef6c00;font-weight:600">${s.mmOnly} ${_novClsLc()}-only</span>)` +
    `${topTxt} · dark matter ${(+s.darkPct || 0).toFixed(1)}%.</span>` +
    `<button type="button" class="novelty-only-link" style="margin-left:.3em;border:1px solid #9fa8da;background:#fff;color:#303f9f;border-radius:4px;padding:1px 8px;cursor:pointer;font-size:.92em;white-space:nowrap">View Novelty →</button>` +
    `</span>` +
    _pathEvidenceHTML(sample)
  );
}

function _noveltyOnlyTip(sample, s) {
  s = s || { cutoff: 0, genera: [] };
  const esc = (x) =>
    String(x == null ? "" : x)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const rows = (s.genera || []).slice(0, 14);
  let html =
    `<b>${esc(sample)}</b><br>` +
    `<span style="color:#9fb0c3">Novelty genus status (cutoff ${(+s.cutoff || 0).toFixed(1)})</span>` +
    `<table style="border-collapse:collapse;margin-top:4px;font-size:0.84em">` +
    `<tr><th style="text-align:left;padding-right:10px;color:#90caf9">Genus</th>` +
    `<th style="text-align:right;padding-right:10px;color:#90caf9">Status</th>` +
    `<th style="text-align:right;padding-right:10px;color:#90caf9">Genus TASS</th>` +
    `<th style="text-align:right;color:#90caf9">${esc(_novClsShort())} hits</th></tr>`;
  rows.forEach((g) => {
    const stCol = g.status === "pass" ? "#2e7d32" : g.status === "below" ? "#c62828" : "#ef6c00";
    html +=
      `<tr><td style="padding-right:10px"><i>${esc(g.name)}</i></td>` +
      `<td style="text-align:right;padding-right:10px;color:${stCol}">${esc(g.status)}</td>` +
      `<td style="text-align:right;padding-right:10px">${g.tass == null ? "-" : (+g.tass).toFixed(1)}</td>` +
      `<td style="text-align:right">${g.mmHits ? Number(g.mmHits).toLocaleString() : "-"}</td></tr>`;
  });
  if ((s.genera || []).length > rows.length)
    html += `<tr><td colspan="4" style="padding-top:2px;color:#aaa">…and ${
      (s.genera || []).length - rows.length
    } more</td></tr>`;
  html += `</table>`;
  return html;
}

function _noveltyOnlyOpen(sample) {
  const btn = document.getElementById("novelty-tab-btn") || document.querySelector('.tab-btn[data-tab="novelty"]');
  if (!btn || btn.classList.contains("hidden") || btn.classList.contains("tab-disabled")) return;
  btn.click();
  _novState.sample = sample;
  _novCmpMode = "genus";
  setTimeout(() => {
    const sel = document.getElementById("novelty-sample-sel");
    if (sel) sel.value = sample;
    const gBtn = document.querySelector('#nov-cmp-toggle .nov-seg-btn[data-cmp="genus"]');
    if (gBtn) gBtn.click();
    else {
      _drawNoveltyCandidates();
      _drawNoveltyGenusCompare();
    }
  }, 0);
}

function _emptyOnlySampleRows(fdRows) {
  const allSamples = Object.keys(SAMPLE_META || {});
  if (!allSamples.length) return [];
  // Exclude samples already represented — including other indicator rows so we
  // don't double-render a sample that has VF/AMR-only or novelty-only evidence.
  const present = new Set((fdRows || []).filter((r) => !r.__emptyOnly).map((r) => r["Specimen ID"]));
  const txt = (document.getElementById("filter-text") || { value: "" }).value.trim();
  const ic = (document.getElementById("filter-ic") || { checked: true }).checked;
  const scope = (document.getElementById("filter-scope") || {}).value || "both";
  let rx = null;
  if (txt) {
    try {
      rx = new RegExp(txt, ic ? "i" : "");
    } catch (e) {
      rx = null;
    }
  }
  const out = [];
  allSamples.forEach((smp) => {
    if (sampleHidden[smp]) return;
    if (present.has(smp)) return;
    if (typeof _isMergedAway === "function" && _isMergedAway(smp)) return;
    if (rx && scope === "organism") return;
    if (rx && scope !== "organism" && !rx.test(smp)) return;
    out.push({
      "Specimen ID": smp,
      "Detected Organism": "",
      __emptyOnly: true,
      __emptyMeta: SAMPLE_META[smp] || {},
    });
  });
  return out;
}

// ── Pathogen cross-reference (no-alignment evidence) ─────────────────────
// Listed pathogens can surface with ZERO reference alignment when they appear
// only in reference-free novelty candidates or in VF/AMR gene hits. These
// helpers flag those cases on the sample-level indicator rows.
const _PATH_SEV = { primary: 4, opportunistic: 3, potential: 2, commensal: 1 };
function _pathClassColor(c) {
  return (
    { primary: "#c62828", opportunistic: "#ef6c00", potential: "#1565c0", commensal: "#2e7d32" }[
      String(c || "").toLowerCase()
    ] || "#6a1b9a"
  );
}
function _pathByName(name) {
  if (!name) return null;
  const r = PATHO.by_name[String(name).trim().toLowerCase()];
  return r ? { name: r.n, class: r.c, hc: !!r.hc, status: r.s, match: "name", genus: r.g } : null;
}
function _pathByGenus(genus) {
  if (!genus) return null;
  const g = PATHO.by_genus[String(genus).trim().toLowerCase()];
  return g ? { name: String(genus), class: g.c, hc: !!g.hc, match: "genus", genusTotal: g.n } : null;
}
// Client-side pathogen matcher for a (taxid, name, rank) triple — mirrors the
// server's bin/make_report.py _match_pathogen so the report flags listed pathogens
// even on reports generated without the server pre-stamp. Order: exact taxid →
// exact name → genus rollup. Genus rollup uses the candidate name (genus rank) or
// its first token (species/strain), and is skipped for phage/host-virus/satellite
// names so they are not mis-attributed to a host genus. (Note: a virus species like
// "Bundibugyo virus" whose NCBI genus is "Orthoebolavirus" can only match by exact
// taxid or via a genus-rank "Orthoebolavirus" candidate — its name does not contain
// the genus, so first-token rollup intentionally won't reach it.)
const _PATH_ROLLUP_RANKS = new Set(["genus", "species", "subspecies", "strain", "serotype", "serovar"]);
function _matchPathTaxon(taxid, name, rank) {
  if (!HAS_PATHO) return null;
  taxid = String(taxid == null ? "" : taxid).trim();
  name = String(name == null ? "" : name).trim();
  rank = String(rank == null ? "" : rank)
    .trim()
    .toLowerCase();
  if (taxid && PATHO.by_taxid[taxid]) {
    const h = PATHO.by_taxid[taxid];
    return { match: "taxid", name: h.n, cls: h.c, status: h.s, hc: !!h.hc, genus: h.g };
  }
  const nl = name.toLowerCase();
  if (nl && PATHO.by_name[nl]) {
    const h = PATHO.by_name[nl];
    return { match: "name", name: h.n, cls: h.c, status: h.s, hc: !!h.hc, genus: h.g };
  }
  if (name && _PATH_ROLLUP_RANKS.has(rank)) {
    let gkey = "";
    if (rank === "genus") gkey = nl;
    else if (!/ phage|prophage| virus| satellite/.test(nl)) gkey = name.split(/\s+/)[0].toLowerCase();
    if (gkey && PATHO.by_genus[gkey]) {
      const g = PATHO.by_genus[gkey];
      return {
        match: "genus",
        name: gkey.charAt(0).toUpperCase() + gkey.slice(1),
        cls: g.c,
        hc: !!g.hc,
        genus: gkey,
        genusTotal: g.n,
      };
    }
  }
  return null;
}
// Novelty candidates for a sample that correspond to listed pathogens. Matched
// client-side (falls back to the server-stamped candidate.pathogen). Returns a
// list sorted high-consequence/severity/reads first.
function _sampleNoveltyPathogens(sample) {
  if (!HAS_PATHO || !HAS_NOVELTY) return [];
  const cands = (_novSamples()[sample] || {}).candidates || [];
  const out = [];
  const seen = new Set();
  cands.forEach((c) => {
    let p = _matchPathTaxon(c.taxid, c.name, c.rank);
    if (!p && c.pathogen) {
      p = { match: c.pathogen.match, name: c.pathogen.name, cls: c.pathogen.class, hc: !!c.pathogen.hc };
    }
    if (!p) return;
    const key = String(c.taxid || c.name || "");
    if (seen.has(key)) return;
    seen.add(key);
    out.push({
      name: c.name || p.name,
      taxid: c.taxid,
      rank: c.rank,
      cls: p.cls,
      hc: !!p.hc,
      match: p.match,
      genus: p.genus || "",
      genusTotal: p.genusTotal || 0,
      reads: +c.reads || 0,
    });
  });
  out.sort((a, b) => b.hc - a.hc || (_PATH_SEV[b.cls] || 0) - (_PATH_SEV[a.cls] || 0) || b.reads - a.reads);
  return out;
}
// VF/AMR gene hits in this sample whose organism is a listed pathogen. Prefers the
// server-stamped row.pathogen (matched by canonical taxid resolved from the hit's
// Source ID via the bvbrc reference — robust to mis-parsed Genus/Species text), and
// falls back to client-side species/genus name matching. By construction these rows
// only appear for samples with no passing/aligned detections, so every hit here is
// "no-alignment" evidence.
function _sampleVfamrPathogens(sample) {
  if (!HAS_PATHO || !HAS_PROT) return [];
  const byOrg = new Map();
  const scan = (rows, kind) => {
    (rows || []).forEach((r) => {
      const s = r["Specimen ID"] || r.Sample || r.sample || null;
      if (sample && s !== sample) return;
      const sp = String(r.Species || r.species || "").trim();
      const gn = String(r.Genus || r.genus || "").trim();
      let hit = null;
      let level = "species";
      let key = "s:" + sp.toLowerCase();
      // 1) server-stamped pathogen match (by canonical taxid / name / genus).
      if (r.pathogen) {
        const p = r.pathogen;
        hit = { class: p.class, hc: !!p.hc, name: p.name, genus: p.genus };
        level = p.match === "genus" ? "genus" : "species";
        key = p.taxid ? "t:" + p.taxid : p.genus ? "g:" + p.genus : "s:" + sp.toLowerCase();
      }
      // 2) fall back to client-side name/genus matching.
      if (!hit) {
        hit = _pathByName(sp);
        if (!hit && sp) {
          const two = sp.split(/\s+/).slice(0, 2).join(" ");
          hit = _pathByName(two);
        }
        if (hit) {
          hit = { class: hit.class, hc: hit.hc, name: hit.name, genus: hit.genus };
        }
      }
      if (!hit) {
        const g = _pathByGenus(gn);
        if (g) {
          hit = { class: g.class, hc: g.hc, name: g.name, genus: gn.toLowerCase() };
          level = "genus";
          key = "g:" + gn.toLowerCase();
        }
      }
      if (!hit) return;
      const label = level === "species" ? sp || hit.name : gn || hit.name;
      let e = byOrg.get(key);
      if (!e) {
        e = { org: label, level, cls: hit.class, hc: !!hit.hc, genus: hit.genus || "", vf: 0, amr: 0 };
        byOrg.set(key, e);
      }
      if (kind === "amr") e.amr += 1;
      else e.vf += 1;
    });
  };
  scan(PROT.per_gene_hits, "vf");
  scan(PROT.amr_genes, "amr");
  const out = [...byOrg.values()];
  out.sort((a, b) => b.hc - a.hc || (_PATH_SEV[b.cls] || 0) - (_PATH_SEV[a.cls] || 0));
  return out;
}
// Kraken2-classified taxa for a sample that are listed pathogens but had NO
// reference alignment (K2 Reads > 0, # Reads Aligned == 0). These rows already
// exist in DATA (carried from paths.json per organism) but may sit below the TASS
// cutoff; this surfaces them as no-alignment pathogen evidence regardless.
function _sampleKraken2Pathogens(sample) {
  if (!HAS_PATHO) return [];
  const out = [];
  const seen = new Set();
  (DATA || []).forEach((r) => {
    if ((r["Specimen ID"] || r.sample) !== sample) return;
    const k2 = +r["K2 Reads"] || 0;
    const aligned = +r["# Reads Aligned"] || 0;
    if (k2 <= 0 || aligned > 0) return; // Kraken2-classified but not aligned
    const taxid = r["Taxonomic ID #"] || r["Subkey"] || "";
    const name = r["Detected Organism"] || r["Species Name"] || "";
    const genus = r["Genus"] || r["Genus Name"] || "";
    let p = _matchPathTaxon(taxid, name, "species");
    if (!p) p = _matchPathTaxon("", genus, "genus");
    if (!p) return;
    const key = String(taxid || name);
    if (seen.has(key)) return;
    seen.add(key);
    out.push({
      name: name || p.name,
      taxid,
      cls: p.cls,
      hc: !!p.hc,
      match: p.match,
      genus: p.genus || genus.toLowerCase(),
      reads: k2,
    });
  });
  out.sort((a, b) => b.hc - a.hc || (_PATH_SEV[b.cls] || 0) - (_PATH_SEV[a.cls] || 0) || b.reads - a.reads);
  return out;
}
// Per-genus rollup: "x / y listed-pathogen taxa under genus G seen with no
// alignment". y = number of listed pathogen species the sheet has under that genus;
// x = how many distinct ones this sample surfaced (via novelty / Kraken2).
function _pathGenusRollup(items) {
  const byGenus = new Map();
  (items || []).forEach((p) => {
    const g = (p.genus || "").toLowerCase();
    if (!g) return;
    let e = byGenus.get(g);
    if (!e) {
      e = { genus: g, seen: new Set(), total: (PATHO.by_genus[g] || {}).n || 0, cls: p.cls, hc: !!p.hc };
      byGenus.set(g, e);
    }
    e.seen.add(String(p.taxid || p.name));
    if ((_PATH_SEV[p.cls] || 0) > (_PATH_SEV[e.cls] || 0)) e.cls = p.cls;
    e.hc = e.hc || !!p.hc;
  });
  return [...byGenus.values()]
    .filter((e) => e.total > 0)
    .sort((a, b) => b.hc - a.hc || (_PATH_SEV[b.cls] || 0) - (_PATH_SEV[a.cls] || 0));
}
function _pathChip(label, sub, cls, hc, esc) {
  const col = _pathClassColor(cls);
  return (
    `<span style="display:inline-flex;align-items:center;gap:.3em;border:1px solid ${col};` +
    `border-radius:4px;padding:0 6px;font-size:.9em;color:${col};background:${col}14">` +
    (hc ? `<i class="fas fa-triangle-exclamation" title="high-consequence agent"></i> ` : "") +
    `<b>${esc(label)}</b>` +
    (sub ? `<span style="color:#777;font-weight:400">${esc(sub)}</span>` : "") +
    (cls
      ? `<span style="color:${col};font-weight:700;text-transform:uppercase;font-size:.8em">${esc(cls)}</span>`
      : "") +
    `</span>`
  );
}
// Combined "listed pathogen — no alignment" evidence block for a sample, drawn from
// three reference-free / no-alignment sources: novelty LCA candidates, Kraken2
// classifications that never aligned, and VF/AMR gene hits. Adds a per-genus rollup
// (x / y listed-pathogen taxa under a genus). Returns "" when there is no evidence.
function _pathEvidenceHTML(sample) {
  if (!HAS_PATHO) return "";
  const esc = (x) =>
    String(x == null ? "" : x)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const nov = _sampleNoveltyPathogens(sample);
  const k2 = _sampleKraken2Pathogens(sample);
  const vf = _sampleVfamrPathogens(sample);
  if (!nov.length && !k2.length && !vf.length) return "";
  const N = 6; // chips shown per source before "+N more"
  let html =
    `<div class="path-evidence" style="flex-basis:100%;display:flex;flex-wrap:wrap;gap:.4em;align-items:center;margin-top:5px">` +
    `<span style="color:#b71c1c;font-weight:700"><i class="fas fa-biohazard"></i> Listed pathogen — no alignment:</span>`;
  const _section = (label, items, render) => {
    if (!items.length) return;
    html += `<span style="color:#555;font-weight:600;font-size:.9em">${label}:</span>`;
    items.slice(0, N).forEach(render);
    if (items.length > N) html += `<span style="color:#777">+${items.length - N} more</span>`;
  };
  _section("novelty", nov, (p) => {
    const sub = `tax ${p.taxid || "?"} · ${p.rank || "?"}` + (p.match === "genus" ? " · genus rollup" : "");
    html += _pathChip(p.name, sub, p.cls, p.hc, esc);
  });
  _section("Kraken2", k2, (p) => {
    html += _pathChip(p.name, `tax ${p.taxid || "?"} · ${(+p.reads).toLocaleString()} K2 reads`, p.cls, p.hc, esc);
  });
  _section("VF/AMR", vf, (p) => {
    const parts = [];
    if (p.vf) parts.push(`${p.vf} VF`);
    if (p.amr) parts.push(`${p.amr} AMR`);
    html += _pathChip(p.org, `${parts.join(" / ")} · ${p.level}`, p.cls, p.hc, esc);
  });
  // Per-genus rollup across novelty + Kraken2 + VF/AMR evidence (VF/AMR items map to
  // their canonical sheet genus via the taxid match, so e.g. Zaire/Orthoebolavirus
  // hits roll up correctly even when the merged sheet's Genus text is mis-parsed).
  const vfForRoll = vf.map((p) => ({ taxid: p.org, name: p.org, genus: p.genus, cls: p.cls, hc: p.hc }));
  const roll = _pathGenusRollup(nov.concat(k2).concat(vfForRoll));
  if (roll.length) {
    html += `<span style="flex-basis:100%;height:0"></span>`; // line break within the flex row
    html += `<span style="color:#555;font-weight:600;font-size:.9em"><i class="fas fa-sitemap"></i> genus rollup:</span>`;
    roll.slice(0, 8).forEach((g) => {
      const col = _pathClassColor(g.cls);
      const gname = g.genus.charAt(0).toUpperCase() + g.genus.slice(1);
      html +=
        `<span title="listed pathogen taxa seen with no alignment / total listed pathogen species in this genus" ` +
        `style="display:inline-flex;align-items:center;gap:.3em;border:1px dashed ${col};border-radius:4px;padding:0 6px;font-size:.88em;color:${col}">` +
        (g.hc ? `<i class="fas fa-triangle-exclamation"></i> ` : "") +
        `<i>${esc(gname)}</i> <b>${g.seen.size}/${g.total}</b> pathogenic</span>`;
    });
  }
  html += `</div>`;
  return html;
}

function _emptyOnlyMessageHTML(sample, meta) {
  meta = meta || {};
  const esc = (x) =>
    String(x == null ? "" : x)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  const totalReads = parseInt(meta.total_reads) || 0;
  const alignedReads = parseInt(meta.aligned_reads) || 0;
  const numKeys = parseInt(meta.num_keys) || 0;
  const numSubkeys = parseInt(meta.num_subkeys) || 0;
  const numToplevel = parseInt(meta.num_toplevelkeys) || 0;
  const hadOrgs = numKeys > 0 || numSubkeys > 0 || numToplevel > 0;
  const alignPct = totalReads > 0 ? ((alignedReads / totalReads) * 100).toFixed(1) : null;

  let reason, icon, color;
  if (!hadOrgs && alignedReads === 0) {
    reason = "No Kraken2 hits · no alignment hits";
    icon = "fa-circle-xmark";
    color = "#9ca3af";
  } else if (!hadOrgs) {
    const aLabel =
      alignPct !== null
        ? `${alignedReads.toLocaleString()} reads aligned (${alignPct}%)`
        : `${alignedReads.toLocaleString()} reads aligned`;
    reason = `No organisms detected · ${aLabel}`;
    icon = "fa-circle-minus";
    color = "#6b7280";
  } else {
    const orgLabel = numKeys
      ? `${numKeys} strain${numKeys !== 1 ? "s" : ""}`
      : numSubkeys
      ? `${numSubkeys} species`
      : `${numToplevel} genus-level`;
    reason = `All detections below TASS cutoff · ${orgLabel} in report, none passing`;
    icon = "fa-circle-arrow-down";
    color = "#b45309";
  }

  const parts = [];
  if (totalReads) parts.push(`${totalReads.toLocaleString()} total reads`);
  if (hadOrgs && alignedReads && alignPct !== null)
    parts.push(`${alignedReads.toLocaleString()} aligned (${alignPct}%)`);
  const platform = meta.platform && meta.platform !== "unknown" ? esc(meta.platform) : null;
  if (platform) parts.push(platform);
  const ct = meta.control_type && meta.control_type !== "none" ? esc(meta.control_type) + " control" : null;
  if (ct) parts.push(ct);

  // Pathogen evidence with no alignment (novelty candidates / VF-AMR hits). When
  // present, suppress the "no VF/AMR · no novelty signal" tail — it would
  // contradict the evidence shown below.
  const pathEv = _pathEvidenceHTML(sample);
  return (
    `<span class="empty-only-msg" style="display:inline-flex;align-items:center;gap:.5em;flex-wrap:wrap">` +
    `<i class="fas ${icon}" style="color:${color}"></i>` +
    `<span><b>${esc(sample)}</b>: ${reason}` +
    (parts.length ? ` · <span style="color:#6b7280;font-size:.92em">${parts.join(" · ")}</span>` : "") +
    (!pathEv && (HAS_PROT || HAS_NOVELTY)
      ? ` — ${[HAS_PROT ? "no VF/AMR" : "", HAS_NOVELTY ? "no novelty signal" : ""].filter(Boolean).join(" · ")}`
      : "") +
    `</span>` +
    `</span>` +
    pathEv
  );
}

function _belowCutoffExtraRows() {
  const tgl = document.getElementById("filter-below-vfamr");
  if (!HAS_PROT || !tgl || !tgl.checked) return [];
  // The PDF (ODR) view shows exactly what the PDF lists — no below-cutoff extras.
  if (_odrViewOn()) return [];
  const onlyP = document.getElementById("filter-pass").checked;
  // "Passes threshold only" is incompatible with showing failing rows.
  if (onlyP) return [];
  const txt = document.getElementById("filter-text").value.trim();
  const ic = document.getElementById("filter-ic").checked;
  const scope = (document.getElementById("filter-scope") || {}).value || "both";
  const viewLevel = (document.getElementById("view-level") || {}).value || "Strain";
  const onlyHC = document.getElementById("filter-hc").checked;
  const mcSel = ttMcSelected();
  const mcFilter = mcSel.length ? new Set(mcSel) : null;
  const kingdomSel2 = Array.from(document.querySelectorAll(".fk-cb:checked")).map((cb) => cb.value);
  const kingdomFilter2 = kingdomSel2.length ? new Set(kingdomSel2) : null;
  const mtDNA = document.getElementById("filter-mt-dna") ? document.getElementById("filter-mt-dna").checked : true;
  const mtRNA = document.getElementById("filter-mt-rna") ? document.getElementById("filter-mt-rna").checked : true;
  const mtBoth = document.getElementById("filter-mt-both") ? document.getElementById("filter-mt-both").checked : true;
  let rx = null;
  if (txt) {
    try {
      rx = new RegExp(txt, ic ? "i" : "");
    } catch (e) {
      rx = null;
    }
  }
  const anyRescale = _hasAnyRescale();
  const out = [];
  for (const r of DATA) {
    if ((r["Level"] || "Strain") !== viewLevel) continue;
    if (sampleHidden[r["Specimen ID"]]) continue;
    if (rx) {
      const inS = rx.test(r["Specimen ID"] || "");
      const inO = rx.test(r["Detected Organism"] || "");
      if (scope === "sample") {
        if (!inS) continue;
      } else if (scope === "organism") {
        if (!inO) continue;
      } else if (!inS && !inO) {
        continue;
      }
    }
    if (onlyHC && !isTruthy(r["High Consequence"])) continue;
    if (mcFilter && !mcFilter.has(r["Microbial Category"] || UNCATEGORIZED)) continue;
    if (kingdomFilter2) {
      const b2 = _rowKingdomBucket(r);
      if (!b2 || !kingdomFilter2.has(b2)) continue;
    }
    if (ttHostSel.size && !ttHostMatch(r, ttHostSel)) continue;
    const mt = (r["Mol Type"] || "").toLowerCase();
    if (mt === "dna" && !mtDNA) continue;
    if (mt === "rna" && !mtRNA) continue;
    if (mt !== "dna" && mt !== "rna" && !mtBoth) continue;
    if (watchFilterMode !== "all" && watchlist.size) {
      const watched = watchlist.has(_watchKey(r));
      if (watchFilterMode === "only" && !watched) continue;
      if (watchFilterMode === "hide" && watched) continue;
    }
    // Must be EXCLUDED by the threshold gate — otherwise it's already
    // visible in filteredData() and must not be duplicated here.
    const pi = rowPassInfo(r);
    if (isNaN(pi.strain)) continue;
    const excluded = ROLLUP_PASS ? !pi.effectivePass : pi.strain < pi.thr;
    if (!excluded) continue;
    // Must carry at least one VF or AMR gene hit in its own sample.
    const v = _vfamrForRow(r);
    if (!v || (!v.vf && !v.amr)) continue;
    const inj = anyRescale ? applyRescale(Object.assign({}, r)) : Object.assign({}, r);
    inj.__belowCutoffVFAMR = true;
    out.push(inj);
  }
  return out;
}

// Small badge appended to the organism cell of a faded below-cutoff row.
function _belowCutoffBadgeHTML(r) {
  if (!r || !r.__belowCutoffVFAMR) return "";
  const pi = rowPassInfo(r);
  const sc = !isNaN(pi.strain) ? pi.strain.toFixed(1) : "—";
  const thr = pi.thr;
  return (
    `<span class="below-cutoff-badge" title="TASS ${sc} is below the cutoff (${thr}) — hidden by score, ` +
    `but shown because VF/AMR genes were detected for this organism's genus in this sample. ` +
    `Uncheck &quot;Below cutoff + VF/AMR&quot; to hide.">&#x2193; below cutoff</span>`
  );
}

// Does this detection row have a matching novelty candidate (species or genus)
// in its own sample? Mirrors the matching used by _noveltyCellHTML so a row's
// novelty signal and its "surfaced because…" reason stay consistent. Returns
// {cand, lvl} ("sp" | "gen") or null.
function _rowNoveltyMatch(r) {
  if (!HAS_NOVELTY) return null;
  const candidates = (_novSamples()[r["Specimen ID"] || ""] || {}).candidates || [];
  if (!candidates.length) return null;
  const rowTaxid = String(r["Taxonomic ID #"] || "").trim();
  const subkeyTaxid = String(r["Subkey"] || "").trim();
  const genusKey = (r["Genus Name"] || r["Genus"] || "").trim().toLowerCase();
  const speciesKey = (r["Species Name"] || "").trim().toLowerCase();
  const orgKey = (r["Detected Organism"] || "").trim().toLowerCase();
  const speciesCand = candidates.find((c) => {
    if ((c.rank || "").toLowerCase() !== "species") return false;
    if (rowTaxid && c.taxid && String(c.taxid) === rowTaxid) return true;
    if (subkeyTaxid && c.taxid && String(c.taxid) === subkeyTaxid) return true;
    const cn = (c.name || "").trim().toLowerCase();
    return cn && (cn === speciesKey || cn === orgKey);
  });
  const genusCand = candidates.find((c) => {
    if ((c.rank || "").toLowerCase() !== "genus") return false;
    return genusKey && (c.name || "").trim().toLowerCase() === genusKey;
  });
  if (speciesCand) return { cand: speciesCand, lvl: "sp" };
  if (genusCand) return { cand: genusCand, lvl: "gen" };
  return null;
}

// Extra rows surfaced by the "sub-threshold & novelty-supported" toggle:
//   • below-cutoff rows that still have reference alignments  (__belowCutoffAligned)
//   • below-cutoff rows with NO alignment but a novelty genus/species match
//     in the same sample                                       (__noveltyNoAlign)
// Mirrors the sidebar-filter predicates of _belowCutoffExtraRows() so the same
// text/category/HC/mol-type filters apply. Rows already surfaced by the VF/AMR
// toggle are skipped to avoid duplicates.
function _noveltySubThresholdExtraRows() {
  const tgl = document.getElementById("filter-novelty-sub");
  if (!tgl || !tgl.checked) return [];
  const onlyP = document.getElementById("filter-pass").checked;
  if (onlyP) return []; // "passes only" is incompatible with showing failing rows
  if (_odrViewOn()) return []; // PDF (ODR) view: nothing beyond what the PDF lists
  const txt = document.getElementById("filter-text").value.trim();
  const ic = document.getElementById("filter-ic").checked;
  const scope = (document.getElementById("filter-scope") || {}).value || "both";
  const viewLevel = (document.getElementById("view-level") || {}).value || "Strain";
  const onlyHC = document.getElementById("filter-hc").checked;
  const mcSel = ttMcSelected();
  const mcFilter = mcSel.length ? new Set(mcSel) : null;
  const kingdomSel3 = Array.from(document.querySelectorAll(".fk-cb:checked")).map((cb) => cb.value);
  const kingdomFilter3 = kingdomSel3.length ? new Set(kingdomSel3) : null;
  const mtDNA = document.getElementById("filter-mt-dna") ? document.getElementById("filter-mt-dna").checked : true;
  const mtRNA = document.getElementById("filter-mt-rna") ? document.getElementById("filter-mt-rna").checked : true;
  const mtBoth = document.getElementById("filter-mt-both") ? document.getElementById("filter-mt-both").checked : true;
  let rx = null;
  if (txt) {
    try {
      rx = new RegExp(txt, ic ? "i" : "");
    } catch (e) {
      rx = null;
    }
  }
  // Skip rows already shown by the VF/AMR below-cutoff toggle.
  const vfTgl = document.getElementById("filter-below-vfamr");
  const vfOn = HAS_PROT && vfTgl && vfTgl.checked;
  const anyRescale = _hasAnyRescale();
  const out = [];
  for (const r of DATA) {
    if ((r["Level"] || "Strain") !== viewLevel) continue;
    if (sampleHidden[r["Specimen ID"]]) continue;
    if (rx) {
      const inS = rx.test(r["Specimen ID"] || "");
      const inO = rx.test(r["Detected Organism"] || "");
      if (scope === "sample") {
        if (!inS) continue;
      } else if (scope === "organism") {
        if (!inO) continue;
      } else if (!inS && !inO) {
        continue;
      }
    }
    if (onlyHC && !isTruthy(r["High Consequence"])) continue;
    if (mcFilter && !mcFilter.has(r["Microbial Category"] || UNCATEGORIZED)) continue;
    if (kingdomFilter3) {
      const b3 = _rowKingdomBucket(r);
      if (!b3 || !kingdomFilter3.has(b3)) continue;
    }
    if (ttHostSel.size && !ttHostMatch(r, ttHostSel)) continue;
    const mt = (r["Mol Type"] || "").toLowerCase();
    if (mt === "dna" && !mtDNA) continue;
    if (mt === "rna" && !mtRNA) continue;
    if (mt !== "dna" && mt !== "rna" && !mtBoth) continue;
    if (watchFilterMode !== "all" && watchlist.size) {
      const watched = watchlist.has(_watchKey(r));
      if (watchFilterMode === "only" && !watched) continue;
      if (watchFilterMode === "hide" && watched) continue;
    }
    // Must be EXCLUDED by the threshold gate — otherwise it's already visible.
    const pi = rowPassInfo(r);
    if (isNaN(pi.strain)) continue;
    const excluded = ROLLUP_PASS ? !pi.effectivePass : pi.strain < pi.thr;
    if (!excluded) continue;
    const aligned = (+r["# Reads Aligned"] || 0) > 0;
    const nov = _rowNoveltyMatch(r);
    // Surface only rows that carry signal: aligned (below cutoff) or novelty-backed.
    if (!aligned && !nov) continue;
    // Don't duplicate rows already surfaced by the VF/AMR toggle.
    if (vfOn) {
      const v = _vfamrForRow(r);
      if (v && (v.vf || v.amr)) continue;
    }
    const inj = anyRescale ? applyRescale(Object.assign({}, r)) : Object.assign({}, r);
    if (aligned) inj.__belowCutoffAligned = true;
    else inj.__noveltyNoAlign = true;
    if (nov) {
      inj.__noveltyMatch = true;
      inj.__noveltyMatchLvl = nov.lvl;
    }
    out.push(inj);
  }
  return out;
}

// Badge(s) for a sub-threshold / novelty-supported row, appended to the
// organism cell so the reason it's visible is obvious.
function _subThresholdBadgeHTML(r) {
  if (!r || (!r.__belowCutoffAligned && !r.__noveltyNoAlign)) return "";
  const pi = rowPassInfo(r);
  const sc = !isNaN(pi.strain) ? pi.strain.toFixed(1) : "—";
  let html = "";
  if (r.__belowCutoffAligned) {
    const reads = _fmtInt(r["# Reads Aligned"]);
    html +=
      `<span class="subthr-aligned-badge" title="TASS ${sc} is below the cutoff (${pi.thr}) — hidden by score, ` +
      `but ${reads} reference read(s) aligned in this sample.">&#x2193; sub-threshold (aligned)</span>`;
  }
  if (r.__noveltyNoAlign) {
    html +=
      `<span class="novelty-noalign-badge" title="No reference alignment, but the novelty classifier placed this ` +
      `organism's ${r.__noveltyMatchLvl === "gen" ? "genus" : "species"} in this sample (TASS ${sc}).">` +
      `&#10022; novelty, no alignment</span>`;
  }
  return html;
}

/* ── Summary "Annotation hits" filter ─────────────────────────────────────
     Hides detection rows that have no VF/AMR (or Transporter / Drug Target)
     hit in their own sample. Only offered when annotation ran (HAS_PROT) and
     the VF/AMR tab is actually available — not hidden/disabled by the report
     config or the Admin dialog — since the counts come from that tab's data
     and honour its category / %id / host filters. */
function _sumAnnotFilterAvailable() {
  if (!HAS_PROT) return false;
  const btn = document.getElementById("prot-tab-btn");
  if (!btn) return false;
  if (typeof TTAdmin !== "undefined" && TTAdmin && typeof TTAdmin.usable === "function") return !!TTAdmin.usable(btn);
  return !btn.classList.contains("hidden") && !btn.classList.contains("tab-disabled");
}
function _sumAnnotRowPasses(r, mode) {
  const v = _vfamrForRow(r);
  if (!v || !v.cats) return false;
  const c = v.cats;
  if (mode === "any") return _VFAMR_CATS.some((k) => c[k] > 0);
  if (mode === "vfamr") return c.vf > 0 || c.amr > 0;
  return (c[mode] || 0) > 0;
}
function _syncSumAnnotFilterControl() {
  const wrap = document.getElementById("summary-annot-filter-wrap");
  const sel = document.getElementById("summary-annot-filter");
  if (!wrap || !sel) return false;
  const ok = _sumAnnotFilterAvailable();
  wrap.style.display = ok ? "flex" : "none";
  sel.disabled = !ok;
  if (!ok) sel.value = "";
  return ok;
}
function _applySumAnnotFilter(fd) {
  const ok = _syncSumAnnotFilterControl();
  const sel = document.getElementById("summary-annot-filter");
  const mode = ok && sel ? sel.value : "";
  if (sel) sel.classList.toggle("active-filter", !!mode);
  if (!mode) return fd;
  return fd.filter((r) => {
    if (r.__vfamrOnly || r.__vfamrExtra) return true;
    if (r.__noveltyOnly || r.__noveltyExtra || r.__emptyOnly) return false;
    return _sumAnnotRowPasses(r, mode);
  });
}

// Wire summary detection-table controls (pager + group + page-size).
(function _initSummaryTableControls() {
  function _go(n) {
    _sumPage = n;
    _renderSummaryTable(filteredData());
  }
  const ids = {
    first: () => _go(0),
    prev: () => _go(_sumPage - 1),
    next: () => _go(_sumPage + 1),
    last: () => {
      const total = filteredData().length;
      const ps = _sumPageSize();
      _go(ps > 0 ? Math.max(0, Math.ceil(total / ps) - 1) : 0);
    },
  };
  Object.entries(ids).forEach(([k, fn]) => {
    const el = document.getElementById("summary-" + k);
    if (el) el.addEventListener("click", fn);
  });
  const ps = document.getElementById("summary-page-size");
  if (ps)
    ps.addEventListener("change", () => {
      _sumPage = 0;
      _renderSummaryTable(filteredData());
    });
  const annot = document.getElementById("summary-annot-filter");
  if (annot)
    annot.addEventListener("change", () => {
      _sumPage = 0;
      _renderSummaryTable(filteredData());
    });
  const grp = document.getElementById("summary-group-sample");
  if (grp)
    grp.addEventListener("change", () => {
      // grouping reads best when sorted by sample; force that when enabled
      if (grp.checked) {
        _sumSortCol = "Specimen ID";
        _sumSortAsc = true;
      }
      _sumPage = 0;
      _renderSummaryTable(filteredData());
    });
})();

/* ── Summary tab pin-bar ─────────────────────────────────────────────── */
function _updateSumPinBar() {
  const bar = document.getElementById("sum-pin-bar");
  const countEl = document.getElementById("sum-pin-bar-count");
  if (!bar) return;
  const n = _sumPinned.size;
  bar.style.display = n > 0 ? "flex" : "none";
  if (countEl) countEl.textContent = `${n} row${n === 1 ? "" : "s"} pinned`;
}

(function _initSumPinBar() {
  const compareBtn = document.getElementById("sum-compare-btn");
  if (compareBtn)
    compareBtn.addEventListener("click", () => {
      // Gather rows matching sumPinned keys from full DATA
      const pinnedRows = DATA.filter((r) => _sumPinned.has(_sumRowKey(r)));
      if (!pinnedRows.length) return;
      _openCompareModalForRows(pinnedRows);
    });
  const unpinBtn = document.getElementById("sum-unpin-all-btn");
  if (unpinBtn)
    unpinBtn.addEventListener("click", () => {
      _sumPinned.clear();
      _updateSumPinBar();
      _renderSummaryTable(filteredData());
    });
})();

// Persistent per-sample hide state for the genera comparison legend.
// Survives redraws triggered by metric/topN changes.
let _genusLegendHidden = {};

function _drawSummaryGenera(fd, samples) {
  const wrap = document.getElementById("summary-genus-wrap");
  if (!wrap) return;
  // If the pane hasn't laid out yet getBoundingClientRect returns 0 — defer
  // one animation frame so the browser can measure the real container width.
  if (wrap.getBoundingClientRect().width === 0) {
    requestAnimationFrame(() => _drawSummaryGenera(fd, samples));
    return;
  }
  wrap.innerHTML = "";
  const metric = (document.getElementById("summary-genus-metric") || {}).value || "# Reads Aligned";
  const topN = parseInt((document.getElementById("summary-genus-topn") || {}).value || "15", 10);
  const showValues = !!(document.getElementById("summary-genus-values") || {}).checked;

  const rows = fd.filter((r) => r["Genus"]);
  if (!rows.length) {
    wrap.innerHTML = '<p style="color:#888;padding:1em">No genus-level data for the current filters.</p>';
    return;
  }

  // genus -> {total, perSample: {sample: val}}
  const genera = {};
  rows.forEach((r) => {
    const g = r["Genus"];
    const sn = r["Specimen ID"] || "Unknown";
    let v;
    if (metric === "count") v = 1;
    else if (metric === "TASS Score") v = num(r["TASS Score"]);
    else v = num(r["# Reads Aligned"]);
    if (!genera[g]) genera[g] = { total: 0, perSample: {} };
    if (metric === "TASS Score") {
      genera[g].perSample[sn] = Math.max(genera[g].perSample[sn] || 0, v);
      genera[g].total = Math.max(genera[g].total, v);
    } else {
      genera[g].perSample[sn] = (genera[g].perSample[sn] || 0) + v;
      genera[g].total += v;
    }
  });

  const sampleList = _orderedSamples(samples.filter((sn) => sn));
  const color = d3.scaleOrdinal().domain(sampleList).range(PALETTE);

  // Only count visible samples toward totals for bar scaling
  const visibleSamples = sampleList.filter((sn) => !_genusLegendHidden[sn]);

  // Recompute totals using only visible samples for ordering + x-scale
  const visGenera = {};
  rows.forEach((r) => {
    const g = r["Genus"];
    const sn = r["Specimen ID"] || "Unknown";
    if (_genusLegendHidden[sn]) return;
    let v;
    if (metric === "count") v = 1;
    else if (metric === "TASS Score") v = num(r["TASS Score"]);
    else v = num(r["# Reads Aligned"]);
    if (!visGenera[g]) visGenera[g] = 0;
    if (metric === "TASS Score") visGenera[g] = Math.max(visGenera[g], v);
    else visGenera[g] += v;
  });

  const ordered = Object.entries(genera)
    .sort((a, b) => {
      const va = visGenera[a[0]] || 0;
      const vb = visGenera[b[0]] || 0;
      return vb - va;
    })
    .slice(0, topN);

  // Legend dimensions
  const legendRowH = 17;
  const legendCtrlH = 46; // header (10) + hide/show row (24) + gap + divider
  const legendW = 140;
  const legendPad = 12;

  // getBoundingClientRect gives the real rendered width even before clientWidth settles.
  const W = Math.max(
    600,
    wrap.getBoundingClientRect().width ||
      (wrap.parentElement && wrap.parentElement.getBoundingClientRect().width) ||
      wrap.clientWidth ||
      900,
  );
  const rowH = 26,
    mT = 10,
    mB = 10,
    mL = 150,
    mR = legendW + legendPad + 50; // +50 leaves ~42 px for value labels before the legend
  const H = Math.max(ordered.length * rowH + mT + mB, legendCtrlH + sampleList.length * legendRowH + mT + 10);
  const iW = Math.max(120, W - mL - mR);
  // Bar length = the visible samples stacked. Same as the total, except for TASS,
  // where the total is the highest sample.
  const _barLen = (info) => d3.sum(visibleSamples, (sn) => info.perSample[sn] || 0);
  const maxVisTotal = d3.max(ordered, (d) => _barLen(d[1])) || 1;
  const x = d3.scaleLinear().domain([0, maxVisTotal]).range([0, iW]);

  const svg = d3.select(wrap).append("svg").attr("width", W).attr("height", H).attr("viewBox", `0 0 ${W} ${H}`);
  const g = svg.append("g").attr("transform", `translate(${mL},${mT})`);

  // ── Bars ──────────────────────────────────────────────────────────────
  ordered.forEach((entry, i) => {
    const [genus, info] = entry;
    const y = i * rowH;

    // Build a per-genus hover tip (total + per-sample breakdown) so the value
    // detail lives on hover instead of as an on-chart label.
    const _metricLbl = metric === "count" ? "# organisms" : metric;
    const _totLbl = metric === "TASS Score" ? "max" : "total";
    const _fmtV = (val) =>
      metric === "count" ? val + " organism(s)" : metric === "TASS Score" ? (+val).toFixed(1) : _fmtInt(val);
    const _visTot = visGenera[genus] || 0;
    const _bd = visibleSamples
      .map((sn) => [sn, info.perSample[sn] || 0])
      .filter((s) => s[1] > 0)
      .sort((a, b) => b[1] - a[1]);
    const _genusTip =
      `<b>${genus}</b><br><span style="color:#9bb">${_totLbl} ${_metricLbl}:</span> <b>${_fmtV(_visTot)}</b>` +
      (_bd.length
        ? `<br><br><b>Per sample:</b><br>` + _bd.map(([sn, val]) => `• ${sn}: <b>${_fmtV(val)}</b>`).join("<br>")
        : "");

    // genus label (hover shows the full breakdown)
    svg
      .append("text")
      .attr("x", mL - 8)
      .attr("y", mT + y + rowH / 2)
      .attr("text-anchor", "end")
      .attr("dominant-baseline", "middle")
      .style("font-size", "11px")
      .style("font-style", "italic")
      .style("fill", "#333")
      .style("cursor", "pointer")
      .text(genus.length > 22 ? genus.slice(0, 21) + "…" : genus)
      .on("mouseover", (ev) => showTip(_genusTip, ev))
      .on("mousemove", moveTip)
      .on("mouseout", hideTip);

    let xacc = 0;
    const segs = visibleSamples.map((sn) => [sn, info.perSample[sn] || 0]).filter((s) => s[1] > 0);
    // Short label for a segment/total value (compact so it fits on the bar).
    const _segLbl = (val) =>
      metric === "count" ? String(val) : metric === "TASS Score" ? (+val).toFixed(1) : _fmtBig(val).short;
    segs.forEach(([sn, val]) => {
      const segX = x(xacc);
      const segW = Math.max(0, x(xacc + val) - x(xacc));
      g.append("rect")
        .attr("x", segX)
        .attr("y", y + 3)
        .attr("width", segW)
        .attr("height", rowH - 6)
        .attr("fill", color(sn))
        .attr("stroke", "#fff")
        .on("mouseover", (ev) =>
          showTip(`<b>${genus}</b><br>${sn}<br>${metric === "count" ? val + " organism(s)" : _fmtInt(val)}`, ev),
        )
        .on("mousemove", moveTip)
        .on("mouseout", hideTip);
      // Per-segment value — only drawn when "Show values" is on AND the segment
      // is wide enough to hold the text, so labels never overlap each other.
      // Narrow segments stay legible via hover. ~6 px per char + padding.
      if (showValues) {
        const _txt = _segLbl(val);
        if (segW >= _txt.length * 6 + 6) {
          g.append("text")
            .attr("x", segX + segW / 2)
            .attr("y", y + rowH / 2)
            .attr("text-anchor", "middle")
            .attr("dominant-baseline", "middle")
            .style("font-size", "9px")
            .style("font-weight", "600")
            .style("fill", "#fff")
            .style("pointer-events", "none")
            .text(_txt);
        }
      }
      xacc += val;
    });

    // Per-genus total at the bar end — one per row, so these never overlap
    // each other. Only shown when "Show values" is on. Clamped left of the
    // legend so the number can't collide with it.
    if (showValues) {
      const _visTotG = visGenera[genus] || 0;
      if (_visTotG > 0) {
        const _tx = Math.min(x(xacc) + 6, iW + 44);
        g.append("text")
          .attr("x", _tx)
          .attr("y", y + rowH / 2)
          .attr("dominant-baseline", "middle")
          .style("font-size", "10px")
          .style("font-weight", "700")
          .style("fill", "#455a64")
          .style("pointer-events", "none")
          .text(_segLbl(_visTotG));
      }
    }
  });

  // ── Vertical right-aligned legend ─────────────────────────────────────
  const legendX = W - legendW - 4;
  const legendG = svg.append("g").attr("transform", `translate(${legendX},${mT})`);

  // "Samples" header
  legendG
    .append("text")
    .attr("x", 0)
    .attr("y", 11)
    .style("font-size", "10px")
    .style("font-weight", "600")
    .style("fill", "#444")
    .text("Samples");

  // Hide All / Show All links (y=26 gives clear gap below header)
  const allHidden = sampleList.every((sn) => _genusLegendHidden[sn]);
  const allVisible = sampleList.every((sn) => !_genusLegendHidden[sn]);

  legendG
    .append("text")
    .attr("x", 0)
    .attr("y", 26)
    .style("font-size", "9px")
    .style("fill", allHidden ? "#aaa" : "#1c7ed6")
    .style("cursor", allHidden ? "default" : "pointer")
    .style("text-decoration", allHidden ? "none" : "underline")
    .text("Hide all")
    .on("click", () => {
      if (allHidden) return;
      sampleList.forEach((sn) => {
        _genusLegendHidden[sn] = true;
      });
      _drawSummaryGenera(fd, samples);
    });

  legendG
    .append("text")
    .attr("x", 54)
    .attr("y", 26)
    .style("font-size", "9px")
    .style("fill", allVisible ? "#aaa" : "#1c7ed6")
    .style("cursor", allVisible ? "default" : "pointer")
    .style("text-decoration", allVisible ? "none" : "underline")
    .text("Show all")
    .on("click", () => {
      if (allVisible) return;
      _genusLegendHidden = {};
      _drawSummaryGenera(fd, samples);
    });

  // Divider sits below the hide/show row with a small gap
  legendG
    .append("line")
    .attr("x1", 0)
    .attr("x2", legendW - 8)
    .attr("y1", 34)
    .attr("y2", 34)
    .attr("stroke", "#ddd")
    .attr("stroke-width", 1);

  // Per-sample items — each row is legendRowH tall, swatch+text vertically centred
  sampleList.forEach((sn, si) => {
    const isHidden = !!_genusLegendHidden[sn];
    // Items start at legendCtrlH (46) so first item top = 46, well below divider at 34
    const iy = legendCtrlH + si * legendRowH;

    const itemG = legendG
      .append("g")
      .attr("transform", `translate(0,${iy})`)
      .style("cursor", "pointer")
      .on("click", () => {
        _genusLegendHidden[sn] = !_genusLegendHidden[sn];
        _drawSummaryGenera(fd, samples);
      })
      .on("mouseover", function () {
        d3.select(this).select("rect").attr("stroke", "#555");
      })
      .on("mouseout", function () {
        d3.select(this).select("rect").attr("stroke", "none");
      });

    // Color swatch — top-aligned at y=0, height=11
    itemG
      .append("rect")
      .attr("width", 11)
      .attr("height", 11)
      .attr("y", 0)
      .attr("rx", 2)
      .attr("fill", color(sn))
      .attr("opacity", isHidden ? 0.25 : 1)
      .attr("stroke", "none");

    // Sample name — baseline vertically centred with the swatch
    itemG
      .append("text")
      .attr("x", 15)
      .attr("y", 9)
      .style("font-size", "9px")
      .style("fill", isHidden ? "#bbb" : "#444")
      .style("text-decoration", isHidden ? "line-through" : "none")
      .text(sn.length > 17 ? sn.slice(0, 16) + "…" : sn);
  });
}
