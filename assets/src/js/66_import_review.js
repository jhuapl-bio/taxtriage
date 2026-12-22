/* ═══════════════════════════════════════════════════════════════════════════
       -  §  IMPORT REVIEW  (what a file drop will change, before it changes)
       -     Every way into the report's data goes through here: the Upload Data
       -     and Upload Metadata zones, a drop anywhere on the page, a sample
       -     row's paperclip and Load State.
       -
       -       ttImportParse(file)          one file → entry: what it is, its rows,
       -                                    problems found. Changes nothing.
       -       ttImportPlan(entries, ctx, opts)
       -                                    pure: entries + the report as it is →
       -                                    what is added, replaced, kept. The
       -                                    dialog shows this plan and
       -                                    _ttImportCommit (27_file_upload.js)
       -                                    applies its `accept` part, so the
       -                                    preview and the result cannot differ.
       -       ttImportReview(files, opts)  parse → dialog → commit.
       -       ttSlowOverlay(msg)           loading screen, only after 3 seconds.
       -
       -     Rules: one file supplies a sample's detections (the most detailed
       -     one); a sample already in the report is replaced or kept, never
       -     doubled; a blank metadata cell never erases a value.
═══════════════════════════════════════════════════════════════════════════ */

const TT_IMPORT_KINDS = {
  paths: { label: "Sample results (JSON)", icon: "fa-file-code", rank: 3 },
  combined: { label: "Combined results (JSON)", icon: "fa-file-code", rank: 3 },
  report: { label: "Interactive report (HTML)", icon: "fa-file-lines", rank: 2 },
  table: { label: "Detections table", icon: "fa-table", rank: 1 },
  novelty: { label: "Novelty results", icon: "fa-lightbulb", rank: 0 },
  vfamr: { label: "VF / AMR annotations", icon: "fa-dna", rank: 0 },
  metadata: { label: "Sample metadata", icon: "fa-map-pin", rank: 0 },
  hopping: { label: "Index-hopping table", icon: "fa-shuffle", rank: 0 },
  state: { label: "Saved report state", icon: "fa-floppy-disk", rank: 0 },
  unknown: { label: "Not recognised", icon: "fa-file", rank: 0 },
};
const _TT_IMP_PROT = ["genus_summary", "per_gene_hits", "sample_overview", "amr_genes"];
// Metadata a .paths.json / all.odr.json carries per sample (same names as a metadata sheet).
const _TT_IMP_JSON_META = [
  "run_id",
  "run",
  "latitude",
  "longitude",
  "depth",
  "salinity",
  "collection_time",
  "location",
  "sample_id",
  "submitter_organization_name",
  "sample_origin_country",
  "sample_origin_state_province_territory",
  "host_scientific_name",
  "environmental_site",
  "host_disease",
  "library_preparation_kit",
  "sequencing_instrument",
  "sequencing_protocol_primer_set",
  "sequencing_platform",
];
const _TT_IMP_NUM_META = new Set(["latitude", "longitude", "depth", "salinity"]);
const _TT_IMP_RUN_FIELDS = ["run_id", "run", "sequencing_run", "run_name", "flowcell"];

const _impBlank = (v) =>
  v === null || v === undefined || v === "" || (Array.isArray(v) && !v.length) || (typeof v === "number" && isNaN(v));
const _impTax = (r) => String(r["Taxonomic ID #"] == null ? "" : r["Taxonomic ID #"]).trim();
const _impLevel = (r) => r["Level"] || "Strain";
const _impKey = (r) => _impLevel(r) + "\u0001" + (_impTax(r) || String(r["Detected Organism"] || "").toLowerCase());
const _impProtSample = (r) => String((r && (r["Specimen ID"] || r.Sample || r.sample)) || "").trim();
const _impPl = (n, w, many) => `${Number(n).toLocaleString("en-US")} ${n === 1 ? w : many || w + "s"}`;
const _impList = (a, n) => a.slice(0, n).join(", ") + (a.length > n ? ` and ${a.length - n} more` : "");

/* ── 1. one file → entry ───────────────────────────────────────────────── */

/** What a header row says the table is: "metadata", "detections", "vfamr" or null. */
function ttImportHeaderKind(header) {
  const h = (header || []).map((c) =>
    String(c == null ? "" : c)
      .trim()
      .toLowerCase(),
  );
  const has = (...names) => names.some((n) => h.includes(n));
  if (has("detected organism", "tass score")) return "detections";
  if (has("gene", "gene_name", "gene name") && has("property", "source", "pident", "%id", "antibiotics", "source_id"))
    return "vfamr";
  if (has("sample", "sample_name", "sample name", "sample id", "sampleid")) return "metadata";
  return null;
}

/** Checks on detection rows. Returns the usable rows and the problems. */
function ttImportCheckRows(rows) {
  const issues = [];
  const good = [];
  let noSample = 0;
  let noOrg = 0;
  let badTass = 0;
  let rangeTass = 0;
  let badReads = 0;
  let noTax = 0;
  const seen = new Set();
  const dup = new Set();
  (rows || []).forEach((r) => {
    const s = String(r["Specimen ID"] == null ? "" : r["Specimen ID"]).trim();
    const o = String(r["Detected Organism"] == null ? "" : r["Detected Organism"]).trim();
    if (!s) return void noSample++;
    if (!o) return void noOrg++;
    r["Specimen ID"] = s;
    const t = r["TASS Score"];
    if (!_impBlank(t)) {
      const n = parseFloat(t);
      if (isNaN(n)) badTass++;
      else if (n < 0 || n > 100) rangeTass++;
    }
    const reads = r["# Reads Aligned"];
    if (!_impBlank(reads) && !(parseFloat(String(reads).replace(/,/g, "")) >= 0)) badReads++;
    if (!_impTax(r)) noTax++;
    const k = s + "\u0001" + _impKey(r);
    if (seen.has(k)) dup.add(k);
    seen.add(k);
    good.push(r);
  });
  const add = (n, level, text) => n && issues.push({ level, text });
  add(noSample, "warn", `${_impPl(noSample, "row")} without a sample name skipped.`);
  add(noOrg, "warn", `${_impPl(noOrg, "row")} without an organism name skipped.`);
  add(badTass, "warn", `${_impPl(badTass, "row")} with a TASS that is not a number (treated as 0).`);
  add(rangeTass, "warn", `${_impPl(rangeTass, "row")} with a TASS outside 0–100.`);
  add(badReads, "warn", `${_impPl(badReads, "row")} with a missing or negative read count.`);
  add(noTax, "info", `${_impPl(noTax, "row")} without a taxonomic ID: matched by name.`);
  add(dup.size, "warn", `${_impPl(dup.size, "organism")} listed more than once for the same sample.`);
  return { rows: good, issues };
}

/** Checks on metadata records ({sample_name, …}). */
function ttImportCheckMeta(records) {
  const issues = [];
  const bad = { lat: [], lon: [], date: [] };
  const by = new Map();
  const clash = new Set();
  (records || []).forEach((r) => {
    const s = r.sample_name;
    const lat = r.latitude;
    const lon = r.longitude;
    if (!_impBlank(lat) && !(Math.abs(Number(lat)) <= 90)) bad.lat.push(s);
    if (!_impBlank(lon) && !(Math.abs(Number(lon)) <= 180)) bad.lon.push(s);
    if (_impBlank(lat) !== _impBlank(lon)) (_impBlank(lat) ? bad.lat : bad.lon).push(s);
    ["collection_time", "collection_date"].forEach((k) => {
      if (!_impBlank(r[k]) && isNaN(Date.parse(String(r[k])))) bad.date.push(s);
    });
    const prev = by.get(s);
    if (prev)
      Object.keys(r).forEach((k) => {
        if (!_impBlank(r[k]) && !_impBlank(prev[k]) && String(r[k]) !== String(prev[k])) clash.add(s);
      });
    by.set(s, Object.assign({}, prev, r));
  });
  const say = (list, text) => list.length && issues.push({ level: "warn", text: `${text}: ${_impList(list, 4)}.` });
  say([...new Set(bad.lat)], "Latitude missing or outside −90 to 90 (not mapped)");
  say([...new Set(bad.lon)], "Longitude missing or outside −180 to 180 (not mapped)");
  say([...new Set(bad.date)], "Collection date not understood (left out of time views)");
  say([...clash], "Sample listed more than once with different values; the last row is used");
  return issues;
}

/** File → entry. Never rejects: a problem becomes an "error" issue. */
async function ttImportParse(file, hint) {
  const e = {
    name: file.name || "file",
    size: file.size || 0,
    file,
    kind: "unknown",
    include: true,
    issues: [],
    rows: [],
    contigs: [],
    prot: {},
    metas: [],
    metaRecords: [],
    novelty: null,
    hop: null,
  };
  const fail = (text) => {
    e.issues.push({ level: "error", text });
    e.include = false;
    return e;
  };
  try {
    const lower = e.name.toLowerCase();
    const isSheet = /\.(xlsx|xls)$/.test(lower);
    const isText = /\.(csv|tsv|txt)$/.test(lower);
    if (!e.size) return fail("The file is empty.");
    if (isSheet || isText) {
      // Look at the first rows only, to decide which reader the file needs.
      let tables;
      if (isSheet) {
        if (typeof XLSX === "undefined") return fail("The Excel reader did not load, so .xlsx files cannot be read.");
        const wb = XLSX.read(new Uint8Array(await file.arrayBuffer()), { type: "array", sheetRows: 30 });
        tables = wb.SheetNames.map((n) =>
          XLSX.utils.sheet_to_json(wb.Sheets[n], { header: 1, defval: "", raw: false }),
        );
      } else {
        tables = [_ttHopSplitText(await file.slice(0, 65536).text(), e.name)];
      }
      const hop = typeof ttHopTryParseFile === "function" ? ttHopParseRows(tables, e.name, true) : null;
      if (hop) {
        e.kind = "hopping";
        e.hop = await ttHopTryParseFile(file, true);
        return e;
      }
      const kinds = tables.map((t) => ttImportHeaderKind(t[0])).concat(tables.map((t) => ttImportHeaderKind(t[1])));
      const isMeta = !kinds.includes("detections") && !kinds.includes("vfamr") && kinds.includes("metadata");
      if (isMeta && !/\.annotate_report\b/.test(lower)) {
        e.kind = "metadata";
        const got = await window._ttParseMetaFile(file);
        e.metaRecords = got.records;
        if (got.skipped)
          e.issues.push({ level: "warn", text: `${_impPl(got.skipped, "row")} without a sample name skipped.` });
        if (!e.metaRecords.length) return fail("No rows with a sample name.");
        e.issues.push(...ttImportCheckMeta(e.metaRecords));
        return e;
      }
      if (hint === "meta" && !kinds.includes("detections") && !kinds.includes("vfamr"))
        return fail("No “sample” (or “sample_name”) column, so its rows cannot be matched to samples.");
    }

    const r = await window._ttParseDataFile(file);
    const c = r.compat || null;
    if (c && c.kind) e.kind = c.kind;
    if (c && c.fatal) {
      if (c.kind !== "state") e.kind = "unknown";
      return fail(c.fatal);
    }
    if (r.novelty && !(r.rows || []).length && !(r.metas || r.meta)) e.kind = "novelty";
    else if (!(r.rows || []).length && !(r.metas || r.meta) && r.prot_data) e.kind = "vfamr";
    if (c && typeof ttCompatAssess === "function") {
      const a = ttCompatAssess(c.kind || "unknown", Object.assign({ name: e.name, rows: r.rows || [] }, c));
      if (a.status === "failed") {
        e.kind = "unknown";
        return fail(a.notes[0]);
      }
      e.version = a.version && !/^(unknown|not recorded)$/.test(a.version) ? a.version : "";
      e.era = a.era || "";
      a.notes.forEach((t) => e.issues.push({ level: a.status === "limited" ? "warn" : "info", text: t }));
      if (a.status === "limited" && !a.notes.length)
        e.issues.push({ level: "warn", text: `From an older TaxTriage version (${a.era || a.version}).` });
    }
    const chk = ttImportCheckRows(r.rows || []);
    e.rows = chk.rows;
    e.issues.push(...chk.issues);
    e.contigs = r.contigs || [];
    e.prot = r.prot_data || {};
    e.metas = r.metas || (r.sampleName && r.meta ? [{ sampleName: r.sampleName, meta: r.meta }] : []);
    e.metaRecords = r.metaRecords || [];
    e.metaFromReport = !!(r.metaRecords && r.metaRecords.length);
    e.novelty = r.novelty || null;
    const nProt = _TT_IMP_PROT.reduce((n, k) => n + (e.prot[k] || []).length, 0);
    const nNov = e.novelty ? Object.keys(e.novelty.samples || {}).length : 0;
    if (!e.rows.length && !e.metas.length && !nProt && !nNov)
      return fail("No detections, annotations or metadata were found in this file.");
    return e;
  } catch (err) {
    const c = err && err.compat;
    if (c && c.kind) e.kind = c.kind === "report" ? "unknown" : c.kind;
    let msg = err && typeof err === "object" && err.message ? err.message : String(err);
    if (msg.startsWith(e.name + ": ")) msg = msg.slice(e.name.length + 2);
    return fail(msg.charAt(0).toUpperCase() + msg.slice(1));
  }
}

/* ── 2. entries + report → plan ────────────────────────────────────────── */

/** The report as it stands, in the shape ttImportPlan reads. */
function ttImportContext() {
  return {
    rows: DATA || [],
    sampleIds: _allSampleIds(),
    sampleMeta: SAMPLE_META || {},
    runMeta: RUN_META || [],
    contigs: CONTIG_DATA || [],
    prot: PROT || {},
    novelty: (NOVELTY && NOVELTY.samples) || {},
    normalize: typeof _normalizeMetaRecord === "function" ? _normalizeMetaRecord : null,
  };
}

function _impSameValue(a, b) {
  if (Array.isArray(a) || Array.isArray(b)) return JSON.stringify([].concat(a)) === JSON.stringify([].concat(b));
  const x = Number(a);
  const y = Number(b);
  if (a !== "" && b !== "" && !isNaN(x) && !isNaN(y)) return x === y;
  return String(a).trim() === String(b).trim();
}

/** opts: { existing: "replace" | "keep", metaOverwrite: bool, addMetaOnly: bool }.
 *  Pure: reads entries and ctx, changes neither. */
function ttImportPlan(entries, ctx, opts) {
  const o = Object.assign({ existing: "replace", metaOverwrite: true, addMetaOnly: false }, opts || {});
  const files = (entries || []).filter((e) => e.include && !e.issues.some((i) => i.level === "error"));
  const notes = new Map(files.map((e) => [e, []])); // per-file notes that depend on the batch
  const note = (e, level, text) => notes.get(e).push({ level, text });

  // ── the report now, per sample ──
  const cur = new Map();
  const at = (s) => cur.get(s) || cur.set(s, { rows: [], strains: new Map(), contigs: 0, prot: 0 }).get(s);
  ctx.rows.forEach((r) => {
    const s = r["Specimen ID"] || "";
    if (!s) return;
    const c = at(s);
    c.rows.push(r);
    if (_impLevel(r) === "Strain") c.strains.set(_impKey(r), r);
  });
  ctx.contigs.forEach((c) => c && c.sample && at(c.sample).contigs++);
  _TT_IMP_PROT.forEach((k) =>
    ((ctx.prot || {})[k] || []).forEach((r) => {
      const s = _impProtSample(r);
      if (s) at(s).prot++;
    }),
  );
  const known = (s) => ctx.sampleIds.has(s);
  const has = (s, what) => {
    const c = cur.get(s);
    return !!c && (what === "rows" ? c.rows.length > 0 : c[what] > 0);
  };

  // ── which file supplies each sample's detections ──
  const offers = new Map(); // sample -> [{e, rows}]
  files.forEach((e) => {
    const mine = new Map();
    e.rows.forEach((r) => {
      const s = r["Specimen ID"];
      (mine.get(s) || mine.set(s, []).get(s)).push(r);
    });
    e.metas.forEach((m) => m.sampleName && !mine.has(m.sampleName) && mine.set(m.sampleName, []));
    mine.forEach((rows, s) => (offers.get(s) || offers.set(s, []).get(s)).push({ e, rows }));
  });

  const accept = {
    rows: [],
    contigs: [],
    prot: { genus_summary: [], per_gene_hits: [], sample_overview: [], amr_genes: [] },
    detReplace: new Set(),
    protReplace: new Set(),
    novelty: { samples: {}, classifier: "", gene_mode: null },
    metas: [], // {sampleName, meta, fresh}
    dataMeta: [], // metadata records that came with results
    sheetMeta: [], // metadata records from metadata files
    hops: [],
  };
  const samples = new Map(); // sample -> row of the "Changes by sample" table
  const sampleRow = (s) =>
    samples.get(s) ||
    samples
      .set(s, { sample: s, status: "new", from: "", before: 0, after: 0, added: 0, removed: 0, extras: [], warn: [] })
      .get(s);
  const taken = new Set(); // samples whose detections are imported
  const sourceOf = new Map(); // sample -> the file its detections come from
  const dupes = new Map(files.map((e) => [e, new Map()])); // file -> file used instead -> {samples, only}

  offers.forEach((list, s) => {
    const rank = (x) => (TT_IMPORT_KINDS[x.e.kind] || {}).rank || 0;
    const best = list
      .map((x, i) => ({ x, i }))
      .sort((a, b) => !!b.x.rows.length - !!a.x.rows.length || rank(b.x) - rank(a.x) || b.i - a.i)[0].x;
    list.forEach((x) => {
      if (x === best || !x.rows.length) return;
      const keys = new Set(best.rows.map(_impKey));
      const only = x.rows.filter((r) => _impLevel(r) === "Strain" && !keys.has(_impKey(r)));
      const mine = dupes.get(x.e);
      const d = mine.get(best.e) || mine.set(best.e, { samples: [], only: [] }).get(best.e);
      d.samples.push(s);
      d.only.push(...only.map((r) => r["Detected Organism"]));
    });
    const strains = new Map();
    best.rows.forEach((r) => _impLevel(r) === "Strain" && strains.set(_impKey(r), r));
    const row = sampleRow(s);
    const c = cur.get(s);
    row.from = best.e.name;
    row.before = c ? c.strains.size : 0;
    row.after = strains.size;
    const contigs = best.e.contigs.filter((x) => x.sample === s);

    if (!known(s)) row.status = "new";
    else if (!has(s, "rows")) row.status = "filled";
    else {
      const same =
        strains.size === c.strains.size &&
        contigs.length <= c.contigs &&
        [...strains].every(([k, r]) => {
          const q = c.strains.get(k);
          return (
            q &&
            Math.abs((parseFloat(q["TASS Score"]) || 0) - (parseFloat(r["TASS Score"]) || 0)) < 0.05 &&
            (parseFloat(q["# Reads Aligned"]) || 0) === (parseFloat(r["# Reads Aligned"]) || 0)
          );
        });
      row.status = same ? "same" : o.existing === "keep" ? "kept" : "replaced";
    }
    if (row.status === "same" || row.status === "kept") {
      row.offered = strains.size;
      row.after = row.before;
      return;
    }
    const was = c ? c.strains : new Map();
    row.added = [...strains.keys()].filter((k) => !was.has(k)).length;
    row.removed = [...was.keys()].filter((k) => !strains.has(k)).length;
    if (row.status === "replaced") {
      accept.detReplace.add(s);
      if (!strains.size) row.warn.push("The new file has no detections for it: its current ones are removed.");
      if (c.contigs && !contigs.length)
        row.warn.push("Its coverage histograms are removed: the new file carries none.");
    }
    if (!strains.size && row.status !== "replaced") row.extras.push("no detections");
    taken.add(s);
    sourceOf.set(s, best.e);
    accept.rows.push(...best.rows);
    accept.contigs.push(...contigs);
    const m = best.e.metas.find((x) => x.sampleName === s);
    accept.metas.push({ sampleName: s, meta: (m && m.meta) || {}, fresh: row.status !== "filled" });
  });
  files.forEach((e) => {
    dupes.get(e).forEach((d, other) => {
      const only = [...new Set(d.only)];
      note(
        e,
        "warn",
        `${_impPl(d.samples.length, "sample")} also in ${other.name}, which is used instead (${_impList(
          d.samples,
          3,
        )}).` + (only.length ? ` Organisms only in this file are not imported: ${_impList(only, 4)}.` : ""),
      );
    });
  });

  // ── VF / AMR: also one file per sample ──
  const protOffers = new Map();
  files.forEach((e) => {
    const n = new Map();
    _TT_IMP_PROT.forEach((k) =>
      (e.prot[k] || []).forEach((r) => {
        const s = _impProtSample(r);
        if (s) n.set(s, (n.get(s) || 0) + 1);
      }),
    );
    n.forEach((count, s) => (protOffers.get(s) || protOffers.set(s, []).get(s)).push({ e, count }));
  });
  const protFrom = new Map();
  protOffers.forEach((list, s) => {
    const best = list.reduce((a, b) => (b.count > a.count ? b : a));
    const row = sampleRow(s);
    if (!samples.get(s).from) {
      row.status = known(s) || offers.has(s) ? "extra" : "new";
      row.before = row.after = cur.has(s) ? cur.get(s).strains.size : 0;
      row.from = best.e.name;
    }
    if (has(s, "prot")) {
      if (o.existing === "keep") return void row.extras.push("VF/AMR kept");
      accept.protReplace.add(s);
      row.extras.push(`VF/AMR replaced (${cur.get(s).prot} → ${best.count} hits)`);
    } else row.extras.push(`VF/AMR added (${_impPl(best.count, "hit")})`);
    protFrom.set(s, best.e);
  });
  files.forEach((e) =>
    _TT_IMP_PROT.forEach((k) =>
      (e.prot[k] || []).forEach((r) => {
        const s = _impProtSample(r);
        if (!s || protFrom.get(s) === e) accept.prot[k].push(r);
      }),
    ),
  );

  // ── novelty ──
  files.forEach((e) => {
    if (!e.novelty) return;
    Object.keys(e.novelty.samples || {}).forEach((s) => {
      const row = sampleRow(s);
      const before = known(s) && !!(ctx.novelty || {})[s];
      if (!row.from) {
        row.status = known(s) || offers.has(s) ? "extra" : "new";
        row.before = row.after = cur.has(s) ? cur.get(s).strains.size : 0;
        row.from = e.name;
      }
      row.extras = row.extras.filter((x) => !/^novelty/.test(x));
      if (before && o.existing === "keep") return void row.extras.push("novelty kept");
      row.extras.push(before ? "novelty replaced" : "novelty added");
      accept.novelty.samples[s] = e.novelty.samples[s];
    });
    if (e.novelty.classifier && !accept.novelty.classifier) accept.novelty.classifier = e.novelty.classifier;
    if (e.novelty.gene_mode != null && accept.novelty.gene_mode == null) accept.novelty.gene_mode = e.novelty.gene_mode;
  });

  // ── metadata ──
  const present = new Set([...ctx.sampleIds, ...taken, ...Object.keys(accept.novelty.samples)]);
  protFrom.forEach((_e, s) => present.add(s));
  const runMeta = new Map(ctx.runMeta.map((r) => [r.sample_name, r]));
  const incoming = []; // {rec, sheet, e}
  accept.metas.forEach(({ sampleName, meta }) => {
    const e = sourceOf.get(sampleName);
    if (e && e.metaFromReport) return; // the report's own metadata table is used below
    const rec = { sample_name: sampleName };
    _TT_IMP_JSON_META.forEach((k) => {
      let v = meta[k];
      if (_TT_IMP_NUM_META.has(k) && !_impBlank(v)) v = parseFloat(v);
      if (!_impBlank(v)) rec[k] = Array.isArray(v) || typeof v === "number" ? v : String(v);
    });
    if (Object.keys(rec).length > 1) incoming.push({ rec, sheet: false, e });
  });
  files.forEach((e) =>
    e.metaRecords.forEach((rec) => {
      if (e.kind !== "metadata" && sourceOf.get(rec.sample_name) !== e) return;
      incoming.push({ rec, sheet: e.kind === "metadata", e });
    }),
  );
  const metaChanges = [];
  const changeAt = new Map(); // sample + field -> its entry in metaChanges
  let metaSame = 0;
  let metaKept = 0;
  let metaBlank = 0;
  const metaOnly = new Set();
  const staged = new Map(); // sample -> values as they will be after the records so far
  incoming.forEach(({ rec: raw, sheet, e }) => {
    const s = raw.sample_name;
    if (!s) return;
    const isNew = !present.has(s);
    if (isNew) metaOnly.add(s);
    const rec = Object.assign({}, raw);
    if (ctx.normalize) ctx.normalize(rec);
    const now = staged.get(s) || staged.set(s, Object.assign({}, ctx.sampleMeta[s] || {}, runMeta.get(s) || {})).get(s);
    const out = { sample_name: s };
    Object.keys(rec).forEach((k) => {
      if (k === "sample_name") return;
      if (_impBlank(rec[k])) {
        if (!_impBlank(now[k])) metaBlank++;
        if (!(k in now)) out[k] = null; // keeps the column
        return;
      }
      if (!_impBlank(now[k])) {
        if (_impSameValue(now[k], rec[k])) return void metaSame++;
        if (!o.metaOverwrite && known(s)) {
          metaKept++;
          return;
        }
      }
      const id = s + "\u0001" + k;
      if (changeAt.has(id)) changeAt.get(id).to = rec[k];
      else if (!isNew || o.addMetaOnly) {
        const c = { sample: s, field: k, from: _impBlank(now[k]) ? null : now[k], to: rec[k] };
        changeAt.set(id, c);
        metaChanges.push(c);
      }
      out[k] = rec[k];
      now[k] = rec[k];
    });
    if (isNew && !o.addMetaOnly) return;
    (sheet ? accept.sheetMeta : accept.dataMeta).push(out);
  });
  if (o.addMetaOnly)
    metaOnly.forEach((s) => {
      const row = sampleRow(s);
      row.status = "metaonly";
      row.from = "metadata only";
    });
  // Sheet rows that match nothing: say so on the file, with the likely name.
  files
    .filter((e) => e.kind === "metadata")
    .forEach((e) => {
      const names = [...new Set(e.metaRecords.map((r) => r.sample_name))];
      const miss = names.filter((s) => metaOnly.has(s));
      if (!miss.length) return;
      const flat = (x) =>
        String(x)
          .toLowerCase()
          .replace(/[^a-z0-9]/g, "");
      const hint = miss
        .map((s) => {
          const f = flat(s);
          const m = f && [...present].find((p) => flat(p) === f || (f.length > 3 && flat(p).startsWith(f)));
          return m ? `“${s}” looks like “${m}”` : null;
        })
        .filter(Boolean);
      note(
        e,
        "warn",
        (miss.length === names.length
          ? `None of its ${_impPl(names.length, "sample name")} match a sample in the report`
          : `${miss.length} of ${_impPl(names.length, "sample name")} match no sample in the report`) +
          ` (${_impList(miss, 4)}).` +
          (hint.length ? ` Check the names: ${_impList(hint, 2)}.` : ""),
      );
    });

  accept.hops = files.filter((e) => e.hop).map((e) => e.hop);

  // ── totals ──
  const runOf = (s, over) => {
    const m = Object.assign({}, ctx.sampleMeta[s] || {}, runMeta.get(s) || {}, over || {});
    const f = _TT_IMP_RUN_FIELDS.find((k) => !_impBlank(m[k]));
    return f ? String(m[f]) : null;
  };
  const count = (ids, over) => new Set([...ids].map((s) => runOf(s, over && over(s))).filter(Boolean)).size;
  const afterIds = new Set(present);
  if (o.addMetaOnly) metaOnly.forEach((s) => afterIds.add(s));
  const strain = (r) => _impLevel(r) === "Strain";
  // Same definition as the banner: distinct taxonomic IDs over all levels.
  const orgs = new Set();
  const orgsAfter = new Set();
  let detBefore = 0;
  let detAfter = 0;
  ctx.rows.forEach((r) => {
    const t = _impTax(r);
    if (t) orgs.add(t);
    if (strain(r)) detBefore++;
    if (accept.detReplace.has(r["Specimen ID"])) return;
    if (t) orgsAfter.add(t);
    if (strain(r)) detAfter++;
  });
  const imported = new Set();
  accept.rows.forEach((r) => {
    const t = _impTax(r);
    if (t) orgsAfter.add(t);
    if (!strain(r)) return;
    detAfter++;
    imported.add(t || r["Detected Organism"]);
    const sub = String(r["Subkey"] == null ? "" : r["Subkey"]).trim(); // its species row is built on import
    if (sub) orgsAfter.add(sub);
  });
  const changedMeta = new Set(metaChanges.map((c) => c.sample));
  const list = [...samples.values()];
  const touched = new Set(
    list
      .filter((r) => !["same", "kept"].includes(r.status) || r.extras.some((x) => !/kept$/.test(x)))
      .map((r) => r.sample),
  );
  changedMeta.forEach((s) => touched.add(s));
  const typesNow = new Set(ctx.rows.map((r) => String(r["Sample Type"] || "").toLowerCase()));
  const newTypes = [...new Set(accept.rows.map((r) => String(r["Sample Type"] || "").toLowerCase()))].filter(
    (t) => t && t !== "unknown" && !typesNow.has(t),
  );
  const conflicts = list.filter(
    (r) => ["replaced", "kept"].includes(r.status) || r.extras.some((x) => /(replaced|kept)/.test(x)),
  ).length;
  const nProt = _TT_IMP_PROT.reduce((n, k) => n + accept.prot[k].length, 0);
  const nNov = Object.keys(accept.novelty.samples).length;
  return {
    accept,
    notes,
    files,
    samples: list,
    metaChanges,
    metaSame,
    metaKept,
    metaBlank,
    metaOnly: [...metaOnly],
    untouched: [...ctx.sampleIds].filter((s) => s && !touched.has(s)),
    newTypes,
    conflicts,
    metaConflicts: metaKept + metaChanges.filter((c) => c.from !== null).length,
    imported: { samples: taken.size, organisms: imported.size, detections: accept.rows.filter(strain).length },
    before: { samples: ctx.sampleIds.size, organisms: orgs.size, detections: detBefore, runs: count(ctx.sampleIds) },
    after: {
      samples: afterIds.size,
      organisms: orgsAfter.size,
      detections: detAfter,
      runs: count(afterIds, (s) => staged.get(s)),
    },
    changes:
      accept.rows.length +
      accept.detReplace.size +
      accept.metas.length +
      nProt +
      nNov +
      metaChanges.length +
      accept.hops.length +
      (o.addMetaOnly ? metaOnly.size : 0),
  };
}

/* ── 3. loading screen, only when it takes more than 3 seconds ─────────── */
/** The element goes in at once but is transparent; a delayed CSS animation
 *  shows it after 3 s. Browsers run that off the main thread, so it appears
 *  (and spins) even while a big file is being parsed. */
function ttSlowOverlay(msg) {
  const el = document.createElement("div");
  el.className = "tt-slow";
  el.setAttribute("role", "status");
  el.innerHTML =
    `<div class="tt-slow-box"><div class="tt-slow-spin"><div class="tt-slow-ring"></div>` +
    `<svg viewBox="0 0 64 64" aria-hidden="true"><g fill="none" stroke="#fff" stroke-width="7" stroke-linecap="round">` +
    `<line x1="10" y1="18" x2="40" y2="18"/><line x1="10" y1="32" x2="32" y2="32"/><line x1="10" y1="46" x2="24" y2="46"/></g>` +
    `<circle cx="52" cy="18" r="7" fill="#fff"/></svg></div><div class="tt-slow-msg"></div></div>`;
  const label = el.querySelector(".tt-slow-msg");
  label.textContent = msg || "Working…";
  document.body.appendChild(el);
  return {
    say: (t) => (label.textContent = t),
    done: () => el.remove(),
  };
}
/** Let the browser paint. rAF stops in a hidden tab, so a timer backs it up. */
function ttNextPaint() {
  return new Promise((ok) => {
    requestAnimationFrame(() => requestAnimationFrame(ok));
    setTimeout(ok, 120);
  });
}

/* ── 4. the dialog ─────────────────────────────────────────────────────── */
const _TT_IMP_STATUS = {
  new: ["New", "add"],
  filled: ["Gets detections", "add"],
  replaced: ["Replaced", "chg"],
  extra: ["Added to", "add"],
  same: ["Identical, no change", "same"],
  kept: ["Kept as it is", "same"],
  metaonly: ["New, metadata only", "add"],
};
const _TT_IMP_ICON = {
  error: "fa-circle-xmark",
  warn: "fa-triangle-exclamation",
  info: "fa-circle-info",
  ok: "fa-circle-check",
};
const _TT_IMP_MAXROWS = 300;

function _impShell(title, icon, body, buttons) {
  const ov = document.createElement("div");
  ov.className = "tt-compat-overlay tt-imp-overlay";
  ov.innerHTML =
    `<div class="tt-compat-modal tt-imp-modal" role="dialog" aria-modal="true" aria-labelledby="tt-imp-title" tabindex="-1">` +
    `<header><i class="fas ${icon}" aria-hidden="true"></i><span id="tt-imp-title">${title}</span>` +
    `<button type="button" class="tt-compat-x" data-act="cancel" aria-label="Cancel">&times;</button></header>` +
    `<div class="tt-compat-body tt-imp-body">${body}</div>` +
    `<footer>${buttons}</footer></div>`;
  return ov;
}
/** Shows ov; resolves true (confirm) or false. A click outside does nothing, so a drop is not lost by accident. */
function _impAsk(ov) {
  return new Promise((resolve) => {
    const back = document.activeElement;
    const end = (v) => {
      ov.remove();
      document.removeEventListener("keydown", key, true);
      if (back && back.focus) back.focus();
      resolve(v);
    };
    const key = (e) => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        end(false);
      } else if (e.key === "Tab") {
        const f = [...ov.querySelectorAll("button, input, summary, a[href]")].filter(
          (x) => !x.disabled && x.offsetParent,
        );
        if (!f.length) return;
        const edge = e.shiftKey ? f[0] : f[f.length - 1];
        if (document.activeElement === edge || !ov.contains(document.activeElement)) {
          e.preventDefault();
          (e.shiftKey ? f[f.length - 1] : f[0]).focus();
        }
      }
    };
    document.addEventListener("keydown", key, true);
    ov.addEventListener("click", (e) => {
      const b = e.target.closest("[data-act]");
      if (b && !b.disabled) end(b.dataset.act === "ok");
    });
    document.body.appendChild(ov);
    (ov.querySelector('[data-act="ok"]:not(:disabled)') || ov.querySelector(".tt-imp-modal")).focus();
  });
}

function _impIssueHTML(i) {
  return `<li class="imp-${i.level}"><i class="fas ${_TT_IMP_ICON[i.level]}" aria-hidden="true"></i> ${_ttCompatEsc(
    i.text,
  )}</li>`;
}
function _impVal(v) {
  return _impBlank(v) ? '<span class="imp-mute">blank</span>' : _ttCompatEsc(Array.isArray(v) ? v.join(", ") : v);
}
function _impFileSummary(e) {
  if (e.issues.some((i) => i.level === "error")) return "—";
  const out = [];
  const ids = new Set(e.rows.map((r) => r["Specimen ID"]).concat(e.metas.map((m) => m.sampleName)));
  if (ids.size) out.push(_impPl(ids.size, "sample"));
  const det = e.rows.filter((r) => _impLevel(r) === "Strain").length;
  if (det || ids.size) out.push(_impPl(det, "detection"));
  const nProt = _TT_IMP_PROT.reduce((n, k) => n + (e.prot[k] || []).length, 0);
  if (nProt) out.push(_impPl(nProt, "VF/AMR hit"));
  if (e.novelty) out.push(`novelty for ${_impPl(Object.keys(e.novelty.samples || {}).length, "sample")}`);
  if (e.kind === "metadata") {
    const cols = new Set();
    e.metaRecords.forEach((r) => Object.keys(r).forEach((k) => k !== "sample_name" && !_impBlank(r[k]) && cols.add(k)));
    out.push(`${_impPl(e.metaRecords.length, "row")}, ${_impPl(cols.size, "column")} with values`);
  }
  if (e.hop) {
    const n = new Set();
    Object.values(e.hop.lanes || {}).forEach((L) => Object.keys(L.samples).forEach((s) => n.add(s)));
    out.push(`${_impPl(Object.keys(e.hop.lanes || {}).length, "lane")}, ${_impPl(n.size, "sample")}`);
  }
  return out.join(" · ");
}

/** Dialog body for the current plan. */
function _impBody(entries, plan, opts, forSample) {
  const esc = _ttCompatEsc;
  const all = (e) => e.issues.concat(plan.notes.get(e) || []);
  const failed = entries.filter((e) => e.issues.some((i) => i.level === "error"));
  const warned = entries.filter((e) => e.include && !failed.includes(e) && all(e).some((i) => i.level === "warn"));
  const sampleWarn = plan.samples.filter((r) => r.warn.length).length;
  const bits = [];
  if (failed.length) bits.push(`${_impPl(failed.length, "file")} cannot be read and will be skipped`);
  if (warned.length) bits.push(`${_impPl(warned.length, "file")} with warnings`);
  if (sampleWarn) bits.push(`${_impPl(sampleWarn, "sample")} would lose data`);
  const level = failed.length ? "error" : bits.length ? "warn" : "ok";
  const verdict = !plan.changes
    ? failed.length === entries.length
      ? "Nothing can be imported."
      : "Nothing would change."
    : bits.length
    ? ""
    : "All files passed the checks.";
  const tile = (label, k) => {
    const a = plan.before[k];
    const b = plan.after[k];
    const d = b - a;
    return (
      `<div class="imp-tile${d ? " chg" : ""}"><span>${label}</span><b>${b.toLocaleString("en-US")}</b>` +
      `<small>${
        d
          ? `was ${a.toLocaleString("en-US")} (${d > 0 ? "+" : "−"}${Math.abs(d).toLocaleString("en-US")})`
          : "no change"
      }</small></div>`
    );
  };
  const metaSamples = new Set(plan.metaChanges.map((c) => c.sample)).size;
  let h =
    `<div class="imp-verdict imp-${level}"><i class="fas ${_TT_IMP_ICON[level]}" aria-hidden="true"></i> ` +
    `${esc([verdict, bits.join(" · ")].filter(Boolean).join(" "))}</div>` +
    `<div class="imp-tiles">${tile("Samples", "samples")}${tile("Organisms", "organisms")}${tile(
      "Detections",
      "detections",
    )}${tile("Runs", "runs")}` +
    `<div class="imp-tile${metaSamples ? " chg" : ""}"><span>Metadata</span><b>${plan.metaChanges.length.toLocaleString(
      "en-US",
    )}</b>` +
    `<small>${metaSamples ? `values in ${_impPl(metaSamples, "sample")}` : "no change"}</small></div></div>`;
  if (plan.imported.samples)
    h += `<p class="imp-line">These files bring ${_impPl(plan.imported.detections, "detection")} of ${_impPl(
      plan.imported.organisms,
      "organism",
    )} in ${_impPl(plan.imported.samples, "sample")}.</p>`;

  // choices, only when they matter
  const radio = (v, t) =>
    `<label><input type="radio" name="imp-existing" value="${v}"${
      opts.existing === v ? " checked" : ""
    }/> ${t}</label>`;
  const box = (k, t) => `<label><input type="checkbox" data-opt="${k}"${opts[k] ? " checked" : ""}/> ${t}</label>`;
  let ch = "";
  if (plan.conflicts)
    ch +=
      `<div class="imp-choice"><b>${_impPl(plan.conflicts, "sample")} already in the report:</b>` +
      radio("replace", "Replace with the new data") +
      radio("keep", "Keep the current data") +
      `</div>`;
  if (plan.metaConflicts)
    ch += `<div class="imp-choice">${box(
      "metaOverwrite",
      `Overwrite ${_impPl(plan.metaConflicts, "metadata value")} that ${
        plan.metaConflicts === 1 ? "is" : "are"
      } already filled in`,
    )}</div>`;
  if (plan.metaOnly.length)
    ch += `<div class="imp-choice">${box(
      "addMetaOnly",
      `Also add ${_impPl(plan.metaOnly.length, "sample")} that ${
        plan.metaOnly.length === 1 ? "is" : "are"
      } only in the metadata (no detections)`,
    )}</div>`;
  if (ch) h += `<div class="imp-choices">${ch}</div>`;

  // files
  h +=
    `<h4>Files</h4><div class="tt-compat-scroll"><table class="tt-imp-table"><thead><tr><th></th><th>File</th><th>Contains</th><th>Checks</th></tr></thead><tbody>` +
    entries
      .map((e, i) => ({ e, i }))
      .sort((a, b) => failed.includes(b.e) - failed.includes(a.e) || a.i - b.i) // problems first
      .map(({ e, i }) => {
        const bad = failed.includes(e);
        const K = TT_IMPORT_KINDS[e.kind] || TT_IMPORT_KINDS.unknown;
        const iss = all(e).sort((a, b) => "ewi".indexOf(a.level[0]) - "ewi".indexOf(b.level[0]));
        if (forSample && !bad) {
          const ids = new Set(e.rows.map((r) => r["Specimen ID"]).concat(e.metas.map((m) => m.sampleName)));
          if (ids.size && !ids.has(forSample))
            iss.unshift({
              level: "warn",
              text: `You added this file to “${forSample}”, but it holds results for ${_impList([...ids], 3)}.`,
            });
        }
        const ok = !iss.some((x) => x.level !== "info");
        return (
          `<tr class="${
            bad ? "bad" : e.include ? "" : "off"
          }"><td><input type="checkbox" data-file="${i}" aria-label="Import ${esc(e.name)}"${
            e.include ? " checked" : ""
          }${bad ? " disabled" : ""}/></td>` +
          `<td><span class="tt-compat-file">${esc(e.name)}</span><small><i class="fas ${
            K.icon
          }" aria-hidden="true"></i> ${K.label}${e.version ? ` · TaxTriage ${esc(e.version)}` : ""}</small></td>` +
          `<td>${esc(_impFileSummary(e))}</td><td><ul>${
            ok ? _impIssueHTML({ level: "ok", text: "Looks good" }) : ""
          }${iss.map(_impIssueHTML).join("")}</ul></td></tr>`
        );
      })
      .join("") +
    `</tbody></table></div>`;

  // samples
  const order = ["replaced", "new", "filled", "extra", "metaonly", "kept", "same"];
  const rows = plan.samples
    .slice()
    .sort(
      (a, b) =>
        b.warn.length - a.warn.length ||
        order.indexOf(a.status) - order.indexOf(b.status) ||
        a.sample.localeCompare(b.sample),
    );
  if (rows.length) {
    h +=
      `<h4>Changes by sample</h4><div class="tt-compat-scroll"><table class="tt-imp-table"><thead><tr><th>Sample</th><th>What happens</th><th>Detections</th><th>Source</th></tr></thead><tbody>` +
      rows
        .slice(0, _TT_IMP_MAXROWS)
        .map((r) => {
          const [t, cls] = _TT_IMP_STATUS[r.status];
          const diff =
            r.status === "replaced"
              ? `${r.before} → ${r.after}<small>${
                  [r.added && `${r.added} new`, r.removed && `${r.removed} removed`].filter(Boolean).join(", ") ||
                  "same organisms, new values"
                }</small>`
              : r.status === "kept"
              ? `${r.before}<small>${r.offered} in the file not used</small>`
              : String(r.after);
          return (
            `<tr><td>${esc(r.sample)}</td><td><span class="imp-pill ${cls}">${t}</span>` +
            (r.extras.length ? `<small>${esc(r.extras.join(", "))}</small>` : "") +
            (r.warn.length ? `<ul>${r.warn.map((x) => _impIssueHTML({ level: "warn", text: x })).join("")}</ul>` : "") +
            `</td><td>${diff}</td><td class="tt-compat-file">${esc(r.from)}</td></tr>`
          );
        })
        .join("") +
      `</tbody></table></div>` +
      (rows.length > _TT_IMP_MAXROWS
        ? `<p class="imp-line">Showing ${_TT_IMP_MAXROWS} of ${rows.length} samples.</p>`
        : "");
  }

  // metadata
  if (plan.metaChanges.length) {
    const mc = plan.metaChanges.slice().sort((a, b) => (a.from === null) - (b.from === null));
    h +=
      `<details${plan.metaChanges.some((c) => c.from !== null) ? " open" : ""}><summary>Metadata: ${
        mc.filter((c) => c.from !== null).length
      } changed, ${mc.filter((c) => c.from === null).length} filled in</summary>` +
      `<div class="tt-compat-scroll"><table class="tt-imp-table"><thead><tr><th>Sample</th><th>Field</th><th>Now</th><th>New</th></tr></thead><tbody>` +
      mc
        .slice(0, _TT_IMP_MAXROWS)
        .map(
          (c) =>
            `<tr><td>${esc(c.sample)}</td><td>${esc(c.field)}</td><td>${_impVal(c.from)}</td><td>${_impVal(
              c.to,
            )}</td></tr>`,
        )
        .join("") +
      `</tbody></table></div>${
        mc.length > _TT_IMP_MAXROWS ? `<p class="imp-line">Showing ${_TT_IMP_MAXROWS} of ${mc.length} values.</p>` : ""
      }</details>`;
  }

  // what stays
  const stay = [];
  if (plan.untouched.length)
    stay.push(`<b>${_impPl(plan.untouched.length, "sample")}</b> not touched: ${esc(_impList(plan.untouched, 8))}.`);
  if (plan.metaSame) stay.push(`${_impPl(plan.metaSame, "metadata value")} already identical.`);
  if (plan.metaBlank) stay.push(`${_impPl(plan.metaBlank, "metadata value")} kept where the file has a blank cell.`);
  if (plan.metaKept) stay.push(`${_impPl(plan.metaKept, "metadata value")} kept because overwriting is off.`);
  stay.push("Your filters, colours, notes and TASS cutoffs.");
  h += `<h4>What stays the same</h4><ul class="imp-stay">${stay.map((x) => `<li>${x}</li>`).join("")}</ul>`;
  if (plan.newTypes.length)
    h += `<p class="imp-line"><i class="fas fa-circle-info" aria-hidden="true"></i> New sample ${
      plan.newTypes.length === 1 ? "type" : "types"
    } (${esc(plan.newTypes.join(", "))}): each gets its own TASS cutoff in the right panel.</p>`;
  return h;
}

/** Shows the plan and lets the user change it. Resolves to the plan, or null. */
async function ttImportDialog(entries, forSample) {
  const ctx = ttImportContext();
  const opts = { existing: "replace", metaOverwrite: true, addMetaOnly: false };
  // Metadata into an empty report: its samples are the point of the import.
  opts.addMetaOnly = !ctx.sampleIds.size && !entries.some((e) => e.rows.length || e.metas.length || e.novelty);
  let plan = ttImportPlan(entries, ctx, opts);
  const ov = _impShell(
    `Review import: ${_impPl(entries.length, "file")}`,
    "fa-file-import",
    _impBody(entries, plan, opts, forSample),
    `<span class="tt-compat-this">Nothing changes until you confirm.</span>` +
      `<button type="button" class="imp-cancel" data-act="cancel">Cancel</button>` +
      `<button type="button" class="tt-compat-okbtn" data-act="ok">Import</button>`,
  );
  const ok = ov.querySelector('[data-act="ok"]');
  const sync = () => {
    ok.disabled = !plan.changes;
    const n = plan.files.length;
    ok.textContent = plan.changes ? `Import ${_impPl(n, "file")}` : "Nothing to import";
  };
  sync();
  ov.addEventListener("change", (e) => {
    const t = e.target;
    if (t.dataset.file) entries[+t.dataset.file].include = t.checked;
    else if (t.name === "imp-existing") opts.existing = t.value;
    else if (t.dataset.opt) opts[t.dataset.opt] = t.checked;
    else return;
    const again = t.dataset.file
      ? `[data-file="${t.dataset.file}"]`
      : t.dataset.opt
      ? `[data-opt="${t.dataset.opt}"]`
      : `[name="imp-existing"][value="${t.value}"]`;
    const body = ov.querySelector(".tt-imp-body");
    const y = body.scrollTop;
    plan = ttImportPlan(entries, ctx, opts);
    body.innerHTML = _impBody(entries, plan, opts, forSample);
    body.scrollTop = y;
    const f = body.querySelector(again);
    if (f) f.focus();
    sync();
  });
  return (await _impAsk(ov)) ? plan : null;
}

/** One line under the "Data" heading of the right panel, so the outcome shows even while that box is closed. */
function ttImportNote(text, level) {
  const el = document.getElementById("data-io-note");
  if (!el) return;
  el.textContent = text || "";
  el.className = level ? "imp-" + level : "";
}

let _ttImportBusy = false;
/** Parse, review, apply. opts: { hint: "meta", forSample }. Resolves true when something was imported. */
async function ttImportReview(files, opts) {
  const list = Array.from(files || []);
  const o = opts || {};
  if (!list.length || _ttImportBusy) return false;
  // A saved state replaces the report, so it has its own path and question.
  _ttImportBusy = true;
  let wait = ttSlowOverlay("Reading files…");
  try {
    await ttNextPaint();
    const entries = [];
    for (let i = 0; i < list.length; i++) {
      wait.say(`Reading ${list[i].name} (${i + 1} of ${list.length})…`);
      if (i) await ttNextPaint();
      entries.push(await ttImportParse(list[i], o.hint));
    }
    wait.done();
    const state = entries.find((e) => e.kind === "state");
    if (state && list.length === 1 && typeof window.ttLoadStateFiles === "function") {
      _ttImportBusy = false;
      window.ttLoadStateFiles([state.file]);
      return false;
    }
    if (state)
      entries
        .filter((e) => e.kind === "state")
        .forEach(
          (e) =>
            (e.issues = [
              { level: "error", text: "A saved state replaces the whole report. Open it on its own with Load State." },
            ]),
        );
    const plan = await ttImportDialog(entries, o.forSample);
    if (!plan) {
      ttImportNote("Import cancelled. Nothing changed.", "info");
      return false;
    }
    wait = ttSlowOverlay("Updating the report…");
    await ttNextPaint();
    await window._ttImportCommit(plan, entries);
    await ttNextPaint();
    return true;
  } catch (err) {
    if (window.console && console.error) console.error("import failed", err);
    ttImportNote("Import failed: " + (err && err.message ? err.message : err), "error");
    return false;
  } finally {
    wait.done();
    _ttImportBusy = false;
  }
}

/** Load State replaces everything: say what is lost and what comes in. */
function ttImportConfirmState(name, boot) {
  const recs = (boot && boot.records) || [];
  const ids = new Set(recs.map((r) => r["Specimen ID"]).concat(Object.keys((boot && boot.sample_meta) || {})));
  ids.delete("");
  ids.delete(undefined);
  const now = _allSampleIds();
  if (!now.size) return Promise.resolve(true);
  const det = (rows) => rows.filter((r) => _impLevel(r) === "Strain").length;
  const gone = [...now].filter((s) => !ids.has(s));
  const esc = _ttCompatEsc;
  const line = (label, a, b) =>
    `<tr><td>${label}</td><td>${a.toLocaleString("en-US")}</td><td>${b.toLocaleString("en-US")}</td></tr>`;
  return _impAsk(
    _impShell(
      "Replace the report with this saved state?",
      "fa-floppy-disk",
      `<p><span class="tt-compat-file">${esc(name)}</span> replaces the data, metadata and filters shown now.</p>` +
        `<table class="tt-imp-table"><thead><tr><th></th><th>Now</th><th>After</th></tr></thead><tbody>` +
        line("Samples", now.size, ids.size) +
        line("Detections", det(DATA || []), det(recs)) +
        `</tbody></table>` +
        (gone.length
          ? `<ul>${_impIssueHTML({
              level: "warn",
              text: `${_impPl(gone.length, "sample")} not in the saved state will be gone: ${_impList(
                gone,
                6,
              )}. Use Export State first to keep a copy.`,
            })}</ul>`
          : "") +
        (ids.size ? "" : `<ul>${_impIssueHTML({ level: "warn", text: "The saved state has no samples." })}</ul>`),
      `<span class="tt-compat-this">Nothing changes until you confirm.</span>` +
        `<button type="button" class="imp-cancel" data-act="cancel">Cancel</button>` +
        `<button type="button" class="tt-compat-okbtn" data-act="ok">Replace</button>`,
    ),
  );
}

/* ── 5. drop files anywhere on the page ────────────────────────────────── */
(function () {
  if (typeof document === "undefined" || !document.addEventListener) return;
  const files = (e) => !!(e.dataTransfer && Array.from(e.dataTransfer.types || []).includes("Files"));
  let hint = null;
  let off = null;
  const hide = () => {
    clearTimeout(off);
    if (hint) hint.classList.remove("on");
  };
  document.addEventListener("dragover", (e) => {
    if (!files(e) || document.querySelector(".tt-imp-overlay")) return;
    e.preventDefault(); // otherwise the browser would open the file in place of the report
    if (!hint) {
      hint = document.createElement("div");
      hint.id = "tt-drop-hint";
      hint.innerHTML =
        `<div><i class="fas fa-file-import" aria-hidden="true"></i><b>Drop files to review them</b>` +
        `<span>Results, tables, metadata or a saved state. You confirm before anything changes.</span></div>`;
      document.body.appendChild(hint);
    }
    hint.classList.add("on");
    clearTimeout(off);
    off = setTimeout(hide, 250); // dragover repeats while over the page; silence = left it
  });
  document.addEventListener("drop", (e) => {
    if (!files(e)) return;
    hide();
    if (e.defaultPrevented) return; // a zone or a sample row took it
    e.preventDefault();
    if (!document.querySelector(".tt-imp-overlay")) ttImportReview(e.dataTransfer.files);
  });
  // Zones and rows stop the event before it gets here: still take the hint down.
  document.addEventListener("drop", hide, true);
})();
