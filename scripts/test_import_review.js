// Unit-test the import planner (assets/src/js/66_import_review.js): what a file
// drop adds, replaces and keeps. The dialog itself needs a DOM and is not
// covered here; ttImportPlan() is pure, and what it returns in `accept` is
// exactly what gets applied.
//
//   node scripts/test_import_review.js
const fs = require("fs"),
  path = require("path"),
  vm = require("vm");

let fails = 0;
const ck = (n, c, e) => {
  console.log((c ? "PASS  " : "FAIL  ") + n + (e !== undefined && !c ? "   " + JSON.stringify(e) : ""));
  if (!c) fails++;
};
const src = fs.readFileSync(path.join(__dirname, "../assets/src/js/66_import_review.js"), "utf8");
const ctx = vm.createContext({ console, window: {} });
vm.runInContext(
  src + "\n;Object.assign(globalThis,{ttImportPlan,ttImportHeaderKind,ttImportCheckRows,ttImportCheckMeta});",
  ctx,
);
const { ttImportPlan, ttImportHeaderKind, ttImportCheckRows, ttImportCheckMeta } = ctx;

const row = (s, tax, tass, extra) =>
  Object.assign(
    {
      "Specimen ID": s,
      "Taxonomic ID #": String(tax),
      Subkey: String(tax),
      "Detected Organism": "Org" + tax,
      "TASS Score": tass,
      "# Reads Aligned": 10,
      "Sample Type": "stool",
    },
    extra,
  );
const entry = (name, kind, o) =>
  Object.assign(
    {
      name,
      kind,
      include: true,
      issues: [],
      rows: [],
      contigs: [],
      prot: {},
      metas: [],
      metaRecords: [],
      novelty: null,
      hop: null,
    },
    o,
  );
const report = () => ({
  rows: [row("S1", 1, 90), row("S1", 2, 80), row("S1", 1, 90, { Level: "Species" }), row("S2", 3, 70)],
  sampleIds: new Set(["S1", "S2", "S3"]),
  sampleMeta: { S1: { sample_name: "S1", run_id: "R1", location: "VA" }, S2: { sample_name: "S2" }, S3: {} },
  runMeta: [{ sample_name: "S1", run_id: "R1", location: "VA", depth: 0 }],
  contigs: [{ sample: "S1" }],
  prot: { per_gene_hits: [{ "Specimen ID": "S1", Gene: "a" }] },
  novelty: {},
});
const status = (p, s) => (p.samples.find((x) => x.sample === s) || {}).status;

// ── new, replaced, kept, identical ──
let p = ttImportPlan(
  [entry("a.json", "paths", { rows: [row("N1", 9, 50)], metas: [{ sampleName: "N1", meta: { run: "R9" } }] })],
  report(),
);
ck(
  "new sample: added, others untouched",
  status(p, "N1") === "new" && p.after.samples === 4 && p.untouched.length === 3,
  p.after,
);
ck("new sample: counts", p.before.detections === 3 && p.after.detections === 4 && p.after.organisms === 4, p.after);
ck("runs counted from the file's metadata", p.before.runs === 1 && p.after.runs === 2);

const s1 = entry("b.json", "paths", {
  rows: [row("S1", 1, 95), row("S1", 4, 60)],
  metas: [{ sampleName: "S1", meta: {} }],
});
p = ttImportPlan([s1], report());
ck("existing sample: replaced, never doubled", status(p, "S1") === "replaced" && p.after.detections === 3, p.after);
ck("replaced: says what is new and removed", p.samples[0].added === 1 && p.samples[0].removed === 1);
ck(
  "replaced: warns that coverage is lost",
  p.samples[0].warn.some((w) => /coverage/.test(w)),
);
p = ttImportPlan([s1], report(), { existing: "keep" });
ck(
  "keep: nothing is applied",
  status(p, "S1") === "kept" && !p.accept.rows.length && !p.accept.detReplace.size && !p.changes,
);
p = ttImportPlan([entry("c.txt", "table", { rows: [row("S2", 3, 70)] })], report());
ck("identical sample: no change", status(p, "S2") === "same" && !p.changes);
p = ttImportPlan([entry("z.json", "paths", { metas: [{ sampleName: "S1", meta: {} }] })], report());
ck(
  "empty result over detections: warned",
  p.samples[0].warn.some((w) => /no detections/.test(w)) && p.after.detections === 1,
);
p = ttImportPlan([entry("f.json", "paths", { rows: [row("S3", 7, 50)] })], report(), { existing: "keep" });
ck("sample without detections gets them even with keep", status(p, "S3") === "filled" && p.accept.rows.length === 1);

// ── one sample in two files ──
const tbl = entry("t.txt", "table", { rows: [row("N1", 9, 50), row("N1", 8, 40)] });
const js = entry("n.json", "paths", { rows: [row("N1", 9, 50)], metas: [{ sampleName: "N1", meta: {} }] });
p = ttImportPlan([tbl, js], report());
ck("two files, one sample: the detailed file wins", p.accept.rows.length === 1 && p.samples[0].from === "n.json");
ck(
  "…and the other file says so, naming what is lost",
  /n\.json.*Org8/.test(
    p.notes
      .get(tbl)
      .map((n) => n.text)
      .join(),
  ),
);
tbl.include = true;
js.include = false;
ck("unticking a file switches to the other", ttImportPlan([tbl, js], report()).samples[0].from === "t.txt");
js.include = true;

// ── VF / AMR ──
const vf = entry("v.tsv", "vfamr", {
  prot: {
    per_gene_hits: [
      { "Specimen ID": "S1", Gene: "a" },
      { "Specimen ID": "S2", Gene: "b" },
    ],
  },
});
p = ttImportPlan([vf], report());
ck(
  "VF/AMR: replaces the sample that has hits, adds to the other",
  p.accept.protReplace.has("S1") && !p.accept.protReplace.has("S2") && p.accept.prot.per_gene_hits.length === 2,
);
p = ttImportPlan([vf], report(), { existing: "keep" });
ck(
  "VF/AMR keep: only the sample without hits",
  p.accept.prot.per_gene_hits.map((r) => r["Specimen ID"]).join() === "S2",
);

// ── metadata ──
const sheet = entry("m.csv", "metadata", {
  metaRecords: [
    { sample_name: "S1", run_id: null, location: "MD", depth: 0 },
    { sample_name: "s-2", location: "x" },
  ],
});
p = ttImportPlan([sheet], report());
ck(
  "metadata: change listed with old and new value",
  p.metaChanges.length === 1 && p.metaChanges[0].from === "VA" && p.metaChanges[0].to === "MD",
  p.metaChanges,
);
ck("metadata: a blank cell keeps the value", p.metaBlank === 1 && !p.accept.sheetMeta.some((r) => r.run_id));
ck("metadata: identical value (0) is not a change", p.metaSame === 1);
ck(
  "metadata: unmatched name is not added, and gets a hint",
  p.metaOnly.join() === "s-2" &&
    p.after.samples === 3 &&
    /looks like “S2”/.test(
      p.notes
        .get(sheet)
        .map((n) => n.text)
        .join(),
    ),
);
ck(
  "metadata: overwrite off keeps the value",
  ttImportPlan([sheet], report(), { metaOverwrite: false }).metaChanges.length === 0,
);
ck("metadata-only samples can be added", ttImportPlan([sheet], report(), { addMetaOnly: true }).after.samples === 4);
p = ttImportPlan(
  [
    entry("r.json", "paths", { rows: [row("N1", 9, 5)], metas: [{ sampleName: "N1", meta: { location: "A" } }] }),
    entry("m2.csv", "metadata", { metaRecords: [{ sample_name: "N1", location: "B" }] }),
  ],
  report(),
);
ck("a sheet beats the metadata inside a results file", p.metaChanges.length === 1 && p.metaChanges[0].to === "B");

// ── purity, errors ──
const before = JSON.stringify([...report().rows]);
const r = report();
ttImportPlan([s1, vf, sheet], r);
ck(
  "planning changes nothing",
  JSON.stringify(r.rows) === before && r.runMeta[0].location === "VA" && r.sampleIds.size === 3,
);
ck(
  "a file with an error is left out",
  !ttImportPlan([entry("x", "paths", { rows: [row("N", 1, 1)], issues: [{ level: "error", text: "" }] })], report())
    .changes,
);

// ── validation ──
ck(
  "headers: detections / metadata / VF-AMR / unknown",
  ttImportHeaderKind(["Specimen ID", "Detected Organism"]) === "detections" &&
    ttImportHeaderKind(["Sample", "latitude"]) === "metadata" &&
    ttImportHeaderKind(["sample", "gene_name", "pident"]) === "vfamr" &&
    ttImportHeaderKind(["a", "b"]) === null,
);
const c = ttImportCheckRows([
  row("", 1, 5),
  row("A", 1, 500),
  row("A", 1, "x"),
  row("A", 2, 5, { "# Reads Aligned": -1 }),
]);
ck("rows: unusable ones dropped, odd ones reported", c.rows.length === 3 && c.issues.length === 5, c.issues);
const m = ttImportCheckMeta([
  { sample_name: "A", latitude: 95, longitude: 5, collection_time: "??" },
  { sample_name: "A", latitude: 9, longitude: 5 },
]);
ck("metadata: range, date and clash reported", m.length === 3, m);

console.log(fails ? `\n${fails} FAILED` : "\nall passed");
process.exit(fails ? 1 : 0);
