/* ═══════════════════════════════════════════════════════════════════════════
       -  §  HELPERS  (cross-tab small functions)
       -     rankLabel() — pull the right taxonomy field from a row given the
       -     currently selected rank. Used by Heatmap, TASS, Sunburst, Coverage.
═══════════════════════════════════════════════════════════════════════════ */
/** Return the rank label string for a row given the current rank setting. */
function rankLabel(row, rank) {
  if (!row) return "";
  const field = rank === "Species" ? "Detected Organism" : rank;
  return (row[field] || "") + (rank !== "Species" ? ` (${rank})` : "");
}

/* ── Reference strain label + strain families (Summary and Table tabs) ──────
   A reference with no strain taxid of its own sits under the species taxid
   ("Pseudomonas aeruginosa", 287), so its strain row reads like the parent of
   the other strain rows. ttRefStrainHTML adds the strain name; ttFamilyOrder
   lists the species' other strains right below that row, indented. */
function ttRefStrainHTML(r) {
  const s = (r["Level"] || "Strain") === "Strain" ? String(r["Reference Strain"] || "") : "";
  if (!s) return "";
  const e = s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  return (
    ` <span class="ref-strain" style="color:#607d8b;font-style:normal;font-weight:400" title="Reference genome aligned to: ${e}. ` +
    `It has no strain taxid, so NCBI lists it under the species taxid. This row is one strain, not the species total.">(${e})</span>`
  );
}

let _ttFamChildren = new Map(); // row to indent -> {head, kids} in the table being drawn
let _ttFamHeads = new Map(); // species row -> {key, kids, open} in the table being drawn
let ttFamCollapsed = false; // "Collapse strains" (65_collapse_strains.js)
const ttFamFlipped = new Set(); // species opened / closed by hand, against the switch

/** Sorted rows -> same rows with each family kept together: the row holding the
    species taxid first, its strains below. A family sits where its best-sorted
    member was. Families need the same sample and a visible species-taxid row. */
function ttFamilyOrder(rows) {
  _ttFamChildren = new Map();
  _ttFamHeads = new Map();
  const lvl = (r) => r["Level"] || "Strain";
  const fam = (r) => (r["Subkey"] && r["Taxonomic ID #"] ? r["Specimen ID"] + "\u0001" + r["Subkey"] : null);
  const heads = new Map();
  rows.forEach((r) => {
    const k = fam(r);
    if (!k || String(r["Taxonomic ID #"]) !== String(r["Subkey"])) return;
    // A true species summary row outranks a species-taxid strain row.
    if (lvl(r) === "Species" || (lvl(r) === "Strain" && !heads.has(k))) heads.set(k, r);
  });
  const kids = new Map();
  rows.forEach((r) => {
    const k = fam(r);
    if (!k || lvl(r) !== "Strain" || !heads.has(k) || heads.get(k) === r) return;
    if (!kids.has(k)) kids.set(k, []);
    kids.get(k).push(r);
    _ttFamChildren.set(r, { head: heads.get(k), kids: kids.get(k) });
  });
  if (!kids.size) return rows;
  const out = [];
  const done = new Set();
  rows.forEach((r) => {
    const k = fam(r);
    if (!k || !kids.has(k) || (r !== heads.get(k) && !_ttFamChildren.has(r))) return void out.push(r);
    if (done.has(k)) return;
    done.add(k);
    const open = ttFamCollapsed === ttFamFlipped.has(k);
    _ttFamHeads.set(heads.get(k), { key: k, kids: kids.get(k), open });
    out.push(heads.get(k));
    if (open) out.push(...kids.get(k));
  });
  return out;
}

function ttFamilyIndentHTML(r) {
  const f = _ttFamHeads.get(r);
  if (f) {
    const e = (s) =>
      String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
    const n = f.kids.length;
    const list = f.kids.map((c) => `${c["Detected Organism"]} (TASS ${(parseFloat(c["TASS Score"]) || 0).toFixed(1)})`);
    // ...nor one that scores higher than the row it is hidden under ("↑ TASS").
    const own = parseFloat(r["TASS Score"]) || 0;
    const best = Math.max(...f.kids.map((c) => parseFloat(c["TASS Score"]) || 0));
    // A hidden high-consequence strain must not go unnoticed.
    const hc = !f.open && f.kids.some((c) => c["High Consequence"]);
    return (
      `<button type="button" class="fam-toggle${hc ? " fam-hc" : ""}" data-fam="${e(f.key)}" aria-expanded="${
        f.open
      }" ` +
      `title="${f.open ? "Hide" : "Show"} ${n} strain${n === 1 ? "" : "s"} of this species:\n${e(list.join("\n"))}">` +
      `${f.open ? "▾" : "▸ +" + n + (best > own ? ` ↑${best.toFixed(1)}` : "")}</button>`
    );
  }
  return _ttFamChildren.has(r)
    ? `<span class="fam-indent" style="display:inline-block;margin-left:14px;margin-right:4px;color:#90a4ae" ` +
        `title="Strain of the species above (taxid ${String(r["Subkey"]).replace(/[^\w.-]/g, "")})">↳</span>`
    : "";
}

/* ── A strain that scores higher than the row with only the species name ────
   That row is one more reference genome (filed under the species taxid), not the
   species total, so nothing keeps it above the other strains; the total is
   "Species TASS". Both TASS cells of such a pair say so: "species 81.5" on the
   species-name row, "▲ +12.3" on the strain. Uses the table being drawn. */
const TT_TASS_TIP =
  "<b>TASS Score</b> (Threat Agnostic Sentinel Surveillance)<br>" +
  "0–100 confidence that the organism in this row is really in the sample. Higher = stronger evidence.<br><br>" +
  "<b style='color:#90caf9'>Can a strain score higher than its species?</b><br>" +
  "Not higher than the species total, but it can beat the row that shows only the species name:<br>" +
  "<span style='color:#ccc'>• Each strain-level row is scored on its own, from the reads that match that one reference genome.<br>" +
  "• <i>Species A</i> (Strain X) is also one genome. It has no strain taxid, so NCBI files it under the species taxid. " +
  "If the reads match Strain Y better, Strain Y scores higher.<br>" +
  "• The species total pools the reads of all its strains. By default it is never below its best strain.</span><br><br>" +
  "<span class='fam-tass fam-tass-sp'>species 81</span> the species total, shown when a strain below beats this row<br>" +
  "<span class='fam-tass fam-tass-up'>▲ +12</span> this strain beats the species-name row by 12 points<br>" +
  "<span style='color:#ccc'>Hover either mark for the scores side by side.</span>";

function ttAttrEsc(s) {
  return String(s ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function ttFamilyTassHTML(r) {
  const f = _ttFamChildren.get(r) || (_ttFamHeads.has(r) && { head: r, kids: _ttFamHeads.get(r).kids });
  // A true species summary row is a total: it needs no explanation.
  if (!f || (f.head["Level"] || "Strain") !== "Strain") return "";
  const tass = (x) => Math.round((parseFloat(x["TASS Score"]) || 0) * 10) / 10;
  const own = tass(f.head);
  const isHead = r === f.head;
  if (!(isHead ? f.kids.some((c) => tass(c) > own) : tass(r) > own)) return "";
  const total = parseFloat(r["Species TASS"]);
  const line = (name, v, reads, color, bold) =>
    `<tr${bold ? " style='font-weight:700'" : ""}><td style="padding:1px 10px 1px 0">${name}</td>` +
    `<td style="padding:1px 6px 1px 0;text-align:right">${v.toFixed(1)}</td>` +
    `<td><span style="display:inline-block;width:64px;height:6px;background:#455a64;border-radius:3px;overflow:hidden">` +
    `<span style="display:block;height:100%;width:${Math.min(
      100,
      Math.max(0, v),
    )}%;background:${color}"></span></span></td>` +
    `<td style="padding:1px 0 1px 8px;text-align:right;color:#b0bec5">${reads}</td></tr>`;
  const reads = (x) => {
    const n = parseInt(x["# Reads Aligned"]) || 0;
    return `${n.toLocaleString()} read${n === 1 ? "" : "s"}`;
  };
  const strains = [f.head, ...f.kids].sort((a, b) => tass(b) - tass(a));
  const shown = strains.filter((x, i) => i < 8 || x === r || x === f.head);
  const tip =
    `<b style="color:#90caf9">Strains of this species in ${ttAttrEsc(r["Specimen ID"])}</b>` +
    `<table class="fam-tass-tbl">` +
    shown
      .map((x) =>
        line(
          `<i>${ttAttrEsc(x["Detected Organism"])}</i>${
            x["Reference Strain"] ? ` (${ttAttrEsc(x["Reference Strain"])})` : ""
          }`,
          tass(x),
          reads(x),
          x === f.head ? "#90a4ae" : "#4fc3f7",
          x === r,
        ),
      )
      .join("") +
    (isNaN(total) ? "" : line("Species total (all strains)", total, "", "#ce93d8")) +
    `</table>` +
    (strains.length > shown.length
      ? `<div style="color:#b0bec5">+${strains.length - shown.length} more strains</div>`
      : "") +
    `<div style="max-width:320px;color:#ccc;font-size:0.9em"><i>${ttAttrEsc(f.head["Detected Organism"])}</i>` +
    `${
      f.head["Reference Strain"] ? ` (${ttAttrEsc(f.head["Reference Strain"])})` : ""
    } is one reference genome filed under ` +
    `the species taxid, not the sum of the strains. Each row is scored on the reads that match its own genome, so a strain ` +
    `that matches better scores higher. For the species as a whole, use the species total.</div>`;
  if (isHead && isNaN(total)) return "";
  return (
    `<span class="fam-tass ${isHead ? "fam-tass-sp" : "fam-tass-up"}" title="" data-fam-tip="${ttAttrEsc(tip)}">` +
    `${isHead ? `species ${total.toFixed(1)}` : `▲ +${(tass(r) - own).toFixed(1)}`}</span>`
  );
}
// The mark's own card, not the cell's title (title="" above) or the row's tip.
["mouseover", "mousemove", "mouseout"].forEach((type) =>
  document.addEventListener(type, (e) => {
    const el = e.target.closest && e.target.closest("[data-fam-tip]");
    if (!el) return;
    if (type === "mouseover") showTip(el.dataset.famTip, e);
    else if (type === "mousemove") moveTip(e);
    else hideTip();
  }),
);

/* ── Scientific / common names (menu: 67_organism_names.js) ─────────────────
   "Detected Organism" is the name the run lists (pathogen sheet first) and stays
   the key everywhere. The two NCBI forms come from bin/organism_names.py. */
let ttNameMode = "listed"; // listed | scientific | common: the form shown first
let ttNameBoth = true; // show the other form below it

/** {main, alt, mainKind, altKind}; alt is "" when there is no second form. */
function ttOrgNames(r) {
  const same = (a, b) => {
    const n = (s) =>
      String(s)
        .toLowerCase()
        .replace(/[^a-z0-9]+/g, "");
    return n(a) === n(b);
  };
  const names = {
    listed: String(r["Detected Organism"] || ""),
    scientific: String(r["Scientific Name"] || ""),
    common: String(r["Common Name"] || ""),
  };
  if (same(names.common, names.listed)) names.common = names.listed; // keep the listed capitals
  const mainKind = names[ttNameMode] ? ttNameMode : "listed";
  const main = names[mainKind];
  const order = mainKind === "scientific" ? ["common", "listed"] : ["scientific", "common", "listed"];
  const altKind = order.find((k) => names[k] && !same(names[k], main)) || "";
  return {
    main,
    alt: altKind ? names[altKind] : "",
    mainKind: names.common && same(main, names.common) ? "common" : mainKind,
    altKind,
    listed: names.listed,
  };
}
function ttOrgMainHTML(r) {
  const n = ttOrgNames(r);
  return (
    `<span${n.main !== n.listed ? ` title="Listed as: ${ttAttrEsc(n.listed)}"` : ""}` +
    `${n.mainKind === "common" ? ' style="font-style:normal"' : ""}>${ttAttrEsc(n.main)}</span>`
  );
}
function ttOrgAltHTML(r) {
  if (!ttNameBoth) return "";
  const n = ttOrgNames(r);
  if (!n.alt) return "";
  const what = {
    scientific: "Scientific name (NCBI Taxonomy)",
    common: "Common name (NCBI Taxonomy)",
    listed: "Name in the pathogen sheet",
  }[n.altKind];
  return (
    `<span class="org-alt${n.altKind === "scientific" ? " org-alt-sci" : ""}${
      _ttFamChildren.has(r) ? " org-alt-kid" : ""
    }" ` + `title="${what}">${ttAttrEsc(n.alt)}</span>`
  );
}
/** Value to sort a column by: the organism column sorts by the name on screen. */
function ttSortVal(r, col) {
  return col === "Detected Organism" ? ttOrgNames(r).main : r[col];
}
