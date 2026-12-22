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

let _ttFamChildren = new Set(); // rows to indent in the table being drawn

/** Sorted rows -> same rows with each family kept together: the row holding the
    species taxid first, its strains below. A family sits where its best-sorted
    member was. Families need the same sample and a visible species-taxid row. */
function ttFamilyOrder(rows) {
  _ttFamChildren = new Set();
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
    _ttFamChildren.add(r);
  });
  if (!kids.size) return rows;
  const out = [];
  const done = new Set();
  rows.forEach((r) => {
    const k = fam(r);
    if (!k || !kids.has(k) || (r !== heads.get(k) && !_ttFamChildren.has(r))) return void out.push(r);
    if (done.has(k)) return;
    done.add(k);
    out.push(heads.get(k), ...kids.get(k));
  });
  return out;
}

function ttFamilyIndentHTML(r) {
  return _ttFamChildren.has(r)
    ? `<span class="fam-indent" style="display:inline-block;margin-left:14px;margin-right:4px;color:#90a4ae" ` +
        `title="Strain of the species above (taxid ${String(r["Subkey"]).replace(/[^\w.-]/g, "")})">↳</span>`
    : "";
}
