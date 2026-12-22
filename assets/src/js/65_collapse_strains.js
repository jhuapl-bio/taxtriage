/* ═══════════════════════════════════════════════════════════════════════════
       -  §  COLLAPSE STRAINS  (Summary → Detections and Table tabs)
       -     Hides the strains listed under a species-taxid row (ttFamilyOrder in
       -     04_helpers.js). The species row then shows "▸ +n"; clicking it opens
       -     that one species, whatever the switch says. Display only: filters,
       -     counts, charts and data exports still use every strain.
       -     Off by default; remembered in this browser and in the session state.
═══════════════════════════════════════════════════════════════════════════ */
const ttCollapseStrains = (function () {
  const KEY = "taxtriage:collapseStrains";
  function sync() {
    document.querySelectorAll("[data-collapse-strains]").forEach((cb) => (cb.checked = ttFamCollapsed));
  }
  function redrawTables() {
    if (typeof _renderSummaryTable === "function") _renderSummaryTable(filteredData());
    if (typeof populateTable === "function") populateTable();
  }
  function set(v, draw) {
    ttFamCollapsed = !!v;
    ttFamFlipped.clear();
    try {
      localStorage.setItem(KEY, ttFamCollapsed ? "1" : "0");
    } catch (e) {}
    sync();
    if (draw !== false) redrawTables();
  }
  try {
    ttFamCollapsed = localStorage.getItem(KEY) === "1";
  } catch (e) {}
  sync();
  document.addEventListener("change", (e) => {
    if (e.target.matches && e.target.matches("[data-collapse-strains]")) set(e.target.checked);
  });
  // Capture phase, so the click does not also pin the row.
  document.addEventListener(
    "click",
    (e) => {
      const b = e.target.closest && e.target.closest(".fam-toggle");
      if (!b) return;
      e.stopPropagation();
      const k = b.dataset.fam;
      if (!ttFamFlipped.delete(k)) ttFamFlipped.add(k);
      redrawTables();
    },
    true,
  );
  return { get: () => ttFamCollapsed, set };
})();
