/* ═══════════════════════════════════════════════════════════════════════════
       -  §  ORGANISM NAMES  (Summary → Detections and Table tabs)
       -     "Names" menu: which form comes first (as listed / scientific /
       -     common / equivalent) and whether the others are shown in grey below.
       -     ttOrgNames in 04_helpers.js picks the names. Display only: every
       -     join, chart, filter setting and export keeps "Detected Organism".
       -     Hidden when no row has a second form (no names.dmp in the run).
═══════════════════════════════════════════════════════════════════════════ */
const ttOrganismNames = (function () {
  const KEY = "taxtriage:organismNames";
  const get = () => ({ mode: ttNameMode, both: ttNameBoth });
  function sync() {
    const any = DATA.some((r) => r["Scientific Name"] || r["Common Name"] || r["Equivalent Names"]);
    document.querySelectorAll(".tt-names").forEach((el) => (el.hidden = !any));
    document.querySelectorAll("[data-name-mode]").forEach((el) => (el.value = ttNameMode));
    document.querySelectorAll("[data-name-both]").forEach((el) => (el.checked = ttNameBoth));
  }
  function assign(v) {
    if (v && ["listed", "scientific", "common", "equivalent"].includes(v.mode)) ttNameMode = v.mode;
    if (v && typeof v.both === "boolean") ttNameBoth = v.both;
  }
  function set(v, draw) {
    assign(v);
    try {
      localStorage.setItem(KEY, JSON.stringify(get()));
    } catch (e) {}
    sync();
    if (draw === false) return;
    if (typeof _renderSummaryTable === "function") _renderSummaryTable(filteredData());
    if (typeof populateTable === "function") populateTable();
  }
  try {
    assign(JSON.parse(localStorage.getItem(KEY)));
  } catch (e) {}
  sync();
  document.addEventListener("change", (e) => {
    if (!e.target.matches) return;
    if (e.target.matches("[data-name-mode]")) set({ mode: e.target.value });
    if (e.target.matches("[data-name-both]")) set({ both: e.target.checked });
  });
  return { get, set, sync };
})();
