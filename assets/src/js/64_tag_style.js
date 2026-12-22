/* ═══════════════════════════════════════════════════════════════════════════
       -  §  TAG STYLE  (Shapes | Text)
       -     The worded tags beside organism names (crossover?, background?, PC,
       -     QC, roll-up, below cutoff, novelty) can show as a coloured
       -     shape (default) or spelled out. The switch sits above the Detections table and the Table
       -     tab; both copies stay in step. Purely CSS: body.tt-tags-shape (see
       -     "Tag style" in main.css), so nothing is redrawn and hover cards
       -     work the same. In shape mode the legends show shape + word.
       -     Remembered in this browser and saved with the session state.
═══════════════════════════════════════════════════════════════════════════ */
const ttTagStyle = (function () {
  const KEY = "taxtriage:tagStyle";
  let style = "shape"; // the default
  function sync() {
    document.body.classList.toggle("tt-tags-shape", style === "shape");
    document
      .querySelectorAll("[data-tag-style]")
      .forEach((b) => b.setAttribute("aria-pressed", b.dataset.tagStyle === style ? "true" : "false"));
  }
  function set(v) {
    style = v === "text" ? "text" : "shape";
    try {
      localStorage.setItem(KEY, style);
    } catch (e) {}
    sync();
  }
  try {
    if (localStorage.getItem(KEY) === "text") style = "text";
  } catch (e) {}
  sync();
  document.addEventListener("click", (e) => {
    const b = e.target.closest && e.target.closest("[data-tag-style]");
    if (b) set(b.dataset.tagStyle);
  });
  return { get: () => style, set };
})();
