/* ═══════════════════════════════════════════════════════════════════════════
       -  §  HOST FILTER  (right panel, below Kingdom)
       -     Tick one or more potential hosts to keep only organisms NCBI lists
       -     with one of them; none ticked = all. The choices are the hosts in the
       -     report plus "Not listed". The state (ttHostSel) and the matching are in
       -     04_helpers.js; filteredData() applies them on every tab.
       -     Hidden when no row has a host (run without host.dmp).
═══════════════════════════════════════════════════════════════════════════ */
(function () {
  const btn = document.getElementById("filter-host-btn");
  const panel = document.getElementById("filter-host-panel");
  const list = document.getElementById("filter-host-list");
  const note = document.getElementById("filter-host-note");
  const label = (h) => (h === TT_HOST_NONE ? "Not listed" : h);
  let built = "";

  /** Hosts in the report with the number of different organisms, "Not listed" last. */
  function options() {
    const taxa = new Map();
    for (const r of DATA) {
      if ((r["Level"] || "Strain") !== "Strain") continue;
      const hosts = ttRowHosts(r);
      (hosts.length ? hosts : [TT_HOST_NONE]).forEach((h) => {
        if (!taxa.has(h)) taxa.set(h, new Set());
        taxa.get(h).add(r["Taxonomic ID #"]);
      });
    }
    ttHostSel.forEach((h) => taxa.has(h) || taxa.set(h, new Set())); // from a saved session
    const rank = (h) => (h === TT_HOST_NONE ? 2 : h === "human" ? 0 : 1);
    return Array.from(taxa, ([h, s]) => [h, s.size]).sort(
      (a, b) => rank(a[0]) - rank(b[0]) || b[1] - a[1] || a[0].localeCompare(b[0]),
    );
  }

  function setOpen(open) {
    panel.classList.toggle("open", open);
    btn.setAttribute("aria-expanded", String(open));
  }

  /** Called at the end of redraw(): uploads and sessions change the choices. */
  function refresh() {
    document.getElementById("filter-host-field").hidden = !ttAnyHosts() && !ttHostSel.size;
    const opts = options();
    const key = JSON.stringify(opts);
    if (key !== built) {
      built = key;
      list.innerHTML = opts
        .map(
          ([h, n]) =>
            `<label class="fk-option"><input type="checkbox" class="fh-cb" value="${ttAttrEsc(h)}" />` +
            `<span>${ttAttrEsc(label(h))}</span>` +
            `<span class="fh-n" title="Different organisms (strain-level taxids) in this report">${n}</span></label>`,
        )
        .join("");
    }
    list.querySelectorAll(".fh-cb").forEach((cb) => (cb.checked = ttHostSel.has(cb.value)));
    const sel = Array.from(ttHostSel, label);
    btn.querySelector(".fk-label").textContent = !sel.length
      ? "All hosts"
      : sel.slice(0, 2).join(", ") + (sel.length > 2 ? "…" : "");
    btn.querySelector(".fk-badge").textContent = sel.length;
    btn.classList.toggle("has-sel", sel.length > 0);
    // Organisms NCBI lists no host for can be the ones that matter: say they are hidden.
    const hidden =
      ttHostSel.size && !ttHostSel.has(TT_HOST_NONE) ? filteredData({ hosts: new Set([TT_HOST_NONE]) }).length : 0;
    note.hidden = !hidden;
    note.querySelector("b").textContent = hidden;
  }

  function changed() {
    _invalidateFilterCache();
    redraw();
  }

  btn.addEventListener("click", (e) => {
    e.stopPropagation();
    setOpen(!panel.classList.contains("open"));
  });
  document.addEventListener("click", (e) => {
    if (!btn.contains(e.target) && !panel.contains(e.target)) setOpen(false);
  });
  panel.addEventListener("keydown", (e) => {
    if (e.key !== "Escape") return;
    setOpen(false);
    btn.focus();
  });
  list.addEventListener("change", (e) => {
    if (!e.target.matches(".fh-cb")) return;
    if (e.target.checked) ttHostSel.add(e.target.value);
    else ttHostSel.delete(e.target.value);
    changed();
  });
  document.getElementById("fh-clear-btn").addEventListener("click", () => {
    ttHostSel.clear();
    changed();
  });
  document.getElementById("filter-host-add-none").addEventListener("click", () => {
    ttHostSel.add(TT_HOST_NONE);
    changed();
  });
  window.ttHostRefreshUi = refresh;
  refresh();
})();
