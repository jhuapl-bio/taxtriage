/* ═══════════════════════════════════════════════════════════════════════════
       -  §  DEV MODE
       -     One switch, in the Admin dialog header (51_admin_panel.js), that
       -     shows the technical right-panel controls: everything carrying the
       -     .dev-only class in heatmap.html (#dev-controls + the search
       -     options). Off by default; remembered per report in this browser
       -     and saved with the session state.
       -
       -     Only controls that EVERY report has belong here. A control that
       -     appears because a workflow option was enabled (VF/AMR, novelty,
       -     masking, adaptive TASS, show controls) stays in the panel.
       -
       -     The switch shows and hides controls; it never changes a setting.
       -     So nothing filters the report unseen, #dev-mode-note lists every
       -     hidden control that still affects what is shown.
═══════════════════════════════════════════════════════════════════════════ */
const ttDevMode = (function () {
  const KEY = "taxtriage:devMode:" + ((typeof BOOT !== "undefined" && BOOT && BOOT.report_generated_at) || "report");
  const MOL = [
    ["filter-mt-dna", "DNA"],
    ["filter-mt-rna", "RNA"],
    ["filter-mt-both", "both/unspecified"],
  ];
  let isOn = false;
  let qcAsBuilt = null; // the QC rules the report opened with
  const $ = (id) => document.getElementById(id);
  const qcNow = () => ({ s: JSON.stringify(ttFlagCaptureConfig()), o: JSON.stringify(ttOFlagCaptureConfig()) });

  /** Hidden controls that currently change the report: [{ text, reset }].
   *  `reset` is null when the setting is the report's own default. */
  function applied() {
    const out = [];
    const add = (text, reset) => out.push({ text, reset });
    if (wxLive())
      add("re-weighted TASS", () => (WX.built ? _wxReset() : wxLoadConfig({ mode: "asrun", base: "asrun" })));

    const scope = $("filter-scope");
    const ic = $("filter-ic");
    if ($("filter-text").value.trim() && (scope.value !== "both" || !ic.checked)) {
      const parts = [];
      if (scope.value !== "both") parts.push(scope.value + " only");
      if (!ic.checked) parts.push("case-sensitive");
      add("search: " + parts.join(", "), () => {
        scope.value = "both";
        ic.checked = true;
        scope.dispatchEvent(new Event("change", { bubbles: true }));
      });
    }

    const level = $("view-level");
    if (level.value !== "Strain")
      add("view level: " + level.value, () => {
        level.value = "Strain";
        level.dispatchEvent(new Event("change", { bubbles: true }));
      });

    const roll = $("filter-rollup");
    // The PDF (ODR) view ignores the roll-up.
    if (roll.checked && !ttOdrActive())
      add("roll-up threshold", () => {
        roll.checked = false;
        roll.dispatchEvent(new Event("change", { bubbles: true }));
      });

    const off = MOL.filter(([id]) => !$(id).checked);
    if (off.length)
      add("molecular type: no " + off.map((m) => m[1]).join(", "), () => {
        off.forEach(([id]) => ($(id).checked = true));
        redraw();
      });

    const now = qcNow();
    const nS = ttFlagCounts().hidden;
    if (nS)
      add(
        `Sample QC: ${nS} sample${nS === 1 ? "" : "s"} hidden`,
        now.s === qcAsBuilt.s
          ? null
          : () => {
              ttFlagLoadConfig(JSON.parse(qcAsBuilt.s));
              ttFlagRefresh();
            },
      );
    const nO = ttOFlagCounts().hidden;
    if (nO)
      add(
        `Organism QC: ${nO.toLocaleString()} row${nO === 1 ? "" : "s"} hidden`,
        now.o === qcAsBuilt.o
          ? null
          : () => {
              ttOFlagLoadConfig(JSON.parse(qcAsBuilt.o));
              ttOFlagRefresh();
            },
      );
    return out;
  }

  /** Called at the end of every redraw() and when the switch changes. */
  function refreshNote() {
    const note = $("dev-mode-note");
    if (!note) return;
    // First redraw: the pipeline's QC defaults are loaded, nothing is edited yet.
    if (!qcAsBuilt) qcAsBuilt = qcNow();
    const list = isOn ? [] : applied();
    note.hidden = !list.length;
    if (!list.length) return;
    note.innerHTML =
      `<i class="fas fa-code" aria-hidden="true"></i> <b>Dev mode settings still apply:</b> ` +
      list.map((x) => x.text).join(" · ") +
      `<div class="dev-mode-note-actions"><button type="button" data-dev="show">Show controls</button>` +
      (list.some((x) => x.reset) ? `<button type="button" data-dev="reset">Reset</button>` : "") +
      `</div>`;
  }

  function syncToggle() {
    const t = $("tt-dev-toggle");
    if (t) t.setAttribute("aria-checked", isOn ? "true" : "false");
  }

  function set(v) {
    isOn = !!v;
    document.body.classList.toggle("tt-dev-mode", isOn);
    try {
      if (isOn) localStorage.setItem(KEY, "1");
      else localStorage.removeItem(KEY);
    } catch (e) {}
    syncToggle();
    // Its button is about to disappear; weights already applied stay applied.
    if (!isOn && WX.open) wxClose();
    if (qcAsBuilt) refreshNote();
  }

  try {
    isOn = localStorage.getItem(KEY) === "1";
  } catch (e) {}
  document.body.classList.toggle("tt-dev-mode", isOn);

  const note = $("dev-mode-note");
  if (note)
    note.addEventListener("click", (e) => {
      const b = e.target.closest("button[data-dev]");
      if (!b) return;
      if (b.dataset.dev === "show") {
        set(true);
        $("dev-controls").scrollIntoView({ block: "nearest" });
      } else {
        applied().forEach((x) => x.reset && x.reset());
        refreshNote();
      }
    });

  return { on: () => isOn, set, toggle: () => set(!isOn), syncToggle, refreshNote };
})();
