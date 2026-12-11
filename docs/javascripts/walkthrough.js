/* Walkthrough dialogs: a button that opens a <dialog> of step-by-step slides.
 *
 * Markup (raw HTML inside any docs page):
 *
 *   <button type="button" class="md-button tt-wt-open" data-walkthrough="my-id">Show me how</button>
 *   <dialog class="tt-wt" id="my-id" aria-labelledby="my-id-title">
 *     <div class="tt-wt__head"><h3 id="my-id-title">Title</h3><button class="tt-wt__close" aria-label="Close">×</button></div>
 *     <div class="tt-wt__slides">
 *       <figure class="tt-wt__slide"><img class="off-glb" src="..." alt="..."><figcaption>…</figcaption></figure>
 *       <figure class="tt-wt__slide"><video src="..." controls muted playsinline></video><figcaption>…</figcaption></figure>
 *       <figure class="tt-wt__slide"><pre><code>…</code></pre><figcaption>…</figcaption></figure>
 *     </div>
 *     <div class="tt-wt__nav"></div>   (filled in here: Back, dots, step count, Next)
 *   </dialog>
 *
 * A slide can hold an image, a video or a code block. Keyboard: ← / → step, Esc closes.
 * Videos pause when you leave their slide or close the dialog.
 */
(function () {
  "use strict";

  function setup(dialog) {
    if (dialog.dataset.wtReady) return;
    dialog.dataset.wtReady = "1";

    const slides = Array.from(dialog.querySelectorAll(".tt-wt__slide"));
    const nav = dialog.querySelector(".tt-wt__nav");
    if (!slides.length || !nav) return;
    let current = 0;

    nav.innerHTML =
      '<button type="button" class="md-button tt-wt__prev">← Back</button>' +
      '<span class="tt-wt__dots" role="tablist"></span>' +
      '<span class="tt-wt__count" aria-live="polite"></span>' +
      '<button type="button" class="md-button md-button--primary tt-wt__next">Next →</button>';
    const prev = nav.querySelector(".tt-wt__prev");
    const next = nav.querySelector(".tt-wt__next");
    const count = nav.querySelector(".tt-wt__count");
    const dots = nav.querySelector(".tt-wt__dots");

    slides.forEach(function (_s, i) {
      const d = document.createElement("button");
      d.type = "button";
      d.className = "tt-wt__dot";
      d.setAttribute("role", "tab");
      d.setAttribute("aria-label", "Step " + (i + 1));
      d.addEventListener("click", function () {
        show(i);
      });
      dots.appendChild(d);
    });

    function pauseVideos() {
      dialog.querySelectorAll("video").forEach(function (v) {
        v.pause();
      });
    }

    function show(i) {
      current = Math.max(0, Math.min(slides.length - 1, i));
      pauseVideos();
      slides.forEach(function (s, k) {
        s.hidden = k !== current;
      });
      Array.from(dots.children).forEach(function (d, k) {
        d.setAttribute("aria-selected", k === current ? "true" : "false");
      });
      count.textContent = "Step " + (current + 1) + " of " + slides.length;
      prev.disabled = current === 0;
      const last = current === slides.length - 1;
      next.textContent = last ? "Done" : "Next →";
    }

    prev.addEventListener("click", function () {
      show(current - 1);
    });
    next.addEventListener("click", function () {
      if (current === slides.length - 1) dialog.close();
      else show(current + 1);
    });
    dialog.querySelectorAll(".tt-wt__close").forEach(function (b) {
      b.addEventListener("click", function () {
        dialog.close();
      });
    });
    dialog.addEventListener("keydown", function (e) {
      if (e.target.closest("input, textarea, select")) return;
      if (e.key === "ArrowRight") {
        e.preventDefault();
        show(current + 1);
      }
      if (e.key === "ArrowLeft") {
        e.preventDefault();
        show(current - 1);
      }
    });
    // Click on the dimmed backdrop (outside the panel) closes.
    dialog.addEventListener("click", function (e) {
      if (e.target !== dialog) return;
      const r = dialog.getBoundingClientRect();
      const inside = e.clientX >= r.left && e.clientX <= r.right && e.clientY >= r.top && e.clientY <= r.bottom;
      if (!inside) dialog.close();
    });
    dialog.addEventListener("close", pauseVideos);

    dialog.wtShow = show;
    show(0);
  }

  function init() {
    document.querySelectorAll("dialog.tt-wt").forEach(setup);
    document.querySelectorAll("[data-walkthrough]").forEach(function (btn) {
      if (btn.dataset.wtBound) return;
      btn.dataset.wtBound = "1";
      btn.addEventListener("click", function () {
        const dialog = document.getElementById(btn.dataset.walkthrough);
        if (!dialog || typeof dialog.showModal !== "function") return;
        setup(dialog);
        if (dialog.wtShow) dialog.wtShow(0);
        dialog.showModal();
      });
    });
  }

  // Material's instant navigation swaps pages without a full reload; document$
  // emits on every page, so re-run init there. Fall back to a normal load.
  if (window.document$ && typeof window.document$.subscribe === "function") {
    window.document$.subscribe(init);
  } else if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
