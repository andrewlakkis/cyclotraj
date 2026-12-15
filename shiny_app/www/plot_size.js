// Plot sizing. Shiny's plot outputs re-render whenever their element changes
// size, so heights are set here rather than in renderPlot (bindCache takes the
// size from the browser).
//  * cyclo-plot-height {id, px}: fixed height in px for one plot.
//  * cyclo-fig3-size {id, n_traj, n_arms, min_width}: the Summary figure keeps
//    its print aspect: width follows its container (at least 95% of
//    min_width; the container scrolls below that) and height follows the width, using the
//    same formula as fig3_height_px() in R/plots_fig3.R.
(function () {
  var fig3 = {};
  // A size change sent from the server comes with new content: the image
  // still shown is the old plot, which the browser would stretch to the new
  // box until the new one arrives. Hide it (Shiny replaces the img element,
  // so the new plot shows as soon as it is drawn).
  function hideStale(el) {
    var im = el.querySelector("img");
    if (im) im.style.visibility = "hidden";
  }
  // Shiny reuses the img element for the new plot: show it again once the
  // new image has loaded (or shortly after, if the source did not change).
  function showNew(e) {
    var im = e.target && e.target.querySelector && e.target.querySelector("img");
    if (!im || im.style.visibility !== "hidden") return;
    var done = false, show = function () { if (!done) { done = true; im.style.visibility = ""; } };
    im.addEventListener("load", show, {once: true});
    setTimeout(show, 600);
  }
  if (window.jQuery) window.jQuery(document).on("shiny:value", showNew);
  function nudge(el) {
    if (window.jQuery) window.jQuery(el).trigger("resize");
    window.dispatchEvent(new Event("resize"));
  }
  function fig3Height(w, nTraj, nArms) {
    var cap = nTraj <= 2 ? 140 : 240;          // FIG3_FEW_CAP : FIG3_PANEL_CAP
    var colW = Math.min(cap, w / Math.max(1, nTraj));
    return Math.round(320 + 1.7 * colW + Math.max(1, nArms) * (1.05 * colW + 200));
  }
  function applyFig3(id) {
    var s = fig3[id], el = document.getElementById(id);
    if (!s || !el || !el.parentElement) return;
    var avail = el.parentElement.clientWidth;
    if (!avail) return;                       // hidden tab: redo when shown
    // Within 5% of the minimum width the figure shrinks to fit rather than
    // scroll a few pixels; text is wrapped to the drawn width either way.
    var w = avail >= 0.95 * s.min_width ? avail : s.min_width;
    var h = fig3Height(w, s.n_traj, s.n_arms);
    var wPx = (w > avail ? w + "px" : "100%"), hPx = h + "px";
    if (el.style.width !== wPx || el.style.height !== hPx) {
      if (s.fresh && el.style.height) hideStale(el);
      el.style.width = wPx; el.style.height = hPx; nudge(el);
    }
    s.fresh = false;                          // size applied for this message
    fig3Cue(el.parentElement);
  }
  // Scroll cue of the Summary figure: classes on .fig3-wrap while part of the
  // figure is hidden to the right / left (CSS fades that edge and shows a
  // chevron button that scrolls it).
  function fig3Cue(sc) {
    var w = sc && sc.closest(".fig3-wrap"); if (!w) return;
    var rest = sc.scrollWidth - sc.clientWidth - sc.scrollLeft;
    w.classList.toggle("more-right", sc.clientWidth > 0 && rest > 2);
    w.classList.toggle("more-left", sc.scrollLeft > 2);
  }
  function cueAll() { document.querySelectorAll(".fig3-wrap .fig3-scroll").forEach(fig3Cue); }
  document.addEventListener("scroll", function (e) {
    var t = e.target; if (t && t.classList && t.classList.contains("fig3-scroll")) fig3Cue(t);
  }, true);
  document.addEventListener("click", function (e) {
    var b = e.target && e.target.closest && e.target.closest(".fig3-nav"); if (!b) return;
    var sc = b.closest(".fig3-wrap").querySelector(".fig3-scroll");
    var step = Math.max(120, 0.8 * sc.clientWidth);
    sc.scrollBy({left: b.classList.contains("fig3-left") ? -step : step, behavior: "smooth"});
  });
  function applyAll() { Object.keys(fig3).forEach(applyFig3); cueAll(); }
  function register() {
    Shiny.addCustomMessageHandler("cyclo-plot-height", function (m) {
      var el = document.getElementById(m.id);
      if (!el) return;
      var px = m.px + "px";
      if (el.style.height !== px) {
        if (el.style.height) hideStale(el);
        el.style.height = px; nudge(el);
      }
    });
    Shiny.addCustomMessageHandler("cyclo-fig3-size", function (m) {
      m.fresh = true;                         // new content: hide the old image on resize
      fig3[m.id] = m;
      applyFig3(m.id);
      var el = document.getElementById(m.id);
      if (el && el.parentElement && window.ResizeObserver && !el.dataset.cycloObserved) {
        el.dataset.cycloObserved = "1";
        new ResizeObserver(function () { applyFig3(m.id); }).observe(el.parentElement);
      }
    });
  }
  if (window.Shiny && Shiny.addCustomMessageHandler) register();
  else document.addEventListener("DOMContentLoaded", register);
  // Tabs and full-screen cards change the available width. On a tab change
  // the size is set synchronously, before Shiny measures the newly shown
  // outputs (its own "shown" handler defers the measurement), so the first
  // render is already at the final size and the plot never jumps.
  if (window.jQuery) window.jQuery(document).on("shown.bs.tab", function () {
    applyAll(); setTimeout(applyAll, 0);
  });
  window.addEventListener("resize", function () { setTimeout(applyAll, 0); });
})();
