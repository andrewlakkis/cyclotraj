// Plot sizing. Shiny's plot outputs re-render whenever their element changes
// size, so heights are set here rather than in renderPlot (bindCache takes the
// size from the browser).
//  * cyclo-plot-height {id, px}: fixed height in px for one plot.
//  * cyclo-fig3-size {id, n_traj, n_arms, min_width}: the Summary figure keeps
//    its print aspect: width follows its container (at least min_width, the
//    container scrolls below that) and height follows the width, using the
//    same formula as fig3_height_px() in R/plots_fig3.R.
(function () {
  var fig3 = {};
  function nudge(el) {
    if (window.jQuery) window.jQuery(el).trigger("resize");
    window.dispatchEvent(new Event("resize"));
  }
  function fig3Height(w, nTraj, nArms) {
    var colW = Math.min(330, w / Math.max(1, nTraj));
    return Math.round(230 + 1.8 * colW + Math.max(1, nArms) * (1.1 * colW + 30));
  }
  function applyFig3(id) {
    var s = fig3[id], el = document.getElementById(id);
    if (!s || !el || !el.parentElement) return;
    var avail = el.parentElement.clientWidth;
    if (!avail) return;                       // hidden tab: redo when shown
    var w = Math.max(s.min_width, avail);
    var h = fig3Height(w, s.n_traj, s.n_arms);
    var wPx = (w > avail ? w + "px" : "100%"), hPx = h + "px";
    if (el.style.width !== wPx || el.style.height !== hPx) {
      el.style.width = wPx; el.style.height = hPx; nudge(el);
    }
  }
  function applyAll() { Object.keys(fig3).forEach(applyFig3); }
  function register() {
    Shiny.addCustomMessageHandler("cyclo-plot-height", function (m) {
      var el = document.getElementById(m.id);
      if (!el) return;
      var px = m.px + "px";
      if (el.style.height !== px) { el.style.height = px; nudge(el); }
    });
    Shiny.addCustomMessageHandler("cyclo-fig3-size", function (m) {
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
  // Tabs and full-screen cards change the available width.
  if (window.jQuery) window.jQuery(document).on("shown.bs.tab", function () { setTimeout(applyAll, 0); });
  window.addEventListener("resize", function () { setTimeout(applyAll, 0); });
})();
