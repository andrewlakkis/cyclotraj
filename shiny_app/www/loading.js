// Initial-load overlay: shown from the first paint until the server has
// computed the first set of outputs (first shiny:idle after connecting).
// A 90 s fallback removes it in any case so it can never trap the page.
(function () {
  var done = false;
  function hide() {
    if (done) return;
    done = true;
    var el = document.getElementById("cyclo-loading");
    if (!el) return;
    el.classList.add("cyclo-loading-hide");
    el.setAttribute("aria-busy", "false");
    setTimeout(function () { if (el.parentNode) el.parentNode.removeChild(el); }, 400);
  }
  // Shiny's events are jQuery events, so they are bound with jQuery.
  function bind() {
    var $ = window.jQuery;
    if (!$) return;
    var connected = false;
    $(document).on("shiny:connected", function () { connected = true; });
    $(document).on("shiny:idle", function () {
      // Let the browser paint the freshly received plots before fading out.
      if (connected) setTimeout(hide, 150);
    });
    $(document).on("shiny:disconnected", hide);
  }
  if (window.jQuery) bind(); else document.addEventListener("DOMContentLoaded", bind);
  setTimeout(hide, 90000);
})();
