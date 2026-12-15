// Export downloads are disabled while the settings differ from the last fit.
// The server sends {ids, disabled, title}; title (optional) replaces the
// default tooltip, e.g. when the column mapping is invalid. A custom class is used instead of
// Bootstrap's "disabled" because Shiny removes that class (and aria-disabled)
// whenever it renders a download link, which happens when a hidden tab is
// first shown; the attributes are re-applied after every such render.
(function () {
  var state = {}, titles = {};
  function apply(id) {
    var el = document.getElementById(id);
    if (!el) return;
    var off = !!state[id];
    el.classList.toggle("cyclotraj-stale", off);
    if (off) {
      el.setAttribute("aria-disabled", "true");
      el.setAttribute("tabindex", "-1");
      el.setAttribute("title", titles[id] || "Settings changed: press Refit to enable downloads.");
    } else if (el.classList.contains("shiny-bound-output")) {
      el.removeAttribute("aria-disabled");
      el.removeAttribute("tabindex");
      el.removeAttribute("title");
    }
  }
  function register() {
    Shiny.addCustomMessageHandler("cyclotraj-dl-toggle", function (m) {
      [].concat(m.ids).forEach(function (id) {
        state[id] = !!m.disabled; titles[id] = m.title || null; apply(id);
      });
    });
  }
  if (window.Shiny && Shiny.addCustomMessageHandler) register();
  else document.addEventListener("DOMContentLoaded", register);
  jQuery(document).on("shiny:value", function (e) {
    if (e.target && e.target.id in state) {
      var id = e.target.id;
      setTimeout(function () { apply(id); }, 0);
    }
  });
  document.addEventListener("click", function (e) {
    var a = e.target.closest && e.target.closest("a.cyclotraj-stale");
    if (a) { e.preventDefault(); e.stopPropagation(); }
  }, true);
})();
