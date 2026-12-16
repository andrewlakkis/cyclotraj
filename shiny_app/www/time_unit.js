// Unit words in static UI text (tu_span() in R/constants.R): the server sends
// the word forms of the chosen time unit ("week", "day", ...) and every
// [data-tu] element shows its form. Labels only; nothing is rescaled.
(function () {
  var forms = null;
  function apply(root) {
    if (!forms || !root || !root.querySelectorAll) return;
    root.querySelectorAll('[data-tu]').forEach(function (el) {
      var v = forms[el.getAttribute('data-tu')];
      if (typeof v === 'string' && el.textContent !== v) el.textContent = v;
    });
  }
  function register() {
    Shiny.addCustomMessageHandler('cyclo-time-unit', function (m) {
      forms = m;
      apply(document);
    });
    // Accessible name of an info icon whose tooltip text the server changes
    // (bslib::update_tooltip() changes only the shown text), e.g. the
    // Explore Fits tooltip for continuous outcomes.
    Shiny.addCustomMessageHandler('cyclo-tip-aria', function (m) {
      var t = document.getElementById(m.id);
      var s = t && t.querySelector('.info-tip');
      if (s) s.setAttribute('aria-label', m.text);
    });
  }
  if (window.Shiny && Shiny.addCustomMessageHandler) register();
  else document.addEventListener('shiny:connected', register, { once: true });
})();
