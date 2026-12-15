// Every tab opens at its top (app.R). The main panel is its own scroll
// container (.bslib-sidebar-layout > .main), so without this a tab opened
// after scrolling another one would start part-way down. Covers clicks and
// server-side jumps (nav_select(): heatmap tile, Overview button), which
// fire the same Bootstrap tab events.
(function () {
  function mains() {
    return document.querySelectorAll('.bslib-sidebar-layout > .main');
  }
  function toTop() {
    mains().forEach(function (m) { m.scrollTop = 0; });
    window.scrollTo(0, 0);
  }
  // A tab inside a card (Explore sub-tabs): if the card's top has scrolled
  // out of view, bring it back so the new sub-tab starts at its top.
  function cardToTop(link) {
    var card = link.closest('.card');
    var main = card && card.closest('.bslib-sidebar-layout > .main');
    if (!main) return;
    var top = card.getBoundingClientRect().top - main.getBoundingClientRect().top + main.scrollTop;
    if (main.scrollTop > top) main.scrollTop = top;
  }
  // While a sub-tab's outputs render, the browser's scroll anchoring would
  // push the view down as content grows above the anchor; pause it until
  // Shiny is idle again.
  var anchorTimer = null;
  function pauseAnchoring() {
    var ms = mains();
    ms.forEach(function (m) { m.style.overflowAnchor = 'none'; });
    var restore = function () {
      clearTimeout(anchorTimer);
      anchorTimer = setTimeout(function () {
        ms.forEach(function (m) { m.style.overflowAnchor = ''; });
      }, 300);
    };
    clearTimeout(anchorTimer);
    anchorTimer = setTimeout(restore, 4000);   // fallback if no idle event comes
    $(document).one('shiny:idle', restore);
  }
  function onTab(e) {
    var link = e.target;
    if (!link || !link.closest) return;
    if (link.closest('.navbar')) {
      toTop();
      // Again once the new tab has laid out (outputs render on first show).
      if (e.type === 'shown') requestAnimationFrame(toTop);
    } else if (link.closest('.bslib-sidebar-layout > .main')) {
      if (e.type === 'show') pauseAnchoring();
      else cardToTop(link);
    }
  }
  // Bootstrap 5 tab events bubble from the tab link; jQuery sees them too.
  document.addEventListener('show.bs.tab', function (e) { onTab({target: e.target, type: 'show'}); });
  document.addEventListener('shown.bs.tab', function (e) { onTab({target: e.target, type: 'shown'}); });
})();
