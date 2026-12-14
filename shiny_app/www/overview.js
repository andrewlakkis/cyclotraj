// Overview helpers (R/mod_overview.R).
(function () {
  // Main-panel Fit / Refit buttons press the sidebar task button
  // (#data-fit), so busy state and fitting stay in one place.
  var focusAfterFit = false;
  $(document).on('click', '.fit-main-btn', function () {
    var target = document.getElementById(this.getAttribute('data-fit-target'));
    if (!target) return;
    this.disabled = true;
    this.setAttribute('aria-busy', 'true');
    focusAfterFit = true;
    target.click();
  });

  $(document).on('shiny:idle', function () {
    // Buttons still on the page (for example a fit that could not run) are usable again.
    $('.fit-main-btn[aria-busy="true"]').prop('disabled', false).removeAttr('aria-busy');
    if (focusAfterFit) {
      focusAfterFit = false;
      // Focus the Explore button that replaces the Fit button; otherwise the sidebar button.
      setTimeout(function () {
        var go = document.getElementById('overview-go_explore');
        if (go && go.offsetParent !== null) go.focus();
        else {
          var b = document.getElementById('data-fit');
          if (b && b.offsetParent !== null) b.focus();
        }
      }, 50);
    }
  });
})();
