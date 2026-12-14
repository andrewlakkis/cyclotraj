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

  // Example source refits automatically when a model setting changes; say so
  // while the refit runs (the old results stay on screen meanwhile).
  var REFIT_INPUTS = /^data-(source|ref|ref_week|drop_patient|traj_.*)$/;
  var pending = false;
  $(document).on('shiny:inputchanged', function (e) {
    if (!e.name || !REFIT_INPUTS.test(e.name)) return;
    var src = (e.name === 'data-source') ? e.value
      : $('input[name="data-source"]:checked').val();
    if (src !== 'example') return;
    pending = true;
    $('#overview-autofit_note').removeClass('d-none').addClass('d-flex');
  });

  $(document).on('shiny:idle', function () {
    if (pending) {
      pending = false;
      $('#overview-autofit_note').removeClass('d-flex').addClass('d-none');
    }
    // Buttons still on the page (for example a fit that could not run) are usable again.
    $('.fit-main-btn[aria-busy="true"]').prop('disabled', false).removeAttr('aria-busy');
    if (focusAfterFit) {
      focusAfterFit = false;
      // Focus the results heading once it is shown; otherwise the sidebar button.
      setTimeout(function () {
        var head = document.getElementById('overview-results_head');
        if (head && head.offsetParent !== null) head.focus();
        else {
          var b = document.getElementById('data-fit');
          if (b && b.offsetParent !== null) b.focus();
        }
      }, 50);
    }
  });
})();
