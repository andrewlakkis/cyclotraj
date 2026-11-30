/* Inactivity timeout: after IDLE_MS with no user activity, tell the server to
   close this session (so a forgotten open tab does not keep the hosted app
   running) and show a reload message. */
(function () {
  var IDLE_MS = 60 * 60 * 1000;  // 1 hour
  var last = Date.now(), done = false;
  var PING_MS = 2 * 60 * 1000;   // report activity to the server at most every 2 min
  var lastPing = 0;
  function touch() {
    last = Date.now();
    if (last - lastPing > PING_MS && window.Shiny && Shiny.setInputValue) {
      lastPing = last;
      Shiny.setInputValue("activity_ping", last, { priority: "event" });
    }
  }
  ["mousemove", "mousedown", "keydown", "scroll", "touchstart", "wheel"].forEach(function (ev) {
    document.addEventListener(ev, touch, { passive: true, capture: true });
  });
  function showOverlay() {
    var d = document.createElement("div");
    d.id = "idle-overlay";
    d.setAttribute("role", "alertdialog");
    d.setAttribute("aria-live", "assertive");
    d.innerHTML = '<div class="idle-box"><h2>Session timed out</h2>' +
      '<p>This session was closed after 1 hour of inactivity.</p>' +
      '<button type="button" class="btn btn-primary" id="idle-reload">Reload the app</button></div>';
    document.body.appendChild(d);
    document.getElementById("idle-reload").addEventListener("click", function () { location.reload(); });
  }
  setInterval(function () {
    if (done || Date.now() - last < IDLE_MS) return;
    done = true;
    if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue("idle_timeout", Date.now(), { priority: "event" });
    showOverlay();
  }, 30 * 1000);
})();
