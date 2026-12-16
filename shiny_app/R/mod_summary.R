# =============================================================================
# Summary table tab: cross-cluster heatmap of the primary test (click a
# tile to open Explore) above the one-row-per-cluster table.
# Definitions only. Returns list(jump): a reactive list(trajectory, nonce) set
# by heatmap clicks.
# =============================================================================

mod_summary_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Summary table", icon = fontawesome::fa("table-list"), value = "summary",
    fit_gated(ns,
    shiny::uiOutput(ns("failed")),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("border-all", a11y = "deco"), " ",
                         summary_head_output(ns("hm_head"), "heat")),
      bslib::card_body(
        controls_row(
          shiny::radioButtons(ns("hm_model"), "Model", inline = TRUE,
            c("Continuous-time" = "continuous", "Difference-in-differences" = "did"))),
        shiny::div(class = "small text-muted mb-1",
                   title = "Tiles use the same test and rule as the table's P column.",
                   "Click a tile to open it in Explore."),
        fixed_plot(ns("heatmap"), heatmap_plot_height(6),
                   click = shiny::clickOpts(ns("hm_click"))),
        shiny::div(shiny::downloadButton(ns("dl_heatmap"), "PNG", class = "btn-sm")))),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("table-list", a11y = "deco"), " ",
                         summary_head_output(ns("table_head"), "table")),
      bslib::card_body(
        shiny::uiOutput(ns("caption")),
        shiny::div(class = "cyclo-hscroll", reactable::reactableOutput(ns("table"))),
        shiny::uiOutput(ns("conv_note")),
        hscroll_assets(),
        shiny::div(class = "d-flex gap-2 mt-2",
          shiny::downloadButton(ns("dl_csv"), "CSV", class = "btn-sm"),
          shiny::downloadButton(ns("dl_xlsx"), "XLSX", class = "btn-sm"),
          shiny::downloadButton(ns("dl_tex"), "LaTeX tabular", class = "btn-sm")),
        bslib::accordion(open = FALSE, class = "mt-2",
          bslib::accordion_panel("LaTeX preview",
            shiny::verbatimTextOutput(ns("tex"))))))))
}

# Card headings of the tab. Without a cluster column the only group is "All
# units", so the headings do not speak of clusters.
summary_headings <- function(res = NULL) {
  all_units <- !is.null(res) && identical(as.character(names(res$trajectories)), "all")
  if (all_units) c(heat = "Which arms differ from the reference",
                   table = "Summary (all units)")
  else c(heat = "Which arms differ from the reference, by cluster",
         table = "One row per cluster")
}
# A text output that shows the clustered heading until the server sends one.
summary_head_output <- function(id, which) {
  htmltools::tags$span(id = id, class = "shiny-text-output", summary_headings()[[which]])
}

# Horizontal-scroll affordance for wide tables (wrap the output in
# div.cyclo-hscroll): an always-visible scrollbar that takes its own space (so
# it never covers the last row), a fade with a chevron on the right edge while
# columns are hidden there, and a shadow on the sticky first column once
# scrolled. The script only toggles the more-right / more-left classes.
hscroll_assets <- function() htmltools::singleton(htmltools::tags$head(
  htmltools::tags$style(htmltools::HTML("
.cyclo-hscroll { position: relative; }
.cyclo-hscroll .rt-table { padding-bottom: 0; }
.cyclo-hscroll .rt-table::-webkit-scrollbar { height: 12px; }
.cyclo-hscroll .rt-table::-webkit-scrollbar-track { background: rgba(127,127,127,0.12); border-radius: 6px; }
.cyclo-hscroll .rt-table::-webkit-scrollbar-thumb { background: rgba(127,127,127,0.55); border-radius: 6px;
  border: 2px solid transparent; background-clip: padding-box; }
.cyclo-hscroll .rt-table::-webkit-scrollbar-thumb:hover { background-color: rgba(127,127,127,0.8); }
@supports not selector(::-webkit-scrollbar) {
  .cyclo-hscroll .rt-table { scrollbar-width: auto; padding-bottom: 14px; }
}
.cyclo-hscroll::after { content: '\\203A'; position: absolute; top: 0; right: 0; bottom: 12px; width: 34px;
  display: flex; align-items: center; justify-content: flex-end; padding-right: 4px;
  font-size: 1.6rem; font-weight: 700; color: var(--bs-primary, #16736B); pointer-events: none;
  background: linear-gradient(to right, rgba(0,0,0,0), rgba(0,0,0,0.16));
  opacity: 0; transition: opacity 0.15s; }
[data-bs-theme='dark'] .cyclo-hscroll::after { background: linear-gradient(to right, rgba(0,0,0,0), rgba(0,0,0,0.55)); }
.cyclo-hscroll.more-right::after { opacity: 1; }
.cyclo-hscroll.more-left .rt-td-sticky, .cyclo-hscroll.more-left .rt-th-sticky,
.cyclo-hscroll.more-left .rt-sticky { box-shadow: 4px 0 6px -3px rgba(0,0,0,0.35); }
")),
  htmltools::tags$script(htmltools::HTML("
(function () {
  function upd(t) {
    var w = t.closest('.cyclo-hscroll'); if (!w) return;
    var rest = t.scrollWidth - t.clientWidth - t.scrollLeft;
    w.classList.toggle('more-right', rest > 2);
    w.classList.toggle('more-left', t.scrollLeft > 2);
  }
  function all() { document.querySelectorAll('.cyclo-hscroll .rt-table').forEach(upd); }
  document.addEventListener('scroll', function (e) {
    var t = e.target; if (t && t.classList && t.classList.contains('rt-table')) upd(t);
  }, true);
  function watch(w) {
    if (w.dataset.hscrollWatch) return; w.dataset.hscrollWatch = '1';
    if (window.ResizeObserver) new ResizeObserver(all).observe(w);
    new MutationObserver(function () { setTimeout(all, 30); }).observe(w, {childList: true, subtree: true});
  }
  function init() { document.querySelectorAll('.cyclo-hscroll').forEach(watch); all(); }
  window.addEventListener('resize', all);
  document.addEventListener('shown.bs.tab', function () { setTimeout(init, 50); });
  if (document.readyState !== 'loading') init(); else document.addEventListener('DOMContentLoaded', init);
  if (window.jQuery) jQuery(document).on('shiny:value', function () { setTimeout(init, 80); setTimeout(all, 600); });
})();
"))))

summary_reactable <- function(st, dark = FALSE) {
  if (!nrow(st)) return(app_reactable(data.frame(note = "No fitted clusters."), dark = dark))
  arms <- attr(st, "arms"); rule <- attr(st, "rule")
  d <- summary_display(st)
  pal <- arm_palette(c(attr(st, "ref"), arms))   # full arm set: colours match the plots
  p_head <- rule_p_head(rule)
  eff_head <- sprintf("%s [95%% CI]", eff_short(attr(st, "scale")))
  joint_w <- if (identical(scale_family(attr(st, "scale")), "gaussian")) "F" else "Wald"
  joint_tip <- sprintf(paste("Secondary test, unadjusted: joint (omnibus) %s test of all the arm's",
                             "treatment-by-time terms at once, in the continuous-time /",
                             "difference-in-differences (DiD) model."), joint_w)
  eff_tip <- if (identical(attr(st, "scale") %|0|% "odds_ratio", "odds_ratio")) tu_sub(TIPS$or_week)
  p_tip <- p_head_tip(p_head)
  unit <- attr(st, "unit") %|0|% "Units"
  tag_style <- function(v) if (nzchar(v)) list(fontWeight = 600) else list()
  # Compact on screen: the unit counts share one cell ("111 (25)"), short
  # headers with tooltips, the cluster column stays put while the arm
  # groups scroll. The CSV/XLSX/LaTeX downloads keep every column.
  refs <- d$clones_ref
  # Fits that did not converge: a dagger (with a tooltip) on the cluster,
  # on P values from the continuous-time model and on tags that rest on the
  # non-converged model; the note under the table explains it.
  nc <- if (is.null(st$not_converged)) rep("", nrow(st)) else st$not_converged
  dag <- "\u2020"
  cols <- list(
    cluster = reactable::colDef(name = "Cluster", minWidth = 86, sticky = "left",
      cell = function(v, i) if (nzchar(nc[i])) htmltools::tags$span(
        title = sprintf("Not converged: %s fit; interpret with caution.", nc[i]),
        class = "th-tip", v, dag) else v),
    not_converged = reactable::colDef(show = FALSE),
    pattern = reactable::colDef(name = "Pattern", minWidth = 128),
    clones_total = reactable::colDef(name = sprintf("%s (ref.)", unit), align = "right",
      minWidth = 96, header = tip_header(sprintf("%s in the cluster (in the reference arm)", unit)),
      cell = function(v, i) if (nzchar(refs[i])) sprintf("%s (%s)", v, refs[i]) else v),
    clones_ref = reactable::colDef(show = FALSE))
  # Cluster gets its own (unnamed) group: a group holding a sticky column
  # is sticky as a whole, so sharing one with Pattern would pin both.
  groups <- list(reactable::colGroup("", "cluster"),
                 reactable::colGroup("", c("pattern", "clones_total")))
  slope_bad <- grepl("continuous-time", nc, fixed = TRUE)
  bad_models <- lapply(nc, function(x) c("continuous", "did")[
    c(grepl("continuous-time", x, fixed = TRUE), grepl("difference-in-differences", x, fixed = TRUE))])
  for (a in arms) {
    tag_bad <- vapply(seq_len(nrow(st)), function(i)
      tag_unconverged(st[[paste0("tag__", a)]][i], bad_models[[i]]), logical(1))
    cols[[paste0("effect__", a)]] <- reactable::colDef(name = eff_head, minWidth = 136, align = "right",
      header = if (!is.null(eff_tip)) tip_header(eff_tip))
    # Bold + tint follow THIS arm's own P under the rule (p_sig_style_fn binds
    # the vector now; see tests/check_summary_table.R).
    cols[[paste0("p__", a)]] <- reactable::colDef(name = p_head, align = "right", minWidth = 82,
      header = if (!is.null(p_tip)) tip_header(p_tip),
      style = p_sig_style_fn(st[[paste0("pnum__", a)]], dark), footer = p_sig_key(dark),
      cell = local({ b <- slope_bad; function(v, i) if (isTRUE(b[i]) && nzchar(v)) paste0(v, dag) else v }))
    cols[[paste0("tag__", a)]] <- reactable::colDef(name = "Tag", minWidth = 88, style = tag_style,
      header = tip_header(TIPS$tags),
      cell = local({ b <- tag_bad; function(v, i) if (isTRUE(b[i]) && nzchar(v)) paste0(v, dag) else v }))
    # The level-and-shape test stays in the CSV/XLSX/LaTeX downloads only.
    cols[[paste0("omni_pkg__", a)]] <- reactable::colDef(show = FALSE)
    # wider when a joint test reads "not estimable" (the cell does not wrap)
    cols[[paste0("omni_int__", a)]] <- reactable::colDef(name = "Joint P (cont / DiD)",
      minWidth = if (any(grepl(NE_TEXT, st[[paste0("omni_int__", a)]], fixed = TRUE))) 184 else 128,
      align = "right", header = tip_header(joint_tip),
      style = list(whiteSpace = "nowrap"))
    groups[[length(groups) + 1]] <- reactable::colGroup(arm_label(a),
      paste0(c("effect__", "p__", "tag__", "omni_int__"), a),
      headerStyle = list(borderBottom = sprintf("3px solid %s", pal[[a]])))
  }
  reactable::reactable(d, columns = cols, columnGroups = groups, striped = TRUE,
                       compact = TRUE, highlight = TRUE, resizable = TRUE,
                       pagination = FALSE, theme = cyclo_reactable_theme(dark),
                       class = "cyclo-wide-table",
                       defaultColDef = reactable::colDef(headerStyle = list(
                         overflowWrap = "normal", wordBreak = "normal")))
}

mod_summary_server <- function(id, fit, rule, settings, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    res <- fit$analysis
    st <- shiny::reactive(summary_table(res(), rule()))
    # Empty state and the "Settings changed" line (mod_fit.R).
    fit_gate_server(output, session, fit)
    output$failed <- shiny::renderUI(failed_notice(res()))
    output$hm_head <- shiny::renderText(summary_headings(res())[["heat"]])
    output$table_head <- shiny::renderText(summary_headings(res())[["table"]])
    output$table <- reactable::renderReactable(summary_reactable(st(), dark()))
    # One line under the table when a fit did not converge (the daggers).
    output$conv_note <- shiny::renderUI(convergence_note_ui(res(), dagger = TRUE))
    output$caption <- shiny::renderUI({
      r <- res(); ref <- levels(r$data$treatment)[1]
      shiny::div(class = "small text-muted mb-2",
        sprintf(paste("Each arm versus %s. %s: slope %s per %s (95%% CI).",
                      "Tag: which model detects a difference (slope = continuous-time,",
                      "DiD = difference-in-differences)."),
                arm_label(ref), eff_short(res_scale(r)),
                if (is_gaussian(r)) "effect" else "odds ratio", tu()$unit))
    })

    # ---- heatmap of the primary test (heatmap_df in plots.R) ------------------
    hm_model <- shiny::reactive(input$hm_model %|0|% "continuous")
    heatmap_plot <- shiny::reactive(
      plot_omnibus_heatmap(res(), hm_model(), "int", rule(), dark()))
    shiny::observe(set_plot_height(session, "heatmap",
      heatmap_plot_height(length(res()$trajectories))))
    # Drawn only at the height set above (plot_size_guard(), plots.R; in the
    # cache key because bindCache() isolates the plot body), so it never snaps.
    output$heatmap <- shiny::renderPlot(heatmap_plot(), res = 100,
      alt = shiny::reactive(plot_alt_text("heatmap", res(), rule = rule(),
                                          model = hm_model(), test = "int"))) |>
      shiny::bindCache(fit$key(), hm_model(), rule(), dark(),
                       plot_size_guard(session, "heatmap",
                                       heatmap_plot_height(length(res()$trajectories))),
                       sizePolicy = exact_plot_size)
    # Like the Export downloads, the heatmap PNG is disabled while the fit is stale.
    shiny::observe(session$sendCustomMessage("cyclotraj-dl-toggle",
      list(ids = session$ns("dl_heatmap"), disabled = isTRUE(fit$stale()))))
    output$dl_heatmap <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_heatmap_%s_%s.png", hm_model(), rule()),
      content = function(f) ggplot2::ggsave(f,
        plot_omnibus_heatmap(res(), hm_model(), "int", rule(), FALSE),
        width = 8, height = 5.2, dpi = 150, bg = "white"))

    # Heatmap click -> Explore (app.R switches the tab).
    jump <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$hm_click, {
      d <- heatmap_df(res(), hm_model(), "int", rule())
      hit <- heatmap_tile_at(d, input$hm_click$x, input$hm_click$y)
      if (is.null(hit)) return()
      n <- (jump()$nonce %|0|% 0) + 1
      jump(list(trajectory = hit$trajectory, nonce = n))
    })

    tex <- shiny::reactive(latex_tabular(st()))
    output$tex <- shiny::renderText(tex())
    stem <- function(ext) paste0(export_stem(settings(), "cyclotraj_summary"), "_", rule(), ".", ext)
    output$dl_csv <- shiny::downloadHandler(filename = function() stem("csv"),
      content = function(f) utils::write.csv(summary_display(st()), f, row.names = FALSE))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() stem("xlsx"),
      content = function(f) writexl::write_xlsx(list(summary = summary_display(st())), f))
    output$dl_tex <- shiny::downloadHandler(filename = function() stem("tex"),
      content = function(f) writeLines(tex(), f))

    list(jump = jump)
  })
}
