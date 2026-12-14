# =============================================================================
# Summary table tab: cross-trajectory omnibus heatmap (click a tile to open
# Explore) above the one-row-per-trajectory table.
# Definitions only. Returns list(jump): a reactive list(trajectory, nonce) set
# by heatmap clicks.
# =============================================================================

mod_summary_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Summary table", icon = fontawesome::fa("table-list"), value = "summary",
    shiny::uiOutput(ns("failed")),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("border-all", a11y = "deco"),
                         " Which arms differ from the reference, by trajectory"),
      bslib::card_body(
        controls_row(
          shiny::radioButtons(ns("hm_model"), "Model", inline = TRUE,
            c("Continuous-time" = "continuous", "Difference-in-differences" = "did"))),
        shiny::uiOutput(ns("stale_note")),
        shiny::div(class = "small text-muted mb-1",
                   title = "Printed P values are unadjusted.",
                   "Click a tile to open it in Explore."),
        fixed_plot(ns("heatmap"), heatmap_plot_height(6),
                   click = shiny::clickOpts(ns("hm_click"))),
        shiny::div(shiny::downloadButton(ns("dl_heatmap"), "PNG", class = "btn-sm")))),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("table-list", a11y = "deco"), " One row per trajectory"),
      bslib::card_body(
        shiny::uiOutput(ns("caption")),
        reactable::reactableOutput(ns("table")),
        shiny::div(class = "d-flex gap-2 mt-2",
          shiny::downloadButton(ns("dl_csv"), "CSV", class = "btn-sm"),
          shiny::downloadButton(ns("dl_xlsx"), "XLSX", class = "btn-sm"),
          shiny::downloadButton(ns("dl_tex"), "LaTeX tabular", class = "btn-sm")),
        bslib::accordion(open = FALSE, class = "mt-2",
          bslib::accordion_panel("LaTeX preview",
            shiny::verbatimTextOutput(ns("tex")))))))
}

# Column definition shown as a header tooltip (title attribute).
tip_header <- function(tip) function(value)
  htmltools::tags$span(title = tip, class = "th-tip", value)

summary_reactable <- function(st, dark = FALSE) {
  if (!nrow(st)) return(app_reactable(data.frame(note = "No fitted trajectories."), dark = dark))
  arms <- attr(st, "arms"); rule <- attr(st, "rule")
  d <- summary_display(st)
  pal <- arm_palette(c(attr(st, "ref"), arms))   # full arm set: colours match the plots
  p_head <- if (identical(rule, "raw")) "P (unadjusted)" else "P (Holm)"
  eff_head <- sprintf("%s [95%% CI]", eff_short(attr(st, "scale")))
  tag_style <- function(v) if (nzchar(v)) list(fontWeight = 600) else list()
  cols <- list(
    trajectory = reactable::colDef(name = "Trajectory", minWidth = 90, sticky = "left"),
    pattern = reactable::colDef(name = "Pattern", minWidth = 175),
    clones_total = reactable::colDef(name = "Units", align = "right", maxWidth = 80),
    clones_ref = reactable::colDef(name = "In reference", align = "right", maxWidth = 100))
  groups <- list(reactable::colGroup(attr(st, "unit") %|0|% "Clones", c("clones_total", "clones_ref")))
  for (a in arms) {
    pn <- st[[paste0("pnum__", a)]]
    cols[[paste0("effect__", a)]] <- reactable::colDef(name = eff_head, minWidth = 150, align = "right")
    cols[[paste0("p__", a)]] <- reactable::colDef(name = p_head, align = "right", minWidth = 85,
      style = function(v, i) if (!is.na(pn[i]) && pn[i] < 0.05) list(fontWeight = 700, background = "#D9A44133") else list())
    cols[[paste0("tag__", a)]] <- reactable::colDef(name = "Tag", minWidth = 85, style = tag_style)
    # The level-and-shape test stays in the CSV/XLSX/LaTeX downloads only.
    cols[[paste0("omni_pkg__", a)]] <- reactable::colDef(show = FALSE)
    cols[[paste0("omni_int__", a)]] <- reactable::colDef(name = "Omnibus P, change over time (cont / DiD)", minWidth = 140, align = "right",
      header = tip_header(TIPS$omnibus))
    groups[[length(groups) + 1]] <- reactable::colGroup(arm_label(a),
      paste0(c("effect__", "p__", "tag__", "omni_int__"), a),
      headerStyle = list(borderBottom = sprintf("3px solid %s", pal[[a]])))
  }
  reactable::reactable(d, columns = cols, columnGroups = groups, striped = TRUE,
                       compact = TRUE, highlight = TRUE, resizable = TRUE,
                       pagination = FALSE, theme = cyclo_reactable_theme(dark))
}

mod_summary_server <- function(id, fit, rule, settings, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    res <- fit$analysis
    st <- shiny::reactive(summary_table(res(), rule()))
    output$failed <- shiny::renderUI(failed_notice(res()))
    output$stale_note <- shiny::renderUI(if (isTRUE(fit$stale()))
      shiny::div(class = "small text-warning mb-1", role = "status",
        fontawesome::fa("triangle-exclamation", a11y = "deco"),
        " Settings changed: these results are from the last fit. Press Fit models to update."))
    output$table <- reactable::renderReactable(summary_reactable(st(), dark()))
    output$caption <- shiny::renderUI({
      r <- res(); ref <- levels(r$data$treatment)[1]
      shiny::div(class = "small text-muted mb-2",
        sprintf(paste("Each arm versus %s. %s: slope %s per week (95%% CI).",
                      "Tag: which model detects a difference. Definitions in About."),
                arm_label(ref), eff_short(res_scale(r)),
                if (is_gaussian(r)) "effect" else "odds ratio"))
    })

    # ---- omnibus heatmap (change over time only, the package test) ----------
    hm_model <- shiny::reactive(input$hm_model %|0|% "continuous")
    heatmap_plot <- shiny::reactive(
      plot_omnibus_heatmap(res(), hm_model(), "int", rule(), dark()))
    shiny::observe(set_plot_height(session, "heatmap",
      heatmap_plot_height(length(res()$trajectories))))
    output$heatmap <- shiny::renderPlot(heatmap_plot(), res = 100,
      alt = shiny::reactive(plot_alt_text("heatmap", res(), rule = rule(),
                                          model = hm_model(), test = "int"))) |>
      shiny::bindCache(fit$key(), hm_model(), rule(), dark(), sizePolicy = exact_plot_size)
    # Like the Export downloads, the heatmap PNG is disabled while the fit is stale.
    shiny::observe(session$sendCustomMessage("cyclotraj-dl-toggle",
      list(ids = session$ns("dl_heatmap"), disabled = isTRUE(fit$stale()))))
    output$dl_heatmap <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_heatmap_%s_int.png", hm_model()),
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
