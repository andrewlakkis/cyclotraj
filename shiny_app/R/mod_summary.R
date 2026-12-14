# =============================================================================
# Summary table tab: one row per trajectory.
# Definitions only.
# =============================================================================

mod_summary_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Summary table", icon = fontawesome::fa("table-list"), value = "summary",
    shiny::uiOutput(ns("failed")),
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
    cols[[paste0("omni_pkg__", a)]] <- reactable::colDef(name = "Omnibus P, level and shape (cont / DiD)", minWidth = 130, align = "right")
    cols[[paste0("omni_int__", a)]] <- reactable::colDef(name = "Omnibus P, change over time (cont / DiD)", minWidth = 140, align = "right")
    groups[[length(groups) + 1]] <- reactable::colGroup(arm_label(a),
      paste0(c("effect__", "p__", "tag__", "omni_int__", "omni_pkg__"), a),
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
    output$table <- reactable::renderReactable(summary_reactable(st(), dark()))
    output$caption <- shiny::renderUI({
      r <- res(); ref <- levels(r$data$treatment)[1]
      if (is_gaussian(r)) {
        sc <- res_scale(r)
        return(shiny::div(class = "small text-muted mb-2",
          sprintf(paste0("Each arm versus the reference arm %s (reference week %s). %s: continuous-time",
                         " %s with unadjusted Satterthwaite 95%% CI; P: %s; Tag: which model(s)",
                         " detect a difference (both / slope only / DiD only). Omnibus P: change over time only (joint F test,",
                         " Satterthwaite; interaction terms) and level and shape (also the reference-week difference),",
                         " unadjusted. Pattern from the pooled observed mean of the modelled outcome by week. Model: %s."),
                  arm_label(ref), levels(r$data$timepoint_cat)[1], eff_short(sc),
                  tolower(eff_label(sc, "slope")), rule_text(rule()), analysis_re_label(r))))
      }
      shiny::div(class = "small text-muted mb-2",
        sprintf(paste0("Each arm versus the reference arm %s (reference week %s). OR/wk: continuous-time",
                       " slope odds ratio per week with unadjusted Wald 95%% CI; P: %s; Tag: which model(s)",
                       " detect a difference (both / slope only / DiD only). Omnibus P: change over time only (joint Wald",
                       " on the interaction terms, %s) and level and shape (also the reference-week difference, %s),",
                       " unadjusted. Pattern from the pooled observed mean by week. Model: %s."),
                arm_label(ref), levels(r$data$timepoint_cat)[1], rule_text(rule()),
                omni_df_text(r, "int"), omni_df_text(r, "pkg"), analysis_re_label(r)))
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
  })
}
