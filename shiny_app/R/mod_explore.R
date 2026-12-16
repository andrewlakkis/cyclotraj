# =============================================================================
# Explore-a-cluster tab. Four sub-tabs: Fits, Effects, Tables, Diagnostics.
# Definitions only. Returns list(traj): the selected cluster (reactive).
# =============================================================================

EXPLORE_TABLES <- c("Joint Wald tests (omnibus, secondary)" = "omnibus",
                    "Slopes, all pairs (Tukey)" = "slopes",
                    "Difference-in-differences, all pairs (Tukey)" = "did_all",
                    "Marginal means (emmeans)" = "emm",
                    "Effects versus the reference (both models)" = "effects")

# Fits help sentence; the noun follows the data (units, or subjects when each
# subject has one series).
fits_help_text <- function(structure = "nested") sprintf(paste(
  "Thin lines are observed %s; the colored line and band are the fit for a typical %s,",
  "solid for continuous-time and dashed for difference-in-differences, and disagreement",
  "between them means non-linear dynamics."),
  unit_noun(structure, 2), unit_noun(structure, 1))

mod_explore_ui <- function(id) {
  ns <- shiny::NS(id)
  dl <- function(nm, label = "CSV") shiny::downloadButton(ns(nm), label, class = "btn-sm")
  tab_title <- function(label, tip, id = NULL) shiny::tagList(label, info_tip(tip, id = id))
  tbl_panel <- function(value, ...) shiny::conditionalPanel(
    sprintf("input.tbl_which == '%s'", value), ns = ns, ...)
  bslib::nav_panel("Explore a cluster", icon = fontawesome::fa("magnifying-glass-chart"),
    value = "explore",
    fit_gated(ns,
    shiny::uiOutput(ns("failed")),
    shiny::uiOutput(ns("ne_note")),
    bslib::card(class = "explore-verdict-card",
      bslib::card_body(shiny::uiOutput(ns("verdict")), shiny::uiOutput(ns("badge")),
                       class = "py-2", fillable = FALSE)),
    # The cluster picker sits in the tab header (right of the sub-tabs), and
    # the header is sticky (app.css .explore-card), so both stay in view on
    # long pages.
    htmltools::tagAppendAttributes(class = "explore-card", bslib::navset_card_tab(
      id = ns("subtab"), full_screen = TRUE,
      bslib::nav_panel(tab_title("Fits", TIPS$fits, ns("fits_tip")), value = "fits",
        icon = fontawesome::fa("chart-area"),
        how_to_read(
          # The noun follows the data: units, or subjects with one series each.
          shiny::p(shiny::textOutput(ns("fits_help"), inline = TRUE))),
        controls_row(
          # continuous outcomes are drawn on the model scale, where the switch
          # has no effect, so it is shown for count (binomial) fits only
          shiny::conditionalPanel(sprintf("!output['%s']", ns("is_gauss")),
            bslib::input_switch(ns("log_y"), "Log scale (y)", TRUE))),
        # side by side from 1200 px; stacked below, where half width is too narrow
        bslib::layout_columns(col_widths = bslib::breakpoints(sm = c(12, 12, 12), xl = c(6, 6, 12)),
                              fill = FALSE,
          fixed_plot(ns("fit_cont"), fit_plot_height(4)),
          fixed_plot(ns("fit_did"), fit_plot_height(4)),
          fixed_plot(ns("emm"), 460)),
        shiny::div(class = "d-flex flex-wrap gap-2",
          dl("dl_fits", "Fits (PNG)"), dl("dl_emm_png", "Marginal means (PNG)"))),
      bslib::nav_panel(tab_title("Effects", TIPS$effects), value = "effects",
        icon = fontawesome::fa("arrows-left-right-to-line"),
        how_to_read(
          shiny::p("Each point compares one arm with the reference, with a 95% CI: right of",
            "the dashed line (forest) or above it (by ", tu_span("pt"), ") means a faster rise (or slower fall) than the reference. Filled",
            "points are significant under the sidebar rule.")),
        bslib::layout_columns(col_widths = c(12, 12), fill = FALSE,
          fixed_plot(ns("forest"), 420),
          fixed_plot(ns("did_week"), 340)),
        shiny::div(class = "d-flex flex-wrap gap-2 mb-2",
          dl("dl_forest", "Forest (PNG)"), dl("dl_did_week", shiny::span("DiD effect by ", tu_span("pt"), " (PNG)"))),
        shiny::h6(class = "mt-2", "Continuous-time: each arm versus the reference"),
        reactable::reactableOutput(ns("tbl_slopes_ref")), shiny::div(dl("dl_slopes_ref")),
        shiny::h6(class = "mt-3", "Difference-in-differences: each arm versus the reference, by ", tu_span("pt")),
        reactable::reactableOutput(ns("tbl_did")), shiny::div(dl("dl_did"))),
      bslib::nav_panel(tab_title("Tables", TIPS$tables), value = "tables",
        icon = fontawesome::fa("table"),
        how_to_read(
          shiny::p("P (raw) is unadjusted, P (Holm) is adjusted within this model and",
            "cluster, and P (Tukey) over all pairs of arms."),
          shiny::p("Joint tests of each arm's time terms; see About.")),
        controls_row(
          shiny::selectInput(ns("tbl_which"), "Table", EXPLORE_TABLES, width = "340px"),
          shiny::div(class = "pt-3", dl("dl_selected", "Download CSV"))),
        tbl_panel("omnibus",
          shiny::div(class = "small text-muted mb-1",
                     fontawesome::fa("triangle-exclamation", a11y = "deco"), " ",
                     shiny::textOutput(ns("joint_note"), inline = TRUE)),
          reactable::reactableOutput(ns("tbl_wald"))),
        tbl_panel("slopes",
          shiny::div(class = "small text-muted mb-1",
            "Continuous-time model, emtrends pairwise contrasts oriented as arm minus",
            "comparison arm; rows versus the reference come first. Effect per ", tu_span("unit"), " of one arm",
            "relative to the other (odds ratio for counts; ratio or difference in slope for",
            "continuous measurements)."),
          reactable::reactableOutput(ns("tbl_slopes"))),
        tbl_panel("did_all",
          shiny::div(class = "small text-muted mb-1",
            "Contrast of contrasts from emmeans: change between two ", tu_span("pts"), " in one arm minus",
            "the same change in another arm, Tukey-adjusted within each ", tu_span("pt"), " pair."),
          reactable::reactableOutput(ns("tbl_did_all"))),
        tbl_panel("emm",
          shiny::div(class = "small text-muted mb-1",
            "Difference-in-differences model marginal means for a typical unit (random",
            "effects at 0), in percent, with pointwise 95% CI."),
          reactable::reactableOutput(ns("tbl_emm"))),
        tbl_panel("effects",
          shiny::div(class = "small text-muted mb-1",
            "Every interaction coefficient of both models: each arm versus the reference.",
            "Holm adjustment is within each model."),
          reactable::reactableOutput(ns("tbl_effects")))),
      bslib::nav_panel(tab_title("Diagnostics", TIPS$diagnostics), value = "diagnostics",
        icon = fontawesome::fa("stethoscope"),
        how_to_read(
          shiny::p("A singular fit (a variance estimated at 0) is common for the subject",
            "term with few subjects per arm; P values may then be optimistic.")),
        shiny::uiOutput(ns("re_struct")),
        reactable::reactableOutput(ns("tbl_diag")),
        shiny::uiOutput(ns("fit_warnings")),
        shiny::h6(class = "mt-3", "Design check"),
        reactable::reactableOutput(ns("tbl_design"))),
      bslib::nav_spacer(),
      bslib::nav_item(shiny::uiOutput(ns("traj_ui"), class = "explore-traj"))))))
}

mod_explore_server <- function(id, fit, rule, data = NULL, dark = shiny::reactive(FALSE),
                               jump = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    fit_gate_server(output, session, fit)
    res <- fit$analysis
    available <- shiny::reactive(names(res()$trajectories))
    ref <- shiny::reactive(levels(res()$data$treatment)[1])
    rweek <- shiny::reactive(levels(res()$data$timepoint_cat)[1])
    subject <- shiny::reactive(identical(analysis_structure(res()), "subject"))
    output$fits_help <- shiny::renderText(fits_help_text(analysis_structure(res())))
    gauss <- shiny::reactive(is_gaussian(res()))
    output$is_gauss <- shiny::reactive(isTRUE(tryCatch(gauss(), error = function(e) FALSE)))
    shiny::outputOptions(output, "is_gauss", suspendWhenHidden = FALSE)
    sc <- shiny::reactive(res_scale(res()))
    ylab <- shiny::reactive(if (gauss()) model_scale_label(res()$data)
                            else if (subject()) SUBJECT_FREQ_YLAB else FREQ_YLAB)
    emm_ylab <- shiny::reactive(if (gauss()) emm_scale_label(res()$data) else ylab())
    output$joint_note <- shiny::renderText(joint_note(res_family(res()), res()))
    # The Fits tab tooltip follows the family: a continuous outcome is not a
    # frequency.
    shiny::observe({
      txt <- fits_tip(isTRUE(tryCatch(gauss(), error = function(e) FALSE)))
      bslib::update_tooltip("fits_tip", txt)
      session$sendCustomMessage("cyclo-tip-aria", list(id = session$ns("fits_tip"), text = txt))
    })
    # Table picker wording follows the family (joint F tests for Gaussian fits).
    shiny::observeEvent(gauss(), {
      ch <- EXPLORE_TABLES
      if (gauss()) names(ch)[ch == "omnibus"] <- "Joint F tests (omnibus, Satterthwaite)"
      shiny::updateSelectInput(session, "tbl_which", choices = ch,
                               selected = input$tbl_which %|0|% "omnibus")
    }, ignoreInit = TRUE)
    log_y <- shiny::reactive(if (is.null(input$log_y)) TRUE else isTRUE(input$log_y))

    output$failed <- shiny::renderUI(failed_notice(res()))

    # The selection lives here so that a heatmap click can set it before the
    # selector has ever been rendered.
    selected <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$traj, selected(input$traj), ignoreInit = FALSE)
    shiny::observeEvent(jump(), {
      j <- jump()$trajectory
      if (is.null(j)) return()
      selected(j)
      shiny::updateSelectInput(session, "traj", selected = j)
      bslib::nav_select("subtab", "fits", session = session)
    })

    output$traj_ui <- shiny::renderUI({
      av <- available(); r <- res()
      # Compact, one line: it sits in the sticky tab header.
      note <- function(txt) shiny::span(class = "small text-muted", txt)
      if (!length(av)) return(note("No cluster could be fitted."))
      if (!"trajectory" %in% names(r$data))
        return(note(label_tip(ALL_UNITS_LABEL,
          "No cluster column; all units are analyzed together.")))
      cur <- shiny::isolate(selected())
      shiny::div(class = "explore-traj-row",
        shiny::tags$label(class = "form-label fw-bold mb-0", `for` = ns("traj"),
                          fontawesome::fa("chart-line", a11y = "deco"), " Cluster"),
        shiny::selectInput(ns("traj"), NULL, av, width = "11rem", selectize = FALSE,
                           selected = if (isTRUE(cur %in% av)) cur else av[1]),
        if (nrow(r$failed)) info_tip(sprintf(
          "Not fitted, so not listed: %s.", paste(cluster_label(r$failed$trajectory), collapse = ", "))))
    })

    cur_traj <- shiny::reactive({
      av <- available()
      shiny::req(length(av) > 0)
      if (identical(av, "all")) return("all")   # no cluster column, no selector
      v <- selected()
      if (is.null(v)) return(av[1])
      shiny::req(v %in% av)
      v
    })
    tr <- shiny::reactive(res()$trajectories[[cur_traj()]])
    sub_data <- shiny::reactive({
      d <- res()$data
      if ("trajectory" %in% names(d)) droplevels(d[d$trajectory == cur_traj(), , drop = FALSE]) else d
    })
    eff <- shiny::reactive({
      e <- res()$effects
      e[e$trajectory == cur_traj(), , drop = FALSE]
    })
    diag <- shiny::reactive({
      dg <- res()$diagnostics
      dg[dg$trajectory == cur_traj(), , drop = FALSE]
    })
    tkey <- function() list(fit$key(), cur_traj(), dark())

    # Models of this cluster that failed lme4's convergence checks: chips
    # resting on them are drawn as outlines and a warning badge is shown.
    bad_models <- shiny::reactive({
      d <- diag()
      if (is.null(d) || !nrow(d)) return(character(0))
      unique(as.character(d$model[!(d$converged %in% TRUE)]))
    })
    output$verdict <- shiny::renderUI({
      tags <- agreement_tags(eff(), rule())
      verdict_chips(tags, ref(), rule(), bad_models = bad_models(), eff = eff())
    })
    output$badge <- shiny::renderUI(trajectory_badges(diag()))
    # Estimates that cannot be estimated in this cluster (complete
    # separation, empty or constant cells, or the generic guard).
    output$ne_note <- shiny::renderUI(not_estimable_note(eff(), tr()))

    # ---- plots: builders take `dark`; downloads always use the light version ----
    b_cont <- function(dk) plot_fit(sub_data(), tr()$continuous, "Continuous-time fit",
                                    ylab = ylab(), log_y = log_y(), dark = dk)
    b_did <- function(dk) plot_fit(sub_data(), tr()$did, "Difference-in-differences fit",
                                   ylab = ylab(), log_y = log_y(), dark = dk)
    b_emm <- function(dk) plot_emm(tr(), emm_ylab(), log_y(), dk)
    b_forest <- function(dk) plot_forest_vs_ref(eff(), ref(), rule(), rweek(), dk, scale = sc())
    b_week <- function(dk) plot_did_by_week(eff(), ref(), rule(), rweek(), dk, scale = sc())
    alt <- function(type) shiny::reactive(plot_alt_text(type, res(), cur_traj(), rule()))

    # Heights scale with the number of facets or rows (ui_helpers.R), so the
    # plots never collapse inside the fillable card.
    n_arms <- shiny::reactive(nlevels(droplevels(sub_data()$treatment)))
    shiny::observe(set_plot_height(session, "fit_cont", fit_plot_height(n_arms())))
    shiny::observe(set_plot_height(session, "fit_did", fit_plot_height(n_arms())))
    forest_h <- function() forest_plot_height(eff(), ref(), rule(), rweek(), sc(),
      session$clientData[[paste0("output_", session$ns("forest"), "_width")]])
    shiny::observe(set_plot_height(session, "forest", forest_h()))
    # The fit plots and the forest are drawn only at the height set for them
    # (plot_size_guard(), in the cache key because bindCache() isolates the
    # plot body), so they never draw at the old size and snap.
    output$fit_cont <- shiny::renderPlot(b_cont(dark()), res = 100, alt = alt("fit_cont")) |>
      shiny::bindCache(tkey(), "cont", log_y(),
                       plot_size_guard(session, "fit_cont", fit_plot_height(n_arms())),
                       sizePolicy = exact_plot_size)
    output$fit_did <- shiny::renderPlot(b_did(dark()), res = 100, alt = alt("fit_did")) |>
      shiny::bindCache(tkey(), "did", log_y(),
                       plot_size_guard(session, "fit_did", fit_plot_height(n_arms())),
                       sizePolicy = exact_plot_size)
    output$emm <- shiny::renderPlot(b_emm(dark()), res = 100, alt = alt("emm")) |>
      shiny::bindCache(tkey(), "emm", log_y(), sizePolicy = exact_plot_size)
    output$forest <- shiny::renderPlot(b_forest(dark()), res = 100, alt = alt("forest")) |>
      shiny::bindCache(tkey(), "forest", rule(), plot_size_guard(session, "forest", forest_h()),
                       sizePolicy = exact_plot_size)
    output$did_week <- shiny::renderPlot(b_week(dark()), res = 100, alt = alt("did_week")) |>
      shiny::bindCache(tkey(), "did_week", rule(), sizePolicy = exact_plot_size)

    fname <- function(x) paste0(gsub("[^A-Za-z0-9]+", "_", cluster_label(cur_traj())), "_", x)
    png_dl <- function(name, build, w, h) shiny::downloadHandler(
      filename = function() fname(name),
      content = function(f) ggplot2::ggsave(f, build(), width = w, height = h, dpi = 150, bg = "white"))
    output$dl_fits <- png_dl("fits.png", function()
      patchwork::wrap_plots(b_cont(FALSE), b_did(FALSE), ncol = 2), 14, 5.5)
    output$dl_emm_png <- png_dl("marginal_means.png", function() b_emm(FALSE), 7, 5)
    output$dl_forest <- png_dl("forest.png", function() b_forest(FALSE), 10, 4.5)
    output$dl_did_week <- png_dl("did_by_week.png",
                                 function() b_week(FALSE), 10, 3.8)

    # ---- tables ----
    wald_df <- shiny::reactive(wald_table_df(res()$omnibus, cur_traj(), ref()))
    with_scale <- function(d) { attr(d, "scale") <- sc(); d }
    slopes_df <- shiny::reactive(with_scale(slopes_table_df(slopes_vs_ref(tr(), ref()), ref())))
    slopes_ref_df <- shiny::reactive(slopes_ref_table_df(eff(), ref()))
    did_df <- shiny::reactive(with_scale(did_ref_table_df(did_vs_ref(tr(), ref()), ref())))
    did_all_df <- shiny::reactive(did_all_table_df(tr()$did_contrasts,
                                                   levels(tr()$did@frame$treatment), ref(),
                                                   est = did_contrast_estimable(tr())))
    emm_df <- shiny::reactive(emm_table_df(tr()$emmeans, ref(), est = emm_estimable(tr())))
    effects_df <- shiny::reactive(effects_table_df(eff(), ref(), sc()))

    output$tbl_slopes_ref <- reactable::renderReactable(slopes_ref_reactable(slopes_ref_df(), dark(), sc()))
    output$tbl_did <- reactable::renderReactable(did_ref_reactable(did_df(), dark()))
    output$tbl_wald <- reactable::renderReactable(wald_reactable(wald_df(), dark()))
    output$tbl_slopes <- reactable::renderReactable(slopes_reactable(slopes_df(), dark()))
    output$tbl_did_all <- reactable::renderReactable(did_all_reactable(did_all_df(), dark(), sc()))
    output$tbl_emm <- reactable::renderReactable(
      emm_reactable(emm_df(), if (subject()) "subject" else "unit", dark(),
                    label = if (gauss()) emm_ylab() else NULL))
    output$tbl_effects <- reactable::renderReactable(effects_reactable(effects_df(), dark(), sc()))
    output$re_struct <- shiny::renderUI(shiny::div(class = "small mb-2",
      shiny::tags$b("Model: "), paste0(analysis_re_label(res()), ".")))
    output$tbl_diag <- reactable::renderReactable(diag_reactable(diag_table_df(diag()), dark()))
    output$fit_warnings <- shiny::renderUI(
      fit_warnings_ui(res()$warnings[[cur_traj()]], diag()))
    output$tbl_design <- reactable::renderReactable({
      dc <- if (is.null(data)) NULL else tryCatch(data$design(), error = function(e) NULL)
      if (is.null(dc) || !nrow(dc))
        return(app_reactable(data.frame(message = "No design check available."), dark = dark()))
      design_reactable(dc[dc$scope %in% c("overall", cur_traj()), , drop = FALSE], dark())
    })

    csv_dl <- function(name, data_fun) shiny::downloadHandler(
      filename = function() fname(paste0(name, ".csv")),
      content = function(f) utils::write.csv(data_fun(), f, row.names = FALSE))
    output$dl_slopes_ref <- csv_dl("slopes_vs_reference", function()
      { e <- eff(); export_names(e[e$model == "slope", , drop = FALSE], res()) })
    output$dl_did <- csv_dl("did_vs_reference", function()
      export_names(did_vs_ref(tr(), ref()), res()))
    which_tbl <- shiny::reactive(input$tbl_which %|0|% "omnibus")
    output$dl_selected <- shiny::downloadHandler(
      filename = function() fname(paste0(switch(which_tbl(),
        omnibus = if (gauss()) "joint_f" else "joint_wald", slopes = "slopes_all_pairs_tukey",
        did_all = "did_all_pairs_tukey",
        emm = if (gauss()) "marginal_means" else "marginal_means_percent",
        effects = "effects_vs_reference"), ".csv")),
      content = function(f) utils::write.csv(switch(which_tbl(),
        omnibus = wald_df(), slopes = export_names(slopes_vs_ref(tr(), ref()), res()),
        did_all = did_contrasts_flagged(tr()), emm = unit_colnames(emm_df()),
        effects = export_names(eff(), res())), f, row.names = FALSE))

    list(traj = cur_traj)
  })
}

# Short note above the Explore cards when some estimates of the cluster are
# not estimable: which arm-by-week cells caused it (from the fitted model's own
# rows), that those rows show "not estimable", and that they are left out of
# the Holm adjustment. NULL when everything is estimable.
not_estimable_note <- function(eff, tr = NULL) {
  if (is.null(eff) || !nrow(eff) || all(row_estimable(eff))) return(NULL)
  cells <- if (is.null(tr)) NULL else
    tryCatch(model_degenerate_cells(tr$did), error = function(e) NULL)
  what <- c("all zero" = "all counts are 0", "all total" = "all counts equal the total",
            "empty" = "no rows", "no variation" = "every value is the same")
  cause <- if (!is.null(cells) && nrow(cells)) {
    paste0(paste(sprintf("%s at %s %s (%s)", arm_label(cells$treatment), tu()$pt, cells$timepoint,
                         unname(what[cells$kind])), collapse = "; "), ".",
           if (any(cells$kind %in% c("all zero", "all total")))
             paste(" With counts all at 0 (or all at the total) the model cannot estimate a",
                   "change there (complete separation)."),
           if (any(cells$kind == "no variation"))
             " With no variation in a cell the model has nothing to compare there.")
  } else "Some estimates or their standard errors are too large to be reliable."
  n <- sum(!row_estimable(eff))
  shiny::div(class = "alert alert-warning small py-2 px-3 mb-2", role = "status",
    fontawesome::fa("triangle-exclamation", a11y = "deco"), " ",
    shiny::tags$b("Not estimable: "), cause,
    sprintf(paste(" %d %s shown as \"not estimable\" (no estimate, CI, or P) and",
                  "left out of the Holm adjustment."),
            n, if (n == 1) "estimate that depends on it is" else "estimates that depend on them are"))
}
