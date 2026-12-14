# =============================================================================
# Explore-a-trajectory tab. Four sub-tabs: Fits, Effects, Tables, Diagnostics.
# Definitions only. Returns list(traj): the selected trajectory (reactive).
# =============================================================================

EXPLORE_TABLES <- c("Omnibus tests (joint Wald)" = "omnibus",
                    "Slopes, all pairs (Tukey)" = "slopes",
                    "Difference-in-differences, all pairs (Tukey)" = "did_all",
                    "Marginal means (emmeans)" = "emm",
                    "Effects versus the reference (both models)" = "effects")

mod_explore_ui <- function(id) {
  ns <- shiny::NS(id)
  dl <- function(nm, label = "CSV") shiny::downloadButton(ns(nm), label, class = "btn-sm")
  tab_title <- function(label, tip) shiny::tagList(label, info_tip(tip))
  tbl_panel <- function(value, ...) shiny::conditionalPanel(
    sprintf("input.tbl_which == '%s'", value), ns = ns, ...)
  bslib::nav_panel("Explore a trajectory", icon = fontawesome::fa("magnifying-glass-chart"),
    value = "explore",
    shiny::uiOutput(ns("failed")),
    bslib::layout_columns(
      fill = FALSE, col_widths = c(4, 8),
      bslib::card(bslib::card_body(shiny::uiOutput(ns("traj_ui")), class = "py-2",
                                   fillable = FALSE)),
      bslib::card(bslib::card_body(shiny::uiOutput(ns("verdict")),
                                   shiny::uiOutput(ns("badge")), class = "py-2",
                                   fillable = FALSE))),
    bslib::navset_card_tab(
      id = ns("subtab"), full_screen = TRUE,
      bslib::nav_panel(tab_title("Fits", TIPS$fits), value = "fits",
        icon = fontawesome::fa("chart-area"),
        how_to_read(
          shiny::p("Each panel shows one arm. Thin lines are the observed series of",
            "individual units; the coloured line and band are the model fit for a",
            "typical unit (random effects at 0) with a pointwise 95% confidence band."),
          shiny::p("The continuous-time fit (solid line) assumes a constant rate of change",
            "on the model scale (log odds for counts; the outcome or its log for continuous",
            "measurements). The difference-in-differences fit (dashed line, a point",
            "per week) estimates each week separately, so it can show spikes and dips.",
            "When the two agree, the trend is steady; when they differ, the dynamics are",
            "not linear. The marginal means put every arm on one chart.")),
        controls_row(
          # continuous outcomes are drawn on the model scale, where the switch
          # has no effect, so it is shown for count (binomial) fits only
          shiny::conditionalPanel(sprintf("!output['%s']", ns("is_gauss")),
            bslib::input_switch(ns("log_y"), "Log scale (y)", TRUE))),
        bslib::layout_columns(col_widths = c(6, 6, 12), fill = FALSE,
          fixed_plot(ns("fit_cont"), fit_plot_height(4)),
          fixed_plot(ns("fit_did"), fit_plot_height(4)),
          fixed_plot(ns("emm"), 460)),
        shiny::div(class = "d-flex flex-wrap gap-2",
          dl("dl_fits", "Fits (PNG)"), dl("dl_emm_png", "Marginal means (PNG)"))),
      bslib::nav_panel(tab_title("Effects", TIPS$effects), value = "effects",
        icon = fontawesome::fa("arrows-left-right-to-line"),
        how_to_read(
          shiny::p("Each point compares one arm with the reference arm. An effect above",
            "the null value (1 for odds ratios and ratios of geometric means, 0 for",
            "differences) means the arm rises faster (or falls more slowly) than the",
            "reference; below it means it falls faster. Horizontal lines are unadjusted",
            "95% confidence intervals."),
          shiny::p("Filled points are significant under the sidebar rule (by default Holm",
            "within this model and trajectory); open points are not. The by-week chart",
            "(ratio of odds ratios, ratio of geometric-mean fold changes, or difference in",
            "differences, following the outcome type)",
            "shows the difference-in-differences effect at each week relative to the",
            "reference week, where it equals the null value by definition.")),
        bslib::layout_columns(col_widths = c(12, 12), fill = FALSE,
          fixed_plot(ns("forest"), 420),
          fixed_plot(ns("did_week"), 340)),
        shiny::div(class = "d-flex flex-wrap gap-2 mb-2",
          dl("dl_forest", "Forest (PNG)"), dl("dl_did_week", "DiD effect by week (PNG)")),
        shiny::h6(class = "mt-2", "Continuous-time: each arm versus the reference"),
        reactable::reactableOutput(ns("tbl_slopes_ref")), shiny::div(dl("dl_slopes_ref")),
        shiny::h6(class = "mt-3", "Difference-in-differences: each arm versus the reference, by week"),
        reactable::reactableOutput(ns("tbl_did")), shiny::div(dl("dl_did"))),
      bslib::nav_panel(tab_title("Tables", TIPS$tables), value = "tables",
        icon = fontawesome::fa("table"),
        how_to_read(
          shiny::p("Pick a table. P (raw) is unadjusted, P (Holm) is adjusted within this",
            "model and trajectory, and P (Tukey) is adjusted over all pairwise comparisons",
            "of arms. For counts, estimates are on the log-odds scale (SE (log odds)) with",
            "Wald z statistics; for continuous measurements they are on the modelled outcome",
            "scale with Satterthwaite t statistics and degrees of freedom."),
          shiny::p("The package joint test (Wald chi-square for counts, F with Satterthwaite",
            "denominator df for continuous measurements) uses the change over time alone; the comparison",
            "columns also include the week 0 difference between arms (so they test level and shape",
            "together).")),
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
            "comparison arm; rows versus the reference come first. Effect per week of one arm",
            "relative to the other (odds ratio for counts; ratio or difference in slope for",
            "continuous measurements)."),
          reactable::reactableOutput(ns("tbl_slopes"))),
        tbl_panel("did_all",
          shiny::div(class = "small text-muted mb-1",
            "Contrast of contrasts from emmeans: change between two weeks in one arm minus",
            "the same change in another arm, Tukey-adjusted within each week pair."),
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
          shiny::p("A singular fit means a random-effect variance was estimated at 0; with",
            "few subjects per arm this is common for the subject term and is not a",
            "convergence failure. When the subject variance is about 0, P values for",
            "treatment effects may be optimistic."),
          shiny::p("Warnings are messages raised by lme4 while fitting this trajectory. The",
            "design check lists problems in the data for this trajectory and overall.")),
        shiny::uiOutput(ns("re_struct")),
        shiny::div(class = "small text-muted mb-1",
          "Converged is recomputed: a 'boundary (singular) fit' message alone is not",
          "a convergence failure (cyclotraj reports those fits as not converged)."),
        reactable::reactableOutput(ns("tbl_diag")),
        shiny::uiOutput(ns("fit_warnings")),
        shiny::h6(class = "mt-3", "Design check"),
        reactable::reactableOutput(ns("tbl_design")))))
}

mod_explore_server <- function(id, fit, rule, data = NULL, dark = shiny::reactive(FALSE),
                               jump = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    res <- fit$analysis
    available <- shiny::reactive(names(res()$trajectories))
    ref <- shiny::reactive(levels(res()$data$treatment)[1])
    rweek <- shiny::reactive(levels(res()$data$timepoint_cat)[1])
    subject <- shiny::reactive(identical(analysis_structure(res()), "subject"))
    gauss <- shiny::reactive(is_gaussian(res()))
    output$is_gauss <- shiny::reactive(isTRUE(tryCatch(gauss(), error = function(e) FALSE)))
    shiny::outputOptions(output, "is_gauss", suspendWhenHidden = FALSE)
    sc <- shiny::reactive(res_scale(res()))
    ylab <- shiny::reactive(if (gauss()) model_scale_label(res()$data)
                            else if (subject()) SUBJECT_FREQ_YLAB else FREQ_YLAB)
    emm_ylab <- shiny::reactive(if (gauss()) emm_scale_label(res()$data) else ylab())
    output$joint_note <- shiny::renderText(joint_note(res_family(res()), res()))
    # Table picker wording follows the family (joint F tests for Gaussian fits).
    shiny::observeEvent(gauss(), {
      ch <- EXPLORE_TABLES
      if (gauss()) names(ch)[ch == "omnibus"] <- "Omnibus tests (joint F, Satterthwaite)"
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
      if (!length(av)) return(shiny::helpText("No trajectory could be fitted."))
      if (!"trajectory" %in% names(r$data))
        return(shiny::helpText("No trajectory column; the whole dataset is one group."))
      cur <- shiny::isolate(selected())
      shiny::tagList(
        shiny::tags$label(class = "form-label fw-bold", `for` = ns("traj"),
                          fontawesome::fa("chart-line", a11y = "deco"), " Trajectory"),
        shiny::selectInput(ns("traj"), NULL, av, width = "100%", selectize = FALSE,
                           selected = if (isTRUE(cur %in% av)) cur else av[1]),
        if (nrow(r$failed)) shiny::helpText(class = "small", sprintf(
          "Not fitted, so not listed: %s.", paste(r$failed$trajectory, collapse = ", "))))
    })

    cur_traj <- shiny::reactive({
      av <- available()
      shiny::req(length(av) > 0)
      if (identical(av, "all")) return("all")   # no trajectory column, no selector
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

    output$verdict <- shiny::renderUI({
      tags <- agreement_tags(eff(), rule())
      verdict_chips(tags, ref(), rule())
    })
    output$badge <- shiny::renderUI(patient_re_badge(diag()))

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
    shiny::observe(set_plot_height(session, "forest", forest_plot_height(eff())))
    output$fit_cont <- shiny::renderPlot(b_cont(dark()), res = 100, alt = alt("fit_cont")) |>
      shiny::bindCache(tkey(), "cont", log_y(), sizePolicy = exact_plot_size)
    output$fit_did <- shiny::renderPlot(b_did(dark()), res = 100, alt = alt("fit_did")) |>
      shiny::bindCache(tkey(), "did", log_y(), sizePolicy = exact_plot_size)
    output$emm <- shiny::renderPlot(b_emm(dark()), res = 100, alt = alt("emm")) |>
      shiny::bindCache(tkey(), "emm", log_y(), sizePolicy = exact_plot_size)
    output$forest <- shiny::renderPlot(b_forest(dark()), res = 100, alt = alt("forest")) |>
      shiny::bindCache(tkey(), "forest", rule(), sizePolicy = exact_plot_size)
    output$did_week <- shiny::renderPlot(b_week(dark()), res = 100, alt = alt("did_week")) |>
      shiny::bindCache(tkey(), "did_week", rule(), sizePolicy = exact_plot_size)

    fname <- function(x) paste0(gsub("[^A-Za-z0-9]+", "_", cur_traj()), "_", x)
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
                                                   levels(tr()$did@frame$treatment), ref()))
    emm_df <- shiny::reactive(emm_table_df(tr()$emmeans, ref()))
    effects_df <- shiny::reactive(effects_table_df(eff(), ref(), sc()))

    output$tbl_slopes_ref <- reactable::renderReactable(slopes_ref_reactable(slopes_ref_df(), dark(), sc()))
    output$tbl_did <- reactable::renderReactable(did_ref_reactable(did_df(), dark()))
    output$tbl_wald <- reactable::renderReactable(wald_reactable(wald_df(), dark()))
    output$tbl_slopes <- reactable::renderReactable(slopes_reactable(slopes_df(), dark()))
    output$tbl_did_all <- reactable::renderReactable(did_all_reactable(did_all_df(), dark(), sc()))
    output$tbl_emm <- reactable::renderReactable(
      emm_reactable(emm_df(), if (subject()) "subject" else "clone", dark(),
                    label = if (gauss()) emm_ylab() else NULL))
    output$tbl_effects <- reactable::renderReactable(effects_reactable(effects_df(), dark(), sc()))
    output$re_struct <- shiny::renderUI(shiny::div(class = "small mb-2",
      shiny::tags$b("Model: "), analysis_re_label(res()), "."))
    output$tbl_diag <- reactable::renderReactable(diag_reactable(diag_table_df(diag()), dark()))
    output$fit_warnings <- shiny::renderUI({
      w <- res()$warnings[[cur_traj()]]
      if (!length(w)) return(shiny::div(class = "small text-muted mt-2",
        "No warnings were raised while fitting this trajectory."))
      shiny::div(class = "small mt-2", shiny::tags$b("Warnings raised while fitting:"),
                 shiny::tags$ul(lapply(w, shiny::tags$li)))
    })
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
        did_all = as.data.frame(tr()$did_contrasts), emm = emm_df(),
        effects = export_names(eff(), res())), f, row.names = FALSE))

    list(traj = cur_traj)
  })
}
