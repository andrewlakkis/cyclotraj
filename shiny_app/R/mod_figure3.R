# =============================================================================
# Summary figure tab (publication-style layout, rebuilt from the live fit).
# Definitions only.
# =============================================================================

mod_figure3_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Summary figure", icon = fontawesome::fa("chart-column"), value = "figure3",
    shiny::uiOutput(ns("failed")),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("chart-column", a11y = "deco"),
        " Observed series, marginal means and effects versus the reference",
        info_tip(TIPS$figure3)),
      bslib::card_body(
        how_to_read(
          shiny::p("One column per trajectory. Row A shows the observed series of every",
            "unit (grey) and, for each arm, the difference-in-differences marginal mean",
            "at each week with its 95% CI (a typical unit, random effects at 0)."),
          shiny::p("Row B has one row per arm, each compared with the reference arm as a",
            "ratio of odds ratios relative to the reference week. The line and band are",
            "the continuous-time model; the points are the difference-in-differences",
            "model. Filled points and solid lines are significant under the sidebar rule",
            "(by default Holm within each model and trajectory); open points and dashed",
            "lines are not. Text appears only where a difference is significant: the slope",
            "odds ratio per week and its P value, or, when only the difference-in-differences",
            "model detects it, the significant week(s). Bottom left of each cell: which",
            "model(s) detect a difference (both, slope only or DiD only); bottom right: the",
            "number of units in that arm.")),
        controls_row(
          shiny::uiOutput(ns("arms_ui")),
          bslib::input_switch(ns("log_y"), "Log scale (y)", TRUE)),
        shiny::uiOutput(ns("caption")),
        # Width follows the card (at least FIG3_MIN_WIDTH px, scrolling below
        # that); height follows the width so the layout keeps its print aspect.
        shiny::div(class = "fig3-scroll",
          shiny::plotOutput(ns("plot"), width = "100%",
                            height = sprintf("%dpx", fig3_height_px(1300, 6, 3)), fill = FALSE)),
        shiny::div(class = "d-flex gap-2",
          shiny::downloadButton(ns("dl_png"), "PNG (300 dpi)", class = "btn-sm"),
          shiny::downloadButton(ns("dl_pdf"), "PDF", class = "btn-sm")))))
}

mod_figure3_server <- function(id, fit, rule, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    res <- fit$analysis
    ref <- shiny::reactive(levels(res()$data$treatment)[1])
    non_ref <- shiny::reactive(setdiff(arm_display_order(levels(res()$data$treatment), ref()), ref()))

    output$failed <- shiny::renderUI(failed_notice(res()))

    output$arms_ui <- shiny::renderUI({
      a <- non_ref()
      if (!length(a)) return(NULL)
      cur <- shiny::isolate(input$arms)
      sel <- if (length(intersect(cur, a))) intersect(cur, a) else a
      shiny::checkboxGroupInput(session$ns("arms"), "Arms shown", choices = arm_choices(a, ref()),
                                selected = sel, inline = TRUE)
    })
    # A selection left over from another dataset (no arm still valid) falls
    # back to every arm instead of silently dropping row B.
    arms <- shiny::reactive({
      a <- non_ref(); v <- input$arms
      keep <- intersect(a, v)
      if (is.null(v) || !length(keep)) a else keep
    })
    log_y <- shiny::reactive(if (is.null(input$log_y)) TRUE else isTRUE(input$log_y))

    build <- function(dk) {
      shiny::req(length(res()$trajectories) > 0)
      # The summary figure is built for binomial fits (ratios of odds ratios);
      # the tab is hidden for Gaussian fits.
      shiny::req(!is_gaussian(res()))
      plot_figure3(res(), rule(), arms = arms(), log_y = log_y(), base_size = 12, dark = dk)
    }
    fig <- shiny::reactive(build(FALSE))
    # The browser sizes the plot from its width (www/plot_size.js, same formula
    # as fig3_height_px()); the server sends the trajectory and arm counts.
    shiny::observe(session$sendCustomMessage("cyclo-fig3-size", list(
      id = session$ns("plot"), n_traj = length(res()$trajectories),
      n_arms = max(1L, length(arms())), min_width = FIG3_MIN_WIDTH)))
    output$plot <- shiny::renderPlot(build(dark()), res = 100,
      alt = shiny::reactive(plot_alt_text("figure3", res(), rule = rule()))) |>
      shiny::bindCache(fit$key(), rule(), arms(), log_y(), dark(), sizePolicy = exact_plot_size)

    output$caption <- shiny::renderUI({
      r <- res()
      shiny::div(class = "small text-muted mb-1",
        shiny::tags$b("Significance: "),
        if (identical(rule(), "raw")) "unadjusted P < 0.05" else paste0(HOLM_RULE_TEXT, ", P < 0.05"),
        ". ", shiny::tags$b("Reference arm: "), arm_label(ref()), ". ",
        shiny::tags$b("Reference week: "), levels(r$data$timepoint_cat)[1], ". ",
        shiny::tags$b("Model: "), analysis_re_label(r), ". ",
        "Row B shows ratios of odds ratios (week t vs the reference week) on a log scale.")
    })

    fname <- function(ext) safe_filename(sprintf("cyclotraj_summary_figure_%s_%s.%s", ref(), rule(), ext))
    dl <- function(type) shiny::downloadHandler(
      filename = function() fname(type),
      content = function(f) save_figure3(fig(), f, length(res()$trajectories),
                                         max(1, length(arms())), type))
    output$dl_png <- dl("png")
    output$dl_pdf <- dl("pdf")
  })
}
