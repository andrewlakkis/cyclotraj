# =============================================================================
# Across-trajectories tab: one arm's slope effect in every trajectory.
# Definitions only.
# =============================================================================

mod_across_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Across trajectories", icon = fontawesome::fa("layer-group"), value = "across",
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("layer-group", a11y = "deco"),
                         " How does one treatment act across trajectories?"),
      bslib::card_body(controls_row(shiny::uiOutput(ns("arm_ui")))),
      bslib::layout_columns(col_widths = c(8, 4),
        shiny::div(fixed_plot(ns("forest"), across_plot_height(6)),
                   shiny::downloadButton(ns("dl_forest"), "PNG", class = "btn-sm")),
        bslib::card(bslib::card_header(fontawesome::fa("lightbulb", a11y = "deco"), " Reading this"),
                    shiny::uiOutput(ns("note"))))))
}

mod_across_server <- function(id, fit, rule, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ref <- shiny::reactive(levels(fit$analysis()$data$treatment)[1])
    arms <- shiny::reactive({
      lev <- levels(fit$analysis()$data$treatment)
      setdiff(arm_display_order(lev, lev[1]), lev[1])
    })

    output$arm_ui <- shiny::renderUI({
      a <- arms()
      if (!length(a)) return(NULL)
      cur <- shiny::isolate(input$arm)
      sel <- if (isTRUE(cur %in% a)) cur else a[1]
      shiny::selectInput(session$ns("arm"), "Treatment arm", choices = arm_choices(a, ref()),
                         selected = sel, width = "240px")
    })

    # When the arm set changes (another dataset or reference arm), a selection
    # that is no longer valid is reset to the first arm, both in the selector
    # (even while this tab is hidden) and in the value used by the plot, so a
    # stale input never blocks the forest plot.
    shiny::observeEvent(arms(), {
      a <- arms()
      if (length(a) && !isTRUE(input$arm %in% a))
        shiny::updateSelectInput(session, "arm", choices = arm_choices(a, ref()), selected = a[1])
    }, ignoreInit = TRUE)

    arm <- shiny::reactive({
      a <- arms(); shiny::req(length(a) > 0)
      v <- input$arm
      if (isTRUE(v %in% a)) v else a[1]
    })

    forest_plot <- shiny::reactive(plot_arm_across(fit$analysis(), arm(), rule(), dark()))
    shiny::observe(set_plot_height(session, "forest",
      across_plot_height(length(fit$analysis()$trajectories))))
    output$forest <- shiny::renderPlot(forest_plot(), res = 100,
      alt = shiny::reactive(plot_alt_text("across", fit$analysis(), rule = rule(), arm = arm()))) |>
      shiny::bindCache(fit$key(), arm(), rule(), dark(), sizePolicy = exact_plot_size)
    output$dl_forest <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_across_%s.png", gsub("[^A-Za-z0-9]+", "_", arm())),
      content = function(f) ggplot2::ggsave(f, plot_arm_across(fit$analysis(), arm(), rule(), FALSE),
                                            width = 8, height = 5,
                                            dpi = 150, bg = "white"))

    output$note <- shiny::renderUI({
      res <- fit$analysis(); a <- arm()
      ref <- levels(res$data$treatment)[1]
      d <- arm_across_df(res, a, rule())
      if (is.null(d)) return(shiny::p("No slope effects available for this arm."))
      up <- sum(d$sig & d$log_or > 0); dn <- sum(d$sig & d$log_or < 0)
      sc <- res_scale(res); nul <- format(null_of(sc))
      what <- if (is_gaussian(res)) tolower(eff_label(sc, "slope")) else "slope odds ratio per week"
      did_only <- sum(d$tag %in% "DiD only")
      shiny::tagList(
        shiny::p(shiny::HTML(sprintf(
          "Each row is the continuous-time %s of <b>%s</b> versus %s in one trajectory, with an unadjusted %s 95%% CI. Right of %s means a steeper rise (or slower decline) than the reference; left of %s a steeper decline.",
          what, arm_label(a), arm_label(ref),
          if (is_gaussian(res)) "Satterthwaite" else "Wald", nul, nul))),
        shiny::p(shiny::HTML(sprintf(
          "Under %s, %s shows a <b>steeper rise than reference</b> in <b>%d</b> and a <b>steeper decline than reference</b> in <b>%d</b> trajectories%s.",
          rule_label(rule()), arm_label(a), up, dn,
          if (did_only) sprintf("; in %d more, only the difference-in-differences model detects a difference", did_only) else ""))),
        shiny::p(class = "small text-muted",
          "Filled points: significant under the sidebar rule; open points: not significant."))
    })
  })
}
