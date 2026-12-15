# =============================================================================
# Across-trajectories tab: one arm's slope effect in every trajectory.
# Definitions only.
# =============================================================================

mod_across_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Across trajectories", icon = fontawesome::fa("layer-group"), value = "across",
    fit_gated(ns, bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("layer-group", a11y = "deco"),
                         " How does one treatment act across trajectories?"),
      bslib::card_body(
        controls_row(shiny::uiOutput(ns("arm_ui"))),
        shiny::uiOutput(ns("caption")),
        bslib::layout_columns(col_widths = 12,
          shiny::div(fixed_plot(ns("forest"), across_plot_height(6)),
                     shiny::downloadButton(ns("dl_forest"), "PNG", class = "btn-sm")))))))
}

mod_across_server <- function(id, fit, rule, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    fit_gate_server(output, session, fit)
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
    # Drawn only at the height set above (plot_size_guard(), in the cache key
    # because bindCache() isolates the plot body), so it never snaps.
    output$forest <- shiny::renderPlot(forest_plot(), res = 100,
      alt = shiny::reactive(plot_alt_text("across", fit$analysis(), rule = rule(), arm = arm()))) |>
      shiny::bindCache(fit$key(), arm(), rule(), dark(),
                       plot_size_guard(session, "forest",
                                       across_plot_height(length(fit$analysis()$trajectories))),
                       sizePolicy = exact_plot_size)
    output$dl_forest <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_across_%s.png", gsub("[^A-Za-z0-9]+", "_", arm())),
      content = function(f) ggplot2::ggsave(f, plot_arm_across(fit$analysis(), arm(), rule(), FALSE),
                                            width = 8, height = 5,
                                            dpi = 150, bg = "white"))

    # The reading hint (which side means a faster rise, what the text labels
    # mean, and "DiD" when a "DiD only" label is drawn) is the plot's own
    # subtitle, so it also travels with the PNG; the caption only carries the
    # convergence note.
    output$caption <- shiny::renderUI(convergence_note_ui(fit$analysis()))
  })
}
