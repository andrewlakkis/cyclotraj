# =============================================================================
# Summary figure tab (publication-style layout, rebuilt from the live fit).
# Definitions only.
# =============================================================================

mod_figure3_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Summary figure", icon = fontawesome::fa("chart-column"), value = "figure3",
    fit_gated(ns,
    shiny::uiOutput(ns("failed")),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("chart-column", a11y = "deco"),
        " Observed series, marginal means and effects versus the reference",
        info_tip(TIPS$figure3)),
      bslib::card_body(
        how_to_read(
          shiny::p("Row A: observed series and marginal means by arm. Row B: each arm",
            "versus the reference; filled points are significant.",
            shiny::textOutput(ns("gloss"), inline = TRUE))),
        controls_row(
          shiny::uiOutput(ns("arms_ui")),
          bslib::input_switch(ns("log_y"), "Log scale (y)", TRUE)),
        shiny::uiOutput(ns("caption")),
        # Width follows the card (at least FIG3_MIN_WIDTH px, scrolling below
        # that); height follows the width so the layout keeps its print aspect.
        # .fig3-wrap carries the scroll cue (edge fade and chevron buttons,
        # www/plot_size.js) shown while part of the figure is hidden.
        # Spinners near the top of the (tall) figure box, where they are in
        # view: Shiny's busy spinner while drawing, and .cyclo-sizing while
        # plot_size.js holds back an image drawn at another size.
        shiny::tags$style(shiny::HTML(sprintf(paste0(
          "#%1$s.recalculating::after{inset:auto;top:96px;left:calc(50%% - 16px);}",
          "#%1$s.cyclo-sizing{position:relative;}",
          "#%1$s.cyclo-sizing::after{content:'';position:absolute;top:96px;left:calc(50%% - 16px);",
          "width:32px;height:32px;border:4px solid var(--bs-primary);border-right-color:transparent;",
          "border-radius:50%%;animation:.75s linear infinite spinner-border;}"), ns("plot")))),
        shiny::div(class = "fig3-wrap",
          # Zero-height sticky bar: the chevron buttons stay at mid-screen
          # beside the figure while the page scrolls.
          shiny::div(class = "fig3-navbar",
            shiny::tags$button(type = "button", class = "btn btn-sm fig3-nav fig3-left",
                               title = "Scroll left", `aria-label` = "Scroll the figure left",
                               fontawesome::fa("chevron-left", a11y = "deco")),
            shiny::tags$button(type = "button", class = "btn btn-sm fig3-nav fig3-right",
                               title = "Scroll right to see the rest", `aria-label` = "Scroll the figure right",
                               fontawesome::fa("chevron-right", a11y = "deco"))),
          shiny::div(class = "fig3-scroll",
            shiny::plotOutput(ns("plot"), width = "100%",
                              height = sprintf("%dpx", fig3_height_px(1300, 6, 3)), fill = FALSE))),
        shiny::div(class = "d-flex gap-2",
          shiny::downloadButton(ns("dl_png"), "PNG (300 dpi)", class = "btn-sm"),
          shiny::downloadButton(ns("dl_pdf"), "PDF", class = "btn-sm"))))))
}

mod_figure3_server <- function(id, fit, rule, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    fit_gate_server(output, session, fit)
    res <- fit$analysis
    ref <- shiny::reactive(levels(res()$data$treatment)[1])
    non_ref <- shiny::reactive(setdiff(arm_display_order(levels(res()$data$treatment), ref()), ref()))

    output$failed <- shiny::renderUI(failed_notice(res()))
    # One plain-words sentence on the row B effect, on the fit's own scale.
    output$gloss <- shiny::renderText({
      r <- tryCatch(res(), error = function(e) NULL)
      fig3_effect_gloss(if (is.null(r)) "odds_ratio" else res_scale(r))
    })
    shiny::outputOptions(output, "gloss", suspendWhenHidden = FALSE)

    # The user's ticks are kept only while the arm set is unchanged (a refit,
    # a rule change). A different dataset (another arm set) starts with every
    # arm ticked: keeping only the arms two datasets share would silently drop
    # the others (e.g. Combination after visiting the continuous example).
    last_arm_set <- shiny::reactiveVal(NULL)
    output$arms_ui <- shiny::renderUI({
      a <- non_ref()
      if (!length(a)) return(NULL)
      cur <- shiny::isolate(input$arms)
      same_set <- identical(sort(a), sort(shiny::isolate(last_arm_set())))
      last_arm_set(a)
      sel <- if (same_set && length(intersect(cur, a))) intersect(cur, a) else a
      shiny::checkboxGroupInput(session$ns("arms"), "Arms shown", choices = arm_choices(a, ref()),
                                selected = sel, inline = TRUE)
    })
    # Drawn while the tab is hidden too, so the controls above the figure are
    # in place when it opens (nothing shifts the figure down after).
    shiny::outputOptions(output, "arms_ui", suspendWhenHidden = FALSE)
    # A selection left over from another dataset (no arm still valid) falls
    # back to every arm instead of silently dropping row B.
    arms_in <- shiny::reactive({
      a <- non_ref(); v <- input$arms
      keep <- intersect(a, v)
      # Checkboxes still showing another dataset's arms (before arms_ui is
      # redrawn) count as "every arm", like the redrawn checkboxes will.
      if (is.null(v) || !length(keep) || length(setdiff(v, a))) a else keep
    })
    # Changes only when the arm set does: the checkboxes reporting the same
    # arms on first showing the tab must not redraw the figure.
    arms_rv <- shiny::reactiveVal(NULL)
    shiny::observe({
      v <- arms_in()
      if (!identical(v, shiny::isolate(arms_rv()))) arms_rv(v)
    }, priority = 100)
    arms <- function() { a <- arms_rv(); if (is.null(a)) arms_in() else a }
    log_y <- shiny::reactive(if (is.null(input$log_y)) TRUE else isTRUE(input$log_y))
    # The log axis defaults by effect scale: off for an untransformed Gaussian
    # outcome (its marginal-mean CIs can reach below zero), on otherwise. Only
    # a change of scale resets it, so the user's choice survives refits.
    last_scale <- shiny::reactiveVal(NULL)
    shiny::observe({
      r <- tryCatch(res(), error = function(e) NULL)
      shiny::req(r)
      sc <- res_scale(r)
      if (!identical(sc, shiny::isolate(last_scale()))) {
        last_scale(sc)
        bslib::update_switch("log_y", value = !identical(sc, "difference"), session = session)
      }
    })

    build <- function(dk) {
      shiny::req(length(res()$trajectories) > 0)
      # Binomial and Gaussian fits alike: row B uses the analysis's effect
      # scale (res$scale), as Explore does.
      plot_figure3(res(), rule(), arms = arms(), log_y = log_y(), base_size = 13, dark = dk)
    }
    fig <- shiny::reactive(build(FALSE))
    # The browser sizes the plot from its width (www/plot_size.js, same formula
    # as fig3_height_px()); the server sends the trajectory and arm counts.
    shiny::observe(session$sendCustomMessage("cyclo-fig3-size", list(
      id = session$ns("plot"), n_traj = length(res()$trajectories),
      n_arms = max(1L, length(arms())), min_width = FIG3_MIN_WIDTH)))
    # Drawn only once the output has the height plot_size.js gives it for
    # its width (same formula), so the figure never draws small and snaps.
    # The guard sits in the cache key: bindCache() isolates the plot body.
    size_ok <- function() {
      w <- session$clientData[[paste0("output_", session$ns("plot"), "_width")]]
      shiny::req(is.numeric(w), cancelOutput = TRUE)
      plot_size_guard(session, "plot", fig3_height_px(w, length(res()$trajectories),
                                                      max(1L, length(arms()))))
    }
    output$plot <- shiny::renderPlot(build(dark()), res = 100,
      alt = shiny::reactive(plot_alt_text("figure3", res(), rule = rule()))) |>
      shiny::bindCache(fit$key(), rule(), arms(), log_y(), dark(), size_ok(),
                       sizePolicy = exact_plot_size)

    output$caption <- shiny::renderUI({
      r <- res()
      shiny::tagList(
        shiny::div(class = "small text-muted mb-1",
          sprintf("Reference: %s, %s %s. Significance: %s.",
                  arm_label(ref()), tu()$pt, levels(r$data$timepoint_cat)[1],
                  if (identical(rule(), "raw")) "unadjusted P < 0.05"
                  else paste0(HOLM_RULE_TEXT, ", P < 0.05"))),
        # Daggers in the figure mark results from these fits.
        convergence_note_ui(r, dagger = TRUE))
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
