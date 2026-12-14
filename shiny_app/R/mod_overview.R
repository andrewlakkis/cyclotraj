# =============================================================================
# Overview tab: empty state (uploads), not-fitted state with a Fit button,
# compact summary strip, cross-trajectory omnibus heatmap (click a tile to
# open Explore), reading note. Definitions only.
# Returns list(jump): a reactive list(trajectory, nonce) set by heatmap clicks.
# =============================================================================

# Short labels; the degrees of freedom and test statistic live in TIPS$omnibus.
OMNIBUS_CHOICES <- c(
  "Change over time only" = "int",
  "Level and shape (adds the reference-week difference)" = "pkg")

# One item of the compact summary strip: icon, label, bold value.
stat_item <- function(label, value, icon) {
  shiny::span(class = "stat-item d-inline-flex align-items-baseline gap-1 text-nowrap",
    fontawesome::fa(icon, a11y = "deco"),
    label, shiny::tags$b(class = "stat-num", value))
}

# Button in the main panel that presses the sidebar "Fit models" task button,
# so busy state and fitting logic stay in one place (mod_data / mod_fit).
# The target id is the namespaced sidebar button (mod_data_ui("data"), id "fit").
# www/overview.js marks it busy and, once the results render, moves keyboard
# focus to the results heading (this button is removed with its card).
fit_main_button <- function(label = "Fit models", target = "data-fit") {
  shiny::tags$button(type = "button", class = "btn btn-primary fit-main-btn",
    `aria-controls` = target, `data-fit-target` = target,
    fontawesome::fa("play", a11y = "deco"), " ", label)
}

mod_overview_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Overview", icon = fontawesome::fa("gauge-high"), value = "overview",
    shiny::uiOutput(ns("empty_state")),
    shiny::conditionalPanel("output.show_main", ns = ns,
      shiny::uiOutput(ns("failed")),
      shiny::uiOutput(ns("validation")),
      # Compact one-line summary (replaces four large value boxes). The unit
      # count is hidden when it equals the subject count (one series per subject).
      shiny::div(class = "stat-strip d-flex flex-wrap align-items-baseline column-gap-4 row-gap-1 px-3 py-2 mb-2 rounded bg-body-tertiary small",
        role = "group", `aria-label` = "Data summary",
        stat_item(shiny::textOutput(ns("vb_patients_title"), inline = TRUE),
                  shiny::textOutput(ns("vb_patients"), inline = TRUE), "users"),
        shiny::span(class = "shiny-panel-conditional", `data-display-if` = "output.show_units",
          `data-ns-prefix` = ns(""), stat_item(shiny::textOutput(ns("vb_clones_title"), inline = TRUE),
                    shiny::textOutput(ns("vb_clones"), inline = TRUE), "dna")),
        stat_item("Trajectories", shiny::textOutput(ns("vb_traj"), inline = TRUE), "chart-line"),
        stat_item("Treatment arms", shiny::textOutput(ns("vb_arms"), inline = TRUE), "flask-vial")),
      shiny::uiOutput(ns("stale_note")),
      # Shown by www/overview.js while an automatic refit (Example source) runs.
      shiny::div(id = ns("autofit_note"), role = "status",
        class = "alert alert-info d-none align-items-center gap-2 py-2 mb-2",
        shiny::span(class = "spinner-border spinner-border-sm", `aria-hidden` = "true"),
        "Refitting with the new settings; the results below are from the previous fit."),
      # Side by side only on wide screens; below 1400px the heatmap gets the
      # full width (its tile labels collide when narrower than about 550px).
      bslib::layout_columns(
        col_widths = bslib::breakpoints(sm = 12, xxl = c(7, 5)),
        shiny::div(
          shiny::uiOutput(ns("not_fitted")),
          shiny::conditionalPanel("output.show_results", ns = ns,
            bslib::card(full_screen = TRUE,
              bslib::card_header(id = ns("results_head"), tabindex = "-1",
                                 fontawesome::fa("border-all", a11y = "deco"),
                                 " Which treatments modulate which trajectories?"),
              bslib::card_body(
                controls_row(
                  shiny::radioButtons(ns("hm_model"), "Model", inline = TRUE,
                    c("Continuous-time" = "continuous", "Difference-in-differences" = "did"))),
                shiny::radioButtons(ns("hm_test"), label_tip("Omnibus test", TIPS$omnibus),
                                    OMNIBUS_CHOICES, selected = "int", width = "100%"),
                shiny::uiOutput(ns("joint_note")),
                fixed_plot(ns("heatmap"), heatmap_plot_height(6),
                           click = shiny::clickOpts(ns("hm_click"))),
                shiny::div(class = "d-flex flex-wrap gap-2 align-items-center",
                  shiny::downloadButton(ns("dl_heatmap"), "PNG", class = "btn-sm"),
                  shiny::span(class = "small text-muted",
                              fontawesome::fa("hand-pointer", a11y = "deco"),
                              " Click a tile to open that trajectory in Explore (or pick it in the Explore tab).")))))),
        bslib::card(
          bslib::card_header(fontawesome::fa("lightbulb", a11y = "deco"), " Reading this"),
          shiny::uiOutput(ns("note"))))))
}

mod_overview_server <- function(id, data, fit, rule, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    hm_model <- shiny::reactive(input$hm_model %|0|% "continuous")
    hm_test <- shiny::reactive(input$hm_test %|0|% "int")

    # ---- empty state: upload chosen, no file yet -------------------------------
    awaiting_file <- shiny::reactive(identical(data$source(), "upload") && !isTRUE(data$has_file()))
    output$show_main <- shiny::reactive(!awaiting_file())
    shiny::outputOptions(output, "show_main", suspendWhenHidden = FALSE)
    template_structure <- shiny::reactive(
      if (identical(data$structure_input(), "subject")) "subject" else "nested")
    output$empty_state <- shiny::renderUI({
      if (!awaiting_file()) return(NULL)
      empty_state_card(ns, template_structure())
    })
    output$dl_template <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_template_%s.csv", template_structure()),
      content = function(f) write_template_csv(f, template_structure()))

    # Validation summary before the first fit of an upload (or when stale).
    output$validation <- shiny::renderUI({
      if (!identical(data$source(), "upload")) return(NULL)
      res <- tryCatch(fit$analysis(), error = function(e) NULL)
      if (!is.null(res) && !isTRUE(fit$stale())) return(NULL)
      validation_card(data$validation())
    })

    output$failed <- shiny::renderUI(failed_notice(fit$analysis()))

    # ---- not fitted yet / stale -----------------------------------------------
    fitted <- shiny::reactive(tryCatch(fit$analysis(), error = function(e) NULL))
    output$show_results <- shiny::reactive(!is.null(fitted()))
    shiny::outputOptions(output, "show_results", suspendWhenHidden = FALSE)
    output$show_units <- shiny::reactive(!isTRUE(data$no_clone()))
    shiny::outputOptions(output, "show_units", suspendWhenHidden = FALSE)

    output$not_fitted <- shiny::renderUI({
      if (!is.null(fitted())) return(NULL)
      auto <- data$source() %in% AUTO_FIT_SOURCES
      bslib::card(class = "border-primary not-fitted",
        bslib::card_header(fontawesome::fa("circle-info", a11y = "deco"), " Models not fitted yet"),
        bslib::card_body(
          if (auto) shiny::p(role = "status",
            shiny::span(class = "spinner-border spinner-border-sm me-2", `aria-hidden` = "true"),
            "Fitting the example models...")
          else shiny::tagList(
            shiny::p("Fitting runs the continuous-time and difference-in-differences models",
                     "for every trajectory. A heatmap then shows which treatment arms change",
                     "which trajectories relative to the reference arm, and the other tabs",
                     "fill in with fitted curves, effect sizes and tables."),
            shiny::p(class = "small text-muted mb-2",
                     "Check the data source, reference arm and random effects in the sidebar",
                     "first; changing them later needs a refit."),
            shiny::div(fit_main_button()))))
    })

    output$stale_note <- shiny::renderUI({
      if (is.null(fitted()) || !isTRUE(fit$stale())) return(NULL)
      shiny::div(class = "alert alert-warning d-flex flex-wrap align-items-center gap-2 py-2 mb-2",
        role = "status",
        fontawesome::fa("triangle-exclamation", a11y = "deco"),
        shiny::span(class = "me-auto",
          "Settings changed since the last fit; the results below are out of date."),
        fit_main_button("Refit models"))
    })

    gauss_data <- shiny::reactive(!is.null(data$family) && identical(data$family(), "gaussian"))
    # One series per subject: the sidebar and status call them subjects.
    output$vb_patients_title <- shiny::renderText(
      if (gauss_data() || isTRUE(data$no_clone())) "Subjects" else "Patients")
    output$vb_patients <- shiny::renderText(nlevels(data$prepared()$patient_id))
    output$vb_clones_title <- shiny::renderText(
      if (isTRUE(data$no_clone())) "Series" else if (gauss_data()) "Units" else "Clones")
    output$joint_note <- shiny::renderUI({
      res <- fit$analysis()
      shiny::div(class = "small text-muted mb-1",
                 fontawesome::fa("triangle-exclamation", a11y = "deco"), " ",
                 joint_note(res_family(res), res))
    })
    output$vb_clones <- shiny::renderText(
      format(nlevels(data$prepared()$clone_id), big.mark = ","))
    output$vb_traj <- shiny::renderText(length(trajectory_levels(data$prepared())))
    output$vb_arms <- shiny::renderText(nlevels(data$prepared()$treatment))

    heatmap_plot <- shiny::reactive(
      plot_omnibus_heatmap(fit$analysis(), hm_model(), hm_test(), rule(), dark()))

    shiny::observe(set_plot_height(session, "heatmap",
      heatmap_plot_height(length(fit$analysis()$trajectories))))
    output$heatmap <- shiny::renderPlot(heatmap_plot(), res = 100,
      alt = shiny::reactive(plot_alt_text("heatmap", fit$analysis(), rule = rule(),
                                          model = hm_model(), test = hm_test()))) |>
      shiny::bindCache(fit$key(), hm_model(), hm_test(), rule(), dark(), sizePolicy = exact_plot_size)

    output$dl_heatmap <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_heatmap_%s_%s.png", hm_model(), hm_test()),
      content = function(f) ggplot2::ggsave(f,
        plot_omnibus_heatmap(fit$analysis(), hm_model(), hm_test(), rule(), FALSE),
        width = 8, height = 5.2, dpi = 150, bg = "white"))

    # ---- heatmap click -> Explore ---------------------------------------------
    jump <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$hm_click, {
      d <- heatmap_df(fit$analysis(), hm_model(), hm_test(), rule())
      hit <- heatmap_tile_at(d, input$hm_click$x, input$hm_click$y)
      if (is.null(hit)) return()
      n <- (jump()$nonce %|0|% 0) + 1
      jump(list(trajectory = hit$trajectory, nonce = n))
    })

    output$note <- shiny::renderUI({
      res <- fitted()
      if (is.null(res)) return(shiny::tagList(
        shiny::p("After fitting, this panel summarises the heatmap in words: which arms",
                 "differ from the reference arm, in which trajectories, and in which direction."),
        shiny::p("Each tile will be an omnibus test of whether an arm changes a trajectory",
                 "over time differently from the reference arm. Darker tiles carry stronger",
                 "evidence (smaller P), not larger effects."),
        shiny::p(class = "small text-muted mb-0",
                 "The strip above counts what is loaded now; the Data tab lists the rows",
                 "and any validation warnings.")))
      ref <- levels(res$data$treatment)[1]
      tags <- agreement_tags(res$effects, rule())
      n_traj <- length(res$trajectories)
      if (!n_traj) return(shiny::p("No trajectory could be fitted; see the Data tab."))
      hit <- tags[!is.na(tags$tag), , drop = FALSE]
      rule_txt <- rule_label(rule())
      summary_p <- if (!nrow(hit)) {
        shiny::p(sprintf("No arm differs from %s in any trajectory (%s, either model).",
                         arm_label(ref), rule_txt))
      } else {
        cnt <- sort(table(hit$arm), decreasing = TRUE)
        top <- names(cnt)[1]
        th <- hit[hit$arm == top, , drop = FALSE]
        th <- th[order(match(th$trajectory, natural_order(th$trajectory))), ]
        shiny::p(shiny::HTML(sprintf(
          "Using effects versus the reference (%s, either model), <b>%s</b> differs from %s in <b>%d</b> of %d trajectories: %s.",
          rule_txt, arm_label(top), arm_label(ref), as.integer(cnt[1]), n_traj,
          paste(sprintf("%s (%s, %s)", th$trajectory, th$tag,
                        ifelse(th$direction == "down", "lower", "higher")),
                collapse = "; "))))
      }
      shiny::tagList(
        shiny::p(shiny::HTML(sprintf(
          "Each tile is an omnibus %s test of whether an arm changes a trajectory relative to the <b>reference arm</b> (%s). Darker tiles carry stronger evidence (smaller P), not larger effects; the arrow gives the direction of the slope %s.",
          if (is_gaussian(res)) "F" else "Wald", arm_label(ref),
          if (is_gaussian(res)) "effect" else "odds ratio"))),
        summary_p,
        shiny::p(class = "small text-muted", sprintf("Model: %s. Reference week %s.",
          analysis_re_label(res), levels(res$data$timepoint_cat)[1])),
        shiny::p(sprintf("Switch the model toggle to compare the continuous-time (overall rate) and difference-in-differences (week-specific) views, and the test toggle to compare change over time only (the %s on the interaction terms) with level and shape (which also includes the reference-week difference). Click a tile to open that trajectory in Explore, with the fitted curves and effect sizes behind it, or choose it in Explore directly.",
                         omni_test_name(res_family(res)))))
    })

    list(jump = jump)
  })
}
