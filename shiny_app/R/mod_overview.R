# =============================================================================
# Overview tab: empty state (uploads), value boxes, cross-trajectory omnibus
# heatmap (click a tile to open Explore), reading note. Definitions only.
# Returns list(jump): a reactive list(trajectory, nonce) set by heatmap clicks.
# =============================================================================

OMNIBUS_CHOICES <- c(
  "Package joint Wald (change over time only; df 1 continuous / 3 DiD)" = "int",
  "Including the week-0 difference (level and shape; df 2 / 4)" = "pkg")

mod_overview_ui <- function(id) {
  ns <- shiny::NS(id)
  # One neutral theme for every value box (primary #16736B with white text,
  # contrast 5.7:1); the icons stay as the visual cue.
  vb <- function(title, value, icon) bslib::value_box(title, value,
    showcase = fontawesome::fa(icon, a11y = "deco"), theme = "primary")
  bslib::nav_panel("Overview", icon = fontawesome::fa("gauge-high"), value = "overview",
    shiny::uiOutput(ns("empty_state")),
    shiny::conditionalPanel("output.show_main", ns = ns,
      shiny::uiOutput(ns("failed")),
      shiny::uiOutput(ns("validation")),
      bslib::layout_columns(
        fill = FALSE, gap = "0.6rem",
        vb(shiny::textOutput(ns("vb_patients_title"), inline = TRUE),
           shiny::textOutput(ns("vb_patients")), "users"),
        vb(shiny::textOutput(ns("vb_clones_title"), inline = TRUE),
           shiny::textOutput(ns("vb_clones")), "dna"),
        vb("Trajectories", shiny::textOutput(ns("vb_traj")), "chart-line"),
        vb("Treatment arms", shiny::textOutput(ns("vb_arms")), "flask-vial")),
      bslib::layout_columns(
        col_widths = c(7, 5),
        bslib::card(full_screen = TRUE,
          bslib::card_header(fontawesome::fa("border-all", a11y = "deco"),
                             " Which treatments modulate which trajectories?"),
          bslib::card_body(
            controls_row(
              shiny::radioButtons(ns("hm_model"), "Model", inline = TRUE,
                c("Continuous-time" = "continuous", "Difference-in-differences" = "did"))),
            shiny::radioButtons(ns("hm_test"), label_tip("Omnibus test", TIPS$omnibus),
                                OMNIBUS_CHOICES, selected = "int", width = "100%"),
            shiny::div(class = "small text-muted mb-1",
                       fontawesome::fa("triangle-exclamation", a11y = "deco"), " ",
                       shiny::textOutput(ns("joint_note"), inline = TRUE)),
            fixed_plot(ns("heatmap"), heatmap_plot_height(6),
                       click = shiny::clickOpts(ns("hm_click"))),
            shiny::div(class = "d-flex flex-wrap gap-2 align-items-center",
              shiny::downloadButton(ns("dl_heatmap"), "PNG", class = "btn-sm"),
              shiny::span(class = "small text-muted",
                          fontawesome::fa("hand-pointer", a11y = "deco"),
                          " Click a tile to open that trajectory in Explore.")))),
        bslib::card(
          bslib::card_header(fontawesome::fa("lightbulb", a11y = "deco"), " Reading this"),
          shiny::uiOutput(ns("note"))))))
}

mod_overview_server <- function(id, data, fit, rule, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    hm_model <- shiny::reactive(input$hm_model %|0|% "continuous")
    hm_test <- shiny::reactive(input$hm_test %|0|% "pkg")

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
      fitted <- tryCatch(fit$analysis(), error = function(e) NULL)
      if (!is.null(fitted) && !isTRUE(fit$stale())) return(NULL)
      validation_card(data$validation())
    })

    output$failed <- shiny::renderUI(failed_notice(fit$analysis()))

    gauss_data <- shiny::reactive(!is.null(data$family) && identical(data$family(), "gaussian"))
    output$vb_patients_title <- shiny::renderText(if (gauss_data()) "Subjects" else "Patients")
    output$vb_patients <- shiny::renderText(nlevels(data$prepared()$patient_id))
    output$vb_clones_title <- shiny::renderText(
      if (isTRUE(data$no_clone())) "Series" else if (gauss_data()) "Units" else "Clones")
    fam <- shiny::reactive(res_family(fit$analysis()))
    output$joint_note <- shiny::renderText(joint_note(fam()))
    # Omnibus-test wording follows the family of the fitted analysis.
    shiny::observeEvent(fam(), {
      ch <- OMNIBUS_CHOICES
      if (identical(fam(), "gaussian")) names(ch) <- c(
        "Package joint F test (Satterthwaite; change over time only)",
        "Including the week-0 difference (level and shape)")
      shiny::updateRadioButtons(session, "hm_test", choices = ch,
                                selected = input$hm_test %|0|% "int")
    }, ignoreInit = TRUE)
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
      res <- fit$analysis()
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
        shiny::p(sprintf("Switch the model toggle to compare the continuous-time (overall rate) and difference-in-differences (week-specific) views, and the test toggle to compare the package %s with the version that also includes the reference-week difference. Click a tile to open that trajectory in Explore, with the fitted curves and effect sizes behind it.",
                         omni_test_name(res_family(res)))))
    })

    list(jump = jump)
  })
}
