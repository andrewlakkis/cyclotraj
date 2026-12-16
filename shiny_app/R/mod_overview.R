# =============================================================================
# Overview tab: what the pipeline does, in one sentence and one schematic,
# plus a single call to action chosen by state. It shows no results (and so
# no P values); those live in the other tabs.
# Definitions only. Returns list(go): the "Explore" button (reactive).
# =============================================================================

OVERVIEW_LEAD <- "Test whether treatment arms differ in how tracked units change over time."
# Cyclone: Wang et al., Cancer Cell 2024 (DOI from the paper itself).
CYCLONE_DOI_URL <- "https://doi.org/10.1016/j.ccell.2024.08.007"
OVERVIEW_TRAJ <- shiny::tagList(
  paste("A cluster is a group of units that change in a similar way over time, for example the",
        "trajectories found by"),
  shiny::tags$a(href = CYCLONE_DOI_URL, target = "_blank", rel = "noopener noreferrer",
                title = paste("Cyclone groups T-cell receptor sequences by how their frequency",
                              "changes over time (Wang et al., Cancer Cell 2024). Opens in a new tab."),
                "Cyclone", .noWS = "after"),
  ". Each cluster is analyzed separately; without a cluster column, all units are",
  "analyzed together.")

# Button in the main panel that presses the sidebar "Refit" task button,
# so busy state and fitting logic stay in one place (mod_data / mod_fit).
# The target id is the namespaced sidebar button (mod_data_ui("data"), id "fit").
# www/overview.js marks it busy and, once the fit is done, moves keyboard
# focus to the Explore button that replaces it.
fit_main_button <- function(label = "Refit", target = "data-fit", class = "") {
  shiny::tags$button(type = "button", class = paste("btn btn-primary fit-main-btn", class),
    `aria-controls` = target, `data-fit-target` = target,
    fontawesome::fa("rotate", a11y = "deco"), " ", label)
}

mod_overview_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Overview", icon = fontawesome::fa("gauge-high"), value = "overview",
    shiny::uiOutput(ns("empty_state")),
    shiny::uiOutput(ns("failed")),
    shiny::uiOutput(ns("stale_note")),
    bslib::card(class = "ov-card",
      bslib::card_body(fillable = FALSE,
        shiny::p(class = "ov-lead", OVERVIEW_LEAD),
        shiny::p(class = "ov-sub text-muted", OVERVIEW_TRAJ),
        # Never drawn narrower than a readable minimum (app.css); scrolls
        # sideways when the main panel is narrower than that.
        shiny::div(class = "pipeline-scroll",
          # Light and dark versions (tools/pipeline_schematic.tex); app.css
          # shows the one matching the theme, so only one is ever displayed.
          shiny::tags$figure(class = "ov-hero",
            shiny::tags$img(src = "pipeline.svg", alt = PIPELINE_ALT,
                            class = "pipeline-fig pipeline-light"),
            shiny::tags$img(src = "pipeline_dark.svg", alt = PIPELINE_ALT,
                            class = "pipeline-fig pipeline-dark"))),
        shiny::div(class = "ov-cta", shiny::uiOutput(ns("cta"))))))
}

mod_overview_server <- function(id, data, fit) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # ---- empty state: upload chosen, no file yet -------------------------------
    awaiting_file <- shiny::reactive(identical(data$source(), "upload") && !isTRUE(data$has_file()))
    template_structure <- shiny::reactive(
      if (identical(data$structure_input(), "subject")) "subject" else "nested")
    output$empty_state <- shiny::renderUI({
      if (!awaiting_file()) return(NULL)
      empty_state_card(ns, template_structure())
    })
    output$dl_template <- shiny::downloadHandler(
      filename = function() sprintf("cyclotraj_template_%s.csv", template_structure()),
      content = function(f) write_template_csv(f, template_structure()))

    fitted <- shiny::reactive(tryCatch(fit$analysis(), error = function(e) NULL))
    output$failed <- shiny::renderUI(if (!awaiting_file()) failed_notice(fitted()))

    output$stale_note <- shiny::renderUI({
      if (awaiting_file() || is.null(fitted()) || !isTRUE(fit$stale())) return(NULL)
      shiny::div(class = "alert alert-warning d-flex flex-wrap align-items-center py-2 mb-2",
        role = "status",
        shiny::span(class = "me-auto",
          fontawesome::fa("triangle-exclamation", a11y = "deco"),
          " Settings changed: press Refit to update the results."),
        fit_main_button("Refit"))
    })

    # ---- one call to action, chosen by state -------------------------------------
    output$cta <- shiny::renderUI({
      if (awaiting_file()) return(NULL)
      src <- data$source()
      if (!is.null(fitted())) {
        stale <- isTRUE(fit$stale())
        label <- if (identical(src, "example") && !stale) "Explore the example" else "Explore results"
        # When stale, the banner's Refit is the primary action; this one steps back.
        return(shiny::actionButton(ns("go_explore"), label, icon = shiny::icon("arrow-right"),
          class = if (stale) "btn-outline-primary btn-lg" else "btn-primary btn-lg"))
      }
      # Every dataset fits automatically once it is ready (mod_fit.R).
      st <- fit$state()
      if (identical(st, "invalid"))
        return(shiny::div(class = "text-muted", role = "status",
          "Complete the column mapping in the sidebar to begin (see the Data tab)."))
      if (identical(st, "failed")) return(fit_main_button(class = "btn-lg"))
      shiny::div(class = "d-inline-flex align-items-center text-muted", role = "status",
        shiny::span(class = "spinner-border spinner-border-sm me-2", `aria-hidden` = "true"),
        "Fitting models...")
    })

    list(go = shiny::reactive(input$go_explore))
  })
}
