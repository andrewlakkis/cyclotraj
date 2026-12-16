# =============================================================================
#  cyclotraj explorer: an interactive dashboard for the cyclotraj pipeline.
#
#  Run:  shiny::runApp("shiny_app")   from the repository root.
#  This file only loads packages, sets the theme and wires the modules.
#  Everything else lives in R/ (auto-sourced by Shiny, definitions only):
#    constants.R  labels, palette, formatting     io.R       upload + column guessing
#    fitting.R    design checks, safe fitting     stats.R    all inference shown
#    plots.R      ggplot builders                 tables.R   reactable builders
#    mod_*.R      one module per sidebar/tab      ui_helpers.R  shared UI bits
#    plots_fig3.R Summary figure builder          export_utils.R  ZIP/XLSX/LaTeX/reproduce.R
#    alt_text.R   plot alt text                   mod_onboarding.R  empty state, template, validation
#  www/app.css holds small layout and accessibility rules.
# =============================================================================

suppressMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
  library(reactable)
  library(fontawesome)
  library(patchwork)
})

## declare lmerTest (needed by cyclotraj for Gaussian fits) so deployment bundles it
if (FALSE) library(lmerTest)

## the default 5 MB cap is smaller than the clone tables this app is meant for
options(shiny.maxRequestSize = 100 * 1024^2)

## every table's page info without reactable's default en dash (R/constants.R)
options(reactable.language = app_reactable_lang())

## ---- make the cyclotraj package available (never modified from here) -------
## An installed cyclotraj is used when present and not older than the package
## source in ../cyclotraj (this repository); otherwise that source is loaded
## with pkgload, so the app runs from a fresh clone without installing the
## package first and never uses a stale install from an earlier version.
src_version <- tryCatch(
  package_version(read.dcf(file.path("..", "cyclotraj", "DESCRIPTION"), "Version")[1, 1]),
  error = function(e) NULL)
## (system.file / packageVersion read the install without loading it)
installed_ok <- nzchar(system.file(package = "cyclotraj")) &&
  (is.null(src_version) || !requireNamespace("pkgload", quietly = TRUE) ||
     utils::packageVersion("cyclotraj") >= src_version)
if (!isNamespaceLoaded("cyclotraj")) {
  if (installed_ok) {
    suppressMessages(loadNamespace("cyclotraj"))
  } else if (dir.exists(file.path("..", "cyclotraj")) &&
             requireNamespace("pkgload", quietly = TRUE)) {
    suppressMessages(pkgload::load_all(file.path("..", "cyclotraj"), quiet = TRUE,
                                       export_all = FALSE))
  } else stop("Install 'cyclotraj', or run the app from the repository root ",
              "so that ../cyclotraj can be loaded with pkgload.")
}

## ---- app-wide cache (analysis objects and rendered plots) ------------------
shinyOptions(cache = cachem::cache_mem(max_size = 300 * 1024^2))

## ---- precomputed example fit (tools/precompute_example.R) ------------------
EXAMPLE_FIT <- load_example_fit(file.path("data", "example_fit.rds"))
## seed the per-trajectory fit cache, so a reference change on the example is
## derived from these fits instead of refitted (R/fit_cache.R); the fits without
## the patient random effect too, so that switch is not a full refit either
if (!is.null(EXAMPLE_FIT)) {
  try(fit_cache_register(EXAMPLE_FIT$analysis), silent = TRUE)
  dp <- EXAMPLE_FIT$extra$drop_patient
  if (!is.null(dp$trajectories)) {
    a_dp <- EXAMPLE_FIT$analysis
    a_dp$trajectories <- dp$trajectories; a_dp$warnings <- dp$warnings
    a_dp$drop_patient <- TRUE
    try(fit_cache_register(a_dp), silent = TRUE)
    rm(a_dp)
  }
  rm(dp)
}

# The navbar collapses to the menu button below 1200px (Bootstrap's default for
# page_navbar is 992px, where the eight tabs no longer fit on one row).
theme_app <- bs_theme(version = 5, primary = "#16736B", secondary = "#2166AC",
                      "navbar-bg" = "#16736B", "navbar-expand-breakpoint" = "xl")

ui <- page_navbar(
  id = "main_nav",
  lang = "en",
  # Brand: favicon + name, with the Penn Medicine logo inline on a slim chip
  # (it used to be a separate nav item that wrapped below the tabs).
  title = tagList(
    tags$img(src = "favicon.svg", height = "24px", alt = "",
             style = "margin-right:7px;vertical-align:text-bottom;"),
    "cyclotraj",
    tags$a(
      href = "https://www.med.upenn.edu/", target = "_blank", rel = "noopener",
      class = "penn-link",
      title = "Perelman School of Medicine, University of Pennsylvania",
      tags$img(src = "pennmed.svg", height = "16px", alt = "Penn Medicine (opens in a new tab)",
               class = "penn-logo"))),
  window_title = "cyclotraj: clonal cluster explorer",
  theme = theme_app,
  fillable = FALSE,   # cards size to their content; plots carry fixed heights
  header = tagList(
    tags$head(
      tags$link(rel = "icon", type = "image/svg+xml", href = "favicon.svg"),
      tags$link(rel = "stylesheet", href = "app.css"),
      tags$script(src = "export.js"),
      tags$script(src = "loading.js"),
      tags$script(src = "idle.js"),
      tags$script(src = "plot_size.js"),
      tags$script(src = "overview.js"),
      tags$script(src = "nav_scroll.js"),
      tags$script(src = "time_unit.js")),
    # Spinners on outputs that are computing, plus a page overlay until the
    # first results arrive (www/loading.js removes it).
    useBusyIndicators(spinners = TRUE, pulse = TRUE),
    div(id = "cyclo-loading", role = "status", `aria-live` = "polite", `aria-busy` = "true",
        div(class = "spinner-border", `aria-hidden` = "true"),
        span(class = "visually-hidden", "Loading"))),

  sidebar = sidebar(
    width = 320, title = "Data and settings",
    # Data, Clusters, Transform, Reference arm and week and Random effects
    # sections, then the top-level `sig_rule` input, live in mod_data_ui().
    mod_data_ui("data"),
    hr(class = "my-0"),
    mod_fit_ui("fit"),
    mod_export_button("export")),

  # Tab order: Overview, Summary table, Summary figure, Explore, Across, Data,
  # Export, About (tests/boot_check.sh checks it).
  mod_overview_ui("overview"),
  mod_summary_ui("summary"),
  mod_figure3_ui("figure3"),
  mod_explore_ui("explore"),
  mod_across_ui("across"),
  mod_datatab_ui("datatab"),
  mod_export_ui("export"),
  nav_panel("About", icon = fa("circle-info"), value = "about",
            card(card_body(about_panel()))),

  nav_spacer(),
  nav_item(input_dark_mode(id = "dark_mode")),
  nav_item(tags$a(
    href = "https://github.com/andrewlakkis/cyclotraj", target = "_blank",
    rel = "noopener", title = "cyclotraj source code on GitHub",
    fa("github", a11y = "deco"), span(class = "code-label", " Code"),
    span(class = "visually-hidden", " (opens in a new tab)")))
)

server <- function(input, output, session) {
  # Close a session left idle for 1 hour (www/idle.js), so a forgotten open tab
  # does not keep a hosted instance running.
  observeEvent(input$idle_timeout, session$close(), ignoreInit = TRUE)
  # Server-side backstop: the browser reports activity at most every 2 min; if
  # nothing arrives for 65 min (for example a frozen background tab whose timer
  # never fires), close the session from the server.
  last_activity <- Sys.time()
  observeEvent(input$activity_ping, last_activity <<- Sys.time(), ignoreInit = TRUE)
  observe({
    invalidateLater(60 * 1000)
    if (difftime(Sys.time(), last_activity, units = "mins") > 65) session$close()
  })

  rule <- reactive(if (identical(input$sig_rule, "raw")) "raw" else "holm")
  dark <- reactive(identical(input$dark_mode, "dark"))
  data <- mod_data_server("data")
  # Time unit of every label (weeks, days, months or generic time units): read
  # by time_unit_current() in renders, and sent to the static UI words
  # (tu_span(), www/time_unit.js).
  set_time_unit_source(session, data$time_unit)
  observe(session$sendCustomMessage("cyclo-time-unit", tu(data$time_unit())))
  fit <- mod_fit_server("fit", data, precomputed = EXAMPLE_FIT)
  analysis <- fit$analysis
  # Arm colours are assigned over every arm of the fitted data (arm_palette()).
  set_arm_universe(session, function() levels(analysis()$data$treatment))
  overview <- mod_overview_server("overview", data, fit)
  summary_tab <- mod_summary_server("summary", fit, rule, data$settings, dark)
  mod_across_server("across", fit, rule, dark)
  explore <- mod_explore_server("explore", fit, rule, data = data, dark = dark,
                                jump = summary_tab$jump)
  mod_datatab_server("datatab", data, dark, fit = fit)
  mod_figure3_server("figure3", fit, rule, dark)
  export <- mod_export_server("export", fit, rule, data$settings)

  # "Across clusters" compares clusters, so it is hidden when the fit has a
  # single group (one cluster, or no cluster column). If it is the open tab
  # at that moment, the Summary table opens instead.
  observe({
    a <- tryCatch(analysis(), error = function(e) NULL)
    if (!inherits(a, "cyclotraj_analysis")) return()
    if (length(a$trajectories) <= 1) {
      if (identical(isolate(input$main_nav), "across"))
        nav_select("main_nav", "summary", session = session)
      nav_hide("main_nav", "across", session = session)
    } else {
      nav_show("main_nav", "across", session = session)
    }
  })

  # The Summary figure tab stays visible for every family: Gaussian fits are
  # drawn on their own effect scale (plot_figure3()).

  # Heatmap tile click (Summary table tab): open Explore on that cluster.
  observeEvent(summary_tab$jump(), nav_select("main_nav", "explore", session = session))
  # Overview call to action: open Explore.
  observeEvent(overview$go(), nav_select("main_nav", "explore", session = session),
               ignoreInit = TRUE)
}

shinyApp(ui, server)
