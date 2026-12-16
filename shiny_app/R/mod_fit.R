# =============================================================================
# Fit module: one cached analysis per data content hash. Definitions only.
#
# Fitting rule, the same for every data source: a dataset is fitted
# automatically once it is ready (a bundled example on selection, an upload
# once its column mapping is complete); later setting changes never refit on
# their own, they mark the results "Settings changed" until Refit is
# pressed. Selecting another dataset resets the settings (mod_data.R).
#
# A precomputed example fit (data/example_fit.rds) is used whenever its key
# matches, so the first load is instant.
# Returns list(analysis, key, stale, state, refit, ...).
# =============================================================================

# Load the precomputed example fit; NULL when absent or unreadable.
load_example_fit <- function(path) {
  if (!file.exists(path)) return(NULL)
  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(obj) || is.null(obj$key) || !inherits(obj$analysis, "cyclotraj_analysis"))
    return(NULL)
  obj
}

# Number of live fits run in this R process (read by the tests).
fit_count <- function() getOption("cyclotraj_app.fit_count", 0L)

run_fit_with_progress <- function(prepared, drop_patient, structure = "nested",
                                  re_opts = NULL) {
  options(cyclotraj_app.fit_count = fit_count() + 1L)
  n <- length(trajectory_levels(prepared))
  gauss <- identical(attr(prepared, "cyclotraj_family"), "gaussian")
  shiny::withProgress(message = if (gauss) "Fitting LMMs" else "Fitting GLMMs", value = 0, {
    res <- safe_run_analysis(prepared, drop_patient, progress = function(i, n, label)
      shiny::incProgress(1 / n, detail = label), structure = structure,
      re_opts = re_opts)
    shiny::setProgress(1, detail = "computing tests")
    enrich_analysis(res)
  })
}

mod_fit_ui <- function(id) {
  shiny::uiOutput(shiny::NS(id, "status"))
}

mod_fit_server <- function(id, data, precomputed = NULL) {
  shiny::moduleServer(id, function(input, output, session) {

    key_now <- shiny::reactive(tryCatch(data$data_key(), error = function(e) NULL))

    # A fit request: the data key to fit and the dataset (epoch) it belongs to.
    request <- shiny::reactiveVal(NULL)
    n_req <- 0L
    ask <- function(k) {
      n_req <<- n_req + 1L
      request(list(key = k, epoch = shiny::isolate(data$epoch()), n = n_req))
    }

    # Automatic first fit of each dataset (see the rule at the top).
    auto_done <- shiny::reactiveVal(-1L)
    shiny::observe({
      e <- data$epoch()
      if (identical(auto_done(), e)) return()
      k <- key_now()
      if (is.null(k)) return()
      auto_done(e)
      ask(k)
    })

    shiny::observeEvent(data$fit_click(), {
      k <- key_now()
      if (is.null(k)) {
        shiny::showNotification("Fix the column mapping first (see the Data tab).",
                                type = "warning", duration = 6)
        return()
      }
      auto_done(data$epoch())
      ask(k)
    }, ignoreInit = TRUE)

    fitted_any <- shiny::reactive({
      key <- request()$key
      res <- if (!is.null(precomputed) && identical(precomputed$key, key)) {
        precomputed$analysis
      } else {
        run_fit_with_progress(data$prepared(), data$drop_patient(), data$structure(),
                              re_opts = if (is.null(data$re_opts)) NULL else data$re_opts())
      }
      if (is.null(res$effects)) res <- enrich_analysis(res)
      if (is.null(res$structure)) res$structure <- "nested"
      if (is.null(res$ref_week)) res$ref_week <- ref_week_of(res$data)
      if (is.null(res$convergence)) res$convergence <- convergence_table(res)
      res$key <- key
      res
    }) |>
      # The guard lives in the cache key, not the body: shiny caches a silent
      # req() error raised inside the body.
      shiny::bindCache(shiny::req(request())$key) |>
      shiny::bindEvent(request())

    # Only a fit of the dataset now selected is shown; an earlier dataset's
    # results never appear under a new one.
    analysis <- shiny::reactive({
      r <- request()
      shiny::req(!is.null(r), identical(r$epoch, data$epoch()))
      fitted_any()
    })

    # The time unit only relabels, so it is not part of the data key (no
    # refit); it is part of this key, which every cached plot is keyed on.
    unit_now <- shiny::reactive(if (is.null(data$time_unit)) DEFAULT_TIME_UNIT
                                else time_unit_code(data$time_unit()))
    key <- shiny::reactive(list(analysis()$key, unit_now()))

    # TRUE when the current settings differ from what was fitted.
    stale <- shiny::reactive({
      k <- key_now()
      a <- tryCatch(analysis()$key, error = function(e) NULL)
      !is.null(k) && !is.null(a) && !identical(k, a)
    })

    # What the result tabs can show: "fitted", "no_file" (Upload chosen, no
    # file), "invalid" (mapping or data problem), "fitting", or "failed".
    state <- shiny::reactive({
      if (identical(data$source(), "upload") && !isTRUE(data$has_file())) return("no_file")
      a <- tryCatch(analysis(), error = function(e) e)
      if (!inherits(a, "error")) return("fitted")
      if (is.null(key_now())) return("invalid")
      if (inherits(a, "shiny.silent.error")) "fitting" else "failed"
    })
    # Read by the result tabs' conditionalPanel (FIT_READY_JS).
    output$state <- shiny::reactive(state())
    shiny::outputOptions(output, "state", suspendWhenHidden = FALSE)

    # Why Refit would do something now: "stale", "failed", or "" (hidden).
    # Read by the sidebar Refit block (REFIT_JS, mod_data.R).
    refit <- shiny::reactive(refit_reason(state(), isTRUE(stale())))
    output$refit <- shiny::renderText(refit())
    shiny::outputOptions(output, "refit", suspendWhenHidden = FALSE)

    # The current mapping and settings are usable (an upload whose mapping was
    # broken after a fit still shows that fit, but must not export it).
    mapping_ok <- shiny::reactive(!is.null(key_now()))
    # Read by the sidebar 'Download all' (EXPORT_READY_JS, mod_export.R).
    output$exportable <- shiny::renderText(
      if (identical(state(), "fitted") && mapping_ok()) "yes" else "no")
    shiny::outputOptions(output, "exportable", suspendWhenHidden = FALSE)

    output$status <- shiny::renderUI({
      st <- state()
      if (st == "no_file") return(shiny::tags$div(class = "small text-muted", "No file loaded."))
      d <- tryCatch(data$prepared(), error = function(e) NULL)
      if (is.null(d)) return(shiny::tags$div(class = "small text-danger",
        "Column mapping incomplete (see the Data tab)."))
      lines <- list(
        shiny::tags$b("Loaded: "),
        if (isTRUE(data$no_clone()))
          sprintf("%d subjects (one series each), %d arms", nlevels(d$patient_id), nlevels(d$treatment))
        # (A continuous outcome shows as the Transform section just above.)
        else sprintf("%s units, %d subjects, %d arms", format(nlevels(d$clone_id), big.mark = ","),
                     nlevels(d$patient_id), nlevels(d$treatment)),
        shiny::br(), shiny::tags$b("Reference: "),
        # One string: separate children would render as "arm , week 0".
        paste0(arm_label(levels(d$treatment)[1]),
               sprintf(", %s %s", tu(unit_now())$pt, levels(d$timepoint_cat)[1])),
        shiny::br(), shiny::tags$b("Model: "),
        short_re_label(data_re_label(data)))
      if (st != "fitted") {
        lines <- c(lines, list(shiny::br(), shiny::span(class = "text-muted",
          if (st == "failed") "Fit failed: press Refit to retry." else "Fitting...")))
      } else {
        fitted <- analysis()
        nf <- nrow(fitted$failed)
        nc <- length(nonconverged_trajectories(fitted))
        lines <- c(lines, list(shiny::br(), shiny::tags$b("Fitted: "),
          sprintf("%s%s%s", n_trajectories(length(fitted$trajectories), names(fitted$trajectories)),
                  if (nf) sprintf(", %d failed", nf) else "",
                  if (nc) sprintf(", %d not converged", nc) else "")))
        # The "Settings changed" message sits with the Refit button at the
        # top of the sidebar (mod_data.R); this line only marks the summary.
        if (stale()) lines <- c(lines, list(shiny::br(), shiny::span(class = "text-warning-emphasis",
          "(from the last fit)")))
      }
      shiny::tags$div(class = "small", lines)
    })

    list(analysis = analysis, key = key, stale = stale, state = state, refit = refit,
         mapping_ok = mapping_ok,
         template_structure = shiny::reactive(
           if (identical(data$structure_input(), "subject")) "subject" else "nested"),
         family = shiny::reactive(if (is.null(data$family)) "binomial" else data$family()))
  })
}

# Random-effects label of the current sidebar settings.
data_re_label <- function(data) {
  fam <- if (is.null(data$family)) "binomial" else data$family()
  re_label(data$structure(), data$drop_patient(),
           if (is.null(data$re_opts)) NULL else data$re_opts(), fam)
}

# The same label shortened for the sidebar status block, so it fits on one
# line there: "unit and subject intercepts", "subject intercept only", ...
short_re_label <- function(x) {
  x <- sub("^Random intercepts: unit and subject", "unit and subject intercepts", x)
  x <- sub("^Random intercept: subject only \\(no unit level\\)", "subject intercept only", x)
  sub("^Random intercept: unit only \\(subject random effect dropped\\)",
      "unit intercept only (no subject)", x)
}

# ---- when Refit does something -------------------------------------------------
# Every dataset fits on its own once ready, so Refit is offered only when it
# would change something: settings changed since the last fit ("stale") or
# the last fit failed ("failed"). Otherwise "": nothing loaded, mapping
# incomplete, a fit under way, or results up to date.
refit_reason <- function(state, stale = FALSE) {
  if (identical(state, "failed")) return("failed")
  if (identical(state, "fitted") && isTRUE(stale)) return("stale")
  ""
}
# JS condition: Refit would do something (output of mod_fit_server("fit")).
REFIT_JS <- "output['fit-refit'] == 'stale' || output['fit-refit'] == 'failed'"

# ---- shared empty state of the result tabs -----------------------------------
# JS condition: the current dataset has a fit (output of mod_fit_server("fit")).
FIT_READY_JS <- "output['fit-state'] == 'fitted'"
# JS condition: a fit exists and the current mapping is valid (sidebar ZIP).
EXPORT_READY_JS <- "output['fit-exportable'] == 'yes'"

# UI of a result tab: the empty-state slot, then the content, shown only once
# a fit exists (never a blank page while there is none).
fit_gated <- function(ns, ...) shiny::tagList(
  shiny::uiOutput(ns("nofit")),
  shiny::conditionalPanel(FIT_READY_JS, ...))

# One-line column list for the expected upload format.
upload_columns_line <- function(structure = "nested", family = "binomial") {
  y <- if (identical(family, "gaussian")) "outcome" else "count, total"
  if (identical(structure, "subject")) paste0("Columns: subject, arm, timepoint, ", y, ".")
  else paste0("Columns: unit, subject, arm, timepoint, ", y, " (cluster optional).")
}

# The card itself, by fit state; NULL once fitted. `stale_line` adds the
# "Settings changed" line with a Refit button to fitted tabs.
no_fit_card <- function(ns, state, structure = "nested", family = "binomial",
                        stale = FALSE, stale_line = TRUE) {
  if (identical(state, "fitted")) {
    if (!isTRUE(stale) || !stale_line) return(NULL)
    return(shiny::div(class = "alert alert-warning d-flex flex-wrap align-items-center gap-2 py-2 mb-2",
      role = "status",
      shiny::span(class = "me-auto", fontawesome::fa("triangle-exclamation", a11y = "deco"),
                  " Settings changed: these results are from the last fit."),
      fit_main_button("Refit", class = "btn-sm")))
  }
  body <- switch(state,
    no_file = shiny::tagList(
      shiny::p(class = "fw-semibold mb-1",
        sprintf("Upload a data file (%s) in the sidebar to begin.", UPLOAD_FORMATS)),
      shiny::p(class = "small text-muted mb-2", upload_columns_line(structure, family)),
      if (!identical(family, "gaussian"))
        shiny::downloadButton(ns("nofit_template"), "Download template CSV",
                              class = "btn-outline-primary btn-sm align-self-start",
                              icon = shiny::icon("download"))),
    invalid = shiny::p(class = "mb-0",
      "Complete the column mapping in the sidebar to begin (see the Data tab)."),
    failed = shiny::p(class = "mb-0", "The fit failed: check the Data tab, then press Refit."),
    shiny::div(class = "d-flex align-items-center",
      shiny::span(class = "spinner-border spinner-border-sm me-2", `aria-hidden` = "true"),
      "Fitting models..."))
  bslib::card(class = "border-primary empty-state no-fit-card", role = "status",
    bslib::card_body(body))
}

# Server half of fit_gated(): fills the empty-state slot of one module.
# `only` limits the card to some states (the Data tab: "no_file").
fit_gate_server <- function(output, session, fit, stale_line = TRUE, only = NULL) {
  output$nofit <- shiny::renderUI({
    st <- fit$state()
    if (!is.null(only) && !st %in% only) return(NULL)
    no_fit_card(session$ns, st, fit$template_structure(), fit$family(),
      stale = isTRUE(tryCatch(fit$stale(), error = function(e) FALSE)), stale_line = stale_line)
  })
  output$nofit_template <- shiny::downloadHandler(
    filename = function() sprintf("cyclotraj_template_%s.csv", fit$template_structure()),
    content = function(f) write_template_csv(f, fit$template_structure()))
}
