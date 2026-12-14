# =============================================================================
# Fit module: one cached analysis per data content hash. Definitions only.
#
# The example fits (or loads) automatically; uploads fit only when the Fit
# button is pressed. A precomputed example fit (data/example_fit.rds) is used
# whenever its key matches, so the first load is instant.
# Returns list(analysis, key, stale).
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

    fit_event <- shiny::reactive({
      if (data$source() %in% AUTO_FIT_SOURCES) return(data$data_key())
      b <- data$fit_click()
      if (is.null(b) || !isTRUE(b > 0)) return(NULL)
      b
    })

    analysis <- shiny::reactive({
      key <- data$data_key()
      res <- if (!is.null(precomputed) && identical(precomputed$key, key)) {
        precomputed$analysis
      } else {
        run_fit_with_progress(data$prepared(), data$drop_patient(), data$structure(),
                              re_opts = if (is.null(data$re_opts)) NULL else data$re_opts())
      }
      if (is.null(res$effects)) res <- enrich_analysis(res)
      if (is.null(res$structure)) res$structure <- "nested"
      if (is.null(res$ref_week)) res$ref_week <- ref_week_of(res$data)
      res$key <- key
      res
    }) |>
      # The guard lives in the cache key, not the body: shiny caches a silent
      # req() error raised inside the body, which would pin an unfitted upload.
      # An upload that has never been fitted shows nothing (silently).
      shiny::bindCache({
        if (!data$source() %in% AUTO_FIT_SOURCES) shiny::req(isTRUE(data$fit_click() > 0))
        data$data_key()
      }) |>
      shiny::bindEvent(fit_event(), ignoreNULL = FALSE)

    key <- shiny::reactive(analysis()$key)

    # TRUE when the current settings differ from what was fitted (uploads).
    stale <- shiny::reactive({
      k <- tryCatch(data$data_key(), error = function(e) NULL)
      a <- tryCatch(analysis()$key, error = function(e) NULL)
      !is.null(k) && !is.null(a) && !identical(k, a)
    })

    output$status <- shiny::renderUI({
      d <- data$prepared()
      fitted <- tryCatch(analysis(), error = function(e) NULL)
      lines <- list(
        shiny::tags$b("Loaded: "),
        if (isTRUE(data$no_clone()))
          sprintf("%d series (one per subject), %d arms", nlevels(d$patient_id), nlevels(d$treatment))
        else if (identical(attr(d, "cyclotraj_family"), "gaussian"))
          sprintf("%s units, %d subjects, %d arms (continuous outcome)",
                  format(nlevels(d$clone_id), big.mark = ","), nlevels(d$patient_id),
                  nlevels(d$treatment))
        else sprintf("%s clones, %d patients, %d arms", format(nlevels(d$clone_id), big.mark = ","),
                     nlevels(d$patient_id), nlevels(d$treatment)),
        shiny::br(), shiny::tags$b("Reference: "), arm_label(levels(d$treatment)[1]),
        sprintf(", week %s", levels(d$timepoint_cat)[1]),
        shiny::br(), shiny::tags$b("Model: "),
        data_re_label(data))
      if (is.null(fitted)) {
        lines <- c(lines, list(shiny::br(), shiny::span(class = "text-muted",
          if (!data$source() %in% AUTO_FIT_SOURCES) "Not fitted yet: press Fit models." else "Fitting...")))
      } else {
        nf <- nrow(fitted$failed)
        lines <- c(lines, list(shiny::br(), shiny::tags$b("Fitted: "),
          sprintf("%d trajectories%s", length(fitted$trajectories),
                  if (nf) sprintf(", %d failed", nf) else "")))
        if (stale()) lines <- c(lines, list(shiny::br(), shiny::span(class = "text-warning fw-semibold",
          fontawesome::fa("triangle-exclamation", a11y = "deco"),
          " Settings changed since the last fit: press Fit models to update.")))
      }
      shiny::tags$div(class = "small", lines)
    })

    list(analysis = analysis, key = key, stale = stale)
  })
}

# Sources fitted automatically (bundled synthetic data); uploads and the
# subject-level demo wait for the Fit button.
AUTO_FIT_SOURCES <- c("example")

# Random-effects label of the current sidebar settings.
data_re_label <- function(data) {
  fam <- if (is.null(data$family)) "binomial" else data$family()
  re_label(data$structure(), data$drop_patient(),
           if (is.null(data$re_opts)) NULL else data$re_opts(), fam)
}
