# =============================================================================
# Onboarding: empty state for uploads, template CSV, validation summary.
# Definitions only.
# =============================================================================

# Generic template columns (all recognised by guess_columns()).
TEMPLATE_NAMES <- c(clone = "unit", patient = "subject", treatment = "group",
                    timepoint = "timepoint", count = "count", total = "total",
                    trajectory = "trajectory")

# Template rows: two units per arm from the bundled synthetic example (nested),
# or two subjects per arm from the synthetic subject-level demo.
template_df <- function(structure = "nested") {
  if (identical(structure, "subject")) {
    d <- utils::read.csv(SUBJECT_DEMO_PATH, stringsAsFactors = FALSE, check.names = FALSE)
    cc <- SUBJECT_DEMO_COLS
    keep_ids <- unlist(lapply(split(d[[cc$patient]], d[[cc$treatment]]),
                              function(x) utils::head(unique(x), 2)))
    d <- d[d[[cc$patient]] %in% keep_ids, , drop = FALSE]
    out <- data.frame(subject = d[[cc$patient]], group = d[[cc$treatment]],
                      timepoint = d[[cc$timepoint]], count = d[[cc$count]],
                      total = d[[cc$total]], stringsAsFactors = FALSE)
    return(out[order(out$group, out$subject, out$timepoint), , drop = FALSE])
  }
  d <- cyclotraj::read_example_data()
  cc <- DEFAULT_COLS
  d <- d[d[[cc$trajectory]] != "Other", , drop = FALSE]
  keep_ids <- unlist(lapply(split(d[[cc$clone]], d[[cc$treatment]]),
                            function(x) utils::head(unique(x), 2)))
  d <- d[d[[cc$clone]] %in% keep_ids, , drop = FALSE]
  # Short unit labels keep the template readable whatever the original IDs are.
  short <- stats::setNames(sprintf("clone_%02d", seq_along(unique(d[[cc$clone]]))),
                           unique(d[[cc$clone]]))
  out <- data.frame(unit = unname(short[d[[cc$clone]]]), subject = d[[cc$patient]],
                    group = d[[cc$treatment]], timepoint = d[[cc$timepoint]],
                    count = d[[cc$count]], total = d[[cc$total]],
                    trajectory = d[[cc$trajectory]], stringsAsFactors = FALSE)
  out <- out[order(out$group, out$unit, out$timepoint), , drop = FALSE]
  rownames(out) <- NULL
  out
}

write_template_csv <- function(path, structure = "nested") {
  utils::write.csv(template_df(structure), path, row.names = FALSE)
  invisible(path)
}

# Small static HTML table (first rows of the template).
html_table <- function(df) {
  shiny::tags$div(class = "table-responsive",
    shiny::tags$table(class = "table table-sm table-striped small mb-2 template-table",
      shiny::tags$caption(class = "visually-hidden", "Example rows in long format"),
      shiny::tags$thead(shiny::tags$tr(lapply(names(df), function(n)
        shiny::tags$th(scope = "col", n)))),
      shiny::tags$tbody(lapply(seq_len(nrow(df)), function(i)
        shiny::tags$tr(lapply(df[i, ], function(v) shiny::tags$td(as.character(v))))))))
}

empty_state_card <- function(ns, structure = "nested") {
  ex <- utils::head(template_df(structure), 6)
  subject <- identical(structure, "subject")
  bslib::card(class = "border-primary empty-state",
    bslib::card_header(fontawesome::fa("file-arrow-up", a11y = "deco"), " Upload a long-format data file"),
    bslib::card_body(
      shiny::p("Choose a file in the sidebar (CSV, TSV, Excel or .rds). The data must be in",
        shiny::tags$b("long format:"),
        if (subject) "one row per subject and timepoint." else
          "one row per unit, subject and timepoint (for example clone x patient x week)."),
      shiny::tags$dl(class = "row small mb-2",
        if (!subject) list(shiny::tags$dt(class = "col-sm-3", "unit"),
          shiny::tags$dd(class = "col-sm-9", "The tracked unit, for example a T-cell clone.")),
        shiny::tags$dt(class = "col-sm-3", "subject"),
        shiny::tags$dd(class = "col-sm-9", "The individual, for example a patient."),
        shiny::tags$dt(class = "col-sm-3", "group"),
        shiny::tags$dd(class = "col-sm-9", "The treatment arm or other group compared."),
        shiny::tags$dt(class = "col-sm-3", "timepoint"),
        shiny::tags$dd(class = "col-sm-9", "Numeric time, for example weeks since baseline."),
        shiny::tags$dt(class = "col-sm-3", "count"),
        shiny::tags$dd(class = "col-sm-9", "Cells of this unit in the sample (a whole number)."),
        shiny::tags$dt(class = "col-sm-3", "total"),
        shiny::tags$dd(class = "col-sm-9", "All cells measured in that sample (the denominator)."),
        if (!subject) list(shiny::tags$dt(class = "col-sm-3", "trajectory"),
          shiny::tags$dd(class = "col-sm-9", "Optional: a cluster label; models are fitted within each one."))),
      shiny::p(class = "small text-muted mb-1", "Example rows",
        if (subject) "(synthetic subject-level demo):" else "(bundled synthetic example):"),
      html_table(ex),
      shiny::div(class = "d-flex flex-wrap gap-2 align-items-center",
        shiny::downloadButton(ns("dl_template"), "Download template CSV", class = "btn-primary btn-sm",
                              icon = shiny::icon("download")),
        shiny::span(class = "small text-muted",
          "Column names need not match: you map them after uploading."))))
}

# Validation summary card from the data module's `validation()` list.
validation_card <- function(v) {
  if (is.null(v)) return(NULL)
  item <- function(label, value) shiny::div(class = "val-item",
    shiny::div(class = "small text-muted", label),
    shiny::div(class = "fw-semibold", value))
  num <- function(x) format(x, big.mark = ",")
  msgs <- v$messages
  msg_ui <- if (!is.null(msgs) && nrow(msgs)) {
    icon <- function(l) switch(l, error = "circle-xmark", warning = "triangle-exclamation", "circle-info")
    cls <- function(l) switch(l, error = "text-danger", warning = "text-warning-emphasis", "text-muted")
    shiny::tags$ul(class = "small mb-0 list-unstyled",
      lapply(seq_len(nrow(msgs)), function(i) shiny::tags$li(class = cls(msgs$level[i]),
        fontawesome::fa(icon(msgs$level[i]), a11y = "deco"), " ",
        shiny::tags$b(tools::toTitleCase(msgs$level[i]), ":"),
        if (!identical(msgs$scope[i], "overall")) paste0("[", msgs$scope[i], "] "),
        msgs$message[i])))
  } else shiny::div(class = "small text-success", fontawesome::fa("circle-check", a11y = "deco"),
                    " No warnings or errors.")
  status <- if (!is.null(msgs) && any(msgs$level == "error")) "Errors found" else
    if (!is.null(msgs) && any(msgs$level == "warning")) "Ready, with warnings" else "Ready to fit"
  bslib::card(class = "validation-card",
    bslib::card_header(fontawesome::fa("list-check", a11y = "deco"), " Validation summary: ", status),
    bslib::card_body(
      shiny::div(class = "d-flex flex-wrap gap-4 mb-2",
        item("Rows", num(v$rows)),
        item(if (isTRUE(v$subject)) "Series" else "Units", num(v$units)),
        item("Subjects", num(v$subjects)),
        item("Timepoints", v$timepoints),
        item("Arms", v$arms),
        item("Trajectories", v$trajectories),
        item("Rows dropped (excluded labels)", num(v$dropped_excluded))),
      msg_ui))
}
