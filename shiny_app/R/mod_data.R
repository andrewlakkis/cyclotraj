# =============================================================================
# Data input module (sidebar): source, upload, column mapping, reference arm,
# patient random-effect switch, the Fit button. Definitions only.
#
# Returns a list of reactives: prepared, data_key, ref, source, drop_patient,
# design, no_clone, family, re_opts, fit_click.
# =============================================================================

FIELD_LABELS <- c(clone = "Unit (e.g. clone)", patient = "Subject (e.g. patient)",
                  treatment = "Group (e.g. treatment arm)", timepoint = "Timepoint",
                  count = "Count", total = "Total (denominator)",
                  trajectory = "Trajectory (optional)",
                  outcome = "Outcome (continuous)",
                  time_exact = "Exact time (optional, continuous model)")
REQUIRED_FIELDS <- c("clone", "patient", "treatment", "timepoint", "count", "total")
# Fields that only one family uses.
BINOMIAL_ONLY_FIELDS <- c("count", "total")
GAUSSIAN_ONLY_FIELDS <- c("outcome", "time_exact")

# Required fields for a family (REQUIRED_FIELDS is the binomial set).
required_fields <- function(family = "binomial")
  if (identical(family, "gaussian")) REQUIRED_FIELDS_GAUSSIAN else REQUIRED_FIELDS

mod_data_ui <- function(id) {
  ns <- shiny::NS(id)
  is_subject_js <- sprintf("input['%s'] == 'subject_demo' || (input['%s'] == 'upload' && input['%s'] == 'subject')",
                           ns("source"), ns("source"), ns("structure"))
  gauss_js <- sprintf(paste0("input['%s'] == 'continuous_example' || ",
                             "(input['%s'] == 'upload' && input['%s'] == 'gaussian')"),
                      ns("source"), ns("source"), ns("outcome_type"))
  shiny::tagList(
    # The main action, pinned to the top of the scrolling sidebar (www/app.css,
    # .sidebar-fit-sticky). The DOM id must stay `data-fit`: the Overview
    # panel's own Fit button clicks it.
    # (conditionalPanel renders with display: contents, so the sticky box is
    # the inner div.)
    shiny::conditionalPanel(sprintf("input['%s'] != 'example'", ns("source")),
      shiny::div(class = "sidebar-fit-sticky",
        bslib::input_task_button(ns("fit"), "Fit models", icon = fontawesome::fa("play", a11y = "deco"),
                                 class = "w-100"))),
    bslib::accordion(id = ns("sb_acc"), multiple = TRUE, open = c("data", "refs", "inference"),
      class = "sidebar-sections",
      bslib::accordion_panel("Data", value = "data",
        icon = fontawesome::fa("database", a11y = "deco"),
        shiny::radioButtons(ns("source"), NULL, DATA_SOURCES),
        shiny::conditionalPanel(sprintf("input['%s'] == 'subject_demo'", ns("source")),
          shiny::div(class = "small alert alert-info py-1 px-2 mb-2",
            fontawesome::fa("flask", a11y = "deco"), " Synthetic data (not real patients): 4 arms,",
            "6 subjects per arm, weeks 0 to 12, counts of marker-positive cells out of gated totals,",
            "one series per subject.")),
        # The bundled examples have a fixed structure (units nested in
        # subjects), so the choice is offered only for uploads.
        shiny::conditionalPanel(sprintf("input['%s'] == 'upload'", ns("source")),
          shiny::radioButtons(ns("structure"), label_tip("Data structure", TIPS$structure),
                              STRUCTURE_CHOICES, selected = "nested")),
        shiny::uiOutput(ns("example_note")),
        shiny::uiOutput(ns("one_to_one")),
        shiny::conditionalPanel(sprintf("input['%s'] == 'upload'", ns("source")),
          shiny::radioButtons(ns("outcome_type"), "Outcome type", OUTCOME_TYPES,
                              selected = "binomial"),
          shiny::fileInput(ns("file"), "Long-format data file",
            accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")),
          shiny::helpText(class = "text-muted small",
            "CSV, TSV/TXT, or Excel (.xlsx/.xls)."),
          bslib::accordion(id = ns("map_acc"), open = FALSE,
            bslib::accordion_panel("Column mapping", value = "colmap",
              icon = fontawesome::fa("table-columns", a11y = "deco"),
              shiny::helpText(class = "small",
                "Pick which column maps to each field. For one series per subject",
                "(for example marker-positive cell counts by patient) choose that data structure",
                "above; the unit field is then not needed."),
              shiny::uiOutput(ns("colmap_ui")),
              shiny::uiOutput(ns("colmap_msg"))))),
        shiny::uiOutput(ns("guard")),
        shiny::uiOutput(ns("fit_hint"))),
      bslib::accordion_panel("Transform", value = "transform",
        icon = fontawesome::fa("wand-magic-sparkles", a11y = "deco"),
        shiny::conditionalPanel(gauss_js,
          shiny::selectInput(ns("transform"), "Outcome transform", TRANSFORM_CHOICES,
                             selected = "log", width = "100%"),
          shiny::conditionalPanel(sprintf("input['%s'] == 'log'", ns("transform")),
            shiny::numericInput(ns("offset"), "Offset", value = 1, min = 0, step = 0.5,
                                width = "100%"))),
        shiny::conditionalPanel(sprintf("!(%s)", gauss_js),
          shiny::div(class = "small text-muted",
            "Not used for count data: counts are modelled on the logit scale",
            "as a proportion of the total."))),
      bslib::accordion_panel("References", value = "refs",
        icon = fontawesome::fa("crosshairs", a11y = "deco"),
        shiny::uiOutput(ns("ref_ui")),
        shiny::uiOutput(ns("ref_week_ui")),
        shiny::uiOutput(ns("traj_ui"))),
      bslib::accordion_panel("Random effects", value = "re",
        icon = fontawesome::fa("layer-group", a11y = "deco"),
        shiny::conditionalPanel(sprintf("!(%s)", is_subject_js),
          bslib::input_switch(ns("drop_patient"),
                              label_tip("Sensitivity: drop patient random effect", TIPS$sensitivity),
                              FALSE)),
        shiny::conditionalPanel(is_subject_js,
          shiny::div(class = "form-check form-switch mb-1",
            shiny::tags$input(class = "form-check-input", type = "checkbox", role = "switch",
                              checked = NA, disabled = NA, id = ns("drop_patient_locked")),
            shiny::tags$label(class = "form-check-label text-muted", `for` = ns("drop_patient_locked"),
                              "Patient random effect dropped (forced)")),
          shiny::div(class = "small text-muted mb-2",
            "With one series per subject the subject is the only grouping level, so a",
            "single random intercept is fitted. ", shiny::tags$b(SUBJECT_RE_LABEL), ".")),
        shiny::conditionalPanel(gauss_js,
          shiny::tags$fieldset(class = "mb-2",
            shiny::tags$legend(class = "form-label fs-6 mb-1", "Random effects (uncorrelated)"),
            shiny::checkboxInput(ns("re_subject_slope"), "Subject random slope", FALSE),
            shiny::checkboxInput(ns("re_unit_slope"), "Unit random slope", FALSE),
            shiny::checkboxInput(ns("re_trt_time"),
                                 "Subject-level random treatment by time", FALSE),
            shiny::div(class = "small text-muted",
              "The treatment-by-time term needs units nested in subjects and the subject",
              "random effect kept.")))),
      bslib::accordion_panel("Inference", value = "inference",
        icon = fontawesome::fa("scale-balanced", a11y = "deco"),
        # Not namespaced: app.R and the other modules read input$sig_rule.
        shiny::selectInput("sig_rule", label_tip("Significance rule", TIPS$sig_rule), SIG_RULES,
                           selected = "holm")))
  )
}

mod_data_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    source <- shiny::reactive(input$source %|0|% "example")
    drop_patient_in <- shiny::reactive(isTRUE(input$drop_patient))
    # The bundled sources have a fixed structure; the radio applies to uploads
    # only (a leftover "subject" choice must not pool the nested examples).
    structure_in <- shiny::reactive({
      if (identical(source(), "subject_demo")) "subject"
      else if (identical(source(), "upload") && identical(input$structure, "subject")) "subject"
      else "nested"
    })

    family <- shiny::reactive({
      if (identical(source(), "continuous_example")) "gaussian"
      else if (identical(source(), "upload") && identical(input$outcome_type, "gaussian")) "gaussian"
      else "binomial"
    })
    # The bundled continuous example is documented on the log scale; do not let
    # it inherit a transform/offset chosen for an earlier upload.
    shiny::observeEvent(input$source, {
      if (identical(input$source, "continuous_example")) {
        shiny::updateSelectInput(session, "transform", selected = "log")
        shiny::updateNumericInput(session, "offset", value = 1)
      }
    }, ignoreInit = TRUE)
    transform <- shiny::reactive(if (identical(input$transform, "none")) "none" else "log")
    offset <- shiny::reactive({
      o <- suppressWarnings(as.numeric(input$offset))
      if (length(o) != 1 || is.na(o) || o < 0) 1 else o
    })
    re_opts <- shiny::reactive(list(subject_slope = isTRUE(input$re_subject_slope),
                                    unit_slope = isTRUE(input$re_unit_slope),
                                    trt_time = isTRUE(input$re_trt_time)))

    raw <- shiny::reactive({
      if (source() == "example") return(cyclotraj::read_example_data())
      if (source() == "continuous_example") return(cyclotraj::read_example_data("continuous"))
      if (source() == "subject_demo")
        return(utils::read.csv(SUBJECT_DEMO_PATH, stringsAsFactors = FALSE,
                               check.names = FALSE))
      shiny::req(input$file)
      tryCatch(read_upload(input$file$datapath, input$file$name),
               error = function(e) shiny::validate(shiny::need(FALSE,
                 paste("Could not read file:", conditionMessage(e)))))
    })

    guessed <- shiny::reactive(guess_columns(names(raw())))

    # Effective mapping. NA = unmapped; trajectory NULL = none; clone "(none)"
    # or NULL = one series per subject.
    cols <- shiny::reactive({
      if (source() == "example") return(DEFAULT_COLS)
      if (source() == "subject_demo") return(SUBJECT_DEMO_COLS)
      if (source() == "continuous_example") {
        out <- CONTINUOUS_EXAMPLE_COLS
        if (structure_in() == "subject") out$clone <- "(none)"
        return(out)
      }
      g <- guessed()
      pick <- function(f) {
        v <- input[[paste0("c_", f)]]
        if (is.null(v)) {
          v <- g[[f]] %|0|% NA_character_
          if (f %in% c("trajectory", "time_exact") && is.na(v)) v <- "(none)"
        }
        if (identical(v, "")) NA_character_ else v
      }
      # Only the fields of the active family, so a hidden selector can never
      # clash with a visible one.
      fields <- setdiff(names(FIELD_LABELS),
        if (family() == "gaussian") BINOMIAL_ONLY_FIELDS else GAUSSIAN_ONLY_FIELDS)
      out <- lapply(stats::setNames(fields, fields), pick)
      if (identical(out$trajectory, "(none)")) out["trajectory"] <- list(NULL)
      if (identical(out$time_exact, "(none)")) out["time_exact"] <- list(NULL)
      if (structure_in() == "subject") out$clone <- "(none)"
      out
    })

    no_clone <- shiny::reactive(structure_in() == "subject" || is.null(cols()$clone) ||
                                  identical(cols()$clone, "(none)"))
    structure <- shiny::reactive(if (no_clone()) "subject" else "nested")

    col_problems <- shiny::reactive({
      if (source() != "upload") return(character(0))
      cc <- cols(); cn <- names(raw())
      probs <- character(0)
      for (f in required_fields(family())) {
        v <- cc[[f]]
        if (is.null(v) || is.na(v)) {
          probs <- c(probs, sprintf("%s is not mapped%s.", FIELD_LABELS[[f]],
            if (f == "clone") " (pick a column, or choose 'One series per subject')" else ""))
        } else if (!(f == "clone" && v == "(none)") && !v %in% cn) {
          probs <- c(probs, sprintf("%s column '%s' is not in the file.", FIELD_LABELS[[f]], v))
        }
      }
      used <- unlist(cc[!vapply(cc, function(v) is.null(v) || is.na(v) || v == "(none)", logical(1))])
      dup <- unique(used[duplicated(used)])
      for (dcol in dup) {
        fl <- FIELD_LABELS[names(used)[used == dcol]]
        probs <- c(probs, sprintf("Column '%s' is mapped to more than one field (%s).",
                                  dcol, paste(fl, collapse = ", ")))
      }
      probs
    })

    output$colmap_ui <- shiny::renderUI({
      shiny::req(source() == "upload", input$file)
      cn <- names(raw())
      shiny::validate(shiny::need(length(cn) > 0, "Could not read column names from the file."))
      g <- guessed()
      sel <- function(f, choices) {
        v <- g[[f]] %|0|% NA_character_
        if (is.na(v)) v <- if (f %in% c("trajectory", "time_exact")) "(none)" else ""
        shiny::selectInput(ns(paste0("c_", f)), FIELD_LABELS[[f]], choices, selected = v)
      }
      base <- c("(not mapped)" = "", stats::setNames(cn, cn))
      is_g <- sprintf("input['%s'] == 'gaussian'", ns("outcome_type"))
      shiny::tagList(
        shiny::conditionalPanel(sprintf("input['%s'] != 'subject'", ns("structure")),
          sel("clone", c(base, "(none: one series per subject)" = "(none)"))),
        sel("patient", base), sel("treatment", base), sel("timepoint", base),
        shiny::conditionalPanel(sprintf("!(%s)", is_g),
          sel("count", base), sel("total", base)),
        shiny::conditionalPanel(is_g,
          sel("outcome", base),
          sel("time_exact", c("(none)" = "(none)", stats::setNames(cn, cn)))),
        sel("trajectory", c("(none)" = "(none)", stats::setNames(cn, cn))))
    })
    shiny::outputOptions(output, "colmap_ui", suspendWhenHidden = FALSE)

    output$colmap_msg <- shiny::renderUI({
      shiny::req(source() == "upload", input$file)
      p <- col_problems()
      if (!length(p)) return(shiny::div(class = "small text-success",
                                        fontawesome::fa("circle-check", a11y = "deco"), " Mapping looks complete."))
      shiny::div(class = "small text-danger",
                 shiny::tags$b("Fix the column mapping:"),
                 shiny::tags$ul(lapply(p, shiny::tags$li)))
    })

    col_values <- function(field) {
      df <- raw(); cc <- cols()
      v <- cc[[field]]
      if (!isTRUE(!is.null(v) && !is.na(v) && v %in% names(df))) return(NULL)
      df[[v]]
    }

    treatment_values <- shiny::reactive({
      v <- col_values("treatment")
      if (is.null(v)) return(character(0))
      v <- unique(as.character(v))
      v[!is.na(v)]
    })

    default_ref <- shiny::reactive({
      v <- treatment_values()
      if (!length(v)) return(NULL)
      default_reference_arm(v)
    })

    output$ref_ui <- shiny::renderUI({
      v <- treatment_values()
      if (!isTRUE(length(v) > 0)) return(NULL)
      ord <- arm_display_order(v, default_ref())
      shiny::selectInput(ns("ref"), "Reference treatment",
                         stats::setNames(ord, arm_label(ord)), selected = default_ref())
    })

    ref <- shiny::reactive({
      r <- input$ref
      v <- treatment_values()
      if (!is.null(r) && length(r) == 1 && r %in% v) r else default_ref()
    })

    # ---- reference timepoint -------------------------------------------------
    timepoint_values <- shiny::reactive({
      v <- suppressWarnings(as.numeric(as.character(col_values("timepoint"))))
      v <- sort(unique(v[!is.na(v)]))
      as.character(v)
    })
    output$ref_week_ui <- shiny::renderUI({
      v <- timepoint_values()
      if (length(v) < 2) return(NULL)
      cur <- shiny::isolate(input$ref_week)
      shiny::selectInput(ns("ref_week"), label_tip("Reference timepoint (DiD baseline)", TIPS$ref_week),
                         stats::setNames(v, paste("week", v)),
                         selected = if (isTRUE(cur %in% v)) cur else v[1])
    })
    ref_week <- shiny::reactive({
      v <- timepoint_values(); r <- input$ref_week
      if (!is.null(r) && length(r) == 1 && r %in% v) r else v[1] %|0|% NULL
    })

    # ---- trajectory exclusion and subset ------------------------------------
    traj_labels <- shiny::reactive({
      v <- col_values("trajectory")
      if (is.null(v)) return(character(0))
      v <- unique(as.character(v)); natural_order(v[!is.na(v)])
    })
    default_exclude <- shiny::reactive(intersect("Other", traj_labels()))
    excl_rv <- shiny::reactiveVal(NULL)      # NULL = default
    shiny::observeEvent(list(source(), input$file), excl_rv(NULL), ignoreInit = TRUE)
    shiny::observeEvent(input$traj_exclude, excl_rv(input$traj_exclude %|0|% character(0)),
                        ignoreNULL = FALSE, ignoreInit = TRUE)
    traj_exclude <- shiny::reactive({
      e <- excl_rv()
      if (is.null(e)) default_exclude() else intersect(e, traj_labels())
    })
    output$traj_ui <- shiny::renderUI({
      lab <- traj_labels()
      if (!length(lab)) return(NULL)
      cur_ex <- shiny::isolate(traj_exclude())
      kept <- setdiff(lab, cur_ex)
      cur_keep <- intersect(shiny::isolate(input$traj_keep), kept)
      bslib::accordion(open = FALSE, class = "mb-2",
        bslib::accordion_panel("Trajectories", icon = fontawesome::fa("filter", a11y = "deco"),
          shiny::selectizeInput(ns("traj_exclude"), "Exclude trajectory labels", lab,
                                selected = cur_ex, multiple = TRUE),
          shiny::selectizeInput(ns("traj_keep"), "Fit only these trajectories", kept,
                                selected = cur_keep, multiple = TRUE,
                                options = list(placeholder = "All trajectories")),
          shiny::helpText(class = "small", "Leave empty to fit every remaining trajectory.")))
    })
    traj_keep <- shiny::reactive({
      k <- input$traj_keep
      k <- intersect(k %|0|% character(0), setdiff(traj_labels(), traj_exclude()))
      if (length(k)) k else NULL
    })

    # ---- preparation ------------------------------------------------------------
    prepared <- shiny::reactive({
      df <- raw(); cc <- cols()
      if (source() == "upload") {
        p <- col_problems()
        shiny::validate(shiny::need(!length(p), paste(
          "Column mapping incomplete:", paste(p, collapse = " "))))
      }
      r <- ref()
      shiny::validate(shiny::need(!is.null(r), "No treatment values found."))
      excl <- traj_exclude()
      out <- tryCatch(
        prepare_for_app(df, cc, structure = structure(), treatment_ref = r,
                        trajectory_exclude = if (length(excl)) excl else character(0),
                        ref_week = ref_week(), trajectories = traj_keep(),
                        family = family(), transform = transform(), offset = offset()),
        error = function(e) shiny::validate(shiny::need(FALSE,
          paste("Data problem:", conditionMessage(e)))))
      shiny::validate(shiny::need(nrow(out) > 0,
        "No rows left after preparing the data (all trajectories excluded?)."))
      out
    })

    # One series per subject: the clone and patient random effects coincide,
    # so a single (subject) intercept is kept.
    drop_patient <- shiny::reactive(drop_patient_in() || no_clone())

    # `extra` is NULL for binomial nested data, so the precomputed example key
    # still matches; the Gaussian family and its settings are added only for
    # Gaussian data.
    data_key <- shiny::reactive({
      ex <- if (structure() == "subject") "subject" else NULL
      if (family() == "gaussian")
        ex <- list(ex, "gaussian", transform(), offset(), re_opts_clean(re_opts()))
      make_data_key(prepared(), drop_patient(), extra = ex)
    })

    # ---- validation: percentage guard + design checks ---------------------------
    # The percentage guard concerns counts, so it is off for a continuous outcome.
    guard <- shiny::reactive(if (family() == "gaussian") NULL else
      percentage_guard(col_values("count"), col_values("total")))
    one_to_one <- shiny::reactive({
      if (structure() == "subject") return(FALSE)
      p <- tryCatch(prepared(), error = function(e) NULL)
      !is.null(p) && nested_one_to_one(p)
    })
    output$guard <- shiny::renderUI({
      g <- guard()
      if (is.null(g)) return(NULL)
      shiny::div(class = "small alert alert-warning py-1 px-2 mb-2",
                 fontawesome::fa("triangle-exclamation", a11y = "deco"), " ", g)
    })
    output$one_to_one <- shiny::renderUI({
      if (!isTRUE(one_to_one())) return(NULL)
      shiny::div(class = "small alert alert-warning py-1 px-2 mb-2",
        fontawesome::fa("triangle-exclamation", a11y = "deco"),
        " Every subject has exactly one unit, so the clone and patient random",
        "intercepts are aliased.",
        shiny::actionLink(ns("switch_subject"), "Switch to one series per subject"))
    })
    shiny::observeEvent(input$switch_subject,
      shiny::updateRadioButtons(session, "structure", selected = "subject"))

    # One series per subject but several rows per subject and timepoint: the
    # rows would be treated as independent repeated observations of one series.
    dup_series <- shiny::reactive({
      if (structure() != "subject") return(0L)
      p <- tryCatch(as.data.frame(prepared()), error = function(e) NULL)
      if (is.null(p) || !nrow(p)) return(0L)
      key <- paste(p$patient_id, p$timepoint_num,
                   if ("trajectory" %in% names(p)) p$trajectory else "")
      length(unique(key[duplicated(key)]))
    })

    # Note for the synthetic continuous example, counted from the data so it
    # always matches the tiles (the example is fixed to units nested in subjects).
    output$example_note <- shiny::renderUI({
      if (!identical(source(), "continuous_example")) return(NULL)
      p <- tryCatch(as.data.frame(prepared()), error = function(e) NULL)
      n_u <- if (is.null(p)) NA else length(unique(p$clone_id))
      n_s <- if (is.null(p)) NA else length(unique(p$patient_id))
      n_a <- if (is.null(p)) NA else length(unique(p$treatment))
      wk <- if (is.null(p)) NULL else range(p$timepoint_num)
      shiny::div(class = "small alert alert-info py-1 px-2 mb-2",
        fontawesome::fa("flask", a11y = "deco"),
        sprintf(paste(" Synthetic data (not real subjects): %s units nested in %s subjects",
                      "(about %s per subject), every subject carrying all %s arms, a continuous",
                      "outcome measured weekly over weeks %s to %s, modelled on the log scale",
                      "by default."),
                n_u, n_s, if (is.na(n_u)) NA else round(n_u / n_s), n_a,
                if (is.null(wk)) "?" else wk[1], if (is.null(wk)) "?" else wk[2]),
        "If models were already fitted in this session it fits on selection;",
        "otherwise press Fit models.")
    })

    design <- shiny::reactive({
      dc <- design_check(prepared(), structure())
      extra <- list()
      if (dup_series() > 0)
        extra[[length(extra) + 1]] <- data.frame(level = "warning", scope = "overall",
          message = sprintf(paste("'One series per subject' is selected but %d subject-timepoint",
            "combinations have more than one row. These rows are treated as separate",
            "observations of the same series (pseudo-replication). If the file holds several",
            "units per subject, choose 'Units nested in subjects' and map the unit column."),
            dup_series()), stringsAsFactors = FALSE)
      if (!is.null(guard()))
        extra[[length(extra) + 1]] <- data.frame(level = "warning", scope = "overall",
                                                 message = guard(), stringsAsFactors = FALSE)
      if (isTRUE(one_to_one()))
        extra[[length(extra) + 1]] <- data.frame(level = "warning", scope = "overall",
          message = paste("Each subject has exactly one unit: the clone and patient",
                          "random intercepts are aliased. Consider 'One series per subject'."),
          stringsAsFactors = FALSE)
      if (structure() == "subject")
        extra[[length(extra) + 1]] <- data.frame(level = "info", scope = "overall",
          message = paste0(SUBJECT_RE_LABEL, "."), stringsAsFactors = FALSE)
      do.call(rbind, c(extra, list(dc)))
    })

    output$fit_hint <- shiny::renderUI({
      # The continuous example's own note already says when it fits.
      if (source() %in% c("example", "continuous_example")) return(NULL)
      shiny::div(class = "small text-muted mt-1",
        "This data source is fitted only when you press Fit models.")
    })

    # Everything needed to reproduce the current analysis (export module).
    settings <- shiny::reactive(list(
      source = source(),
      data_file = switch(source(), example = "example_trajectories.csv (synthetic, bundled with cyclotraj)",
                         subject_demo = "example_subject_level.csv (synthetic, bundled with the app)",
                         continuous_example = "example_continuous.csv (synthetic, bundled with cyclotraj)",
                         upload = input$file$name %|0|% "uploaded file"),
      cols = cols(), structure = structure(), treatment_ref = ref(),
      ref_week = ref_week(), trajectory_exclude = traj_exclude(),
      trajectories = traj_keep(), drop_patient = drop_patient(),
      guard = guard(), family = family(),
      transform = if (family() == "gaussian") transform() else NULL,
      offset = if (family() == "gaussian") offset() else NULL,
      re_opts = if (family() == "gaussian") re_opts_clean(re_opts()) else NULL))

    # ---- onboarding: open the mapping after an upload; validation summary ----
    has_file <- shiny::reactive(!is.null(input$file))
    # Count of accepted Fit presses (read by the fit module). A press with
    # Upload selected but no file loaded only shows a notification: it is not
    # counted, so it cannot leave a pending fit that runs later on another source.
    fit_n <- shiny::reactiveVal(0L)
    shiny::observeEvent(input$fit, {
      if (identical(source(), "upload") && !has_file()) {
        shiny::showNotification(
          "Load a data file first: choose it under Long-format data file in the Data section.",
          type = "warning", duration = 6)
      } else {
        fit_n(fit_n() + 1L)
      }
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$file,
      bslib::accordion_panel_open("map_acc", "colmap", session = session), ignoreInit = TRUE)

    validation <- shiny::reactive({
      p <- tryCatch(prepared(), error = function(e) e)
      if (inherits(p, "error")) {
        msg <- conditionMessage(p)
        if (!nzchar(msg)) return(NULL)
        return(list(rows = NA, units = NA, subjects = NA, timepoints = NA, arms = NA,
                    trajectories = NA, dropped_excluded = NA, subject = structure() == "subject",
                    messages = data.frame(level = "error", scope = "overall", message = msg,
                                          stringsAsFactors = FALSE)))
      }
      tv <- col_values("trajectory")
      dropped <- if (is.null(tv)) 0L else sum(as.character(tv) %in% traj_exclude())
      dg <- tryCatch(design(), error = function(e) NULL)
      msgs <- if (is.null(dg)) NULL else dg[dg$level %in% c("error", "warning"), , drop = FALSE]
      list(rows = nrow(p), units = nlevels(droplevels(p$clone_id)),
           subjects = nlevels(droplevels(p$patient_id)),
           timepoints = length(unique(p$timepoint_num)),
           arms = nlevels(droplevels(p$treatment)),
           trajectories = length(trajectory_levels(p)),
           dropped_excluded = dropped, subject = structure() == "subject",
           messages = msgs)
    })

    list(prepared = prepared, data_key = data_key, ref = ref, source = source,
         has_file = has_file, validation = validation,
         structure_input = structure_in,
         drop_patient = drop_patient, design = design, no_clone = no_clone,
         structure = structure, ref_week = ref_week, settings = settings,
         family = family, re_opts = re_opts,
         fit_click = shiny::reactive(fit_n()))
  })
}

# ---- Data tab: validation summary, design checks, prepared-data preview ------
mod_datatab_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::nav_panel("Data", icon = fontawesome::fa("table"), value = "data",
    shiny::uiOutput(ns("validation")),
    bslib::card(
      bslib::card_header(fontawesome::fa("list-check", a11y = "deco"), " Design checks"),
      bslib::card_body(
        shiny::div(class = "small text-muted",
          "Errors block the fit of their scope (a trajectory, or everything when the",
          "scope is overall); warnings flag unstable estimates."),
        reactable::reactableOutput(ns("design")))),
    bslib::card(full_screen = TRUE,
      bslib::card_header(fontawesome::fa("table", a11y = "deco"),
                         shiny::textOutput(ns("preview_title"), inline = TRUE)),
      bslib::card_body(reactable::reactableOutput(ns("preview")))))
}

mod_datatab_server <- function(id, data, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    output$validation <- shiny::renderUI(validation_card(data$validation()))
    output$design <- reactable::renderReactable(design_reactable(data$design(), dark()))
    output$preview_title <- shiny::renderText(if (identical(data$structure(), "subject"))
      " Prepared data (one row per subject and timepoint)" else
      " Prepared data (one row per unit and timepoint)")
    output$preview <- reactable::renderReactable({
      d <- as.data.frame(data$prepared())
      ref <- levels(d$treatment)[1]
      # One series per subject: clone_id only repeats patient_id, so hide it.
      if (identical(data$structure(), "subject")) d$clone_id <- NULL
      d$treatment <- arm_label(as.character(d$treatment), ref)
      cols <- list()
      if ("perc" %in% names(d)) {
        d$perc <- round(d$perc, 3)
        cols$perc <- reactable::colDef(name = "Frequency (%)")
      }
      if ("y" %in% names(d)) {
        d$y <- round(d$y, 4)
        cols$y_raw <- reactable::colDef(name = outcome_info(data$prepared())$name)
        cols$y <- reactable::colDef(name = paste("Model scale:",
                                                 model_scale_label(data$prepared())))
      }
      # Long unit IDs (e.g. TCR nucleotide sequences) are cut to one line; the
      # full ID is in the tooltip.
      if ("clone_id" %in% names(d))
        cols$clone_id <- reactable::colDef(minWidth = 220, cell = function(v)
          shiny::span(class = "cell-ellipsis", title = v, v))
      reactable::reactable(d, striped = TRUE, compact = TRUE, filterable = TRUE,
        defaultPageSize = 15, showPageSizeOptions = TRUE,
        columns = cols,
        theme = cyclo_reactable_theme(dark()))
    })
  })
}
