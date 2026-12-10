# =============================================================================
# Robust fitting: design checks, a crash-proof wrapper around the cyclotraj
# per-trajectory analysis, and the content hash used as the cache key.
# Definitions only.
# =============================================================================

# Content hash of what the fit depends on: the prepared data (values, factor
# levels incl. the reference order) and the patient random-effect switch.
# Columns are rebuilt as plain (non-ALTREP) vectors first: R may store the same
# values in different internal forms (e.g. deferred number-to-string levels),
# which would serialize, and hash, differently.
make_data_key <- function(prepared, drop_patient, extra = NULL) {
  d <- as.data.frame(prepared)
  canon <- lapply(d, function(x) {
    if (is.factor(x)) list(as.integer(x) + 0L, paste0(levels(x)))
    else if (is.character(x)) paste0(x)
    else if (is.integer(x)) x + 0L
    else if (is.numeric(x)) x + 0
    else x
  })
  # `extra` (e.g. the data structure) is appended only when set, so the
  # default nested key equals the precomputed example key.
  if (is.null(extra)) rlang::hash(list(names(d), canon, isTRUE(drop_patient)))
  else rlang::hash(list(names(d), canon, isTRUE(drop_patient), extra))
}

# Trajectories in display order ("all" when there is no trajectory column).
trajectory_levels <- function(prepared) {
  if ("trajectory" %in% names(prepared))
    natural_order(levels(droplevels(prepared$trajectory)))
  else "all"
}

# Design checks. Returns data.frame(level, scope, message), level in
# error / warning / info. Errors block the fit of their scope. `structure`
# only sets the wording: clones (nested) or subjects (one series per subject).
design_check <- function(prepared, structure = "nested") {
  rows <- list()
  add <- function(level, scope, msg)
    rows[[length(rows) + 1]] <<- data.frame(level = level, scope = scope,
                                            message = msg, stringsAsFactors = FALSE)
  gauss <- identical(attr(prepared, "cyclotraj_family"), "gaussian")
  d <- as.data.frame(prepared)
  if (!nrow(d)) {
    add("error", "overall", "No rows left after preparing the data.")
    return(do.call(rbind, rows))
  }
  ref <- levels(prepared$treatment)[1]
  arms <- unique(as.character(d$treatment))
  tps <- sort(unique(d$timepoint_num))
  ref_lab <- levels(prepared$timepoint_cat)[1]
  has_traj <- "trajectory" %in% names(d)

  if (length(arms) < 2)
    add("error", "overall", sprintf(
      "Only %d treatment arm present; at least 2 are needed to compare arms.",
      length(arms)))
  if (length(tps) < 2)
    add("error", "overall", sprintf(
      "Only %d timepoint present; at least 2 are needed to model change over time.",
      length(tps)))
  if (!has_traj && nrow(d) > 20000)
    add("error", "overall", sprintf(paste(
      "No trajectory column and %s rows: fitting everything as one group would",
      "be very slow. Map a trajectory/cluster column or subset the data."),
      format(nrow(d), big.mark = ",")))
  add("info", "overall", sprintf(
    "%d arms, %d timepoints (reference week %s), %d %s, reference arm %s.",
    length(arms), length(tps), ref_lab, length(unique(d$patient_id)),
    if (identical(structure, "subject")) "subjects" else "patients",
    arm_label(ref)))

  scopes <- if (has_traj) trajectory_levels(prepared) else "all"
  for (s in scopes) {
    sub <- if (has_traj) d[as.character(d$trajectory) == s, , drop = FALSE] else d
    n_clone <- length(unique(sub$clone_id))
    s_arms <- unique(as.character(sub$treatment))
    if (n_clone < 2)
      add("error", s, sprintf("Only %d %s; at least 2 are needed.", n_clone,
                              unit_noun(structure, n_clone)))
    if (length(s_arms) < 2)
      add("error", s, sprintf("Only %d arm present; at least 2 are needed.",
                              length(s_arms)))
    if (!ref %in% s_arms)
      add("error", s, sprintf(
        "The reference arm (%s) is absent from this trajectory.", arm_label(ref)))
    for (a in s_arms) {
      sa <- sub[sub$treatment == a, , drop = FALSE]
      if (!any(as.character(sa$timepoint_cat) != ref_lab))
        add("error", s, sprintf("Arm %s has no timepoint other than the reference week.",
                                arm_label(a)))
      if (!gauss && sum(sa$count) == 0)
        add("warning", s, sprintf(
          "Arm %s has all-zero counts here; its estimates will be unstable.",
          arm_label(a)))
    }
  }
  do.call(rbind, rows)
}

# Fit every trajectory without ever throwing. Returns a cyclotraj_analysis
# (so cyclotraj::results_table still works) with extra elements `failed`
# (data.frame trajectory/reason) and `warnings` (named list).
safe_run_analysis <- function(prepared, drop_patient = FALSE, progress = NULL,
                              structure = c("nested", "subject"), re_opts = NULL) {
  if (!inherits(prepared, "cyclotraj_data"))
    stop("`prepared` must come from cyclotraj::prepare_clone_data().")
  structure <- match.arg(structure)
  family <- attr(prepared, "cyclotraj_family") %|0|% "binomial"
  # One series per subject: clone_id carries the subject, so only one random
  # intercept may be fitted.
  if (structure == "subject") drop_patient <- TRUE
  fit_re <- fit_re_args(re_opts, structure, drop_patient, family)
  ref <- levels(prepared$treatment)[1]
  has_traj <- "trajectory" %in% names(prepared)
  trajs <- trajectory_levels(prepared)
  dc <- design_check(prepared, structure)
  overall_err <- dc$message[dc$level == "error" & dc$scope == "overall"]

  results <- list(); failed <- list(); warns <- list()
  n <- length(trajs)
  for (i in seq_along(trajs)) {
    tv <- trajs[i]
    if (is.function(progress)) try(progress(i, n, tv), silent = TRUE)
    errs <- c(overall_err, dc$message[dc$level == "error" & dc$scope == tv])
    if (length(errs)) {
      failed[[length(failed) + 1]] <- data.frame(
        trajectory = tv, reason = paste(errs, collapse = " "),
        stringsAsFactors = FALSE)
      next
    }
    sub <- if (has_traj) prepared[prepared$trajectory == tv, , drop = FALSE] else prepared
    w <- character(0)
    fit <- tryCatch(
      withCallingHandlers(
        do.call(cyclotraj::analyze_trajectory,
                c(list(sub, drop_patient = drop_patient, label = tv, family = family),
                  fit_re)),
        warning = function(cw) {
          w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning")
        },
        message = function(cm) invokeRestart("muffleMessage")),
      error = function(e) e)
    if (length(w)) warns[[tv]] <- unique(w)
    if (inherits(fit, "error")) {
      failed[[length(failed) + 1]] <- data.frame(
        trajectory = tv, reason = paste("Model fit failed:", conditionMessage(fit)),
        stringsAsFactors = FALSE)
      next
    }
    fit_ref <- levels(fit$continuous@frame$treatment)[1]
    if (!identical(fit_ref, ref)) {
      failed[[length(failed) + 1]] <- data.frame(
        trajectory = tv, reason = sprintf(
          "reference arm absent (fit used %s instead of %s)",
          arm_label(fit_ref), arm_label(ref)), stringsAsFactors = FALSE)
      next
    }
    results[[tv]] <- fit
  }
  failed <- if (length(failed)) do.call(rbind, failed) else
    data.frame(trajectory = character(0), reason = character(0),
               stringsAsFactors = FALSE)
  out <- list(data = prepared, trajectories = results, failed = failed,
              warnings = warns, design = dc, reference = ref,
              drop_patient = isTRUE(drop_patient), structure = structure,
              ref_week = ref_week_of(prepared))
  # Family and scale only for Gaussian fits, so binomial analyses (and the
  # precomputed example) keep exactly their previous shape.
  if (identical(family, "gaussian")) {
    out$family <- family
    out$scale <- if (length(results)) cyclotraj::effect_scale(results[[1]]$continuous)
                 else cyclotraj::effect_scale(prepared)
    out$re_opts <- re_opts_clean(re_opts)
  }
  class(out) <- "cyclotraj_analysis"
  out
}

# ---- data structure, reference week, trajectory subset -----------------------

STRUCTURE_CHOICES <- c(
  "Units nested in subjects (e.g. clones within patients)" = "nested",
  "One series per subject (no unit level, e.g. a flow cytometry proportion)" = "subject")

SUBJECT_RE_LABEL <- "Random intercept: subject only (no unit level)"

# Random-effect options of the Gaussian path (checkboxes in the sidebar):
# subject_slope, unit_slope, trt_time (subject-level random treatment by time).
re_opts_clean <- function(re_opts) {
  list(subject_slope = isTRUE(re_opts$subject_slope),
       unit_slope = isTRUE(re_opts$unit_slope),
       trt_time = isTRUE(re_opts$trt_time))
}

# Map the options onto cyclotraj's fitting arguments. With one series per
# subject clone_id carries the subject, so a subject slope is a unit slope and
# the subject-level treatment-by-time term (which needs patient_id) is not
# available. Binomial fits keep the package defaults.
fit_re_args <- function(re_opts, structure = "nested", drop_patient = FALSE,
                        family = "binomial") {
  o <- re_opts_clean(re_opts)
  if (!identical(family, "gaussian") || !any(unlist(o))) return(list())
  if (identical(structure, "subject") || isTRUE(drop_patient)) {
    return(list(re_unit = if (o$unit_slope || o$subject_slope) "slope" else "intercept"))
  }
  list(re_unit = if (o$unit_slope) "slope" else "intercept",
       re_subject = if (o$subject_slope) "slope" else "intercept",
       random_trt_time = o$trt_time)
}

# Plain-language random-effects structure actually fitted. `re` (optional) is
# the random-effects string of a fitted model, appended verbatim.
re_label <- function(structure = "nested", drop_patient = FALSE, re_opts = NULL,
                     family = "binomial", re = NULL) {
  base <- if (identical(structure, "subject")) SUBJECT_RE_LABEL
    else if (isTRUE(drop_patient)) "Random intercept: clone only (patient random effect dropped)"
    else "Random intercepts: clone and patient"
  if (!identical(family, "gaussian")) return(base)
  args <- fit_re_args(re_opts, structure, drop_patient, family)
  extra <- c(if (identical(args$re_unit, "slope"))
               if (identical(structure, "subject")) "subject random slope" else "unit random slope",
             if (identical(args$re_subject, "slope")) "subject random slope",
             if (isTRUE(args$random_trt_time)) "subject-level random treatment by time")
  if (identical(structure, "subject")) base <- "Random intercept: subject only (no unit level)"
  else base <- sub("clone", "unit", sub("patient", "subject", base))
  out <- if (length(extra)) paste0(base, "; ", paste(extra, collapse = ", "), " (uncorrelated)") else base
  if (!is.null(re)) out <- paste0(out, " [", re, "]")
  out
}
analysis_structure <- function(res) res$structure %|0|% "nested"
analysis_re_label <- function(res) {
  if (!is_gaussian(res))
    return(re_label(analysis_structure(res), isTRUE(res$drop_patient)))
  re <- NULL
  if (length(res$trajectories)) {
    tr <- res$trajectories[[1]]
    rc <- attr(tr$continuous, "cyclotraj_re"); rd <- attr(tr$did, "cyclotraj_re")
    re <- if (identical(rc, rd)) rc else paste0("continuous: ", rc, "; DiD: ", rd)
  }
  re_label(analysis_structure(res), isTRUE(res$drop_patient), res$re_opts,
           "gaussian", re)
}

# Reference week label (first level of timepoint_cat) and its numeric value.
ref_week_of <- function(prepared) {
  lv <- levels(prepared$timepoint_cat)
  if (!length(lv)) return(NA_real_)
  suppressWarnings(as.numeric(lv[1]))
}
# Original (unshifted) week of every row.
original_week <- function(prepared) {
  rw <- ref_week_of(prepared)
  prepared$timepoint_num + (if (is.na(rw)) 0 else rw)
}

# Make `ref` (a timepoint label) the reference week: relevel timepoint_cat so
# it comes first (DiD contrasts are then week t vs week ref) and shift
# timepoint_num so 0 is the reference week (the continuous model's treatment
# main effect is then the difference at the reference week). Labels of
# timepoint_cat keep the original weeks. A no-op for the smallest week when it
# is 0, so the default prepared data are unchanged.
apply_reference_week <- function(prepared, ref = NULL) {
  lv <- levels(prepared$timepoint_cat)
  if (is.null(ref) || !length(ref) || is.na(ref) || !as.character(ref) %in% lv)
    ref <- lv[1]
  ref <- as.character(ref)
  num <- as.numeric(lv)
  new_lv <- c(ref, lv[lv != ref])
  if (!identical(new_lv, lv))
    prepared$timepoint_cat <- factor(as.character(prepared$timepoint_cat), levels = new_lv)
  shift <- as.numeric(ref)
  if (shift != 0) prepared$timepoint_num <- prepared$timepoint_num - shift
  prepared
}

# Keep only the selected trajectories (NULL/empty = all). Drops unused levels.
subset_trajectories <- function(prepared, keep = NULL) {
  if (!"trajectory" %in% names(prepared) || !length(keep)) return(prepared)
  keep <- intersect(as.character(keep), levels(prepared$trajectory))
  if (!length(keep)) return(prepared)
  if (setequal(keep, levels(droplevels(prepared$trajectory)))) return(prepared)
  out <- prepared[prepared$trajectory %in% keep, , drop = FALSE]
  out$trajectory <- droplevels(out$trajectory)
  out$clone_id <- droplevels(out$clone_id)
  out$patient_id <- droplevels(out$patient_id)
  out
}

PERCENT_GUARD_MSG <- paste(
  "Counts look like percentages. The binomial model treats them as cell counts",
  "out of the total, which misstates precision; obtain the gated cell counts if possible.")

# Fires (returns the message) when the count column has non-integer values,
# or the total is constant or equal to 100. Run on the raw columns, before
# prepare_clone_data() rounds them. NULL when it does not fire.
percentage_guard <- function(count, total) {
  count <- suppressWarnings(as.numeric(count))
  total <- suppressWarnings(as.numeric(total))
  count <- count[!is.na(count)]; total <- total[!is.na(total)]
  if (!length(count) || !length(total)) return(NULL)
  non_int <- any(abs(count - round(count)) > 1e-8)
  const <- length(unique(total)) == 1
  is100 <- all(abs(total - 100) < 1e-8)
  if (non_int || const || is100) PERCENT_GUARD_MSG else NULL
}

# In nested mode: does every subject carry exactly one unit (clone)? Then the
# clone and patient random intercepts are aliased.
nested_one_to_one <- function(prepared) {
  d <- as.data.frame(prepared)
  if (!nrow(d)) return(FALSE)
  per_pat <- tapply(as.character(d$clone_id), d$patient_id,
                    function(x) length(unique(x)))
  per_pat <- per_pat[!is.na(per_pat)]
  length(per_pat) > 0 && all(per_pat == 1)
}

# The single preparation path shared by the app, the tests and reproduce.R.
# cols: named list (clone, patient, treatment, timepoint, count, total,
# trajectory or NULL). structure "subject" sets clone := patient.
# Gaussian: family = "gaussian" with cols$outcome (and optionally
# cols$time_exact) mapped; transform/offset as in prepare_clone_data().
prepare_for_app <- function(raw, cols, structure = "nested", treatment_ref = NULL,
                            trajectory_exclude = "Other", ref_week = NULL,
                            trajectories = NULL, family = "binomial",
                            outcome = NULL, transform = "none", offset = 1,
                            time_exact = NULL) {
  clone_col <- if (identical(structure, "subject") || is.null(cols$clone) ||
                   identical(cols$clone, "(none)")) cols$patient else cols$clone
  out <- if (identical(family, "gaussian")) {
    te <- time_exact %|0|% cols$time_exact
    if (identical(te, "(none)")) te <- NULL
    cyclotraj::prepare_clone_data(raw, clone = clone_col, patient = cols$patient,
      treatment = cols$treatment, timepoint = cols$timepoint,
      trajectory = cols$trajectory, treatment_ref = treatment_ref,
      trajectory_exclude = trajectory_exclude, family = "gaussian",
      outcome = outcome %|0|% cols$outcome, transform = transform,
      offset = offset, time_exact = te)
  } else cyclotraj::prepare_clone_data(raw, clone = clone_col, patient = cols$patient,
    treatment = cols$treatment, timepoint = cols$timepoint, count = cols$count,
    total = cols$total, trajectory = cols$trajectory, treatment_ref = treatment_ref,
    trajectory_exclude = trajectory_exclude)
  out <- subset_trajectories(out, trajectories)
  apply_reference_week(out, ref_week)
}
