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
      if (sum(sa$count) == 0)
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
                              structure = c("nested", "subject")) {
  if (!inherits(prepared, "cyclotraj_data"))
    stop("`prepared` must come from cyclotraj::prepare_clone_data().")
  structure <- match.arg(structure)
  # One series per subject: clone_id carries the subject, so only one random
  # intercept may be fitted.
  if (structure == "subject") drop_patient <- TRUE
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
        cyclotraj::analyze_trajectory(sub, drop_patient = drop_patient, label = tv),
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
  class(out) <- "cyclotraj_analysis"
  out
}

# ---- data structure, reference week, trajectory subset -----------------------

STRUCTURE_CHOICES <- c(
  "Units nested in subjects (e.g. clones within patients)" = "nested",
  "One series per subject (no unit level, e.g. a flow cytometry proportion)" = "subject")

SUBJECT_RE_LABEL <- "Random intercept: subject only (no unit level)"

# Plain-language random-effects structure actually fitted.
re_label <- function(structure = "nested", drop_patient = FALSE) {
  if (identical(structure, "subject")) SUBJECT_RE_LABEL
  else if (isTRUE(drop_patient)) "Random intercept: clone only (patient random effect dropped)"
  else "Random intercepts: clone and patient"
}
analysis_structure <- function(res) res$structure %|0|% "nested"
analysis_re_label <- function(res)
  re_label(analysis_structure(res), isTRUE(res$drop_patient))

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
prepare_for_app <- function(raw, cols, structure = "nested", treatment_ref = NULL,
                            trajectory_exclude = "Other", ref_week = NULL,
                            trajectories = NULL) {
  clone_col <- if (identical(structure, "subject") || is.null(cols$clone) ||
                   identical(cols$clone, "(none)")) cols$patient else cols$clone
  out <- cyclotraj::prepare_clone_data(raw, clone = clone_col, patient = cols$patient,
    treatment = cols$treatment, timepoint = cols$timepoint, count = cols$count,
    total = cols$total, trajectory = cols$trajectory, treatment_ref = treatment_ref,
    trajectory_exclude = trajectory_exclude)
  out <- subset_trajectories(out, trajectories)
  apply_reference_week(out, ref_week)
}
