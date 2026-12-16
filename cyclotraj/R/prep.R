#' Prepare longitudinal clone-count data for modeling
#'
#' Validates and standardizes a long-format data set (one row per
#' clone x patient x timepoint) into the canonical columns used by the rest of
#' the package. The function is deliberately generic: any nested longitudinal
#' count/proportion data can be supplied by mapping its column names through the
#' arguments below.
#'
#' @param data A data frame in long format.
#' @param clone,patient,treatment,timepoint,count,total Column names (as strings)
#'   for, respectively, the tracked unit (clone), the grouping subject (patient),
#'   the treatment/condition, the observation time (numeric weeks or similar),
#'   the observed count of the unit, and the sample total the count is out of.
#' @param trajectory Optional column name giving a pre-computed trajectory/cluster
#'   label (e.g. Cyclone's output). If \code{NULL}, all rows are treated as a
#'   single group.
#' @param treatment_ref Reference level for \code{treatment}. Defaults to the
#'   first level encountered. All treatment effects are reported relative to this
#'   arm.
#' @param trajectory_exclude Character vector of trajectory labels to drop
#'   (e.g. \code{"Other"} for non-selected clones). Ignored if \code{trajectory}
#'   is \code{NULL}.
#' @param family Outcome family, set once here and read by every downstream
#'   function: \code{"binomial"} (the default; a count out of a sample total,
#'   modeled with a binomial GLMM) or \code{"gaussian"} (a continuous
#'   measurement, modeled with a linear mixed model). Stored as
#'   \code{attr(, "cyclotraj_family")}.
#' @param outcome Gaussian only: the column holding the continuous measurement.
#'   Ignored for the binomial family.
#' @param transform Gaussian only: \code{"none"} models the outcome as is;
#'   \code{"log"} models \code{log(outcome + offset)}, so effects
#'   exponentiate to ratios of geometric means. Ignored for the binomial family.
#' @param offset Gaussian only: the constant added before taking logs (default
#'   1, which keeps zeros finite). Use 0 for a strictly positive outcome.
#' @param time_exact Gaussian only, optional: a column of exact observation
#'   times (e.g. \code{day / 7}). If given, \code{timepoint_num} (used by the
#'   continuous-time model) comes from this column while \code{timepoint_cat}
#'   (used by the difference-in-differences model) stays the binned
#'   \code{timepoint}.
#' @param keep Optional character vector of extra columns carried through
#'   unchanged, for use in custom random-effects terms (see the \code{random}
#'   argument of \code{\link{fit_continuous}}).
#'
#' @details Validation is strict by design, because the failure modes it guards
#'   against are silent: a missing identifier or treatment value, or a row with
#'   \code{total == 0}, would otherwise be dropped (or turned into an undefined
#'   proportion) somewhere downstream rather than reported here. All such rows
#'   raise an error. Numeric coercion of \code{count} and \code{total} goes
#'   through character for non-numeric columns, so a factor-valued count yields
#'   its labels rather than its integer level codes; non-integer values are
#'   rounded with a warning.
#'
#'   For the Gaussian family the outcome must be numeric, finite and
#'   non-missing. Rows with a missing outcome must be dropped beforehand;
#'   unbalanced panels, including units that drop out early, are fine for a
#'   linear mixed model. Treatment may vary within a subject (for example a
#'   xenograft model carrying both a treated and a control arm).
#'
#' @return A data frame of class \code{cyclotraj_data} with standardized columns:
#'   \code{clone_id}, \code{patient_id}, \code{treatment} (factor, reference
#'   first), \code{timepoint_num} (numeric), \code{timepoint_cat} (factor,
#'   baseline first), (if supplied) \code{trajectory} (factor), any \code{keep}
#'   columns, and the outcome columns: \code{count}, \code{total}, \code{perc}
#'   for the binomial family, or \code{y_raw} (the outcome as supplied) and
#'   \code{y} (the modeling scale) for the Gaussian family. Attributes
#'   \code{cyclotraj_family} and \code{cyclotraj_transform} (a list with
#'   \code{type} and \code{offset}) record how the data are to be modeled.
#'
#' @examples
#' d <- prepare_clone_data(read_example_data())
#' levels(d$treatment)
#'
#' g <- prepare_clone_data(read_example_data("continuous"), clone = "unit_id",
#'                         patient = "subject_id", timepoint = "week",
#'                         trajectory = "cluster", family = "gaussian",
#'                         outcome = "volume", transform = "log")
#' head(g)
#'
#' @export
prepare_clone_data <- function(data,
                               clone = "clone_id",
                               patient = "patient_alias",
                               treatment = "treatment",
                               timepoint = "timepoint",
                               count = "n",
                               total = "n_tcells_tp",
                               trajectory = "k",
                               treatment_ref = NULL,
                               trajectory_exclude = "Other",
                               family = c("binomial", "gaussian"),
                               outcome = "y",
                               transform = c("none", "log"),
                               offset = 1,
                               time_exact = NULL,
                               keep = NULL) {
  stopifnot(is.data.frame(data))
  family <- match.arg(family)
  if (identical(family, "gaussian")) {
    return(.prepare_gaussian(
      data, clone = clone, patient = patient, treatment = treatment,
      timepoint = timepoint, trajectory = trajectory,
      treatment_ref = treatment_ref, trajectory_exclude = trajectory_exclude,
      outcome = outcome, transform = match.arg(transform), offset = offset,
      time_exact = time_exact, keep = keep))
  }
  if (!is.null(time_exact)) {
    stop("`time_exact` is only supported with family = \"gaussian\".",
         call. = FALSE)
  }
  .check_keep(data, keep)
  req <- c(clone, patient, treatment, timepoint, count, total)
  missing_cols <- setdiff(req, names(data))
  if (length(missing_cols)) {
    stop("Missing required column(s): ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }
  has_traj <- !is.null(trajectory) && trajectory %in% names(data)

  ## Coerce via character when the column is not already numeric: as.numeric()
  ## applied to a factor returns the integer level codes, which would silently
  ## substitute ranks for counts.
  as_num <- function(x) {
    if (is.numeric(x)) as.numeric(x) else suppressWarnings(as.numeric(as.character(x)))
  }

  out <- data.frame(
    clone_id = as.factor(data[[clone]]),
    patient_id = as.factor(data[[patient]]),
    treatment = as.character(data[[treatment]]),
    timepoint_num = as_num(data[[timepoint]]),
    count = as_num(data[[count]]),
    total = as_num(data[[total]]),
    stringsAsFactors = FALSE
  )
  if (has_traj) out$trajectory <- as.character(data[[trajectory]])
  for (k in keep) out[[k]] <- data[[k]]

  ## ---- validation ----------------------------------------------------------
  if (any(is.na(out$timepoint_num))) {
    stop("`timepoint` must be numeric (or coercible to numeric).", call. = FALSE)
  }
  ## A missing identifier or treatment label is not benign: lme4 would drop
  ## those rows silently, changing the analysis set without saying so.
  id_na <- c(clone = anyNA(out$clone_id), patient = anyNA(out$patient_id),
             treatment = anyNA(out$treatment))
  if (any(id_na)) {
    stop("Missing values in: ", paste(names(id_na)[id_na], collapse = ", "),
         ". Rows with a missing identifier or treatment label would be dropped ",
         "silently when fitting; remove or impute them first.", call. = FALSE)
  }
  n_bad <- sum(is.na(out$count) | is.na(out$total))
  if (n_bad) {
    stop("`count` and `total` must be numeric and non-missing (", n_bad,
         " row(s) are missing or not coercible to a number).", call. = FALSE)
  }
  if (any(out$count < 0) || any(out$total < 0)) {
    stop("`count` and `total` must be non-negative.", call. = FALSE)
  }
  if (any(out$count > out$total)) {
    stop("`count` cannot exceed `total` in any row.", call. = FALSE)
  }
  ## total == 0 passes every check above but is a zero-trial binomial
  ## observation: it carries no information and makes `perc` undefined.
  n_zero <- sum(out$total == 0)
  if (n_zero) {
    stop(n_zero, " row(s) have `total` == 0. A sample with no observed units ",
         "contributes nothing to a binomial likelihood and gives an undefined ",
         "proportion; drop those rows before preparing the data.", call. = FALSE)
  }
  if (any(abs(out$count - round(out$count)) > 1e-8) ||
      any(abs(out$total - round(out$total)) > 1e-8)) {
    warning("Non-integer values in `count`/`total` were rounded; check that ",
            "these columns are counts and not proportions.", call. = FALSE)
  }
  out$count <- as.integer(round(out$count))
  out$total <- as.integer(round(out$total))
  if (anyNA(out$count) || anyNA(out$total)) {
    stop("`count`/`total` exceed the largest representable integer (",
         .Machine$integer.max, ").", call. = FALSE)
  }

  out <- .filter_trajectories(out, has_traj, trajectory_exclude)
  out <- .set_levels(out, treatment_ref)

  tp_levels <- sort(unique(out$timepoint_num))
  out$timepoint_cat <- factor(out$timepoint_num, levels = tp_levels)
  out$perc <- 100 * out$count / out$total

  class(out) <- c("cyclotraj_data", "data.frame")
  attr(out, "cyclotraj_family") <- "binomial"
  attr(out, "cyclotraj_transform") <- list(type = "none", offset = 0)
  out
}

## ---- helpers shared by both families --------------------------------------

## Drop rows with a missing trajectory label (with a warning) and the excluded
## labels, then turn the label into a factor.
.filter_trajectories <- function(out, has_traj, trajectory_exclude) {
  if (has_traj) {
    ## NA labels survive `trajectory_exclude` but are silently skipped later by
    ## run_clone_analysis(), so drop them here and say so.
    na_traj <- is.na(out$trajectory)
    if (any(na_traj)) {
      warning(sum(na_traj), " row(s) have a missing trajectory label and were ",
              "excluded.", call. = FALSE)
      out <- out[!na_traj, , drop = FALSE]
    }
    if (length(trajectory_exclude)) {
      out <- out[!out$trajectory %in% trajectory_exclude, , drop = FALSE]
    }
    out$trajectory <- factor(out$trajectory)
  }
  if (!nrow(out)) {
    stop("No rows remain after trajectory filtering; check `trajectory_exclude`.",
         call. = FALSE)
  }

  out
}

## Treatment levels (reference first) and dropped identifier levels.
.set_levels <- function(out, treatment_ref) {
  trt_levels <- unique(out$treatment)
  if (!is.null(treatment_ref)) {
    if (!treatment_ref %in% trt_levels) {
      stop("`treatment_ref` (\"", treatment_ref,
           "\") is not a value of `treatment`.", call. = FALSE)
    }
    trt_levels <- c(treatment_ref, setdiff(trt_levels, treatment_ref))
  }
  out$treatment <- factor(out$treatment, levels = trt_levels)
  out$clone_id <- droplevels(out$clone_id)
  out$patient_id <- droplevels(out$patient_id)

  out
}

.check_keep <- function(data, keep) {
  if (!length(keep)) return(invisible(NULL))
  if (!is.character(keep)) stop("`keep` must be a character vector of column names.",
                                call. = FALSE)
  miss <- setdiff(keep, names(data))
  if (length(miss)) {
    stop("`keep` column(s) not found in `data`: ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
  reserved <- c("clone_id", "patient_id", "treatment", "timepoint_num",
                "timepoint_cat", "count", "total", "perc", "trajectory",
                "y", "y_raw")
  clash <- intersect(keep, reserved)
  if (length(clash)) {
    stop("`keep` column(s) clash with standardized column names: ",
         paste(clash, collapse = ", "), ". Rename them first.", call. = FALSE)
  }
  invisible(NULL)
}

## Coerce via character when the column is not already numeric (a factor's
## integer codes are not its values).
.as_num <- function(x) {
  if (is.numeric(x)) as.numeric(x) else suppressWarnings(as.numeric(as.character(x)))
}

## Gaussian preparation: a continuous outcome per unit x timepoint.
.prepare_gaussian <- function(data, clone, patient, treatment, timepoint,
                              trajectory, treatment_ref, trajectory_exclude,
                              outcome, transform, offset, time_exact, keep) {
  if (!is.character(outcome) || length(outcome) != 1L || is.na(outcome)) {
    stop("`outcome` must be a single column name.", call. = FALSE)
  }
  if (!is.numeric(offset) || length(offset) != 1L || !is.finite(offset)) {
    stop("`offset` must be a single finite number.", call. = FALSE)
  }
  req <- c(clone, patient, treatment, timepoint, outcome, time_exact)
  missing_cols <- setdiff(req, names(data))
  if (length(missing_cols)) {
    stop("Missing required column(s): ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }
  .check_keep(data, keep)
  has_traj <- !is.null(trajectory) && trajectory %in% names(data)

  tp <- .as_num(data[[timepoint]])
  out <- data.frame(
    clone_id = as.factor(data[[clone]]),
    patient_id = as.factor(data[[patient]]),
    treatment = as.character(data[[treatment]]),
    timepoint_num = if (is.null(time_exact)) tp else .as_num(data[[time_exact]]),
    y_raw = .as_num(data[[outcome]]),
    .tp_bin = tp,
    stringsAsFactors = FALSE
  )
  if (has_traj) out$trajectory <- as.character(data[[trajectory]])
  for (k in keep) out[[k]] <- data[[k]]

  if (anyNA(tp)) {
    stop("`timepoint` must be numeric (or coercible to numeric).", call. = FALSE)
  }
  if (anyNA(out$timepoint_num) || any(!is.finite(out$timepoint_num))) {
    stop("`time_exact` must be numeric, finite and non-missing.", call. = FALSE)
  }
  id_na <- c(clone = anyNA(out$clone_id), patient = anyNA(out$patient_id),
             treatment = anyNA(out$treatment))
  if (any(id_na)) {
    stop("Missing values in: ", paste(names(id_na)[id_na], collapse = ", "),
         ". Rows with a missing identifier or treatment label would be dropped ",
         "silently when fitting; remove or impute them first.", call. = FALSE)
  }
  n_bad <- sum(!is.finite(out$y_raw))
  if (n_bad) {
    stop("`outcome` must be numeric, finite and non-missing (", n_bad,
         " row(s) are missing, infinite or not coercible to a number); ",
         "drop rows with missing outcome; unbalanced or dropout panels are fine.",
         call. = FALSE)
  }
  if (identical(transform, "log")) {
    if (any(out$y_raw + offset <= 0)) {
      stop("transform = \"log\" needs `outcome` + `offset` > 0 in every row (",
           sum(out$y_raw + offset <= 0), " row(s) fail); raise `offset` or use ",
           "transform = \"none\".", call. = FALSE)
    }
    out$y <- log(out$y_raw + offset)
  } else {
    out$y <- out$y_raw
  }

  out <- .filter_trajectories(out, has_traj, trajectory_exclude)
  out <- .set_levels(out, treatment_ref)
  ## the categorical (DiD) encoding uses the binned `timepoint`; with
  ## `time_exact` the continuous encoding uses the exact time instead
  out$timepoint_cat <- factor(out$.tp_bin, levels = sort(unique(out$.tp_bin)))
  out$.tp_bin <- NULL

  class(out) <- c("cyclotraj_data", "data.frame")
  attr(out, "cyclotraj_family") <- "gaussian"
  attr(out, "cyclotraj_transform") <- list(
    type = transform, offset = if (identical(transform, "log")) offset else 0)
  attr(out, "cyclotraj_outcome") <- outcome
  out
}

## Family of a prepared data set: the stored attribute, else inferred from the
## columns (attributes can be lost by some subsetting operations).
.data_family <- function(data) {
  f <- attr(data, "cyclotraj_family")
  if (!is.null(f)) return(f)
  if (all(c("count", "total") %in% names(data))) "binomial"
  else if ("y" %in% names(data)) "gaussian"
  else "binomial"
}

.data_transform <- function(data) {
  tr <- attr(data, "cyclotraj_transform")
  if (is.null(tr)) list(type = "none", offset = 0) else tr
}

## Subsetting with `[` keeps the class but drops other attributes; carry the
## family, transform and outcome name along so a subset of a prepared data set
## is still modeled on the right scale.
#' @export
`[.cyclotraj_data` <- function(x, ...) {
  out <- NextMethod()
  if (is.data.frame(out)) {
    for (a in c("cyclotraj_family", "cyclotraj_transform", "cyclotraj_outcome")) {
      attr(out, a) <- attr(x, a)
    }
  }
  out
}

#' Load the bundled example trajectory data
#'
#' Reads the synthetic example data distributed with the package: 500 units in
#' 6 trajectory groups, nested in 18 subjects across 4 unbalanced treatment arms,
#' each observed at weeks 0, 3, 6 and 9.
#'
#' The data are simulated from the binomial mixed model this package fits, with
#' parameters chosen to reproduce the structural features that motivate it: a
#' ~23-fold spread in sample totals, ~23\% zero counts, median frequency well
#' under 1\%, and unit-level variance far exceeding subject-level variance. The
#' generating script is \code{data-raw/make_example_data.R} in the source
#' repository. No real subject data is distributed with this package.
#'
#' \code{type = "continuous"} instead reads a synthetic continuous-outcome
#' example for the Gaussian path (\code{data-raw/make_example_continuous.R}):
#' 144 units in 16 subjects, every subject carrying all three arms
#' (\code{Control}, \code{Drug A}, \code{Drug B}) with 3 units per arm, measured
#' weekly over weeks 0-4, with 15\% of units dropping out after week 3. Each
#' subject belongs to cluster \code{"G1"} or \code{"G2"} (the trajectory
#' analogue). On the log scale the control arm grows 0.35 per week;
#' \code{Drug A} lowers that slope by 0.30 in G1 and 0.10 in G2 (with a
#' subject-level random \code{Drug A}-by-time SD of 0.10), and \code{Drug B}
#' has no effect.
#'
#' @param type Which example: \code{"trajectories"} (the default; binomial
#'   counts) or \code{"continuous"} (a continuous outcome for
#'   \code{family = "gaussian"}).
#' @return For \code{type = "trajectories"}, a raw data frame with columns
#'   \code{clone_id}, \code{patient_alias},
#'   \code{treatment}, \code{timepoint}, \code{n}, \code{n_tcells_tp},
#'   \code{perc}, \code{k}. Pass it to
#'   \code{\link{prepare_clone_data}} before modeling. Treatment arms have
#'   generic names \code{Control} (the reference; pass
#'   \code{treatment_ref = "Control"}), \code{Drug A}, \code{Drug B} and
#'   \code{Combination}; trajectory
#'   labels are \code{"Cluster 1"} to \code{"Cluster 6"}. For
#'   \code{type = "continuous"}, a data frame with columns \code{unit_id},
#'   \code{subject_id}, \code{treatment}, \code{week}, \code{volume},
#'   \code{cluster}.
#' @export
read_example_data <- function(type = c("trajectories", "continuous")) {
  type <- match.arg(type)
  file <- if (identical(type, "trajectories")) "example_trajectories.csv"
          else "example_continuous.csv"
  path <- system.file("extdata", file, package = "cyclotraj")
  if (!nzchar(path)) {
    stop("Example data not found; is the package installed correctly?",
         call. = FALSE)
  }
  utils::read.csv(path, stringsAsFactors = FALSE)
}
