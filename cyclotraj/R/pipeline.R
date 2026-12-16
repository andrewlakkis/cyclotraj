#' Analyze a single trajectory with both GLMM parameterizations
#'
#' Fits the continuous-time and difference-in-differences models to one
#' trajectory's data and computes the associated inference (joint Wald tests,
#' slope contrasts, difference-in-differences contrasts, marginal means) and
#' diagnostics.
#'
#' @param data A single-trajectory \code{cyclotraj_data} frame.
#' @param drop_patient Passed to the fitters; drop the patient random intercept.
#' @param label Optional label stored with the result (e.g. the trajectory name).
#' @param family,re_unit,re_subject,random_trt_time,random Passed to
#'   \code{\link{fit_continuous}} and \code{\link{fit_did}} (the same settings
#'   for both models unless \code{re_did} overrides them for the
#'   difference-in-differences fit). The defaults reproduce the original
#'   binomial pipeline.
#' @param re_did Optional named list overriding any of \code{re_unit},
#'   \code{re_subject}, \code{random_trt_time} and \code{random} for the
#'   difference-in-differences model only, e.g.
#'   \code{list(re_subject = "intercept")} to keep a subject-level time slope
#'   in the continuous-time model but not in the difference-in-differences
#'   model. \code{NULL} (the default) uses the same settings for both.
#'
#' @return A list of class \code{cyclotraj_traj} with elements \code{label},
#'   \code{continuous}, \code{did} (the two fits),
#'   \code{joint_wald}, \code{slopes}, \code{did_contrasts}, \code{emmeans},
#'   and \code{diagnostics}.
#' @export
analyze_trajectory <- function(data, drop_patient = FALSE, label = NULL,
                               family = NULL,
                               re_unit = c("intercept", "slope"),
                               re_subject = c("intercept", "slope"),
                               random_trt_time = FALSE, random = NULL,
                               re_did = NULL) {
  re_unit <- match.arg(re_unit)
  re_subject <- match.arg(re_subject)
  fit_args <- list(drop_patient = drop_patient, family = family,
                   re_unit = re_unit, re_subject = re_subject,
                   random_trt_time = random_trt_time, random = random)
  did_args <- fit_args
  if (!is.null(re_did)) {
    ok <- c("re_unit", "re_subject", "random_trt_time", "random")
    if (!is.list(re_did) || is.null(names(re_did)) ||
        !all(names(re_did) %in% ok) || anyDuplicated(names(re_did))) {
      stop("`re_did` must be a named list with elements among ",
           paste(sQuote(ok), collapse = ", "), ".", call. = FALSE)
    }
    did_args[names(re_did)] <- re_did
  }
  m_cont <- do.call(fit_continuous, c(list(data), fit_args))
  m_did  <- do.call(fit_did, c(list(data), did_args))

  diags <- rbind(
    cbind(model = "continuous", glmm_diagnostics(m_cont)),
    cbind(model = "did",        glmm_diagnostics(m_did))
  )

  out <- list(
    label = label,
    continuous = m_cont,
    did = m_did,
    joint_wald = list(
      continuous = joint_wald(m_cont),
      did = joint_wald(m_did)
    ),
    slopes = slope_contrasts(m_cont),
    did_contrasts = did_contrasts(m_did),
    emmeans = emm_means(m_did),
    diagnostics = diags
  )
  class(out) <- "cyclotraj_traj"
  out
}

#' Run the full trajectory analysis pipeline
#'
#' The single entry point. Optionally prepares the data, then fits and analyzes
#' every trajectory (or the whole data set as one group if no trajectory column
#' is present).
#'
#' Trajectories are independent analyses, so a group that cannot be fit (too few
#' arms, a single timepoint in an arm, a model that will not converge) is
#' reported as a warning and skipped rather than aborting the whole run; the
#' returned \code{trajectories} list contains only the groups that succeeded.
#'
#' @param data Either a raw data frame (in which case \code{prepare = TRUE}
#'   standardizes it) or an already-prepared \code{cyclotraj_data} frame.
#' @param prepare If \code{TRUE}, run \code{\link{prepare_clone_data}} on
#'   \code{data} first; extra arguments in \code{...} are forwarded to it.
#' @param drop_patient Drop the patient random intercept in all fits.
#' @param family \code{NULL} (default) takes the family from the prepared data.
#'   When \code{prepare = TRUE} a non-\code{NULL} value is also forwarded to
#'   \code{\link{prepare_clone_data}} (as are \code{outcome},
#'   \code{transform}, \code{offset} and \code{time_exact} through
#'   \code{...}).
#' @param re_unit,re_subject,random_trt_time,random,re_did Random-effects
#'   settings passed to \code{\link{analyze_trajectory}} (\code{re_did}
#'   overrides them for the difference-in-differences model only).
#' @param ... Passed to \code{\link{prepare_clone_data}} when \code{prepare = TRUE}.
#'
#' @return An object of class \code{cyclotraj_analysis}: a list with \code{data}
#'   (the prepared data), \code{trajectories} (a named list of
#'   \code{cyclotraj_traj} results, one per successfully fitted group),
#'   \code{family} and \code{scale} (see \code{\link{effect_scale}}).
#'
#' @examples
#' \donttest{
#' res <- run_clone_analysis(read_example_data())
#' results_table(res)
#'
#' ## a continuous outcome, modeled on the log scale
#' g <- run_clone_analysis(read_example_data("continuous"), clone = "unit_id",
#'                         patient = "subject_id", timepoint = "week",
#'                         trajectory = "cluster", treatment_ref = "Control",
#'                         family = "gaussian", outcome = "volume",
#'                         transform = "log")
#' results_table(g)
#' }
#' @export
run_clone_analysis <- function(data, prepare = TRUE, drop_patient = FALSE,
                               family = NULL,
                               re_unit = c("intercept", "slope"),
                               re_subject = c("intercept", "slope"),
                               random_trt_time = FALSE, random = NULL,
                               re_did = NULL, ...) {
  re_unit <- match.arg(re_unit)
  re_subject <- match.arg(re_subject)
  if (prepare) {
    data <- if (is.null(family)) prepare_clone_data(data, ...)
            else prepare_clone_data(data, family = family, ...)
  }
  if (!inherits(data, "cyclotraj_data")) {
    stop("`data` must be prepared; set prepare = TRUE or call prepare_clone_data().",
         call. = FALSE)
  }
  if (is.null(family)) family <- .data_family(data)
  has_traj <- "trajectory" %in% names(data)
  traj_vals <- if (has_traj) levels(droplevels(data$trajectory)) else "all"

  results <- lapply(traj_vals, function(tv) {
    sub <- if (has_traj) data[data$trajectory == tv, , drop = FALSE] else data
    message("Fitting trajectory: ", tv,
            " (", length(unique(sub$clone_id)),
            if (identical(family, "gaussian")) " units)" else " clones)")
    ## one group's failure (unestimable design, no convergence) must not take
    ## the other groups with it; warn, record nothing, and carry on
    tryCatch(
      analyze_trajectory(sub, drop_patient = drop_patient, label = tv,
                         family = family, re_unit = re_unit,
                         re_subject = re_subject,
                         random_trt_time = random_trt_time, random = random,
                         re_did = re_did),
      error = function(e) {
        warning("Trajectory ", sQuote(tv), " was skipped: ",
                conditionMessage(e), call. = FALSE)
        NULL
      })
  })
  names(results) <- traj_vals
  failed <- names(results)[vapply(results, is.null, logical(1))]
  results <- results[!names(results) %in% failed]
  if (!length(results)) {
    stop("No trajectory could be analyzed; see the warnings above.",
         call. = FALSE)
  }

  out <- list(data = data, trajectories = results, family = family,
              scale = effect_scale(results[[1]]$continuous))
  class(out) <- "cyclotraj_analysis"
  out
}

#' Combined tidy results table across trajectories
#'
#' Collates the \code{\link{joint_wald}} omnibus test (does each treatment arm
#' change over time differently from the reference arm? Only the
#' treatment-by-time interaction terms are tested, so a difference in level at
#' the reference timepoint alone does not count) for both parameterizations
#' into a single long table.
#'
#' @param x A \code{cyclotraj_analysis} object.
#' @return A data frame with columns \code{trajectory}, \code{model}
#'   (\code{"continuous"} or \code{"did"}), \code{treatment} (the non-reference
#'   arm being compared with the reference), \code{df} (degrees of freedom of the
#'   joint test), \code{chisq} and \code{p_value}. For Gaussian analyses the
#'   columns are \code{trajectory}, \code{model}, \code{treatment}, \code{df},
#'   \code{den_df}, \code{F}, \code{p_value} (joint F tests with
#'   Satterthwaite denominator df). The p-values are the raw
#'   omnibus p-values: they are not adjusted across arms, parameterizations or
#'   trajectories, so apply a correction if the whole table is screened at once.
#' @export
results_table <- function(x) {
  stopifnot(inherits(x, "cyclotraj_analysis"))
  do.call(rbind, lapply(names(x$trajectories), function(tv) {
    tr <- x$trajectories[[tv]]
    rbind(
      cbind(trajectory = tv, model = "continuous", tr$joint_wald$continuous),
      cbind(trajectory = tv, model = "did",        tr$joint_wald$did)
    )
  }))
}

#' @export
print.cyclotraj_analysis <- function(x, ...) {
  cat("<cyclotraj_analysis>\n")
  cat("  trajectories:", length(x$trajectories),
      paste0("(", paste(names(x$trajectories), collapse = ", "), ")"), "\n")
  cat("  clones:", length(unique(x$data$clone_id)),
      " patients:", length(unique(x$data$patient_id)),
      " treatments:", nlevels(x$data$treatment), "\n")
  cat("  reference treatment:", levels(x$data$treatment)[1], "\n")
  cat("  use results_table(), plot_trajectory(), or inspect $trajectories\n")
  invisible(x)
}

#' @export
summary.cyclotraj_analysis <- function(object, ...) {
  rt <- results_table(object)
  if (identical(.analysis_family(object), "gaussian")) {
    cat("Joint F tests (Satterthwaite) (treatment alters trajectory vs. reference):\n\n")
  } else {
    cat("Joint Wald tests (treatment alters trajectory vs. reference):\n\n")
  }
  rt$signif <- ifelse(is.na(rt$p_value), "",
                ifelse(rt$p_value < 0.001, "***",
                ifelse(rt$p_value < 0.01, "**",
                ifelse(rt$p_value < 0.05, "*", ""))))
  rt$p_value <- signif(rt$p_value, 3)
  print(rt, row.names = FALSE)
  invisible(rt)
}

#' @export
print.cyclotraj_traj <- function(x, ...) {
  cat("<cyclotraj_traj>", if (!is.null(x$label)) x$label else "", "\n")
  test <- if (identical(.model_family(x$continuous), "gaussian")) "F test" else "Wald"
  cat("  continuous joint ", test, ":\n", sep = "")
  print(x$joint_wald$continuous, row.names = FALSE)
  cat("  DiD contrasts with adjusted p < 0.05:",
      sum(x$did_contrasts$p.value < 0.05, na.rm = TRUE),
      "of", nrow(x$did_contrasts), "\n")
  invisible(x)
}

## Family of an analysis: stored element, else from its first fit.
.analysis_family <- function(x) {
  if (!is.null(x$family)) return(x$family)
  if (length(x$trajectories)) return(.model_family(x$trajectories[[1]]$continuous))
  .data_family(x$data)
}
