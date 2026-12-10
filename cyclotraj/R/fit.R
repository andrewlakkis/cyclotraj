#' Fit the continuous-time (linear-slope) binomial GLMM
#'
#' Treats time as a numeric covariate, so the treatment-by-time interaction
#' measures each treatment's overall rate (slope) of clonal expansion or
#' contraction relative to the reference arm.
#'
#' Model (binomial family, logit link):
#' \code{cbind(count, total - count) ~ treatment * timepoint_num +
#' (1 | clone_id) + (1 | patient_id)}.
#'
#' For the Gaussian family (see \code{\link{prepare_clone_data}}) the model is
#' the linear mixed model \code{y ~ treatment * timepoint_num + <random>},
#' fitted by REML with \code{lmerTest::lmer}, so that Satterthwaite degrees of
#' freedom are available to \code{\link{joint_wald}} and the contrasts.
#'
#' @section Random effects:
#' All random-effect terms are uncorrelated, each written as its own bar.
#' \code{re_unit = "intercept"} gives \code{(1 | clone_id)}; \code{"slope"}
#' adds \code{(0 + timepoint_num | clone_id)}. \code{re_subject} does the same
#' for \code{patient_id}. \code{random_trt_time = TRUE} adds a subject-level
#' random treatment-by-time effect: one numeric column per non-reference arm
#' (\code{.tt_k = (treatment == arm_k) * timepoint_num}) in the continuous
#' model, or per non-reference arm and non-baseline week
#' (\code{.tt_k_w = (treatment == arm_k) * (timepoint_cat == week_w)}) in the
#' difference-in-differences model, each with its own term
#' \code{(0 + .tt_k | patient_id)}. The column names are index-based, so arm
#' labels never appear in the formula. Slope terms always use
#' \code{timepoint_num}, in the difference-in-differences model too. A
#' character \code{random} replaces all of the above with the given string.
#' The defaults give exactly \code{(1 | clone_id) + (1 | patient_id)}.
#'
#' @param data A \code{cyclotraj_data} frame (see \code{\link{prepare_clone_data}}),
#'   typically already subset to a single trajectory.
#' @param drop_patient If \code{TRUE}, omit the patient random intercept (useful
#'   when it is singular, e.g. very few patients per arm).
#' @param optimizer,maxfun Passed to \code{lme4::glmerControl} (binomial) or
#'   \code{lme4::lmerControl} (Gaussian).
#' @param family \code{NULL} (the default) uses the family stored on
#'   \code{data} by \code{\link{prepare_clone_data}}, else \code{"binomial"}.
#' @param re_unit,re_subject \code{"intercept"} or \code{"slope"} (adds an
#'   uncorrelated random slope on \code{timepoint_num}) for the unit
#'   (\code{clone_id}) and subject (\code{patient_id}) levels.
#' @param random_trt_time Logical; add the subject-level random
#'   treatment-by-time terms described below. Cannot be combined with
#'   \code{drop_patient = TRUE}.
#' @param random Optional character string of random-effect terms (e.g.
#'   \code{"(1 | clone_id) + (1 | patient_id) + (1 | exp_group:treatment)"})
#'   that replaces everything above. Every variable it names must be a column
#'   of \code{data} (use \code{keep} in \code{prepare_clone_data} to carry
#'   extra columns).
#'
#' @return A \code{glmerMod} (binomial) or \code{lmerModLmerTest} (Gaussian)
#'   object, with attributes \code{cyclotraj_time}, \code{cyclotraj_family},
#'   \code{cyclotraj_transform} and \code{cyclotraj_re} (the random-effects
#'   string fitted).
#' @seealso \code{\link{fit_did}}
#' @examples
#' \donttest{
#' g <- prepare_clone_data(read_example_data("continuous"), clone = "unit_id",
#'                         patient = "subject_id", timepoint = "week",
#'                         trajectory = "cluster", family = "gaussian",
#'                         outcome = "volume", transform = "log")
#' m <- fit_continuous(g[g$trajectory == "G1", ], re_unit = "slope",
#'                     re_subject = "slope", random_trt_time = TRUE)
#' attr(m, "cyclotraj_re")
#' }
#' @export
fit_continuous <- function(data, drop_patient = FALSE,
                           optimizer = "bobyqa", maxfun = 2e5,
                           family = NULL,
                           re_unit = c("intercept", "slope"),
                           re_subject = c("intercept", "slope"),
                           random_trt_time = FALSE, random = NULL) {
  .fit_glmm(data, time_term = "timepoint_num",
            drop_patient = drop_patient,
            optimizer = optimizer, maxfun = maxfun, family = family,
            re_unit = match.arg(re_unit), re_subject = match.arg(re_subject),
            random_trt_time = random_trt_time, random = random)
}

#' Fit the difference-in-differences (categorical-time) binomial GLMM
#'
#' Treats time as a factor with the baseline timepoint as reference, so the
#' treatment-by-timepoint interaction is the difference-in-differences estimator:
#' how much a treatment's change from baseline to each timepoint exceeds the
#' reference arm's change over the same interval. Makes no linearity assumption.
#'
#' Model (binomial family, logit link):
#' \code{cbind(count, total - count) ~ treatment * timepoint_cat +
#' (1 | clone_id) + (1 | patient_id)}. For the Gaussian family:
#' \code{y ~ treatment * timepoint_cat + <random>} by REML (see
#' \code{\link{fit_continuous}}, including its Random effects section).
#'
#' @inheritParams fit_continuous
#' @inheritSection fit_continuous Random effects
#' @return A \code{glmerMod} (binomial) or \code{lmerModLmerTest} (Gaussian)
#'   object with the same attributes as \code{\link{fit_continuous}}.
#' @seealso \code{\link{fit_continuous}}
#' @export
fit_did <- function(data, drop_patient = FALSE,
                    optimizer = "bobyqa", maxfun = 2e5,
                    family = NULL,
                    re_unit = c("intercept", "slope"),
                    re_subject = c("intercept", "slope"),
                    random_trt_time = FALSE, random = NULL) {
  .fit_glmm(data, time_term = "timepoint_cat",
            drop_patient = drop_patient,
            optimizer = optimizer, maxfun = maxfun, family = family,
            re_unit = match.arg(re_unit), re_subject = match.arg(re_subject),
            random_trt_time = random_trt_time, random = random)
}

## internal fitter shared by both parameterizations
.fit_glmm <- function(data, time_term, drop_patient, optimizer, maxfun,
                      family = NULL, re_unit = "intercept",
                      re_subject = "intercept", random_trt_time = FALSE,
                      random = NULL) {
  if (!inherits(data, "cyclotraj_data")) {
    warning("`data` is not a cyclotraj_data object; did you run prepare_clone_data()?")
  }
  if (is.null(family)) family <- .data_family(data)
  family <- match.arg(family, c("binomial", "gaussian"))
  transform <- if (identical(family, "gaussian")) .data_transform(data)
               else list(type = "none", offset = 0)
  outcome_name <- attr(data, "cyclotraj_outcome")
  stopifnot(is.logical(random_trt_time), length(random_trt_time) == 1L,
            !is.na(random_trt_time))
  if (!is.null(random) &&
      (!is.character(random) || length(random) != 1L || !grepl("|", random, fixed = TRUE))) {
    stop("`random` must be a single string of random-effect terms such as ",
         "\"(1 | clone_id) + (1 | patient_id)\".", call. = FALSE)
  }
  if (is.null(random) && drop_patient && random_trt_time) {
    stop("`random_trt_time = TRUE` adds subject-level terms and cannot be ",
         "combined with `drop_patient = TRUE`.", call. = FALSE)
  }
  if (is.null(random) && drop_patient && identical(re_subject, "slope")) {
    stop("`re_subject = \"slope\"` needs the subject random effect and cannot ",
         "be combined with `drop_patient = TRUE`.", call. = FALSE)
  }
  needed <- c(if (identical(family, "gaussian")) "y" else c("count", "total"),
              "treatment", "clone_id", time_term)
  if (!drop_patient && is.null(random)) needed <- c(needed, "patient_id")
  if (identical(re_unit, "slope") || identical(re_subject, "slope") ||
      random_trt_time) {
    needed <- c(needed, "timepoint_num", "timepoint_cat")
  }
  needed <- unique(needed)
  miss <- setdiff(needed, names(data))
  if (length(miss)) {
    stop("`data` is missing required column(s): ", paste(miss, collapse = ", "),
         ". Run prepare_clone_data() first.", call. = FALSE)
  }

  trt_before <- levels(data$treatment)
  data <- droplevels(as.data.frame(data))
  if (!nrow(data)) stop("`data` has no rows to fit.", call. = FALSE)

  ## Subsetting to one trajectory can empty a whole arm. droplevels() then
  ## renumbers the factor, and if the dropped arm was the reference every
  ## coefficient is suddenly relative to a different baseline.
  trt_after <- levels(data$treatment)
  if (length(trt_before) && !identical(trt_before, trt_after)) {
    msg <- paste0("Treatment level(s) ",
                  paste(sQuote(setdiff(trt_before, trt_after)), collapse = ", "),
                  " have no rows in this subset and were dropped")
    if (!trt_before[1] %in% trt_after) {
      msg <- paste0(msg, "; the reference arm is now ", sQuote(trt_after[1]),
                    ", so all treatment effects are relative to it")
    }
    warning(msg, ".", call. = FALSE)
  }

  ## Guard the identifiability conditions for this design up front: without
  ## these, lme4 either aborts with a message about contrasts or silently drops
  ## rank-deficient interaction columns, which would quietly shrink the
  ## hypothesis tested by joint_wald().
  n_trt <- length(unique(data$treatment))
  if (n_trt < 2L) {
    stop("`treatment` has only one level in this subset; at least two groups ",
         "are needed to estimate a treatment effect.", call. = FALSE)
  }
  n_time <- length(unique(data[[time_term]]))
  if (n_time < 2L) {
    stop("`", time_term, "` has only one distinct value in this subset; at ",
         "least two timepoints are needed to estimate a time effect.",
         call. = FALSE)
  }
  tp_per_arm <- tapply(data[[time_term]], factor(data$treatment),
                       function(z) length(unique(z)))
  thin <- names(tp_per_arm)[is.na(tp_per_arm) | tp_per_arm < 2L]
  if (length(thin)) {
    stop("Treatment arm(s) ", paste(sQuote(thin), collapse = ", "),
         " are observed at a single timepoint, so their treatment-by-time ",
         "terms are not estimable.", call. = FALSE)
  }
  ## In the difference-in-differences model every arm needs rows at every
  ## timepoint: an empty arm-by-week cell makes treatment<arm>:timepoint_cat<w>
  ## inestimable, lme4 drops that column with only a message, and the joint
  ## test, the contrasts and the predictions then silently describe a smaller
  ## (and, for the missing cell, fabricated) model.
  if (identical(time_term, "timepoint_cat")) {
    cell_n <- table(factor(data$treatment), factor(data$timepoint_cat))
    empty <- which(cell_n == 0L, arr.ind = TRUE)
    if (nrow(empty)) {
      cells <- sprintf("%s at %s", rownames(cell_n)[empty[, 1]],
                       colnames(cell_n)[empty[, 2]])
      stop("The difference-in-differences model needs every arm observed at ",
           "every timepoint, but these arm-by-timepoint cells have no rows: ",
           paste(sQuote(cells), collapse = ", "),
           ". Drop or merge those timepoints (or arms) before fitting.",
           call. = FALSE)
    }
  }
  if (length(unique(data$clone_id)) < 2L) {
    stop("`clone_id` has only one level in this subset; a unit-level random ",
         "intercept is not identifiable.", call. = FALSE)
  }
  if (!drop_patient && is.null(random) && length(unique(data$patient_id)) < 2L) {
    stop("`patient_id` has only one level in this subset; the subject random ",
         "intercept cannot be estimated. Re-fit with drop_patient = TRUE.",
         call. = FALSE)
  }

  re_spec <- .re_terms(data, time_term = time_term, drop_patient = drop_patient,
                       re_unit = re_unit, re_subject = re_subject,
                       random_trt_time = random_trt_time, random = random)
  data <- re_spec$data
  re <- re_spec$re

  if (identical(family, "gaussian")) {
    if (!requireNamespace("lmerTest", quietly = TRUE)) {
      stop("The Gaussian family needs the 'lmerTest' package for Satterthwaite ",
           "degrees of freedom; install it with install.packages(\"lmerTest\").",
           call. = FALSE)
    }
    form <- stats::as.formula(sprintf("y ~ treatment * %s + %s", time_term, re))
    ctrl <- lme4::lmerControl(optimizer = optimizer,
                              optCtrl = list(maxfun = maxfun))
    fit <- lmerTest::lmer(form, data = data, REML = TRUE, control = ctrl)
  } else {
    form <- stats::as.formula(sprintf(
      "cbind(count, total - count) ~ treatment * %s + %s", time_term, re))
    ctrl <- lme4::glmerControl(optimizer = optimizer,
                               optCtrl = list(maxfun = maxfun))
    fit <- lme4::glmer(form, family = stats::binomial(link = "logit"),
                       data = data, control = ctrl)
  }
  ## Any remaining rank deficiency (e.g. a covariate pattern that makes an
  ## interaction collinear) is also dropped silently by lme4; refuse it rather
  ## than report results for a model other than the one specified.
  dropped <- attr(lme4::getME(fit, "X"), "col.dropped")
  if (length(dropped)) {
    stop("The fixed-effect design is rank deficient; lme4 dropped ",
         paste(sQuote(names(dropped)), collapse = ", "),
         ". Check for empty or collinear treatment-by-time cells.",
         call. = FALSE)
  }
  attr(fit, "cyclotraj_time") <- time_term
  attr(fit, "cyclotraj_family") <- family
  attr(fit, "cyclotraj_transform") <- transform
  attr(fit, "cyclotraj_re") <- re
  if (!is.null(outcome_name)) attr(fit, "cyclotraj_outcome") <- outcome_name
  fit
}

## Build the random-effects string (and any helper columns it needs). All terms
## are uncorrelated, one bar each. The defaults give exactly
## "(1 | clone_id) + (1 | patient_id)", the formula of the original binomial
## pipeline.
.re_terms <- function(data, time_term, drop_patient = FALSE,
                      re_unit = "intercept", re_subject = "intercept",
                      random_trt_time = FALSE, random = NULL) {
  needs_tt <- random_trt_time ||
    (!is.null(random) && grepl(".tt_", random, fixed = TRUE))
  tt_names <- character(0)
  if (needs_tt) {
    arms <- levels(droplevels(factor(data$treatment)))[-1]
    if (identical(time_term, "timepoint_num")) {
      for (k in seq_along(arms)) {
        nm <- paste0(".tt_", k)
        data[[nm]] <- as.numeric(data$treatment == arms[k]) * data$timepoint_num
        ## an all-zero column carries no information and would make the fit
        ## singular; keep the index-based name stable but leave it out
        if (any(data[[nm]] != 0)) tt_names <- c(tt_names, nm)
      }
    } else {
      weeks <- levels(droplevels(factor(data$timepoint_cat)))[-1]
      for (k in seq_along(arms)) for (w in seq_along(weeks)) {
        nm <- paste0(".tt_", k, "_", w)
        data[[nm]] <- as.numeric(data$treatment == arms[k] &
                                   as.character(data$timepoint_cat) == weeks[w])
        if (any(data[[nm]] != 0)) tt_names <- c(tt_names, nm)
      }
    }
  }

  if (!is.null(random)) {
    vars <- all.vars(stats::as.formula(paste("~", random)))
    miss <- setdiff(vars, names(data))
    if (length(miss)) {
      stop("`random` refers to column(s) not in `data`: ",
           paste(miss, collapse = ", "),
           ". Carry extra columns with prepare_clone_data(keep = ...).",
           call. = FALSE)
    }
    return(list(data = data, re = random))
  }

  terms <- "(1 | clone_id)"
  if (identical(re_unit, "slope")) terms <- c(terms, "(0 + timepoint_num | clone_id)")
  if (!drop_patient) {
    terms <- c(terms, "(1 | patient_id)")
    if (identical(re_subject, "slope")) {
      terms <- c(terms, "(0 + timepoint_num | patient_id)")
    }
    if (random_trt_time) {
      terms <- c(terms, sprintf("(0 + %s | patient_id)", tt_names))
    }
  }
  list(data = data, re = paste(terms, collapse = " + "))
}

#' Convergence and singularity diagnostics for a fitted GLMM
#'
#' @param model A \code{glmerMod} or \code{lmerModLmerTest} from
#'   \code{\link{fit_continuous}} or \code{\link{fit_did}}.
#' @return A one-row data frame with the number of observations, whether the fit
#'   is singular, any convergence-warning messages, and the estimated
#'   random-effect standard deviations for clone and patient (the intercept
#'   terms). For Gaussian fits two columns are appended: \code{sd_residual}
#'   (the residual standard deviation) and \code{re_formula} (the
#'   random-effects string fitted).
#' @export
glmm_diagnostics <- function(model) {
  vc <- as.data.frame(lme4::VarCorr(model))
  sd_of <- function(grp) {
    ## uncorrelated slope terms add groups named "<grp>.1", "<grp>.2", ...;
    ## report the intercept SD of the grouping factor
    base <- sub("\\.[0-9]+$", "", vc$grp)
    v <- vc$sdcor[base == grp & vc$var1 %in% "(Intercept)" & is.na(vc$var2)]
    if (!length(v)) v <- vc$sdcor[vc$grp == grp & is.na(vc$var2)]
    if (length(v)) v[1] else NA_real_
  }
  ## lme4 files the benign "boundary (singular) fit" note in the same slot as
  ## real optimizer failures. A singular fit means a variance component was
  ## estimated at zero, which is expected here (treatment is assigned at the
  ## subject level, so the subject variance is often zero) and is reported on
  ## its own by `singular`. Counting it as non-convergence would flag 10 of 12
  ## fits on the melanoma data, all of which converged, so it is excluded:
  ## `singular = TRUE, converged = FALSE` is benign, and
  ## `singular = FALSE, converged = FALSE` is the combination to worry about.
  warns <- model@optinfo$conv$lme4$messages
  real <- warns[!grepl("boundary (singular) fit", warns, fixed = TRUE)]
  out <- data.frame(
    n_obs = stats::nobs(model),
    singular = lme4::isSingular(model),
    converged = !length(real),
    message = paste(real, collapse = "; "),
    sd_clone = sd_of("clone_id"),
    sd_patient = sd_of("patient_id"),
    stringsAsFactors = FALSE
  )
  if (identical(.model_family(model), "gaussian")) {
    out$sd_residual <- stats::sigma(model)
    re <- attr(model, "cyclotraj_re")
    out$re_formula <- if (is.null(re)) NA_character_ else re
  }
  out
}

## Family of a fitted model: the stored attribute, else inferred from the class.
.model_family <- function(model) {
  f <- attr(model, "cyclotraj_family")
  if (!is.null(f)) return(f)
  if (inherits(model, "glmerMod")) "binomial"
  else if (inherits(model, "lmerMod")) "gaussian"
  else "binomial"
}

.model_transform <- function(model) {
  tr <- attr(model, "cyclotraj_transform")
  if (is.null(tr)) list(type = "none", offset = 0) else tr
}
