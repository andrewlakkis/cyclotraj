#' Population-level predictions with confidence bands
#'
#' Computes fitted proportions and 95% confidence limits for a fitted GLMM.
#' Intervals are built on the linear predictor, where the standard error is
#' \code{sqrt(t(x) \%*\% V \%*\% x)} for the fixed-effect covariance \code{V},
#' and the limits
#' are then back-transformed through the inverse logit; this keeps them inside
#' (0, 1) and avoids a delta-method approximation on the response scale. The
#' random effects are held at zero, so the curve describes a typical unit in a
#' typical subject and the band reflects fixed-effect uncertainty only. This
#' backs the confidence ribbons drawn by \code{\link{plot_trajectory}}.
#'
#' @param model A \code{glmerMod} or \code{lmerModLmerTest} from
#'   \code{\link{fit_continuous}} or \code{\link{fit_did}}.
#' @param data The \code{cyclotraj_data} the model was fit on (used to build the
#'   prediction grid and align factor levels).
#' @param level Confidence level (default 0.95).
#' @param n_grid Number of time points in the grid for the continuous model.
#' @param scale Gaussian fits only (ignored for binomial fits, which are always
#'   returned as percentages): \code{"model"} (the default) returns the fit and
#'   band on the modeling scale \code{y}; \code{"response"} back-transforms a
#'   log-scale fit to the outcome scale as \code{exp(.) - offset} (a geometric
#'   mean minus the offset). For Gaussian fits the band is
#'   \code{eta +/- qt * se} (identity link), where the t quantile uses the
#'   smallest Satterthwaite df among the fixed effects (a conservative choice;
#'   a plain \code{lmerMod} without df falls back to \code{qnorm}), and the
#'   continuous-model grid
#'   spans \code{range(data$timepoint_num)}, which is the exact-time range when
#'   \code{time_exact} was used.
#'
#' @return A data frame with \code{treatment}, \code{timepoint_num},
#'   \code{fitted}, \code{lower}, \code{upper}: on the percentage scale
#'   (0-100) for binomial fits, on the scale chosen by \code{scale} for
#'   Gaussian fits.
#' @export
predict_with_ci <- function(model, data, level = 0.95, n_grid = 100,
                            scale = c("model", "response")) {
  scale <- match.arg(scale)
  gauss <- identical(.model_family(model), "gaussian")
  time_term <- attr(model, "cyclotraj_time")
  if (is.null(time_term)) time_term <- "timepoint_num"
  ## Subsetting to one trajectory leaves the factor levels of the full data set
  ## behind, while the fitter drops the unused ones. Without this droplevels()
  ## the grid would contain arms (or timepoints) the model never saw; their
  ## design-matrix columns are not in `beta` and would be silently discarded
  ## below, giving those rows the reference arm's / baseline's prediction.
  data <- droplevels(as.data.frame(data))
  trt_levels <- levels(data$treatment)
  tp_levels <- levels(data$timepoint_cat)
  tp_num <- as.numeric(as.character(tp_levels))

  if (identical(time_term, "timepoint_num")) {
    rng <- if (gauss) range(data$timepoint_num) else c(min(tp_num), max(tp_num))
    grid <- expand.grid(
      treatment = factor(trt_levels, levels = trt_levels),
      timepoint_num = seq(rng[1], rng[2], length.out = n_grid)
    )
    fixed <- stats::formula(~ treatment * timepoint_num)
  } else {
    grid <- expand.grid(
      treatment = factor(trt_levels, levels = trt_levels),
      timepoint_cat = factor(tp_levels, levels = tp_levels)
    )
    grid$timepoint_num <- as.numeric(as.character(grid$timepoint_cat))
    fixed <- stats::formula(~ treatment * timepoint_cat)
  }

  X <- stats::model.matrix(fixed, grid)
  beta <- lme4::fixef(model)
  ## the grid must reproduce every column the model estimated, otherwise the
  ## prediction would silently correspond to a different model than was fit
  absent <- setdiff(names(beta), colnames(X))
  if (length(absent)) {
    stop("`data` does not reproduce the model's design: no grid column for ",
         paste(absent, collapse = ", "),
         ". Pass the same data the model was fit on.", call. = FALSE)
  }
  ## and the converse: a grid column with no coefficient means the model
  ## dropped a term (e.g. an empty arm-by-week cell), and subsetting X to
  ## names(beta) would predict that cell as if it followed the reference arm
  extra <- setdiff(colnames(X), names(beta))
  if (length(extra)) {
    stop("The model has no coefficient for grid column(s) ",
         paste(extra, collapse = ", "),
         "; predictions there would not be estimates. Was a term dropped ",
         "during fitting?", call. = FALSE)
  }
  X <- X[, names(beta), drop = FALSE]
  V <- as.matrix(stats::vcov(model))

  eta <- as.vector(X %*% beta)
  se <- sqrt(pmax(0, rowSums((X %*% V) * X)))
  z <- stats::qnorm(1 - (1 - level) / 2)
  if (gauss) {
    ## t quantile with a conservative df: the smallest Satterthwaite df among
    ## the fixed effects (a plain lmerMod has none, so fall back to normal)
    sm <- stats::coef(summary(model))
    if ("df" %in% colnames(sm)) {
      df_min <- min(sm[, "df"], na.rm = TRUE)
      if (is.finite(df_min) && df_min > 0) z <- stats::qt(1 - (1 - level) / 2, df_min)
    }
  }

  if (gauss) {
    tr <- .model_transform(model)
    back <- if (identical(scale, "response") && identical(tr$type, "log")) {
      function(v) exp(v) - tr$offset
    } else {
      identity
    }
    return(data.frame(
      treatment = grid$treatment,
      timepoint_num = grid$timepoint_num,
      fitted = back(eta),
      lower = back(eta - z * se),
      upper = back(eta + z * se)
    ))
  }

  inv <- stats::plogis
  data.frame(
    treatment = grid$treatment,
    timepoint_num = grid$timepoint_num,
    fitted = 100 * inv(eta),
    lower = 100 * inv(eta - z * se),
    upper = 100 * inv(eta + z * se)
  )
}

#' Plot a single trajectory: observed clones with a fitted GLMM overlay
#'
#' Draws individual clones (grey spaghetti) and the population-level GLMM fit
#' with a 95% confidence band, faceted by treatment. Works for either model; the
#' continuous fit is drawn as a smooth line, the difference-in-differences fit as
#' points connected across the discrete timepoints. For Gaussian fits the
#' spaghetti and the fit are drawn on the modeling scale (\code{y}, i.e.
#' \code{log(outcome + offset)} under a log transform).
#'
#' @param data A single-trajectory \code{cyclotraj_data} frame.
#' @param model A fitted GLMM (\code{\link{fit_continuous}} or
#'   \code{\link{fit_did}}).
#' @param title,subtitle Plot annotations.
#' @param fit_color Colour of the fitted line/band.
#' @return A \code{ggplot} object.
#' @export
plot_trajectory <- function(data, model,
                            title = NULL, subtitle = NULL,
                            fit_color = "#2166AC") {
  time_term <- attr(model, "cyclotraj_time")
  is_cont <- identical(time_term, "timepoint_num")
  gauss <- identical(.model_family(model), "gaussian")
  outcome_name <- attr(model, "cyclotraj_outcome") %||%
    attr(data, "cyclotraj_outcome") %||% "outcome"
  ## drop arms with no rows in this subset, so the facets match the arms the
  ## model was fit on instead of adding an empty NA-labelled panel
  data <- droplevels(as.data.frame(data))
  pred <- predict_with_ci(model, data)

  counts <- stats::aggregate(clone_id ~ treatment, data = data,
                             FUN = function(x) length(unique(x)))
  names(counts)[2] <- "n_clones"
  lab <- stats::setNames(
    sprintf(if (gauss) "%s (n=%d units)" else "%s (n=%d)",
            counts$treatment, counts$n_clones),
    as.character(counts$treatment))
  if (gauss) {
    tr <- .model_transform(model)
    data$.yplot <- data$y
    y_lab <- if (identical(tr$type, "log")) {
      sprintf("log(%s + %s)", outcome_name, format(tr$offset))
    } else {
      outcome_name
    }
  } else {
    data$.yplot <- data$perc
    y_lab <- "Clone frequency (%)"
  }
  data$treatment_label <- factor(lab[as.character(data$treatment)],
                                 levels = lab[levels(data$treatment)])
  pred$treatment_label <- factor(lab[as.character(pred$treatment)],
                                 levels = lab[levels(data$treatment)])

  p <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = data,
      ggplot2::aes(.data$timepoint_num, .data$.yplot, group = .data$clone_id),
      alpha = 0.25, colour = "grey55") +
    ggplot2::geom_ribbon(
      data = pred,
      ggplot2::aes(.data$timepoint_num, ymin = .data$lower, ymax = .data$upper),
      fill = fit_color, alpha = 0.20) +
    ggplot2::geom_line(
      data = pred,
      ggplot2::aes(.data$timepoint_num, .data$fitted),
      colour = fit_color, linewidth = 1.1) +
    ggplot2::facet_wrap(~ treatment_label) +
    ggplot2::labs(
      title = title, subtitle = subtitle,
      x = "Time (weeks)", y = y_lab) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold"))

  if (!is_cont) {
    p <- p + ggplot2::geom_point(
      data = pred,
      ggplot2::aes(.data$timepoint_num, .data$fitted),
      colour = fit_color, size = 2)
  }
  p
}

`%||%` <- function(a, b) if (is.null(a)) b else a
