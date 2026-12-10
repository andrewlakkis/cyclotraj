#' Joint Wald test that a treatment alters the trajectory at all
#'
#' For each non-reference treatment, jointly tests all of its treatment-by-time
#' interaction coefficients against zero with a multi-degree-of-freedom Wald
#' chi-square test (df 1 for the continuous model; the number of post-reference
#' timepoints for the difference-in-differences model). This asks "does this
#' treatment change differently over time than the reference arm?", which is
#' more powerful and less multiplicity-prone than inspecting individual
#' coefficients. Works for either parameterization (the interaction terms
#' differ, but they are detected automatically).
#'
#' By default the treatment main effect, the group difference at the reference
#' timepoint, is excluded: when the reference timepoint is a pre-treatment
#' baseline it is a nuisance parameter, and including it would let a baseline
#' imbalance alone produce a significant result. Set
#' \code{include_baseline = TRUE} to test the main effect together with the
#' interactions (df 2 and 4 with four timepoints), which asks whether an arm
#' differs in level and/or shape. The main effect is the group difference at
#' \code{timepoint_num == 0}, interpretable only because time is coded with
#' the reference timepoint at zero. For pairwise tests of the change over time
#' use \code{\link{slope_contrasts}} (continuous model) or
#' \code{\link{did_contrasts}} (categorical model).
#'
#' For Gaussian fits the same hypothesis is tested with a joint F test using
#' Satterthwaite denominator degrees of freedom
#' (\code{lmerTest::contest(..., joint = TRUE, ddf = "Satterthwaite")}).
#'
#' @param model A \code{glmerMod} or \code{lmerModLmerTest} from
#'   \code{\link{fit_continuous}} or \code{\link{fit_did}}.
#' @param include_baseline Logical. If \code{FALSE} (the default), test the
#'   treatment-by-time interaction terms only. If \code{TRUE}, also include the
#'   treatment main effect (the difference at the reference timepoint).
#' @return A data frame with one row per non-reference treatment. Binomial:
#'   \code{treatment}, \code{df}, \code{chisq}, \code{p_value}. Gaussian:
#'   \code{treatment}, \code{df} (numerator df), \code{den_df}
#'   (Satterthwaite denominator df), \code{F}, \code{p_value}. P-values are per
#'   treatment and are not adjusted for the number of treatments compared.
#' @export
joint_wald <- function(model, include_baseline = FALSE) {
  stopifnot(is.logical(include_baseline), length(include_baseline) == 1L,
            !is.na(include_baseline))
  beta <- lme4::fixef(model)
  cf <- names(beta)
  ## split each coefficient name into its interaction components so we can match
  ## a treatment term exactly. Component-wise equality (rather than a regex or
  ## prefix match on the whole name) keeps levels that are prefixes of one
  ## another apart, e.g. "drug-A" vs "drug-A (naive)", and tolerates spaces,
  ## hyphens and parentheses in level names. A ":" inside a level name is the
  ## one case it cannot resolve; that is caught and reported below.
  parts <- strsplit(cf, ":", fixed = TRUE)
  trt <- model@frame$treatment
  if (is.null(trt)) {
    stop("`model` has no `treatment` variable; joint_wald() expects a fit from ",
         "fit_continuous() or fit_did().", call. = FALSE)
  }
  ## a character/logical treatment is converted to a factor with sorted levels
  ## when the model matrix is built, so mirror that to recover the arm names
  trt_levels <- if (is.factor(trt)) levels(trt) else sort(unique(as.character(trt)))
  others <- trt_levels[-1]
  gauss <- identical(.model_family(model), "gaussian")
  if (gauss && !requireNamespace("lmerTest", quietly = TRUE)) {
    stop("Joint F tests for Gaussian fits need the 'lmerTest' package.",
         call. = FALSE)
  }
  if (!length(others)) {
    if (gauss) {
      return(data.frame(treatment = character(0), df = integer(0),
                        den_df = numeric(0), F = numeric(0),
                        p_value = numeric(0), stringsAsFactors = FALSE))
    }
    return(data.frame(treatment = character(0), df = integer(0),
                      chisq = numeric(0), p_value = numeric(0),
                      stringsAsFactors = FALSE))
  }

  do.call(rbind, lapply(others, function(tt) {
    tag <- paste0("treatment", tt)
    ## interaction terms have more than one ':'-separated component; the
    ## treatment main effect has exactly one
    idx <- which(vapply(parts, function(p)
      tag %in% p && (include_baseline || length(p) > 1L), logical(1)))
    if (!length(idx)) {
      warning("No fixed-effect coefficients matched treatment level ",
              sQuote(tt), "; returning NA. If the level name contains a \":\" ",
              "it cannot be matched against coefficient names: rename the ",
              "level and re-fit.", call. = FALSE)
      if (gauss) {
        return(data.frame(treatment = tt, df = NA_integer_, den_df = NA_real_,
                          F = NA_real_, p_value = NA_real_,
                          stringsAsFactors = FALSE))
      }
      return(data.frame(treatment = tt, df = NA_integer_,
                        chisq = NA_real_, p_value = NA_real_,
                        stringsAsFactors = FALSE))
    }
    ## build a contrast matrix selecting exactly this treatment's coefficients
    L <- matrix(0, nrow = length(idx), ncol = length(beta),
                dimnames = list(NULL, cf))
    L[cbind(seq_along(idx), idx)] <- 1
    if (gauss) {
      ct <- lmerTest::contest(model, L, joint = TRUE, ddf = "Satterthwaite")
      return(data.frame(
        treatment = tt,
        df = ct$NumDF[1],
        den_df = ct$DenDF[1],
        F = ct$`F value`[1],
        p_value = ct$`Pr(>F)`[1],
        stringsAsFactors = FALSE
      ))
    }
    lh <- car::linearHypothesis(model, hypothesis.matrix = L,
                                rhs = rep(0, nrow(L)), test = "Chisq")
    data.frame(
      treatment = tt,
      df = lh$Df[2],
      chisq = lh$Chisq[2],
      p_value = lh$`Pr(>Chisq)`[2],
      stringsAsFactors = FALSE
    )
  }))
}

#' Pairwise comparison of treatment slopes (continuous-time model)
#'
#' Uses \code{emmeans::emtrends} to compare the estimated time slopes (rate of
#' change per unit time on the logit scale) between every pair of treatments,
#' with Tukey adjustment for multiplicity.
#'
#' For Gaussian fits, the degrees of freedom are Satterthwaite's
#' (\code{lmer.df = "satterthwaite"}), and estimates are differences of slopes
#' on the modeling scale. With \code{transform = "log"} the columns
#' \code{ratio}, \code{ratio.LCL} and \code{ratio.UCL} are appended:
#' \code{exp(estimate)} is the ratio of the two arms' geometric-mean growth per
#' unit time (a row \code{"A - B"} gives A's growth over B's), with an
#' unadjusted confidence interval
#' \code{exp(estimate +/- qt(0.975, df) * SE)}.
#'
#' @param model A \code{glmerMod} or \code{lmerModLmerTest} from
#'   \code{\link{fit_continuous}}.
#' @return A tidy data frame of pairwise slope contrasts. For binomial fits,
#'   estimates are
#'   differences of log-odds slopes, so \code{exp(estimate)} is the ratio of the
#'   two arms' per-unit-time odds ratios. The Tukey adjustment covers the
#'   pairwise comparisons within this one model; it does not account for fitting
#'   several trajectories.
#' @export
slope_contrasts <- function(model) {
  if (identical(.model_family(model), "gaussian")) {
    emt <- emmeans::emtrends(model, ~ treatment, var = "timepoint_num",
                             lmer.df = "satterthwaite", lmerTest.limit = Inf)
    out <- as.data.frame(emmeans::contrast(emt, method = "pairwise",
                                           adjust = "tukey"))
    return(.add_ratio(out, model))
  }
  emt <- emmeans::emtrends(model, ~ treatment, var = "timepoint_num")
  as.data.frame(emmeans::contrast(emt, method = "pairwise", adjust = "tukey"))
}

## Append exp-scale ratios (unadjusted t intervals) under a log transform.
.add_ratio <- function(out, model, level = 0.95) {
  if (!identical(.model_transform(model)$type, "log")) return(out)
  q <- stats::qt(1 - (1 - level) / 2, out$df)
  out$ratio <- exp(out$estimate)
  out$ratio.LCL <- exp(out$estimate - q * out$SE)
  out$ratio.UCL <- exp(out$estimate + q * out$SE)
  out
}

#' Difference-in-differences contrasts (categorical-time model)
#'
#' Computes the contrast-of-contrasts: for each pair of treatments and each pair
#' of timepoints, how much the change between those timepoints differs between
#' the two treatments. Tukey-adjusted within each pair of timepoints, i.e. the
#' adjustment covers the treatment comparisons made at a given pair of
#' timepoints, not the full set of timepoint pairs.
#'
#' For Gaussian fits, degrees of freedom are Satterthwaite's and, under
#' \code{transform = "log"}, \code{ratio}, \code{ratio.LCL} and
#' \code{ratio.UCL} (ratios of geometric-mean fold changes, unadjusted
#' intervals) are appended, as in \code{\link{slope_contrasts}}.
#'
#' @section Direction:
#' For Gaussian fits the timepoint contrast is later minus earlier (e.g.
#' \code{timepoints = "timepoint_cat2 - timepoint_cat0"}), so a row with
#' \code{treatments = "A - B"} estimates (A's change) minus (B's change), and
#' \code{ratio} is A's geometric-mean fold change divided by B's. This is the
#' same direction as \code{\link{slope_contrasts}}, where \code{"A - B"} is
#' A's slope minus B's. \code{\link{coef_table}} reports each arm versus the
#' reference (arm over reference), so where the reference is listed first in
#' \code{treatments} its ratios are the reciprocals of these.
#' For binomial fits the original orientation is kept: the timepoint contrast
#' is earlier minus later (\code{"timepoint_cat0 - timepoint_cat3"}), so
#' \code{"A - B"} estimates (B's change from the earlier to the later
#' timepoint) minus (A's change), on the log odds ratio scale.
#'
#' @param model A \code{glmerMod} or \code{lmerModLmerTest} from
#'   \code{\link{fit_did}}.
#' @param alpha Optional significance threshold applied to the adjusted
#'   p-values; if not \code{NULL}, only rows with \code{p.value < alpha} are
#'   returned.
#' @return A tidy data frame of difference-in-differences estimates with columns
#'   \code{treatments} (the pair of arms), \code{timepoints} (the pair of
#'   timepoints) and the estimate. For binomial fits the estimate is on the
#'   log odds ratio scale, so \code{exp(estimate)} is a ratio of odds ratios.
#'   For Gaussian fits it is a difference of changes on the modeling scale
#'   (the log scale under \code{transform = "log"}, with the \code{ratio}
#'   columns appended; the outcome scale under \code{transform = "none"}).
#'   See the Direction section for which arm is the numerator.
#' @export
did_contrasts <- function(model, alpha = NULL) {
  gauss <- identical(.model_family(model), "gaussian")
  emm <- if (gauss) {
    emmeans::emmeans(model, ~ timepoint_cat | treatment,
                     lmer.df = "satterthwaite", lmerTest.limit = Inf)
  } else {
    emmeans::emmeans(model, ~ timepoint_cat | treatment)
  }
  ## first contrast: change between each pair of timepoints, within an arm.
  ## Gaussian fits use "revpairwise" (later minus earlier), so that the
  ## estimate and ratio read "first-named arm's change over the second-named
  ## arm's", the same direction as slope_contrasts(). The binomial path keeps
  ## its original "pairwise" (earlier minus later) orientation unchanged.
  time_diffs <- emmeans::contrast(emm, if (gauss) "revpairwise" else "pairwise",
                                  by = "treatment")
  ## second contrast: compare those changes between arms. emmeans keeps the
  ## inner contrast labels in `contrast` and names the new (treatment) ones
  ## `contrast1`, hence the renaming below.
  did <- emmeans::contrast(time_diffs, "pairwise", by = "contrast")
  ## drop to a plain data frame before renaming: as.data.frame() on an emmeans
  ## object keeps class "summary_emm" and a "by.vars" attribute pointing at the
  ## old "contrast" column, so renaming it leaves print() looking for a column
  ## that no longer exists.
  out <- as.data.frame(did)
  class(out) <- "data.frame"
  attr(out, "by.vars") <- NULL
  names(out)[names(out) == "contrast1"] <- "treatments"
  names(out)[names(out) == "contrast"] <- "timepoints"
  if (gauss) out <- .add_ratio(out, model)
  if (!is.null(alpha)) out <- out[out$p.value < alpha, , drop = FALSE]
  out
}

#' Estimated marginal means by treatment and timepoint (categorical-time model)
#'
#' Means are formed on the logit scale and back-transformed, with the random
#' effects held at zero, so they describe a typical unit in a typical subject
#' rather than the average proportion across units.
#'
#' For Gaussian fits with \code{transform = "log"}, means are formed on the
#' log scale and back-transformed with \code{emmeans::make.tran("genlog",
#' offset)} (or \code{"log"} when the offset is 0), so they are geometric means
#' minus the offset, on the original outcome scale (column \code{response}).
#' With \code{transform = "none"} the means are on the outcome scale (column
#' \code{emmean}). Degrees of freedom are Satterthwaite's.
#'
#' @param model A \code{glmerMod} or \code{lmerModLmerTest} from
#'   \code{\link{fit_did}}.
#' @return A data frame of estimated marginal means (response scale) with
#'   confidence limits, by treatment and timepoint: proportions for binomial
#'   fits.
#' @export
emm_means <- function(model) {
  if (identical(.model_family(model), "gaussian")) {
    emm <- emmeans::emmeans(model, ~ treatment | timepoint_cat,
                            lmer.df = "satterthwaite", lmerTest.limit = Inf)
    tr <- .model_transform(model)
    if (identical(tr$type, "log")) {
      tran <- if (isTRUE(tr$offset == 0)) "log"
              else emmeans::make.tran("genlog", tr$offset)
      emm <- stats::update(emm, tran = tran)
      return(as.data.frame(summary(emm, type = "response")))
    }
    return(as.data.frame(emm))
  }
  emm <- emmeans::emmeans(model, ~ treatment | timepoint_cat, type = "response")
  as.data.frame(emm)
}

#' Effect scale of a fitted model or prepared data set
#'
#' Reports the scale on which exponentiated (or raw) treatment-by-time effects
#' are read: \code{"odds_ratio"} for the binomial family, \code{"ratio"} for
#' the Gaussian family with \code{transform = "log"} (ratios of geometric
#' means), and \code{"difference"} for the Gaussian family with
#' \code{transform = "none"}.
#'
#' @param x A model from \code{\link{fit_continuous}} / \code{\link{fit_did}}
#'   or a \code{cyclotraj_data} frame.
#' @return A single string: \code{"odds_ratio"}, \code{"ratio"} or
#'   \code{"difference"}.
#' @seealso \code{\link{effect_label}}
#' @examples
#' effect_scale(prepare_clone_data(read_example_data()))
#' @export
effect_scale <- function(x) {
  if (is.data.frame(x)) {
    fam <- .data_family(x); tr <- .data_transform(x)
  } else {
    fam <- .model_family(x); tr <- .model_transform(x)
  }
  if (!identical(fam, "gaussian")) return("odds_ratio")
  if (identical(tr$type, "log")) "ratio" else "difference"
}

#' Human-readable label for an effect on a given scale
#'
#' @param scale One of \code{"odds_ratio"}, \code{"ratio"},
#'   \code{"difference"} (see \code{\link{effect_scale}}).
#' @param what \code{"slope"} (continuous-time model) or \code{"did"}
#'   (difference-in-differences model).
#' @return A single string, e.g. \code{"Odds ratio per week"}.
#' @examples
#' effect_label("ratio", "did")
#' @export
effect_label <- function(scale = c("odds_ratio", "ratio", "difference"),
                         what = c("slope", "did")) {
  scale <- match.arg(scale)
  what <- match.arg(what)
  labs <- list(
    slope = c(odds_ratio = "Odds ratio per week",
              ratio = "Ratio of geometric-mean growth per week",
              difference = "Difference in slope per week"),
    did = c(odds_ratio = "Ratio of odds ratios",
            ratio = "Ratio of geometric-mean fold changes",
            difference = "Difference in differences"))
  unname(labs[[what]][scale])
}

#' Null value of an effect scale
#'
#' @param scale One of \code{"odds_ratio"}, \code{"ratio"},
#'   \code{"difference"}.
#' @return 1 for the two ratio scales, 0 for \code{"difference"}.
#' @examples
#' null_value("difference")
#' @export
null_value <- function(scale = c("odds_ratio", "ratio", "difference")) {
  scale <- match.arg(scale)
  if (identical(scale, "difference")) 0 else 1
}

#' Treatment-by-time interaction coefficients with confidence intervals
#'
#' One row per treatment-by-time interaction coefficient (the effects versus
#' the reference arm). For binomial fits the test is a Wald z test and
#' \code{effect = exp(estimate)} is an odds ratio (continuous model) or a ratio
#' of odds ratios (difference-in-differences model). For Gaussian fits the test
#' is a t test with Satterthwaite degrees of freedom; \code{effect} is
#' \code{exp(estimate)} under a log transform (a ratio of geometric means) and
#' the estimate itself otherwise. Confidence intervals are unadjusted.
#'
#' @param model A model from \code{\link{fit_continuous}} or
#'   \code{\link{fit_did}}.
#' @param level Confidence level (default 0.95).
#' @return A data frame with columns \code{term}, \code{arm}, \code{time}
#'   (the timepoint label for difference-in-differences terms, \code{NA} for
#'   slope terms), \code{estimate}, \code{se}, \code{df} (\code{Inf} for the
#'   binomial Wald z), \code{lower}, \code{upper}, \code{effect},
#'   \code{effect_lower}, \code{effect_upper}, \code{p_value}.
#' @export
coef_table <- function(model, level = 0.95) {
  beta <- lme4::fixef(model)
  cf <- names(beta)
  trt <- model@frame$treatment
  lev <- if (is.factor(trt)) levels(trt) else sort(unique(as.character(trt)))
  arms <- lev[-1]
  parts <- strsplit(cf, ":", fixed = TRUE)
  arm <- vapply(parts, function(p) {
    if (length(p) < 2L) return(NA_character_)
    hit <- arms[paste0("treatment", arms) %in% p]
    if (length(hit)) hit[1] else NA_character_
  }, character(1))
  keep <- !is.na(arm)
  empty <- data.frame(term = character(0), arm = character(0),
                      time = character(0), estimate = numeric(0),
                      se = numeric(0), df = numeric(0), lower = numeric(0),
                      upper = numeric(0), effect = numeric(0),
                      effect_lower = numeric(0), effect_upper = numeric(0),
                      p_value = numeric(0), stringsAsFactors = FALSE)
  if (!any(keep)) return(empty)
  cf <- cf[keep]; arm <- arm[keep]; parts <- parts[keep]
  time <- vapply(parts, function(p) {
    tp <- p[!startsWith(p, "treatment")][1]
    if (startsWith(tp, "timepoint_cat")) sub("^timepoint_cat", "", tp)
    else NA_character_
  }, character(1))

  gauss <- identical(.model_family(model), "gaussian")
  if (gauss) {
    sm <- stats::coef(summary(model))
    est <- unname(sm[cf, "Estimate"])
    se <- unname(sm[cf, "Std. Error"])
    df <- if ("df" %in% colnames(sm)) unname(sm[cf, "df"]) else rep(Inf, length(cf))
    q <- stats::qt(1 - (1 - level) / 2, df)
    p <- 2 * stats::pt(-abs(est / se), df)
  } else {
    V <- as.matrix(stats::vcov(model))
    est <- unname(beta[cf])
    se <- unname(sqrt(pmax(0, diag(V)[cf])))
    df <- rep(Inf, length(cf))
    q <- stats::qnorm(1 - (1 - level) / 2)
    p <- 2 * stats::pnorm(-abs(est / se))
  }
  lower <- est - q * se
  upper <- est + q * se
  ef <- if (identical(effect_scale(model), "difference")) identity else exp
  data.frame(term = cf, arm = arm, time = time, estimate = est, se = se,
             df = df, lower = lower, upper = upper, effect = ef(est),
             effect_lower = ef(lower), effect_upper = ef(upper), p_value = p,
             stringsAsFactors = FALSE, row.names = NULL)
}
