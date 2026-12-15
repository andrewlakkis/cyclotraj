# =============================================================================
# Per-trajectory fit cache and exact reference changes. Definitions only.
#
# Every trajectory is an independent pair of models, so fits are cached one
# trajectory at a time, keyed by the content of that trajectory's data, its
# label, the family and the random-effect settings. Changing which
# trajectories are fitted or excluded then reuses earlier fits.
#
# Changing the reference arm or the reference week only reparameterises the
# fixed effects (treatment coding and the time origin); the likelihood, its
# maximum and the random-effect variances are unchanged. When the random
# effects do not involve treatment or time, the new-reference fit is derived
# exactly from a cached fit: beta_new = A beta_old with X_old = X_new A, and
# the deviance Hessian (which the binomial vcov is computed from) is mapped the
# same way. lme4 then builds a genuine model object at that optimum (one
# deviance evaluation, no optimisation), so every downstream function (emmeans,
# joint Wald, coefficient tables) works on it unchanged. The derived fit is
# checked against its source (same linear predictor, same deviance) and a
# full fit is run instead whenever a check fails.
# =============================================================================

FIT_CACHE_MAX_N <- 120L                 # trajectory entries (2 models each)
FIT_CACHE_MAX_BYTES <- 150 * 1024^2     # serialized size of all entries

.fit_cache <- new.env(parent = emptyenv())
.fit_cache$entries <- list()    # exact key -> list(fit, warnings, bytes, used)
.fit_cache$by_inv <- list()     # invariant key -> exact key of the latest fit
.fit_cache$tick <- 0

fit_cache_clear <- function() {
  .fit_cache$entries <- list(); .fit_cache$by_inv <- list(); .fit_cache$tick <- 0
  invisible(NULL)
}

# Counts of trajectory fits by route (read by the tests and the timing script).
fit_cache_stats <- function()
  getOption("cyclotraj_app.traj_fits", c(fit = 0L, derived = 0L, hit = 0L))
.fit_cache_count <- function(route) {
  s <- fit_cache_stats(); s[[route]] <- s[[route]] + 1L
  options(cyclotraj_app.traj_fits = s)
}

# Canonical column values for hashing (see make_data_key()).
.canon_col <- function(x) {
  if (is.factor(x)) list(as.integer(x) + 0L, paste0(levels(x)))
  else if (is.character(x)) paste0(x)
  else if (is.integer(x)) x + 0L
  else if (is.numeric(x)) x + 0
  else x
}

# Exact and reference-invariant keys of one trajectory's data and settings.
# The invariant key drops the treatment level order, the timepoint level order
# and the time origin (timepoint_num is put back on the original week scale),
# so two data sets that differ only by reference arm / reference week share it.
traj_fit_keys <- function(sub, label, drop_patient, family, fit_re) {
  d <- droplevels(as.data.frame(sub))
  at <- list(family, attr(sub, "cyclotraj_transform"), attr(sub, "cyclotraj_outcome"),
             label, isTRUE(drop_patient),
             if (length(fit_re)) fit_re[order(names(fit_re))] else list(),
             as.character(utils::packageVersion("cyclotraj")),
             as.character(utils::packageVersion("lme4")),
             sort(paste0(levels(sub$treatment))))   # unused arms change the package warnings
  exact <- rlang::hash(list("exact", names(d), lapply(d, .canon_col), at,
                            paste0(levels(sub$treatment))))
  shift <- if ("timepoint_cat" %in% names(d))
    suppressWarnings(as.numeric(levels(d$timepoint_cat)[1])) else NA_real_
  inv <- d
  if ("treatment" %in% names(inv)) inv$treatment <- as.character(inv$treatment)
  if (!is.na(shift)) {
    if ("timepoint_cat" %in% names(inv)) inv$timepoint_cat <- as.character(inv$timepoint_cat)
    if ("timepoint_num" %in% names(inv)) inv$timepoint_num <- inv$timepoint_num + shift
  }
  invariant <- rlang::hash(list("invariant", names(inv), lapply(inv, .canon_col), at))
  list(exact = exact, invariant = invariant)
}

.fit_cache_get <- function(key) {
  e <- .fit_cache$entries[[key]]
  if (is.null(e)) return(NULL)
  .fit_cache$tick <- .fit_cache$tick + 1
  .fit_cache$entries[[key]]$used <- .fit_cache$tick
  e
}

.fit_cache_put <- function(keys, fit, warnings) {
  bytes <- tryCatch(as.numeric(length(serialize(fit, NULL))), error = function(e) 1e6)
  .fit_cache$tick <- .fit_cache$tick + 1
  .fit_cache$entries[[keys$exact]] <- list(fit = fit, warnings = warnings,
                                           bytes = bytes, used = .fit_cache$tick)
  .fit_cache$by_inv[[keys$invariant]] <- keys$exact
  # evict least recently used entries beyond either bound
  repeat {
    ent <- .fit_cache$entries
    tot <- sum(vapply(ent, `[[`, numeric(1), "bytes"))
    if (length(ent) <= FIT_CACHE_MAX_N && (tot <= FIT_CACHE_MAX_BYTES || length(ent) <= 1)) break
    used <- vapply(ent, `[[`, numeric(1), "used")
    drop <- names(ent)[which.min(used)]
    .fit_cache$entries[[drop]] <- NULL
    stale <- vapply(.fit_cache$by_inv, identical, logical(1), drop)
    .fit_cache$by_inv[stale] <- NULL
  }
  invisible(NULL)
}

# Register the trajectories of an existing analysis (e.g. the precomputed
# example) so later reference changes can be derived from them.
fit_cache_register <- function(res, re_opts = NULL) {
  if (is.null(res) || !length(res$trajectories)) return(invisible(0L))
  prepared <- res$data
  family <- attr(prepared, "cyclotraj_family") %|0|% "binomial"
  structure <- res$structure %|0|% "nested"
  drop_patient <- isTRUE(res$drop_patient)
  fit_re <- fit_re_args(re_opts %|0|% res$re_opts, structure, drop_patient, family)
  has_traj <- "trajectory" %in% names(prepared)
  n <- 0L
  for (tv in names(res$trajectories)) {
    sub <- if (has_traj) prepared[prepared$trajectory == tv, , drop = FALSE] else prepared
    keys <- tryCatch(traj_fit_keys(sub, tv, drop_patient, family, fit_re),
                     error = function(e) NULL)
    if (is.null(keys) || !is.null(.fit_cache$entries[[keys$exact]])) next
    .fit_cache_put(keys, res$trajectories[[tv]], res$warnings[[tv]] %|0|% character(0))
    n <- n + 1L
  }
  invisible(n)
}

# ---- exact reparameterisation of one fitted model ----------------------------

# An "optimizer" that stays at the start: lme4 then evaluates the deviance once
# at the supplied parameters and builds the model object there.
.stay_at_start <- function(par, fn, lower, upper, control, ...) {
  f <- fn(par)
  list(par = par, fval = f, value = f, conv = 0L, convergence = 0L,
       message = "parameters derived exactly from an equivalent fit")
}

CONV_WARNING_PATTERN <- paste(
  "Model failed to converge", "Model is nearly unidentifiable",
  "unable to evaluate scaled gradient", "Gradient contains NAs",
  "Hessian is numerically singular", "Problem with Hessian check", sep = "|")

# Rebuild `src` (fitted on the same rows with another treatment / time
# coding) on `newdata` without optimising. Returns list(fit, warnings) or
# NULL when the derivation does not apply or fails a check.
reparam_model <- function(src, newdata) {
  re <- attr(src, "cyclotraj_re") %|0|% ""
  time_term <- attr(src, "cyclotraj_time")
  fam <- attr(src, "cyclotraj_family") %|0|% "binomial"
  if (is.null(time_term) || grepl(".tt_", re, fixed = TRUE)) return(NULL)
  d <- droplevels(as.data.frame(newdata))
  # an arm absent here makes the package warn about (or move) the reference:
  # leave that case to a full fit so the warning is its own
  if (!identical(levels(newdata$treatment), levels(d$treatment))) return(NULL)
  fr <- src@frame
  # random effects must not change under the new coding: grouping factors
  # only, plus timepoint_num slopes when the time origin is unchanged
  if (grepl("timepoint", re, fixed = TRUE)) {
    old_t <- fr[["timepoint_num"]]
    if (is.null(old_t) || length(old_t) != nrow(d) ||
        max(abs(old_t - d$timepoint_num)) > 1e-12) return(NULL)
  }
  form <- stats::formula(src)
  fixed_rhs <- stats::delete.response(stats::terms(lme4::nobars(form)))
  Xo <- lme4::getME(src, "X")
  Xn <- tryCatch(stats::model.matrix(fixed_rhs, d), error = function(e) NULL)
  if (is.null(Xn) || nrow(Xn) != nrow(Xo) || ncol(Xn) != ncol(Xo)) return(NULL)
  u <- !duplicated(cbind(Xn, Xo))
  A <- tryCatch(qr.solve(Xn[u, , drop = FALSE], Xo[u, , drop = FALSE]),
                error = function(e) NULL)
  if (is.null(A)) return(NULL)
  # same column space, rows aligned: X_new A reproduces X_old exactly
  if (max(abs(Xn %*% A - Xo)) > 1e-8 * max(1, abs(Xo))) return(NULL)
  B <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(B)) return(NULL)
  beta <- drop(A %*% lme4::fixef(src))
  theta <- lme4::getME(src, "theta")
  reml <- identical(fam, "gaussian") && lme4::isREML(src)

  # The model's call and formula live in a small fresh environment (not this
  # frame), so a derived fit does not keep its source fit alive.
  e <- new.env(parent = globalenv())
  environment(form) <- e
  e$form <- form; e$data <- d; e$reml <- reml
  e$start <- if (identical(fam, "gaussian")) list(theta = theta)
             else list(theta = theta, fixef = unname(beta))
  build <- function() {
    if (identical(fam, "gaussian")) {
      e$ctrl <- lme4::lmerControl(optimizer = .stay_at_start, calc.derivs = FALSE,
                                  check.conv.singular = "ignore")
      fit <- suppressMessages(eval(quote(lmerTest::lmer(form, data = data, REML = reml,
                                                        control = ctrl, start = start)), e))
      # the stored call now refits from these values with the package optimizer
      e$ctrl <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
    } else {
      e$ctrl <- lme4::glmerControl(optimizer = .stay_at_start, calc.derivs = FALSE,
                                   nAGQ0initStep = FALSE, check.conv.singular = "ignore")
      fit <- suppressMessages(eval(quote(lme4::glmer(form, family = stats::binomial(link = "logit"),
                                                     data = data, control = ctrl, start = start)), e))
      e$ctrl <- lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
    }
    fit
  }
  fit <- tryCatch(build(), error = function(e) NULL)
  if (is.null(fit) || !identical(colnames(lme4::getME(fit, "X")), colnames(Xn))) return(NULL)

  # checks: identical linear predictor and deviance / REML criterion
  eta_o <- drop(Xo %*% lme4::fixef(src)); eta_n <- drop(lme4::getME(fit, "X") %*% lme4::fixef(fit))
  if (max(abs(eta_o - eta_n)) > 1e-6 * max(1, abs(eta_o))) return(NULL)
  if (!identical(fam, "gaussian")) {
    if (abs(stats::deviance(fit) - stats::deviance(src)) > 1e-6 * max(1, abs(stats::deviance(src))))
      return(NULL)
  }

  # map the derivatives: p_new = M p_old, M = diag(I_theta, A)
  oi <- fit@optinfo
  der <- src@optinfo$derivs
  nth <- length(theta)
  if (!is.null(der) && !identical(fam, "gaussian")) {
    np <- nth + ncol(A)
    if (length(der$gradient) != np || !all(dim(der$Hessian) == np)) return(NULL)
    Minv <- diag(np); Minv[-seq_len(nth), -seq_len(nth)] <- B
    der <- list(gradient = drop(crossprod(Minv, der$gradient)),
                Hessian = crossprod(Minv, der$Hessian %*% Minv))
  }
  # (Gaussian: derivatives are with respect to theta only, so unchanged)
  oi$derivs <- der
  oi$optimizer <- src@optinfo$optimizer
  oi$feval <- src@optinfo$feval
  oi$message <- src@optinfo$message
  oi$warnings <- src@optinfo$warnings
  ctrl_chk <- if (identical(fam, "gaussian")) lme4::lmerControl()$checkConv
              else lme4::glmerControl()$checkConv
  par <- if (identical(fam, "gaussian")) theta else c(theta, beta)
  w <- character(0)
  cc <- tryCatch(withCallingHandlers(
    lme4:::checkConv(der, par, ctrl = ctrl_chk, lbound = lme4::getME(fit, "lower")),
    warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") },
    message = function(cm) invokeRestart("muffleMessage")),
    error = function(e) NULL)
  oi$conv <- src@optinfo$conv
  oi$conv$lme4 <- if (is.null(cc)) list() else cc
  fit@optinfo <- oi
  for (a in c("cyclotraj_time", "cyclotraj_family", "cyclotraj_transform",
              "cyclotraj_re", "cyclotraj_outcome"))
    attr(fit, a) <- attr(src, a)
  attr(fit, "cyclotraj_derived") <- TRUE
  list(fit = fit, warnings = w)
}

# The cyclotraj_traj object of cyclotraj::analyze_trajectory(), assembled
# from two already fitted models.
assemble_traj <- function(m_cont, m_did, label) {
  diags <- rbind(cbind(model = "continuous", cyclotraj::glmm_diagnostics(m_cont)),
                 cbind(model = "did", cyclotraj::glmm_diagnostics(m_did)))
  out <- list(label = label, continuous = m_cont, did = m_did,
              joint_wald = list(continuous = cyclotraj::joint_wald(m_cont),
                                did = cyclotraj::joint_wald(m_did)),
              slopes = cyclotraj::slope_contrasts(m_cont),
              did_contrasts = cyclotraj::did_contrasts(m_did),
              emmeans = cyclotraj::emm_means(m_did),
              diagnostics = diags)
  class(out) <- "cyclotraj_traj"
  out
}

# Derive a whole trajectory (both models) from a cached equivalent fit.
derive_traj <- function(src, sub, label) {
  mc <- reparam_model(src$continuous, sub)
  if (is.null(mc)) return(NULL)
  md <- reparam_model(src$did, sub)
  if (is.null(md)) return(NULL)
  w <- character(0)
  tr <- tryCatch(withCallingHandlers(assemble_traj(mc$fit, md$fit, label),
    warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") },
    message = function(cm) invokeRestart("muffleMessage")),
    error = function(e) NULL)
  if (is.null(tr)) return(NULL)
  list(fit = tr, warnings = unique(c(mc$warnings, md$warnings, w)))
}

# Cached analyze_trajectory(): exact hit, else exact derivation from an
# equivalent fit, else a full fit. Returns list(fit, warnings, route); `fit`
# is a condition object when the full fit failed (nothing is cached then).
# options(cyclotraj_app.fit_cache = FALSE) switches the cache off.
cached_analyze_trajectory <- function(sub, drop_patient, label, family, fit_re) {
  keys <- if (!isTRUE(getOption("cyclotraj_app.fit_cache", TRUE))) NULL else
    tryCatch(traj_fit_keys(sub, label, drop_patient, family, fit_re),
             error = function(e) NULL)
  if (!is.null(keys)) {
    hit <- .fit_cache_get(keys$exact)
    if (!is.null(hit)) {
      .fit_cache_count("hit")
      return(list(fit = hit$fit, warnings = hit$warnings, route = "hit"))
    }
    src_key <- .fit_cache$by_inv[[keys$invariant]]
    src <- if (is.null(src_key)) NULL else .fit_cache_get(src_key)
    if (!is.null(src)) {
      der <- tryCatch(derive_traj(src$fit, sub, label), error = function(e) NULL)
      if (!is.null(der)) {
        keep <- src$warnings[!grepl(CONV_WARNING_PATTERN, src$warnings)]
        w <- unique(c(keep, der$warnings))
        .fit_cache_put(keys, der$fit, w)
        .fit_cache_count("derived")
        return(list(fit = der$fit, warnings = w, route = "derived"))
      }
    }
  }
  w <- character(0)
  fit <- tryCatch(
    withCallingHandlers(
      do.call(cyclotraj::analyze_trajectory,
              c(list(sub, drop_patient = drop_patient, label = label, family = family),
                fit_re)),
      warning = function(cw) {
        w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning")
      },
      message = function(cm) invokeRestart("muffleMessage")),
    error = function(e) e)
  w <- unique(w)
  .fit_cache_count("fit")
  if (!inherits(fit, "error") && !is.null(keys)) .fit_cache_put(keys, fit, w)
  list(fit = fit, warnings = w, route = "fit")
}
