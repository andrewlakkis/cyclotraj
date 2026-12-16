# =============================================================================
# The single source of all inference shown in the app. Definitions only.
#
# Effects vs the reference arm are the treatment-by-time interaction
# coefficients (Wald z, unadjusted 95% CI), with Holm adjustment within each
# model x trajectory family (3 slope terms, 9 DiD terms on the example).
# =============================================================================

# Which non-reference arm does each ':' coefficient belong to? Matches the exact
# "treatment<level>" component, so levels with spaces/brackets/hyphens work.
.coef_arm <- function(cf, arms) {
  parts <- strsplit(cf, ":", fixed = TRUE)
  vapply(parts, function(p) {
    hit <- arms[paste0("treatment", arms) %in% p]
    if (length(hit)) hit[1] else NA_character_
  }, character(1))
}

.empty_effects <- function() {
  data.frame(trajectory = character(0), model = character(0), arm = character(0),
             time = numeric(0), log_or = numeric(0), se = numeric(0),
             or = numeric(0), lo = numeric(0), hi = numeric(0),
             p_raw = numeric(0), p_holm = numeric(0), sig_holm = logical(0),
             estimable = logical(0), note = character(0),
             stringsAsFactors = FALSE)
}

# ---- estimability (complete separation and empty cells) ----------------------
# An arm-by-timepoint cell gives the model nothing to estimate when its counts
# are all 0, or all equal to the total (complete separation: the estimate runs
# off towards infinity and its Wald SE explodes, so the P value is meaningless),
# when it has no rows, or, for continuous outcomes, when two or more rows all
# carry the same value (no variation). Estimates resting on such a cell are
# reported as not estimable: no effect, CI or P, and they are left out of the
# Holm family. A generic guard catches what the cell check misses: any count
# (log odds) estimate with |estimate| > max_est or SE > max_se, and any
# estimate or SE that is not finite.

# Degenerate cells of one group. `total` NULL = continuous outcome.
# Returns data.frame(treatment, timepoint, kind), kind one of "all zero",
# "all total", "empty", "no variation".
degenerate_cells <- function(treatment, timepoint, y, total = NULL) {
  a <- factor(treatment); t <- factor(timepoint)
  g <- expand.grid(timepoint = levels(t), treatment = levels(a), stringsAsFactors = FALSE)
  g <- g[, c("treatment", "timepoint")]
  ai <- as.integer(a); ti <- as.integer(t)
  g$kind <- vapply(seq_len(nrow(g)), function(i) {
    w <- which(ai == match(g$treatment[i], levels(a)) & ti == match(g$timepoint[i], levels(t)))
    yy <- y[w]
    ok <- !is.na(yy)
    if (!any(ok)) return("empty")
    yy <- yy[ok]
    if (!is.null(total)) {
      tt <- total[w][ok]
      if (all(yy == 0)) return("all zero")
      if (all(yy == tt)) return("all total")
      return("")
    }
    if (length(yy) >= 2 && max(yy) - min(yy) <= 1e-10 * max(1, abs(yy))) "no variation" else ""
  }, character(1))
  out <- g[nzchar(g$kind), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Degenerate cells of a fitted model, read from its own model frame (the
# difference-in-differences model carries timepoint_cat; the continuous-time
# model of the same group has the same rows).
model_degenerate_cells <- function(model) {
  none <- data.frame(treatment = character(0), timepoint = character(0),
                     kind = character(0), stringsAsFactors = FALSE)
  if (is.null(model)) return(none)
  fr <- model@frame
  if (is.null(fr$timepoint_cat) || is.null(fr$treatment)) return(none)
  y <- fr[[1]]
  if (is.matrix(y)) degenerate_cells(fr$treatment, fr$timepoint_cat, y[, 1], rowSums(y))
  else degenerate_cells(fr$treatment, fr$timepoint_cat, y)
}

# Generic guard on estimates and SEs (model scale). `count` = binomial model.
estimate_guard <- function(est, se, count = TRUE, max_est = 10, max_se = 5) {
  ok <- is.finite(est) & is.finite(se)
  if (isTRUE(count)) ok <- ok & abs(est) <= max_est & se <= max_se
  ok
}

# Arms of a group whose slope cannot be estimated: fewer than two timepoints
# with a usable (non-degenerate) cell.
slope_bad_arms <- function(cells, arms, timepoints) {
  arms[vapply(arms, function(a)
    length(setdiff(timepoints, cells$timepoint[cells$treatment == a])) < 2, logical(1))]
}

# Estimability of arm-versus-reference terms. kind "slope": arm and reference
# both need two usable timepoints. kind "did": the four cells of the
# difference-in-differences (arm and reference, at week t and at the reference
# week) must all be usable. Returns list(ok, note); note names the cells.
term_estimable <- function(kind, arm, time, ref, ref_t, cells, arms, timepoints) {
  ck <- paste(cells$treatment, cells$timepoint, sep = "\r")
  kind_words <- c("all zero" = "all counts are 0", "all total" = "all counts equal the total",
                  "empty" = "no rows", "no variation" = "every value is the same")
  descr <- function(a, t) {
    i <- match(paste(a, t, sep = "\r"), ck)
    # "{pt}" is the time unit's timepoint word, filled in where the note is
    # written out (tu_sub(), export_names()), so it follows the chosen unit.
    if (is.na(i)) NA_character_ else sprintf("%s at {pt} %s: %s", a, t, kind_words[[cells$kind[i]]])
  }
  bad_slope <- slope_bad_arms(cells, arms, timepoints)
  n <- length(arm)
  ok <- rep(TRUE, n); note <- rep("", n)
  for (j in seq_len(n)) {
    if (identical(kind, "slope")) {
      b <- intersect(c(arm[j], ref), bad_slope)
      if (length(b)) {
        ok[j] <- FALSE
        note[j] <- paste(sprintf("%s has fewer than two timepoints with usable data", b),
                         collapse = "; ")
      }
    } else {
      tj <- as.character(time[j])
      d <- c(descr(arm[j], tj), descr(arm[j], ref_t), descr(ref, tj), descr(ref, ref_t))
      d <- unique(d[!is.na(d)])
      if (length(d)) { ok[j] <- FALSE; note[j] <- paste(d, collapse = "; ") }
    }
  }
  list(ok = ok, note = note)
}

# Estimable flag of a results table (TRUE when the column is absent, e.g. in
# analyses stored before the check existed).
row_estimable <- function(df) {
  if (is.null(df) || !nrow(df)) return(logical(0))
  if (is.null(df$estimable)) rep(TRUE, nrow(df)) else !(df$estimable %in% FALSE)
}

# One row per interaction term of both models of one trajectory, from
# cyclotraj::coef_table(). The column names log_or / or / lo / hi are kept for
# every family: they carry the estimate on the model scale and the effect on
# the active scale (odds ratio, ratio of geometric means, or difference; see
# cyclotraj::effect_scale()). Binomial: Wald z; Gaussian: Satterthwaite t.
# Terms that rest on a degenerate cell, or fail the generic guard, get
# estimable = FALSE, a note, and NA estimates, CI and P; Holm runs over the
# estimable terms of each model only.
effects_vs_ref <- function(tr, ref = NULL) {
  if (is.null(tr)) return(.empty_effects())
  cells <- tryCatch(model_degenerate_cells(tr$did), error = function(e) NULL)
  one <- function(model, kind) {
    lev <- levels(model@frame$treatment)
    if (is.null(ref)) ref <- lev[1]
    ct <- cyclotraj::coef_table(model)
    ct <- ct[ct$arm %in% setdiff(lev, ref), , drop = FALSE]
    if (!nrow(ct)) return(.empty_effects())
    time <- if (kind == "slope") rep(NA_real_, nrow(ct)) else
      suppressWarnings(as.numeric(ct$time))
    count <- !identical(attr(model, "cyclotraj_family"), "gaussian")
    ok <- estimate_guard(ct$estimate, ct$se, count) & !is.na(ct$p_value)
    note <- ifelse(ok, "", "estimate or standard error too large to be reliable")
    if (!is.null(cells) && nrow(cells)) {
      fd <- tr$did@frame
      te <- term_estimable(kind, ct$arm, if (kind == "slope") NA else ct$time, ref,
                           levels(fd$timepoint_cat)[1], cells,
                           levels(droplevels(fd$treatment)), levels(droplevels(fd$timepoint_cat)))
      note <- ifelse(te$ok, note, te$note)
      ok <- ok & te$ok
    }
    p_holm <- rep(NA_real_, nrow(ct))
    if (any(ok)) p_holm[ok] <- stats::p.adjust(ct$p_value[ok], method = "holm")
    na_if <- function(x) ifelse(ok, x, NA_real_)
    data.frame(trajectory = tr$label %|0|% "all", model = kind, arm = ct$arm,
               time = time, log_or = na_if(ct$estimate), se = na_if(ct$se),
               or = na_if(ct$effect), lo = na_if(ct$effect_lower), hi = na_if(ct$effect_upper),
               p_raw = na_if(ct$p_value), p_holm = p_holm, sig_holm = NA,
               estimable = ok, note = note, stringsAsFactors = FALSE)
  }
  out <- rbind(one(tr$continuous, "slope"), one(tr$did, "did"))
  if (!nrow(out)) return(.empty_effects())
  out$sig_holm <- !is.na(out$p_holm) & out$p_holm < 0.05
  rownames(out) <- NULL
  out
}

# Effects for every fitted trajectory of an analysis.
all_effects <- function(res) {
  if (is.null(res) || !length(res$trajectories)) return(.empty_effects())
  ref <- levels(res$data$treatment)[1]
  out <- do.call(rbind, lapply(res$trajectories, effects_vs_ref, ref = ref))
  rownames(out) <- NULL
  out
}

# Display text of an estimate that cannot be estimated.
NE_TEXT <- "not estimable"

# Add the `sig` column for the chosen significance rule (and the estimable /
# note columns when an analysis stored before the check lacks them).
apply_rule <- function(eff, rule = c("holm", "raw")) {
  rule <- match.arg(rule)
  if (!is.null(eff) && is.null(eff$estimable)) {
    eff$estimable <- rep(TRUE, nrow(eff)); eff$note <- rep("", nrow(eff))
  }
  eff$p_rule <- if (rule == "holm") eff$p_holm else eff$p_raw
  eff$sig <- !is.na(eff$p_rule) & eff$p_rule < 0.05
  eff
}

# Model-agreement tags, one row per trajectory x arm.
agreement_tags <- function(eff, rule = c("holm", "raw")) {
  rule <- match.arg(rule)
  empty <- data.frame(trajectory = character(0), arm = character(0),
                      s_sig = logical(0), d_sig = logical(0), tag = character(0),
                      slope_or = numeric(0), direction = character(0),
                      stringsAsFactors = FALSE)
  if (is.null(eff) || !nrow(eff)) return(empty)
  e <- apply_rule(eff, rule)
  keys <- unique(e[, c("trajectory", "arm")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    tv <- keys$trajectory[i]; a <- keys$arm[i]
    s <- e[e$trajectory == tv & e$arm == a & e$model == "slope", , drop = FALSE]
    d <- e[e$trajectory == tv & e$arm == a & e$model == "did", , drop = FALSE]
    s_sig <- nrow(s) > 0 && isTRUE(s$sig[1])
    d_sig <- nrow(d) > 0 && any(d$sig)
    tag <- if (s_sig && d_sig) "both" else if (s_sig) "slope only" else
      if (d_sig) "DiD only" else NA_character_
    s_or <- if (nrow(s)) s$or[1] else NA_real_
    # effect below the null value of its scale (1 for ratios, 0 for
    # differences) is the estimate below 0 on the model scale
    dir <- if (s_sig) { if (s$log_or[1] < 0) "down" else "up" }
      else if (d_sig) { if (sum(d$log_or[d$sig]) < 0) "down" else "up" }
      else NA_character_
    data.frame(trajectory = tv, arm = a, s_sig = s_sig, d_sig = d_sig, tag = tag,
               slope_or = s_or, direction = dir, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Joint Wald test that also includes each arm's reference-week main effect
# (level and shape; df 2 continuous / 4 DiD with four timepoints). App-side
# sensitivity check; the package default tests the interaction terms only.
wald_with_baseline <- function(model) {
  out <- tryCatch(cyclotraj::joint_wald(model, include_baseline = TRUE),
                  error = function(e) NULL)
  if (is.null(out)) {
    arms <- levels(model@frame$treatment)[-1]
    if (inherits(model, "lmerMod"))
      return(data.frame(treatment = arms, df = NA_integer_, den_df = NA_real_,
                        F = NA_real_, p_value = NA_real_, stringsAsFactors = FALSE))
    return(data.frame(treatment = arms, df = NA_integer_, chisq = NA_real_,
                      p_value = NA_real_, stringsAsFactors = FALSE))
  }
  out
}

# Omnibus tests side by side: the package joint Wald test, interaction terms
# only (p_int/df_int), and the version that also includes the reference-week
# main effect (p_pkg/df_pkg, from include_baseline = TRUE).
omnibus_table <- function(res) {
  empty <- data.frame(trajectory = character(0), model = character(0),
                      treatment = character(0), df_pkg = numeric(0),
                      chisq_pkg = numeric(0), p_pkg = numeric(0),
                      df_int = numeric(0), chisq_int = numeric(0),
                      p_int = numeric(0), stringsAsFactors = FALSE)
  if (is.null(res) || !length(res$trajectories)) return(empty)
  rt <- cyclotraj::results_table(res)
  if (is.null(rt) || !nrow(rt)) return(empty)
  # Gaussian fits carry F and Satterthwaite den_df in place of chisq.
  ren <- function(d, sfx) {
    for (n in c("df", "chisq", "F", "den_df"))
      names(d)[names(d) == n] <- paste0(n, "_", sfx)
    names(d)[names(d) == "p_value"] <- paste0("p_", sfx)
    d
  }
  rt <- ren(rt, "int")
  base <- do.call(rbind, lapply(names(res$trajectories), function(tv) {
    tr <- res$trajectories[[tv]]
    rbind(cbind(trajectory = tv, model = "continuous",
                wald_with_baseline(tr$continuous)),
          cbind(trajectory = tv, model = "did", wald_with_baseline(tr$did)))
  }))
  base <- ren(base, "pkg")
  out <- merge(rt, base, by = c("trajectory", "model", "treatment"),
               all.x = TRUE, sort = FALSE)
  out$trajectory <- as.character(out$trajectory)
  out <- out[order(match(out$trajectory, natural_order(out$trajectory)),
                   out$model, match(out$treatment, levels(res$data$treatment))), ]
  rownames(out) <- NULL
  omnibus_flag_estimable(out, res$effects %|0|% all_effects(res))
}

# A joint test of an arm whose model has a non-estimable term is itself not
# estimable: its statistic and P are set to NA (df kept), estimable = FALSE.
omnibus_flag_estimable <- function(om, eff) {
  if (is.null(om) || !nrow(om)) return(om)
  om$estimable <- TRUE
  if (is.null(eff) || !nrow(eff) || is.null(eff$estimable)) return(om)
  bad <- eff[!row_estimable(eff), , drop = FALSE]
  if (!nrow(bad)) return(om)
  key_bad <- paste(bad$trajectory, ifelse(bad$model == "slope", "continuous", "did"),
                   bad$arm, sep = "\r")
  hit <- paste(om$trajectory, om$model, om$treatment, sep = "\r") %in% key_bad
  om$estimable <- !hit
  # (chisq / F / p_value: the package's own column names, used by reproduce.R)
  for (col in intersect(c("chisq_int", "F_int", "p_int", "chisq_pkg", "F_pkg", "p_pkg",
                          "chisq", "F", "p_value"),
                        names(om)))
    om[[col]][hit] <- NA
  om
}

# Estimable flags of the all-pairs DiD contrasts (tr$did_contrasts): each row
# compares the change between two weeks in two arms, so its four cells must
# be usable; the generic guard applies on top.
did_contrast_estimable <- function(tr) {
  dc <- as.data.frame(tr$did_contrasts)
  if (!nrow(dc)) return(logical(0))
  count <- !identical(attr(tr$did, "cyclotraj_family"), "gaussian")
  ok <- estimate_guard(dc$estimate, dc$SE, count)
  cells <- model_degenerate_cells(tr$did)
  if (!nrow(cells)) return(ok)
  lev <- levels(tr$did@frame$treatment)
  strip <- function(x) gsub("[() ]", "", x)
  pr <- utils::combn(lev, 2)
  lab <- paste0(strip(pr[1, ]), "-", strip(pr[2, ]))
  ck <- paste(cells$treatment, cells$timepoint, sep = "\r")
  wk <- strsplit(gsub("timepoint_cat", "", as.character(dc$timepoints), fixed = TRUE), " - ", fixed = TRUE)
  arms_of <- match(strip(as.character(dc$treatments)), lab)
  for (i in seq_len(nrow(dc))) {
    a <- if (is.na(arms_of[i])) lev else pr[, arms_of[i]]
    w <- trimws(wk[[i]])
    if (any(outer(a, w, paste, sep = "\r") %in% ck)) ok[i] <- FALSE
  }
  ok
}

# The package's all-pairs DiD contrasts and marginal means with an estimable
# column; numbers of rows not estimable are NA (exports, CSV downloads).
did_contrasts_flagged <- function(tr) {
  d <- as.data.frame(tr$did_contrasts)
  if (!nrow(d)) return(d)
  ok <- tryCatch(did_contrast_estimable(tr), error = function(e) rep(TRUE, nrow(d)))
  for (col in intersect(c("estimate", "SE", "z.ratio", "t.ratio", "p.value"), names(d)))
    d[[col]][!ok] <- NA
  d$estimable <- ok
  d
}
emmeans_flagged <- function(tr) {
  e <- as.data.frame(tr$emmeans)
  if (!nrow(e)) return(e)
  ok <- tryCatch(emm_estimable(tr), error = function(e) rep(TRUE, nrow(e)))
  for (col in intersect(c("prob", "SE", "asymp.LCL", "asymp.UCL", "response", "emmean",
                          "lower.CL", "upper.CL"), names(e)))
    e[[col]][!ok] <- NA
  e$estimable <- ok
  e
}

# Estimable flags of the marginal means (tr$emmeans): FALSE in degenerate cells.
emm_estimable <- function(tr) {
  e <- as.data.frame(tr$emmeans)
  if (!nrow(e)) return(logical(0))
  cells <- model_degenerate_cells(tr$did)
  !(paste(e$treatment, e$timepoint_cat, sep = "\r") %in%
      paste(cells$treatment, cells$timepoint, sep = "\r"))
}

# lme4 stores "boundary (singular) fit" among the convergence messages, which
# makes cyclotraj report converged = FALSE for every singular fit. Recompute.
fix_diagnostics <- function(diag) {
  if (is.null(diag) || !nrow(diag)) return(diag)
  msgs <- strsplit(ifelse(is.na(diag$message), "", diag$message), "; ", fixed = TRUE)
  diag$converged <- vapply(msgs, function(m) {
    m <- m[nzchar(m)]
    !length(m) || all(grepl("^boundary \\(singular\\)", m))
  }, logical(1))
  diag$patient_sd_zero <- !is.na(diag$sd_patient) & diag$sd_patient < 1e-3
  diag
}

all_diagnostics <- function(res) {
  if (is.null(res) || !length(res$trajectories)) return(NULL)
  structure <- analysis_structure(res)
  out <- do.call(rbind, lapply(names(res$trajectories), function(tv) {
    tr <- res$trajectories[[tv]]
    cbind(trajectory = tv, fix_diagnostics(relabel_re_sds(tr$diagnostics, tr, structure)))
  }))
  rownames(out) <- NULL
  out
}

# Intercept SD of each random-effect role (unit, subject), read from the
# VarCorr group names of a fitted model. NA = term not in the model. With one
# series per subject the single grouping factor (clone_id) is the subject.
re_role_sds <- function(model, structure = "nested") {
  vc <- tryCatch(as.data.frame(lme4::VarCorr(model)), error = function(e) NULL)
  if (is.null(vc)) return(c(unit = NA_real_, subject = NA_real_))
  base <- sub("\\.[0-9]+$", "", vc$grp)
  sd_of <- function(g) {
    v <- vc$sdcor[base == g & vc$var1 %in% "(Intercept)" & is.na(vc$var2)]
    if (!length(v)) v <- vc$sdcor[base == g & is.na(vc$var2)]
    if (length(v)) v[1] else NA_real_
  }
  if (identical(structure, "subject"))
    return(c(unit = NA_real_, subject = sd_of(setdiff(unique(base), "Residual")[1])))
  c(unit = sd_of("clone_id"), subject = sd_of("patient_id"))
}

# Put the SDs in the columns of their role: sd_clone = unit, sd_patient =
# subject. The package always files the clone_id SD under sd_clone, which for
# one series per subject is the subject.
relabel_re_sds <- function(dg, tr, structure = "nested") {
  if (is.null(dg) || !nrow(dg) || !"model" %in% names(dg)) return(dg)
  for (i in seq_len(nrow(dg))) {
    m <- if (identical(dg$model[i], "did")) tr$did else tr$continuous
    if (is.null(m)) next
    s <- re_role_sds(m, structure)
    dg$sd_clone[i] <- s[["unit"]]
    dg$sd_patient[i] <- s[["subject"]]
  }
  dg
}

# emtrends pairwise slope contrasts reoriented as "arm minus reference".
# emmeans' pairwise order matches utils::combn over the factor levels.
slopes_vs_ref <- function(tr, ref = NULL) {
  s <- as.data.frame(tr$slopes)
  lev <- levels(tr$continuous@frame$treatment)
  if (is.null(ref)) ref <- lev[1]
  pr <- utils::combn(lev, 2)
  if (ncol(pr) != nrow(s)) stop("Unexpected number of slope contrasts.")
  strip <- function(x) gsub("[() ]", "", x)
  expect <- paste0(strip(pr[1, ]), "-", strip(pr[2, ]))
  if (!all(strip(s$contrast) == expect))
    stop("Slope contrast labels do not match the factor levels.")
  a <- pr[1, ]; b <- pr[2, ]; est <- s$estimate
  swap <- a == ref
  a2 <- ifelse(swap, b, a); b2 <- ifelse(swap, a, b)
  est[swap] <- -est[swap]
  vs_ref <- b2 == ref
  sc <- cyclotraj::effect_scale(tr$continuous)
  ef <- if (identical(sc, "difference")) identity else exp
  # Wald z (binomial) or Satterthwaite t (Gaussian) intervals
  q <- if (is.null(s$df) || all(is.infinite(s$df))) stats::qnorm(0.975) else
    stats::qt(0.975, s$df)
  stat <- if (!is.null(s$z.ratio)) s$z.ratio else s$t.ratio
  # A pair is not estimable when either arm's slope rests on fewer than two
  # usable timepoints (degenerate cells), or the estimate fails the guard.
  cells <- tryCatch(model_degenerate_cells(tr$did), error = function(e) NULL)
  bad <- if (is.null(cells) || !nrow(cells)) character(0) else {
    fd <- tr$did@frame
    slope_bad_arms(cells, levels(droplevels(fd$treatment)),
                   levels(droplevels(fd$timepoint_cat)))
  }
  ok <- estimate_guard(est, s$SE, identical(sc, "odds_ratio")) &
    !(a2 %in% bad) & !(b2 %in% bad)
  na_if <- function(x) ifelse(ok, x, NA_real_)
  out <- data.frame(
    arm = a2, versus = b2,
    pair = paste(arm_label(a2), "minus", arm_label(b2)),
    group = ifelse(vs_ref, "vs reference", "other pairs"),
    vs_reference = vs_ref,
    estimate = na_if(est), se = na_if(s$SE),
    or = na_if(ef(est)), lo = na_if(ef(est - q * s$SE)),
    hi = na_if(ef(est + q * s$SE)),
    z = na_if(ifelse(swap, -1, 1) * stat),
    p_tukey = na_if(s$p.value), estimable = ok, stringsAsFactors = FALSE)
  out <- out[order(!out$vs_reference, match(out$arm, lev)), ]
  rownames(out) <- NULL
  out
}

# The baseline-anchored DiD estimands: arm vs reference, week t vs week 0.
did_vs_ref <- function(tr, ref = NULL) {
  e <- effects_vs_ref(tr, ref)
  e <- e[e$model == "did", , drop = FALSE]
  lev <- levels(tr$did@frame$treatment)
  e <- e[order(match(e$arm, lev), e$time), , drop = FALSE]
  rownames(e) <- NULL
  e
}

# Derived results attached to an analysis once (also stored in the precomputed
# example rds), so every tab reads the same numbers.
enrich_analysis <- function(res) {
  res$effects <- all_effects(res)
  res$omnibus <- omnibus_table(res)
  res$diagnostics <- all_diagnostics(res)
  res$convergence <- convergence_table(res)
  res
}

# ---- convergence flags -----------------------------------------------------------
# One row per trajectory, fitted or failed: `converged` is TRUE when every model
# of the trajectory passed lme4's convergence checks (a singular fit alone
# counts as converged, see fix_diagnostics()); `models` names the models that
# did not ("continuous", "did"); `failed` marks trajectories that could not be
# fitted at all (res$failed; converged FALSE). Attached as res$convergence by
# enrich_analysis(), and by the fit module for analyses stored without it.
convergence_table <- function(res) {
  out <- data.frame(trajectory = character(0), converged = logical(0),
                    failed = logical(0), models = character(0), stringsAsFactors = FALSE)
  if (is.null(res)) return(out)
  tv <- names(res$trajectories)
  dg <- res$diagnostics
  if (is.null(dg) && length(tv)) dg <- all_diagnostics(res)
  if (length(tv)) out <- do.call(rbind, lapply(tv, function(t) {
    d <- if (is.null(dg)) NULL else dg[dg$trajectory == t, , drop = FALSE]
    bad <- if (is.null(d)) character(0) else unique(as.character(d$model[!(d$converged %in% TRUE)]))
    data.frame(trajectory = t, converged = !length(bad), failed = FALSE,
               models = paste(bad, collapse = ", "), stringsAsFactors = FALSE)
  }))
  f <- res$failed
  if (!is.null(f) && nrow(f))
    out <- rbind(out, data.frame(trajectory = as.character(f$trajectory), converged = FALSE,
                                 failed = TRUE, models = "", stringsAsFactors = FALSE))
  rownames(out) <- NULL
  out
}

# Trajectories that were fitted but did not converge (character, display order).
nonconverged_trajectories <- function(res) {
  cv <- res$convergence %|0|% convergence_table(res)
  if (is.null(cv) || !nrow(cv)) return(character(0))
  natural_order(cv$trajectory[!cv$converged & !cv$failed])
}

# Models ("continuous", "did") of trajectory `tv` that did not converge.
nonconverged_models <- function(res, tv) {
  cv <- res$convergence %|0|% convergence_table(res)
  m <- cv$models[cv$trajectory == tv & !cv$failed & !cv$converged]
  if (!length(m) || !nzchar(m[1])) return(character(0))
  strsplit(m[1], ", ", fixed = TRUE)[[1]]
}

# Human-readable model names ("continuous-time", "difference-in-differences" or
# the short "DiD").
model_words <- function(models, short = FALSE) {
  w <- c(continuous = "continuous-time", did = if (short) "DiD" else "difference-in-differences")
  unname(w[models])
}

# TRUE where an agreement tag rests on a model that did not converge: "slope
# only" and "both" rest on the continuous-time model, "DiD only" and "both" on
# the DiD model. `bad` is nonconverged_models() of the tag's trajectory.
tag_unconverged <- function(tag, bad) {
  !is.na(tag) & ((tag %in% c("both", "slope only") & "continuous" %in% bad) |
                 (tag %in% c("both", "DiD only") & "did" %in% bad))
}

# Short note naming the non-converged fits of an analysis ("" when none), e.g.
# "Not converged: Cluster 2 (continuous-time fit)".
nonconverged_note <- function(res, short = FALSE) {
  nc <- nonconverged_trajectories(res)
  if (!length(nc)) return("")
  parts <- vapply(nc, function(tv) {
    what <- paste(model_words(nonconverged_models(res, tv), short), collapse = " and ")
    if (identical(tv, "all")) sprintf("%s fit", what) else sprintf("%s (%s fit)", tv, what)
  }, character(1))
  paste0("Not converged: ", paste(parts, collapse = "; "))
}

# ---- one-row-per-cluster summary ---------------------------------------------
# Columns: trajectory, pattern, clones_total, clones_ref, then per non-reference
# arm <arm> (prefix): effect__<arm> (slope effect per week on the active scale,
# e.g. OR per week [95% CI]), p__<arm>
# (slope P under the rule), tag__<arm> (agreement tag), omni_pkg__<arm> and
# omni_int__<arm> (continuous / DiD omnibus P, with week 0 and package interaction-only).
# Numeric companions (or__, lo__, hi__, pnum__) are kept for exports.
summary_table <- function(res, rule = "holm") {
  if (is.null(res) || !length(res$trajectories)) return(data.frame())
  ref <- levels(res$data$treatment)[1]
  arms <- setdiff(arm_display_order(levels(res$data$treatment), ref), ref)  # display order
  hdr <- fig3_headers(res)
  eff <- apply_rule(res$effects, rule)
  tags <- agreement_tags(res$effects, rule)
  om <- res$omnibus
  out <- data.frame(trajectory = hdr$trajectory, pattern = ifelse(hdr$direction == "Contracting", "Contracting",
                                     sub("^Expanding, p", "P", hdr$direction)),
                    clones_total = hdr$n_units, clones_ref = hdr$n_ref,
                    stringsAsFactors = FALSE)
  for (a in arms) {
    sl <- eff[eff$model == "slope" & eff$arm == a, , drop = FALSE]
    i <- match(out$trajectory, sl$trajectory)
    tg <- tags[tags$arm == a, , drop = FALSE]
    omp <- function(col, model) {
      o <- om[om$treatment == a & om$model == model, , drop = FALSE]
      o[[col]][match(out$trajectory, o$trajectory)]
    }
    out[[paste0("or__", a)]] <- sl$or[i]
    out[[paste0("lo__", a)]] <- sl$lo[i]
    out[[paste0("hi__", a)]] <- sl$hi[i]
    ne <- !is.na(i) & !row_estimable(sl)[i]
    out[[paste0("estimable__", a)]] <- !ne
    out[[paste0("effect__", a)]] <- ifelse(is.na(i), "NA", ifelse(ne, NE_TEXT,
      sprintf("%s [%s, %s]", fmt_or(sl$or[i]), fmt_or(sl$lo[i]), fmt_or(sl$hi[i]))))
    out[[paste0("pnum__", a)]] <- sl$p_rule[i]
    out[[paste0("p__", a)]] <- ifelse(ne, NE_TEXT, fmt_p(sl$p_rule[i]))
    out[[paste0("tag__", a)]] <- tg$tag[match(out$trajectory, tg$trajectory)]
    # joint tests: "not estimable" in place of a P (omnibus_flag_estimable())
    omf <- function(col, model) {
      est <- if ("estimable" %in% names(om)) omp("estimable", model) else NULL
      if (length(est) != nrow(out)) est <- rep(TRUE, nrow(out))
      ifelse(est %in% FALSE, NE_TEXT, fmt_p(omp(col, model)))
    }
    out[[paste0("omni_pkg__", a)]] <- paste(omf("p_pkg", "continuous"),
                                            omf("p_pkg", "did"), sep = " / ")
    out[[paste0("omni_int__", a)]] <- paste(omf("p_int", "continuous"),
                                            omf("p_int", "did"), sep = " / ")
  }
  attr(out, "arms") <- arms
  attr(out, "ref") <- ref
  attr(out, "rule") <- rule
  attr(out, "scale") <- res_scale(res)
  attr(out, "unit") <- if (identical(analysis_structure(res), "subject")) "Subjects" else "Units"
  # Fits that failed lme4's convergence checks: "" when converged, else the
  # model(s), e.g. "continuous-time". Shown as a dagger on screen.
  out$not_converged <- vapply(out$trajectory, function(tv)
    paste(model_words(nonconverged_models(res, tv)), collapse = ", "), character(1),
    USE.NAMES = FALSE)
  out
}

# Display version: drops numeric companions, readable column names.
summary_display <- function(st) {
  if (!nrow(st)) return(st)
  arms <- attr(st, "arms"); ref <- attr(st, "ref")
  keep <- c("trajectory", "pattern", "clones_total", "clones_ref",
            if ("not_converged" %in% names(st)) "not_converged",
            unlist(lapply(arms, function(a) paste0(c("effect__", "p__", "tag__",
                                                     "omni_pkg__", "omni_int__"), a))))
  out <- st[, keep, drop = FALSE]
  out[is.na(out)] <- ""
  # Shown and exported as "cluster"; the single group without a cluster
  # column reads "All units".
  out$trajectory <- cluster_label(out$trajectory)
  names(out)[names(out) == "trajectory"] <- "cluster"
  out
}
