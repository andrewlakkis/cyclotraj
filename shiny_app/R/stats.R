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
             stringsAsFactors = FALSE)
}

# One row per interaction term of both models of one trajectory, from
# cyclotraj::coef_table(). The column names log_or / or / lo / hi are kept for
# every family: they carry the estimate on the model scale and the effect on
# the active scale (odds ratio, ratio of geometric means, or difference; see
# cyclotraj::effect_scale()). Binomial: Wald z; Gaussian: Satterthwaite t.
effects_vs_ref <- function(tr, ref = NULL) {
  if (is.null(tr)) return(.empty_effects())
  one <- function(model, kind) {
    lev <- levels(model@frame$treatment)
    if (is.null(ref)) ref <- lev[1]
    ct <- cyclotraj::coef_table(model)
    ct <- ct[ct$arm %in% setdiff(lev, ref), , drop = FALSE]
    if (!nrow(ct)) return(.empty_effects())
    time <- if (kind == "slope") rep(NA_real_, nrow(ct)) else
      suppressWarnings(as.numeric(ct$time))
    data.frame(trajectory = tr$label %|0|% "all", model = kind, arm = ct$arm,
               time = time, log_or = ct$estimate, se = ct$se, or = ct$effect,
               lo = ct$effect_lower, hi = ct$effect_upper,
               p_raw = ct$p_value, p_holm = stats::p.adjust(ct$p_value, method = "holm"),
               stringsAsFactors = FALSE)
  }
  out <- rbind(one(tr$continuous, "slope"), one(tr$did, "did"))
  if (!nrow(out)) return(.empty_effects())
  out$sig_holm <- out$p_holm < 0.05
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

# Add the `sig` column for the chosen significance rule.
apply_rule <- function(eff, rule = c("holm", "raw")) {
  rule <- match.arg(rule)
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
  out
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
  out <- data.frame(
    arm = a2, versus = b2,
    pair = paste(arm_label(a2), "minus", arm_label(b2)),
    group = ifelse(vs_ref, "vs reference", "other pairs"),
    vs_reference = vs_ref,
    estimate = est, se = s$SE,
    or = ef(est), lo = ef(est - q * s$SE),
    hi = ef(est + q * s$SE),
    z = ifelse(swap, -1, 1) * stat,
    p_tukey = s$p.value, stringsAsFactors = FALSE)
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
# "Not converged: Traj 2 (continuous-time fit)".
nonconverged_note <- function(res, short = FALSE) {
  nc <- nonconverged_trajectories(res)
  if (!length(nc)) return("")
  parts <- vapply(nc, function(tv) {
    what <- paste(model_words(nonconverged_models(res, tv), short), collapse = " and ")
    if (identical(tv, "all")) sprintf("%s fit", what) else sprintf("%s (%s fit)", tv, what)
  }, character(1))
  paste0("Not converged: ", paste(parts, collapse = "; "))
}

# ---- one-row-per-trajectory summary ------------------------------------------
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
    out[[paste0("effect__", a)]] <- ifelse(is.na(i), "NA",
      sprintf("%s [%s, %s]", fmt_or(sl$or[i]), fmt_or(sl$lo[i]), fmt_or(sl$hi[i])))
    out[[paste0("pnum__", a)]] <- sl$p_rule[i]
    out[[paste0("p__", a)]] <- fmt_p(sl$p_rule[i])
    out[[paste0("tag__", a)]] <- tg$tag[match(out$trajectory, tg$trajectory)]
    out[[paste0("omni_pkg__", a)]] <- paste(fmt_p(omp("p_pkg", "continuous")),
                                            fmt_p(omp("p_pkg", "did")), sep = " / ")
    out[[paste0("omni_int__", a)]] <- paste(fmt_p(omp("p_int", "continuous")),
                                            fmt_p(omp("p_int", "did")), sep = " / ")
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
  out
}
