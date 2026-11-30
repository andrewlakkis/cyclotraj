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

# One row per interaction term of both models of one trajectory.
effects_vs_ref <- function(tr, ref = NULL) {
  if (is.null(tr)) return(.empty_effects())
  one <- function(model, kind) {
    beta <- lme4::fixef(model)
    V <- as.matrix(stats::vcov(model))
    lev <- levels(model@frame$treatment)
    if (is.null(ref)) ref <- lev[1]
    arms <- setdiff(lev, ref)
    cf <- names(beta)
    keep <- grepl(":", cf, fixed = TRUE)
    if (!any(keep)) return(.empty_effects())
    cf <- cf[keep]
    arm <- .coef_arm(cf, arms)
    ok <- !is.na(arm)
    cf <- cf[ok]; arm <- arm[ok]
    if (!length(cf)) return(.empty_effects())
    est <- unname(beta[cf])
    se <- sqrt(pmax(0, diag(V)[cf]))
    time <- if (kind == "slope") rep(NA_real_, length(cf)) else {
      tp <- vapply(strsplit(cf, ":", fixed = TRUE), function(p)
        p[!startsWith(p, "treatment")][1], character(1))
      suppressWarnings(as.numeric(sub("^timepoint_cat", "", tp)))
    }
    p <- 2 * stats::pnorm(-abs(est / se))
    data.frame(trajectory = tr$label %|0|% "all", model = kind, arm = arm,
               time = time, log_or = est, se = unname(se), or = exp(est),
               lo = exp(est - stats::qnorm(0.975) * se),
               hi = exp(est + stats::qnorm(0.975) * se),
               p_raw = p, p_holm = stats::p.adjust(p, method = "holm"),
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
    dir <- if (s_sig) { if (s_or < 1) "down" else "up" }
      else if (d_sig) { if (sum(d$log_or[d$sig]) < 0) "down" else "up" }
      else NA_character_
    data.frame(trajectory = tv, arm = a, s_sig = s_sig, d_sig = d_sig, tag = tag,
               slope_or = s_or, direction = dir, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Joint Wald test restricted to each arm's interaction (':') terms: df 1 for the
# continuous model, (timepoints - 1) for DiD. App-side sensitivity check.
wald_interaction_only <- function(model) {
  beta <- lme4::fixef(model)
  cf <- names(beta)
  lev <- levels(model@frame$treatment)
  arms <- lev[-1]
  carm <- .coef_arm(cf, arms)
  inter <- grepl(":", cf, fixed = TRUE)
  do.call(rbind, lapply(arms, function(a) {
    idx <- which(inter & !is.na(carm) & carm == a)
    if (!length(idx))
      return(data.frame(treatment = a, df = NA_integer_, chisq = NA_real_,
                        p_value = NA_real_, stringsAsFactors = FALSE))
    L <- matrix(0, nrow = length(idx), ncol = length(beta),
                dimnames = list(NULL, cf))
    L[cbind(seq_along(idx), idx)] <- 1
    lh <- tryCatch(car::linearHypothesis(model, hypothesis.matrix = L,
                                         rhs = rep(0, nrow(L)), test = "Chisq"),
                   error = function(e) NULL)
    if (is.null(lh))
      return(data.frame(treatment = a, df = length(idx), chisq = NA_real_,
                        p_value = NA_real_, stringsAsFactors = FALSE))
    data.frame(treatment = a, df = lh$Df[2], chisq = lh$Chisq[2],
               p_value = lh$`Pr(>Chisq)`[2], stringsAsFactors = FALSE)
  }))
}

# Package joint Wald (p_pkg/df_pkg, includes the week-0 main effect) side by
# side with the interaction-only version (p_int/df_int).
omnibus_table <- function(res) {
  empty <- data.frame(trajectory = character(0), model = character(0),
                      treatment = character(0), df_pkg = numeric(0),
                      chisq_pkg = numeric(0), p_pkg = numeric(0),
                      df_int = numeric(0), chisq_int = numeric(0),
                      p_int = numeric(0), stringsAsFactors = FALSE)
  if (is.null(res) || !length(res$trajectories)) return(empty)
  rt <- cyclotraj::results_table(res)
  if (is.null(rt) || !nrow(rt)) return(empty)
  names(rt)[names(rt) == "df"] <- "df_pkg"
  names(rt)[names(rt) == "chisq"] <- "chisq_pkg"
  names(rt)[names(rt) == "p_value"] <- "p_pkg"
  int <- do.call(rbind, lapply(names(res$trajectories), function(tv) {
    tr <- res$trajectories[[tv]]
    rbind(cbind(trajectory = tv, model = "continuous",
                wald_interaction_only(tr$continuous)),
          cbind(trajectory = tv, model = "did", wald_interaction_only(tr$did)))
  }))
  names(int)[names(int) == "df"] <- "df_int"
  names(int)[names(int) == "chisq"] <- "chisq_int"
  names(int)[names(int) == "p_value"] <- "p_int"
  out <- merge(rt, int, by = c("trajectory", "model", "treatment"),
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
  out <- do.call(rbind, lapply(names(res$trajectories), function(tv)
    cbind(trajectory = tv, fix_diagnostics(res$trajectories[[tv]]$diagnostics))))
  rownames(out) <- NULL
  out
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
  out <- data.frame(
    arm = a2, versus = b2,
    pair = paste(arm_label(a2), "minus", arm_label(b2)),
    group = ifelse(vs_ref, "vs reference", "other pairs"),
    vs_reference = vs_ref,
    estimate = est, se = s$SE,
    or = exp(est), lo = exp(est - stats::qnorm(0.975) * s$SE),
    hi = exp(est + stats::qnorm(0.975) * s$SE),
    z = ifelse(swap, -1, 1) * s$z.ratio,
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
  res
}

# ---- one-row-per-trajectory summary ------------------------------------------
# Columns: trajectory, pattern, clones_total, clones_ref, then per non-reference
# arm <arm> (prefix): effect__<arm> (slope OR per week [95% CI]), p__<arm>
# (slope P under the rule), tag__<arm> (agreement tag), omni_pkg__<arm> and
# omni_int__<arm> (continuous / DiD omnibus P, package and interaction-only).
# Numeric companions (or__, lo__, hi__, pnum__) are kept for exports.
summary_table <- function(res, rule = "holm") {
  if (is.null(res) || !length(res$trajectories)) return(data.frame())
  ref <- levels(res$data$treatment)[1]
  arms <- setdiff(arm_display_order(levels(res$data$treatment), ref), ref)  # display order
  hdr <- fig3_headers(res)
  eff <- apply_rule(res$effects, rule)
  tags <- agreement_tags(res$effects, rule)
  om <- res$omnibus
  out <- data.frame(trajectory = hdr$trajectory, pattern = hdr$direction,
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
  attr(out, "unit") <- if (identical(analysis_structure(res), "subject")) "Series" else "Clones"
  out
}

# Display version: drops numeric companions, readable column names.
summary_display <- function(st) {
  if (!nrow(st)) return(st)
  arms <- attr(st, "arms"); ref <- attr(st, "ref")
  keep <- c("trajectory", "pattern", "clones_total", "clones_ref",
            unlist(lapply(arms, function(a) paste0(c("effect__", "p__", "tag__",
                                                     "omni_pkg__", "omni_int__"), a))))
  out <- st[, keep, drop = FALSE]
  out[is.na(out)] <- ""
  out
}
