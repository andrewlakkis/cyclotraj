# =============================================================================
# reactable helpers. Every P column names its adjustment in the header.
# Definitions only.
# =============================================================================

# Table "sheet": light, or dark (matching bslib's dark body background).
cyclo_reactable_theme <- function(dark = FALSE) {
  if (isTRUE(dark)) return(reactable::reactableTheme(
    color = DARK_INK, backgroundColor = DARK_PANEL, borderColor = "#3A3F44",
    stripedColor = "#2C3034", highlightColor = "#33393E", cellPadding = "6px 9px",
    style = list(fontSize = "0.9rem"),
    headerStyle = list(background = "#2F3438", color = DARK_INK,
                       fontWeight = 700, borderColor = "#454B51"),
    searchInputStyle = list(color = DARK_INK, background = DARK_BG,
                            borderColor = "#454B51"),
    inputStyle = list(color = DARK_INK, background = DARK_BG),
    selectStyle = list(color = DARK_INK, background = DARK_BG),
    pageButtonStyle = list(color = DARK_INK),
    paginationStyle = list(color = DARK_INK),
    footerStyle = list(color = DARK_INK, fontWeight = 400, fontSize = "0.8rem",
                       borderColor = "#454B51")))
  reactable::reactableTheme(
    color = "#1c2b2b", backgroundColor = "#ffffff", borderColor = "#e6ebee",
    stripedColor = "#f6f8f9", highlightColor = "#eaf2f1", cellPadding = "6px 9px",
    style = list(fontSize = "0.9rem"),
    headerStyle = list(background = "#EEF3F5", color = "#12333a",
                       fontWeight = 700, borderColor = "#dbe4e8"),
    searchInputStyle = list(color = "#1c2b2b", background = "#fff",
                            borderColor = "#cdd8dc"),
    paginationStyle = list(color = "#1c2b2b"),
    footerStyle = list(color = "#1c2b2b", fontWeight = 400, fontSize = "0.8rem"))
}

# Significant P cells: one amber tint plus bold, the same in every table.
# Every other P cell keeps the table's own ink (full contrast in both modes).
# The tint is keyed in the column footer (p_sig_key).
SIG_TINT <- "#D9A44147"
p_sig_style <- function(dark = FALSE) list(fontWeight = 700, background = SIG_TINT)
p_is_sig <- function(p) { p <- suppressWarnings(as.numeric(p)); !is.na(p) & p < 0.05 }
# Style function for a P column whose significance comes from `p` (one value
# per row). A factory, so each column keeps its own vector: a closure built
# in a loop would otherwise see the loop's last value.
p_sig_style_fn <- function(p, dark = FALSE) {
  sig <- p_is_sig(p); sty <- p_sig_style(dark)
  function(value, index) if (isTRUE(sig[index])) sty else list()
}
# One-line key under a highlighted P column: tint swatch + "< 0.05".
p_sig_key <- function(dark = FALSE)
  htmltools::tags$span(class = "p-sig-key",
    title = "Shaded and bold: P < 0.05 in this column.",
    htmltools::tags$span(class = "p-sig-swatch", `aria-hidden` = "true",
      style = sprintf(paste("display:inline-block;width:0.85em;height:0.85em;margin-right:4px;",
                            "vertical-align:-1px;border-radius:2px;background:%s;"),
                      p_sig_style(dark)$background)),
    "< 0.05")

# Header shown with a one-sentence definition as its tooltip (title
# attribute; dotted underline, app.css .th-tip).
tip_header <- function(tip) function(value)
  htmltools::tags$span(title = tip, class = "th-tip", value)

# Definition tooltip of a P column header, by its adjustment (NULL for raw P).
p_head_tip <- function(header) {
  if (grepl("Holm", header, fixed = TRUE)) tu_sub(TIPS$holm)
  else if (grepl("Tukey", header, fixed = TRUE)) TIPS$tukey
  else NULL
}

# Column definition for a P value: formatted; bold and tinted when < 0.05,
# with the key in the footer. Adjusted P headers carry a definition tooltip.
# `est` (optional, one flag per row): rows FALSE print blank (not estimable).
p_coldef <- function(header, highlight = TRUE, dark = FALSE, est = NULL) {
  tip <- p_head_tip(header)
  reactable::colDef(
    name = header, align = "right", minWidth = 95,
    header = if (!is.null(tip)) tip_header(tip),
    cell = function(v, index) if (!is.null(est) && isFALSE(est[index])) "" else fmt_p(v),
    style = function(v) if (highlight && isTRUE(p_is_sig(v))) p_sig_style(dark) else list(),
    footer = if (highlight) p_sig_key(dark))
}

# `est` (optional, one flag per row): rows FALSE print `ne` (NE_TEXT in the
# estimate column, blank elsewhere) in place of the number.
num_coldef <- function(header, digits = 3, tip = NULL, est = NULL, ne = "") {
  reactable::colDef(name = header, align = "right",
                    header = if (!is.null(tip)) tip_header(tip),
                    cell = function(v, index) {
                      if (!is.null(est) && isFALSE(est[index])) ne
                      else if (is.na(v)) "NA" else formatC(v, format = "f", digits = digits)
                    })
}
# Hidden flag column of the tables below.
EST_COL <- reactable::colDef(show = FALSE)
# CI text, blank where not estimable.
fmt_ci_est <- function(lo, hi, est) ifelse(est, fmt_ci(lo, hi), "")

# Minimum column width (px) that fits the longest word of a header on one line
# (bold 0.9rem, about 8.4 px a character, plus the 9 px cell padding each
# side), so headers wrap only at spaces and never break inside a word or an
# identifier such as timepoint_num. `floor` keeps narrow headers usable;
# `max_lines` (optional) also widens long multi-word headers to wrap onto
# about that many lines at most.
header_min_width <- function(header, floor = 60, max_lines = NULL) {
  header <- as.character(header)
  words <- strsplit(header, "\\s+")[[1]]
  chars <- max(nchar(words), 0L)
  if (!is.null(max_lines)) chars <- max(chars, ceiling(nchar(header) / max_lines))
  max(floor, ceiling(8.4 * chars + 22))
}
# Header style that wraps only at spaces (pair with header_min_width()).
HEADER_NO_BREAK <- list(overflowWrap = "normal", wordBreak = "normal", hyphens = "none")

# Drop columns that carry no information (all infinite, e.g. asymptotic df = Inf).
drop_inf_cols <- function(df) {
  keep <- vapply(df, function(v) !(is.numeric(v) && length(v) && all(is.infinite(v))), logical(1))
  df[, keep, drop = FALSE]
}

app_reactable <- function(df, columns = list(), page = 12, dark = FALSE, ...) {
  df <- drop_inf_cols(as.data.frame(df))
  columns <- columns[names(columns) %in% names(df)]
  reactable::reactable(df, columns = columns, striped = TRUE, highlight = TRUE,
                       compact = TRUE, defaultPageSize = page,
                       searchable = nrow(df) > page, resizable = TRUE,
                       theme = cyclo_reactable_theme(dark), ...)
}

# ---- per-trajectory tables ---------------------------------------------------
# The display tables keep the column names Week / Weeks internally; their
# headers, and the CSV downloads (unit_colnames()), use the time unit's word.
unit_colnames <- function(df) {
  if (is.null(df) || !is.data.frame(df)) return(df)
  n <- names(df)
  n[n == "Week"] <- tu()$Pt; n[n == "Weeks"] <- tu()$Pts
  names(df) <- n
  df
}

# Display names follow one vocabulary: "Odds ratio per week" (in the chosen
# time unit, tu()), "Ratio of ORs",
# "95% CI", "P (raw)", "P (Holm)", "P (Tukey)", "SE (log odds)", "z".
CI_HEAD <- "95% CI"

wald_table_df <- function(om, tv, ref = NULL) {
  d <- om[om$trajectory == tv, , drop = FALSE]
  ord <- arm_display_order(d$treatment, ref)
  d <- d[order(d$model != "continuous", match(d$treatment, ord)), , drop = FALSE]
  lead <- data.frame(Model = ifelse(d$model == "did", "Difference-in-differences", "Continuous-time"),
                     Arm = arm_label(d$treatment), stringsAsFactors = FALSE)
  est <- row_estimable(d)
  # Gaussian fits: joint F tests with Satterthwaite denominator df.
  if ("F_int" %in% names(d))
    return(cbind(lead, F_int = d$F_int, df_int = d$df_int, den_df_int = d$den_df_int,
                 p_int = d$p_int, F_pkg = d$F_pkg, df_pkg = d$df_pkg,
                 den_df_pkg = d$den_df_pkg, p_pkg = d$p_pkg, estimable = est))
  cbind(lead, chisq_int = d$chisq_int, df_int = d$df_int, p_int = d$p_int,
        chisq_pkg = d$chisq_pkg, df_pkg = d$df_pkg, p_pkg = d$p_pkg, estimable = est)
}

wald_reactable <- function(df, dark = FALSE) {
  est <- row_estimable(df)
  if ("F_int" %in% names(df)) {
    return(app_reactable(df, dark = dark, columns = list(
      F_pkg = num_coldef("F", 2, est = est, ne = NE_TEXT),
      df_pkg = reactable::colDef(name = "df", align = "right", maxWidth = 70),
      den_df_pkg = num_coldef("Den. df", 1, est = est),
      p_pkg = p_coldef("P (raw)", dark = dark, est = est),
      F_int = num_coldef("F", 2, est = est, ne = NE_TEXT),
      df_int = reactable::colDef(name = "df", align = "right", maxWidth = 70),
      den_df_int = num_coldef("Den. df", 1, est = est),
      p_int = p_coldef("P (raw)", dark = dark, est = est), estimable = EST_COL),
      columnGroups = list(
        reactable::colGroup("Change over time only (joint F test, Satterthwaite; interaction terms)",
                            c("F_int", "df_int", "den_df_int", "p_int")),
        reactable::colGroup(sprintf("Level and shape (adds the reference-%s difference; sensitivity)", tu()$pt),
                            c("F_pkg", "df_pkg", "den_df_pkg", "p_pkg")))))
  }
  app_reactable(df, dark = dark, columns = list(
    chisq_pkg = num_coldef("Chi-square", 2, est = est, ne = NE_TEXT),
    df_pkg = reactable::colDef(name = "df", align = "right", maxWidth = 70),
    p_pkg = p_coldef("P (raw)", dark = dark, est = est),
    chisq_int = num_coldef("Chi-square", 2, est = est, ne = NE_TEXT),
    df_int = reactable::colDef(name = "df", align = "right", maxWidth = 70),
    p_int = p_coldef("P (raw)", dark = dark, est = est), estimable = EST_COL),
    columnGroups = list(
      reactable::colGroup("Change over time only (joint Wald; interaction terms)",
                          c("chisq_int", "df_int", "p_int"), header = tip_header(TIPS$joint_wald)),
      reactable::colGroup(sprintf("Level and shape (adds the reference-%s difference; sensitivity)", tu()$pt),
                          c("chisq_pkg", "df_pkg", "p_pkg"))))
}

slopes_table_df <- function(s, ref = NULL) {
  # Rows versus the reference first, then other pairs; arms in display order.
  if (nrow(s)) {
    ord <- arm_display_order(c(s$arm, s$versus), ref)
    s <- s[order(!s$vs_reference, match(s$arm, ord), match(s$versus, ord)), , drop = FALSE]
  }
  est <- row_estimable(s)
  data.frame(Comparison = s$pair, Group = s$group,
             or = s$or, ci = fmt_ci_est(s$lo, s$hi, est), se = s$se, z = s$z, p = s$p_tukey,
             estimable = est, stringsAsFactors = FALSE)
}

# The effect scale travels as attr(df, "scale") (odds ratios when absent).
slopes_reactable <- function(df, dark = FALSE) {
  scale <- attr(df, "scale") %|0|% "odds_ratio"
  est <- row_estimable(df)
  app_reactable(df, dark = dark, columns = list(
    Group = reactable::colDef(name = "Pairs", minWidth = 90),
    or = num_coldef(eff_label(scale, "slope"), 3, est = est, ne = NE_TEXT),
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef(se_label(scale), 3, est = est),
    z = num_coldef(stat_name(scale_family(scale)), 2, est = est),
    p = p_coldef("P (Tukey)", dark = dark, est = est), estimable = EST_COL))
}

# Family implied by an effect scale (odds ratios are binomial).
scale_family <- function(scale) if (identical(scale %|0|% "odds_ratio", "odds_ratio")) "binomial" else "gaussian"

# Slope effects versus the reference only (rows of the arm-vs-reference
# coefficients; P raw and Holm within the trajectory's slope family).
slopes_ref_table_df <- function(eff, ref = NULL) {
  e <- order_by_arm(eff[eff$model == "slope", , drop = FALSE], "arm", ref)
  est <- row_estimable(e)
  data.frame(Arm = arm_label(e$arm), or = e$or, ci = fmt_ci_est(e$lo, e$hi, est),
             se = e$se, z = e$log_or / e$se, p_raw = e$p_raw, p_holm = e$p_holm,
             estimable = est, stringsAsFactors = FALSE)
}

slopes_ref_reactable <- function(df, dark = FALSE, scale = "odds_ratio") {
  est <- row_estimable(df)
  or_def <- num_coldef(eff_label(scale, "slope"), 3,
                       tip = if (identical(scale %|0|% "odds_ratio", "odds_ratio")) tu_sub(TIPS$or_week),
                       est = est, ne = NE_TEXT)
  app_reactable(df, dark = dark, columns = list(
    or = or_def,
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef(se_label(scale), 3, est = est),
    z = num_coldef(stat_name(scale_family(scale)), 2, est = est),
    p_raw = p_coldef("P (raw)", dark = dark, est = est),
    p_holm = p_coldef("P (Holm)", dark = dark, est = est), estimable = EST_COL))
}

did_ref_table_df <- function(d, ref = NULL) {
  d <- order_by_arm(d, "arm", ref)
  est <- row_estimable(d)
  data.frame(Arm = arm_label(d$arm), Week = d$time, or = d$or,
             ci = fmt_ci_est(d$lo, d$hi, est), se = d$se, z = d$log_or / d$se,
             p_raw = d$p_raw, p_holm = d$p_holm,
             estimable = est, stringsAsFactors = FALSE)
}

did_ref_reactable <- function(df, dark = FALSE) {
  scale <- attr(df, "scale") %|0|% "odds_ratio"
  binom <- identical(scale %|0|% "odds_ratio", "odds_ratio")
  est <- row_estimable(df)
  or_def <- num_coldef(if (binom) "Ratio of ORs" else eff_label(scale, "did"), 3,
                       tip = if (binom) tu_sub(TIPS$ror), est = est, ne = NE_TEXT)
  app_reactable(df, dark = dark, columns = list(
    Week = reactable::colDef(name = tu()$Pt, align = "right", maxWidth = 80),
    or = or_def,
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef(se_label(scale), 3, est = est),
    z = num_coldef(stat_name(scale_family(scale)), 2, est = est),
    p_raw = p_coldef("P (raw)", dark = dark, est = est),
    p_holm = p_coldef("P (Holm)", dark = dark, est = est), estimable = EST_COL))
}

# All arm-versus-reference interaction terms of one trajectory (both models).
effects_table_df <- function(eff, ref = NULL, scale = "odds_ratio") {
  ord <- arm_display_order(eff$arm, ref)
  eff <- eff[order(eff$model != "slope", match(eff$arm, ord), eff$time), , drop = FALSE]
  did_q <- if (identical(scale %|0|% "odds_ratio", "odds_ratio")) "Ratio of ORs"
           else eff_label(scale, "did")
  data.frame(Model = ifelse(eff$model == "slope", "Continuous-time", "Difference-in-differences"),
             Arm = arm_label(eff$arm),
             Quantity = ifelse(eff$model == "slope", eff_label(scale, "slope"),
                               sprintf("%s, %s %s", did_q, tu()$pt, trimws(format(eff$time)))),
             or = eff$or, ci = fmt_ci_est(eff$lo, eff$hi, row_estimable(eff)),
             se = eff$se, z = eff$log_or / eff$se,
             p_raw = eff$p_raw, p_holm = eff$p_holm, estimable = row_estimable(eff),
             stringsAsFactors = FALSE)
}

effects_reactable <- function(df, dark = FALSE, scale = "odds_ratio") {
  est <- row_estimable(df)
  app_reactable(df, dark = dark, page = 15, columns = list(
    or = num_coldef("Estimate", 3, est = est, ne = NE_TEXT),
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef(se_label(scale), 3, est = est),
    z = num_coldef(stat_name(scale_family(scale)), 2, est = est),
    p_raw = p_coldef("P (raw)", dark = dark, est = est),
    p_holm = p_coldef("P (Holm)", dark = dark, est = est), estimable = EST_COL))
}

# The package's contrast-of-contrasts table with display labels.
# `est` (optional): estimable flag per row (did_contrast_estimable()); rows
# FALSE get NA numbers and print "not estimable".
did_all_table_df <- function(dc, lev, ref, est = NULL) {
  dc <- as.data.frame(dc)
  if (is.null(est) || length(est) != nrow(dc)) est <- rep(TRUE, nrow(dc))
  # Longest level first, each swapped for a control-character token before any
  # label is inserted, so a level contained in another (aPD1 in aPD1+aCTLA4)
  # never matches inside an earlier replacement.
  relabel <- function(x) {
    out <- as.character(x)
    ord <- lev[order(-nchar(lev))]
    tok <- vapply(seq_along(ord), function(i) paste0("\001", strrep("\003", i), "\002"), "")
    for (i in seq_along(ord)) for (pat in c(paste0("(", ord[i], ")"), ord[i]))
      out <- gsub(pat, tok[i], out, fixed = TRUE)
    out <- gsub(" - ", " minus ", out, fixed = TRUE)
    for (i in seq_along(ord)) out <- gsub(tok[i], arm_label(ord[i]), out, fixed = TRUE)
    out
  }
  tp <- gsub("timepoint_cat", paste0(tu()$pt, " "), as.character(dc$timepoints), fixed = TRUE)
  tp <- gsub(" - ", " minus ", tp, fixed = TRUE)
  stat <- if (!is.null(dc$z.ratio)) dc$z.ratio else dc$t.ratio
  na_if <- function(x) ifelse(est, x, NA_real_)
  data.frame(Arms = relabel(dc$treatments), Weeks = tp,
             estimate = na_if(dc$estimate), se = na_if(dc$SE), z = na_if(stat),
             p = na_if(dc$p.value), estimable = est, stringsAsFactors = FALSE)
}

did_all_reactable <- function(df, dark = FALSE, scale = "odds_ratio") {
  est_lab <- switch(scale %|0|% "odds_ratio", odds_ratio = "Estimate (log odds)",
                    ratio = "Estimate (log scale)", difference = "Estimate")
  df <- df[order(df$p), , drop = FALSE]
  est <- row_estimable(df)
  app_reactable(df, dark = dark, columns = list(
    Weeks = reactable::colDef(name = tu()$Pts),
    estimate = num_coldef(est_lab, 3, est = est, ne = NE_TEXT),
    se = num_coldef(se_label(scale), 3, est = est),
    z = num_coldef(stat_name(scale_family(scale)), 2, est = est),
    p = p_coldef("P (Tukey)", dark = dark, est = est), estimable = EST_COL))
}

# `est` (optional): estimable flag per row of `e` (emm_estimable()); rows FALSE
# (degenerate arm-by-week cells) get NA and print "not estimable".
emm_table_df <- function(e, ref, est = NULL) {
  e <- as.data.frame(e)
  e$estimable <- if (is.null(est) || length(est) != nrow(e)) TRUE else est
  for (col in intersect(c("prob", "asymp.LCL", "asymp.UCL", "response", "emmean",
                          "lower.CL", "upper.CL"), names(e)))
    e[[col]][!e$estimable] <- NA
  e <- order_by_arm(e, "treatment", ref)
  # Gaussian fits: means on the outcome scale (geometric means when logged).
  if (is.null(e$prob)) {
    m <- if (!is.null(e$response)) e$response else e$emmean
    return(data.frame(Arm = arm_label(e$treatment, ref),
                      Week = as.numeric(as.character(e$timepoint_cat)),
                      mean = m, lo = e$lower.CL, hi = e$upper.CL,
                      estimable = e$estimable, stringsAsFactors = FALSE))
  }
  data.frame(Arm = arm_label(e$treatment, ref),
             Week = as.numeric(as.character(e$timepoint_cat)),
             pct = 100 * e$prob, lo = 100 * e$asymp.LCL, hi = 100 * e$asymp.UCL,
             estimable = e$estimable, stringsAsFactors = FALSE)
}

emm_reactable <- function(df, unit = "unit", dark = FALSE, label = NULL) {
  est <- row_estimable(df)
  if ("mean" %in% names(df))
    return(app_reactable(df, dark = dark, columns = list(
      Week = reactable::colDef(name = tu()$Pt, align = "right"),
      mean = num_coldef(label %|0|% "Mean", 3, est = est, ne = NE_TEXT),
      lo = num_coldef("95% CI lower", 3, est = est),
      hi = num_coldef("95% CI upper", 3, est = est), estimable = EST_COL)))
  app_reactable(df, dark = dark, columns = list(
    Week = reactable::colDef(name = tu()$Pt, align = "right"),
    pct = num_coldef(sprintf("Fitted frequency (%%), typical %s", unit), 4, est = est, ne = NE_TEXT),
    lo = num_coldef("95% CI lower (%)", 4, est = est),
    hi = num_coldef("95% CI upper (%)", 4, est = est), estimable = EST_COL))
}

diag_table_df <- function(dg) {
  out <- data.frame(Model = ifelse(dg$model == "did", "Difference-in-differences", "Continuous-time"),
             Observations = dg$n_obs, Converged = dg$converged, Singular = dg$singular,
             sd_clone = dg$sd_clone, sd_patient = dg$sd_patient,
             Messages = dg$message, stringsAsFactors = FALSE)
  # Gaussian fits also report the residual SD and the random-effects formula
  # (placed before the messages).
  if (!is.null(dg$sd_residual)) {
    out$sd_residual <- dg$sd_residual
    # in words, not model code (re_words(), plots.R); with one series per
    # subject only the subject SD is set and clone_id is the subject
    out$re_formula <- re_words(dg$re_formula,
                               subject = all(is.na(dg$sd_clone)) && !all(is.na(dg$sd_patient)))
    out <- out[c(setdiff(names(out), "Messages"), "Messages")]
  }
  # sd_clone / sd_patient hold the unit / subject SD (NA = term not in the
  # model, see relabel_re_sds); a role absent from every fit gets no column.
  for (col in c("sd_clone", "sd_patient"))
    if (all(is.na(out[[col]]))) out[[col]] <- NULL
  out
}

diag_reactable <- function(df, dark = FALSE) {
  yn <- function(v) if (isTRUE(v)) "yes" else if (isFALSE(v)) "no" else "NA"
  gauss <- "sd_residual" %in% names(df)
  # Gaussian fits have three more columns: narrower minimum widths and short
  # headers keep the table close to its card (about 900 px); every header is
  # at least as wide as its longest word (header_min_width), so no header is
  # clipped or broken inside a word; long cells wrap at spaces.
  mw <- function(header, w) max(w, header_min_width(header))
  sd_coldef <- function(header) reactable::colDef(name = header, align = "right",
    minWidth = mw(header, if (gauss) 85 else 100),
    cell = function(v) if (is.na(v)) "not in model" else formatC(v, format = "f", digits = 4))
  obs_head <- if (gauss) "Obs." else "Observations"
  app_reactable(df, dark = dark, columns = list(
    Model = reactable::colDef(minWidth = if (gauss) 120 else 150),
    Observations = reactable::colDef(name = obs_head, align = "right",
                                     minWidth = mw(obs_head, if (gauss) 55 else 100)),
    Converged = reactable::colDef(cell = yn, minWidth = mw("Converged", if (gauss) 98 else 100)),
    Singular = reactable::colDef(cell = yn, minWidth = mw("Singular", if (gauss) 82 else 100)),
    sd_clone = sd_coldef(if (gauss) "SD unit intercept (model scale)" else "SD unit (log odds)"),
    sd_patient = sd_coldef(if (gauss) "SD subject intercept (model scale)" else "SD subject (log odds)"),
    sd_residual = reactable::colDef(name = "Residual SD", align = "right",
      minWidth = mw("Residual SD", 80),
      cell = function(v) if (is.na(v)) "NA" else formatC(v, format = "f", digits = 4)),
    re_formula = reactable::colDef(name = "Random effects", minWidth = 130),
    Messages = reactable::colDef(minWidth = if (gauss) 100 else 220)),
    defaultColDef = reactable::colDef(headerStyle = HEADER_NO_BREAK))
}

# Warnings under the diagnostics table. lme4 reports a singular fit as a
# message, not a warning, so it is named here from the Singular column.
singular_note <- function(dg) {
  s <- dg$singular %in% TRUE
  if (!any(s)) return(NULL)
  mods <- unique(ifelse(dg$model[s] == "did", "difference-in-differences", "continuous-time"))
  sprintf("Singular fit (boundary) in the %s model%s: a variance was estimated at 0.",
          paste(mods, collapse = " and "), if (length(mods) > 1) "s" else "")
}
fit_warnings_ui <- function(w, dg = NULL) {
  sing <- singular_note(dg)
  if (!length(w)) return(shiny::div(class = "small text-muted mt-2",
    if (is.null(sing)) "No warnings were raised while fitting this cluster."
    else paste(sing, "No other warnings.")))
  shiny::div(class = "small mt-2", if (!is.null(sing)) shiny::div(sing),
             shiny::tags$b("Warnings raised while fitting:"),
             shiny::tags$ul(lapply(w, shiny::tags$li)))
}

design_reactable <- function(dc, dark = FALSE) {
  err <- if (isTRUE(dark)) "#F28B82" else "#9b1c1c"
  warn <- if (isTRUE(dark)) "#F2C46D" else "#8a5a00"
  info <- if (isTRUE(dark)) "#B5BBC1" else "#555"
  lvl_style <- function(v) switch(v,
    error = list(color = err, fontWeight = 700),
    warning = list(color = warn, fontWeight = 600), list(color = info))
  if (!is.null(dc) && "scope" %in% names(dc)) dc$scope <- cluster_label(dc$scope)   # "all": All units
  app_reactable(dc, page = 15, dark = dark, columns = list(
    level = reactable::colDef(name = "Level", style = lvl_style, maxWidth = 100),
    scope = reactable::colDef(name = "Scope", maxWidth = 120),
    message = reactable::colDef(name = "Message", minWidth = 300)))
}
