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
    paginationStyle = list(color = DARK_INK)))
  reactable::reactableTheme(
    color = "#1c2b2b", backgroundColor = "#ffffff", borderColor = "#e6ebee",
    stripedColor = "#f6f8f9", highlightColor = "#eaf2f1", cellPadding = "6px 9px",
    style = list(fontSize = "0.9rem"),
    headerStyle = list(background = "#EEF3F5", color = "#12333a",
                       fontWeight = 700, borderColor = "#dbe4e8"),
    searchInputStyle = list(color = "#1c2b2b", background = "#fff",
                            borderColor = "#cdd8dc"),
    paginationStyle = list(color = "#1c2b2b"))
}

# Column definition for a P value: formatted, highlighted when < 0.05.
p_coldef <- function(header, highlight = TRUE, dark = FALSE) {
  muted <- if (isTRUE(dark)) "#9AA0A6" else "#777"
  reactable::colDef(
    name = header, align = "right", minWidth = 95,
    cell = function(v) fmt_p(v),
    style = function(v) {
      if (!highlight || is.na(v)) return(list())
      if (v < 0.001) list(background = "#16736B44", fontWeight = 600)
      else if (v < 0.05) list(background = "#D9A44144", fontWeight = 600)
      else list(color = muted)
    })
}

num_coldef <- function(header, digits = 3) {
  reactable::colDef(name = header, align = "right",
                    cell = function(v) if (is.na(v)) "NA" else formatC(v, format = "f", digits = digits))
}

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
# Display names follow one vocabulary: "Odds ratio per week", "Ratio of ORs",
# "95% CI", "P (raw)", "P (Holm)", "P (Tukey)", "SE (log odds)", "z".
CI_HEAD <- "95% CI"

wald_table_df <- function(om, tv, ref = NULL) {
  d <- om[om$trajectory == tv, , drop = FALSE]
  ord <- arm_display_order(d$treatment, ref)
  d <- d[order(d$model != "continuous", match(d$treatment, ord)), , drop = FALSE]
  data.frame(Model = ifelse(d$model == "did", "Difference-in-differences", "Continuous-time"),
             Arm = arm_label(d$treatment),
             chisq_int = d$chisq_int, df_int = d$df_int, p_int = d$p_int,
             chisq_pkg = d$chisq_pkg, df_pkg = d$df_pkg, p_pkg = d$p_pkg,
             stringsAsFactors = FALSE)
}

wald_reactable <- function(df, dark = FALSE) {
  app_reactable(df, dark = dark, columns = list(
    chisq_pkg = num_coldef("Chi-square", 2),
    df_pkg = reactable::colDef(name = "df", align = "right", maxWidth = 70),
    p_pkg = p_coldef("P (raw)", dark = dark),
    chisq_int = num_coldef("Chi-square", 2),
    df_int = reactable::colDef(name = "df", align = "right", maxWidth = 70),
    p_int = p_coldef("P (raw)", dark = dark)),
    columnGroups = list(
      reactable::colGroup("Package joint Wald (interaction terms; change over time)",
                          c("chisq_int", "df_int", "p_int")),
      reactable::colGroup("Including week 0 (level and shape; sensitivity)",
                          c("chisq_pkg", "df_pkg", "p_pkg"))))
}

slopes_table_df <- function(s, ref = NULL) {
  # Rows versus the reference first, then other pairs; arms in display order.
  if (nrow(s)) {
    ord <- arm_display_order(c(s$arm, s$versus), ref)
    s <- s[order(!s$vs_reference, match(s$arm, ord), match(s$versus, ord)), , drop = FALSE]
  }
  data.frame(Comparison = s$pair, Group = s$group,
             or = s$or, ci = fmt_ci(s$lo, s$hi), se = s$se, z = s$z, p = s$p_tukey,
             stringsAsFactors = FALSE)
}

slopes_reactable <- function(df, dark = FALSE) {
  app_reactable(df, dark = dark, columns = list(
    Group = reactable::colDef(name = "Group", minWidth = 90),
    or = num_coldef("Odds ratio per week", 3),
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef("SE (log odds)", 3),
    z = num_coldef("z", 2),
    p = p_coldef("P (Tukey)", dark = dark)))
}

# Slope effects versus the reference only (rows of the arm-vs-reference
# coefficients; P raw and Holm within the trajectory's slope family).
slopes_ref_table_df <- function(eff, ref = NULL) {
  e <- order_by_arm(eff[eff$model == "slope", , drop = FALSE], "arm", ref)
  data.frame(Arm = arm_label(e$arm), or = e$or, ci = fmt_ci(e$lo, e$hi),
             se = e$se, z = e$log_or / e$se, p_raw = e$p_raw, p_holm = e$p_holm,
             stringsAsFactors = FALSE)
}

slopes_ref_reactable <- function(df, dark = FALSE) {
  app_reactable(df, dark = dark, columns = list(
    or = num_coldef("Odds ratio per week", 3),
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef("SE (log odds)", 3), z = num_coldef("z", 2),
    p_raw = p_coldef("P (raw)", dark = dark),
    p_holm = p_coldef("P (Holm)", dark = dark)))
}

did_ref_table_df <- function(d, ref = NULL) {
  d <- order_by_arm(d, "arm", ref)
  data.frame(Arm = arm_label(d$arm), Week = d$time, or = d$or,
             ci = fmt_ci(d$lo, d$hi), se = d$se, z = d$log_or / d$se,
             p_raw = d$p_raw, p_holm = d$p_holm,
             stringsAsFactors = FALSE)
}

did_ref_reactable <- function(df, dark = FALSE) {
  app_reactable(df, dark = dark, columns = list(
    Week = reactable::colDef(name = "Week", align = "right", maxWidth = 80),
    or = num_coldef("Ratio of ORs", 3),
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef("SE (log odds)", 3), z = num_coldef("z", 2),
    p_raw = p_coldef("P (raw)", dark = dark),
    p_holm = p_coldef("P (Holm)", dark = dark)))
}

# All arm-versus-reference interaction terms of one trajectory (both models).
effects_table_df <- function(eff, ref = NULL) {
  ord <- arm_display_order(eff$arm, ref)
  eff <- eff[order(eff$model != "slope", match(eff$arm, ord), eff$time), , drop = FALSE]
  data.frame(Model = ifelse(eff$model == "slope", "Continuous-time", "Difference-in-differences"),
             Arm = arm_label(eff$arm),
             Quantity = ifelse(eff$model == "slope", "Odds ratio per week",
                               sprintf("Ratio of ORs, week %s", format(eff$time))),
             or = eff$or, ci = fmt_ci(eff$lo, eff$hi), se = eff$se, z = eff$log_or / eff$se,
             p_raw = eff$p_raw, p_holm = eff$p_holm, stringsAsFactors = FALSE)
}

effects_reactable <- function(df, dark = FALSE) {
  app_reactable(df, dark = dark, page = 15, columns = list(
    or = num_coldef("Estimate", 3),
    ci = reactable::colDef(name = CI_HEAD, align = "right"),
    se = num_coldef("SE (log odds)", 3), z = num_coldef("z", 2),
    p_raw = p_coldef("P (raw)", dark = dark),
    p_holm = p_coldef("P (Holm)", dark = dark)))
}

# The package's contrast-of-contrasts table with display labels.
did_all_table_df <- function(dc, lev, ref) {
  dc <- as.data.frame(dc)
  relabel <- function(x) {
    out <- as.character(x)
    for (l in lev[order(-nchar(lev))]) {
      for (pat in c(paste0("(", l, ")"), l)) {
        out <- gsub(pat, paste0("{", arm_label(l), "}"), out, fixed = TRUE)
      }
    }
    out <- gsub("\\{([^}]*)\\}", "\\1", out)
    gsub(" - ", " minus ", out, fixed = TRUE)
  }
  tp <- gsub("timepoint_cat", "week ", as.character(dc$timepoints), fixed = TRUE)
  tp <- gsub(" - ", " minus ", tp, fixed = TRUE)
  data.frame(Arms = relabel(dc$treatments), Weeks = tp,
             estimate = dc$estimate, se = dc$SE, z = dc$z.ratio, p = dc$p.value,
             stringsAsFactors = FALSE)
}

did_all_reactable <- function(df, dark = FALSE) {
  app_reactable(df[order(df$p), , drop = FALSE], dark = dark, columns = list(
    estimate = num_coldef("Estimate (log odds)", 3),
    se = num_coldef("SE (log odds)", 3), z = num_coldef("z", 2),
    p = p_coldef("P (Tukey)", dark = dark)))
}

emm_table_df <- function(e, ref) {
  e <- order_by_arm(as.data.frame(e), "treatment", ref)
  data.frame(Arm = arm_label(e$treatment, ref),
             Week = as.numeric(as.character(e$timepoint_cat)),
             pct = 100 * e$prob, lo = 100 * e$asymp.LCL, hi = 100 * e$asymp.UCL,
             stringsAsFactors = FALSE)
}

emm_reactable <- function(df, unit = "clone", dark = FALSE) {
  app_reactable(df, dark = dark, columns = list(
    Week = reactable::colDef(align = "right"),
    pct = num_coldef(sprintf("Typical-%s frequency (%%)", unit), 4),
    lo = num_coldef("95% CI lower (%)", 4),
    hi = num_coldef("95% CI upper (%)", 4)))
}

diag_table_df <- function(dg) {
  data.frame(Model = ifelse(dg$model == "did", "Difference-in-differences", "Continuous-time"),
             Observations = dg$n_obs, Converged = dg$converged, Singular = dg$singular,
             sd_clone = dg$sd_clone, sd_patient = dg$sd_patient,
             Messages = dg$message, stringsAsFactors = FALSE)
}

diag_reactable <- function(df, dark = FALSE) {
  yn <- function(v) if (isTRUE(v)) "yes" else if (isFALSE(v)) "no" else "NA"
  app_reactable(df, dark = dark, columns = list(
    Converged = reactable::colDef(cell = yn),
    Singular = reactable::colDef(cell = yn),
    sd_clone = num_coldef("SD unit (log odds)", 4),
    sd_patient = num_coldef("SD subject (log odds)", 4),
    Messages = reactable::colDef(minWidth = 220)))
}

design_reactable <- function(dc, dark = FALSE) {
  err <- if (isTRUE(dark)) "#F28B82" else "#9b1c1c"
  warn <- if (isTRUE(dark)) "#F2C46D" else "#8a5a00"
  info <- if (isTRUE(dark)) "#B5BBC1" else "#555"
  lvl_style <- function(v) switch(v,
    error = list(color = err, fontWeight = 700),
    warning = list(color = warn, fontWeight = 600), list(color = info))
  app_reactable(dc, page = 15, dark = dark, columns = list(
    level = reactable::colDef(name = "Level", style = lvl_style, maxWidth = 100),
    scope = reactable::colDef(name = "Scope", maxWidth = 120),
    message = reactable::colDef(name = "Message", minWidth = 300)))
}
