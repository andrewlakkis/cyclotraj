# =============================================================================
# Constants and small formatting helpers shared by every module.
# Definitions only: Shiny sources this file automatically (no side effects).
# =============================================================================

# Default column mapping (the bundled synthetic example in the cyclotraj package).
DEFAULT_COLS <- list(clone = "clone_id", patient = "patient_alias",
                     treatment = "treatment", timepoint = "timepoint",
                     count = "n", total = "n_tcells_tp", trajectory = "k")

# Raw treatment code -> display-order key and colour (Okabe-Ito). The codes
# are those of immune checkpoint blockade studies, plus the synthetic examples'
# generic arms (Control, Drug A, Drug B, Combination), which take the same four
# colours as the Overview pipeline diagram. Any other arm takes a colour from
# arm_palette(). `label` is a display name, but it is applied ONLY to the arms
# of the bundled example data (`example` = TRUE, see arm_label()); for every
# other code it is used only as the key of ARM_DISPLAY_ORDER. Uploaded arm
# names are therefore never rewritten: an uploaded "aPD1" is shown as "aPD1".
EXAMPLE_ARM_CODES <- c("Control", "Drug A", "Drug B", "Combination")
ARM_MAP <- data.frame(
  code   = c("aCTLA-4", "aPD1", "aPD-1 (naive)", "aPD-1 naive", "Combination",
             "Control", "Drug A", "Drug B"),
  label  = c("anti-CTLA-4", "anti-PD-1 (prior ipi)", "anti-PD-1 (naive)",
             "anti-PD-1 (naive)", "Combination", "Control", "Drug A", "Drug B"),
  colour = c("#4D4D4D", "#0072B2", "#009E73", "#009E73", "#D95F02",
             "#4D4D4D", "#009E73", "#0072B2"),
  stringsAsFactors = FALSE
)
ARM_MAP$example <- ARM_MAP$code %in% EXAMPLE_ARM_CODES

# Null/empty-default operator. Deliberately NOT named `%||%`, so base R's
# operator (R >= 4.4) is never shadowed.
`%|0|%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (is.character(a) && !nzchar(a[1])) ||
      (length(a) == 1 && is.na(a))) b else a
}

# Display label for raw arm codes. Arm names are shown exactly as they are in
# the data; the ARM_MAP display-name lookup applies only to the arms of the
# bundled example data (ARM_MAP$example), never to other (uploaded) arms. The
# reference level gets " (reference)" appended.
arm_label <- function(x, ref = NULL) {
  x <- as.character(x)
  i <- match(x, ARM_MAP$code[ARM_MAP$example])
  out <- ARM_MAP$label[ARM_MAP$example][i]
  out[is.na(i)] <- x[is.na(i)]
  if (!is.null(ref) && length(ref) == 1 && !is.na(ref)) {
    is_ref <- !is.na(x) & x == ref
    out[is_ref] <- paste0(out[is_ref], " (reference)")
  }
  out
}

# Key of a raw arm code in ARM_DISPLAY_ORDER: its ARM_MAP label (for every
# recognised code, example or not), else the raw value. Ordering only: this is
# never displayed.
arm_order_key <- function(x) {
  x <- as.character(x)
  out <- ARM_MAP$label[match(x, ARM_MAP$code)]
  out[is.na(out)] <- x[is.na(out)]
  out
}

# ---- arm display order ---------------------------------------------------------
# One fixed display order for legends, Summary figure rows, heatmap columns, tables
# and selectors: the reference arm first, then these labels in this order,
# then any other arm in natural order. Display only: the factor levels (and so
# the reference) used for fitting are never changed. The fixed order is keyed
# by arm_order_key(), so a recognised code keeps its place without being renamed.
ARM_DISPLAY_ORDER <- c("Combination", "anti-PD-1 (prior ipi)", "anti-PD-1 (naive)",
                       "anti-CTLA-4")

arm_display_order <- function(levels, ref = NULL) {
  levels <- unique(as.character(levels))
  levels <- levels[!is.na(levels)]
  if (!length(levels)) return(character(0))
  first <- if (!is.null(ref) && length(ref) == 1 && isTRUE(ref %in% levels)) ref else character(0)
  rest <- setdiff(levels, first)
  rank <- match(arm_order_key(rest), ARM_DISPLAY_ORDER)
  known <- rest[!is.na(rank)][order(rank[!is.na(rank)])]
  c(first, known, natural_order(rest[is.na(rank)]))
}

# Sort a data frame's rows by the display order of its arm column (stable, so
# the existing order within an arm, e.g. by model or week, is kept).
order_by_arm <- function(df, arm_col, ref = NULL, levels = NULL) {
  if (is.null(df) || !nrow(df)) return(df)
  a <- as.character(df[[arm_col]])
  ord <- arm_display_order(if (is.null(levels)) a else c(levels, a), ref)
  out <- df[order(match(a, ord)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Default reference arm for a set of raw arm values: a control arm (control,
# ctrl, placebo, vehicle, untreated), else aCTLA-4 or any anti-CTLA-4 synonym
# (both case-insensitive, ignoring spaces, hyphens, underscores and dots:
# aCTLA-4, anti-CTLA-4, CTLA4, ipi, ipilimumab), else the first arm in natural
# order.
CONTROL_SYNONYMS <- c("control", "ctrl", "placebo", "vehicle", "untreated")
CTLA4_SYNONYMS <- c("actla4", "antictla4", "ctla4", "ipi", "ipilimumab")
default_reference_arm <- function(v) {
  v <- unique(as.character(v)); v <- v[!is.na(v) & nzchar(v)]
  if (!length(v)) return(NULL)
  key <- gsub("[[:space:]_.-]", "", tolower(v))
  ctrl <- v[key %in% CONTROL_SYNONYMS]
  if (length(ctrl)) return(natural_order(ctrl)[1])
  if ("aCTLA-4" %in% v) return("aCTLA-4")
  hit <- v[key %in% CTLA4_SYNONYMS]
  if (length(hit)) return(natural_order(hit)[1])
  natural_order(v)[1]
}

# Colours keyed by raw code: the one place arm colours are assigned. Known
# codes take their ARM_MAP colour. Unknown arms take hcl.colors(n, "Dark 3"),
# assigned in natural order over the FULL arm set of the data, so an arm keeps
# its colour whichever arms a view shows, a trajectory contains or an export
# draws. That set is `all` when given; otherwise, inside the app, the arm
# levels of the current fit (set_arm_universe()); otherwise `levels` itself.
# Returns a palette named by `levels` only (the arms being drawn).
# dark = TRUE: the reference grey #4D4D4D has a contrast of only about 1.9:1
# against the dark background #1D1F21 (below the 3:1 minimum for graphics), so
# in dark mode only it is lightened to #9A9A9A (about 6:1). All other arm
# colours are identical in both modes.
arm_palette <- function(levels, dark = FALSE, all = NULL) {
  levels <- unique(as.character(levels))
  levels <- levels[!is.na(levels)]
  universe <- unique(c(as.character(all %|0|% session_arm_universe()), levels))
  out <- ARM_MAP$colour[match(levels, ARM_MAP$code)]
  miss <- is.na(out)
  if (any(miss)) {
    unk <- natural_order(universe[is.na(match(universe, ARM_MAP$code))])
    out[miss] <- grDevices::hcl.colors(length(unk), palette = "Dark 3")[match(levels[miss], unk)]
  }
  if (isTRUE(dark)) out[!is.na(out) & toupper(out) == "#4D4D4D"] <- DARK_REF_GREY
  stats::setNames(out, levels)
}

# Arm set of the current fit, read by arm_palette() when a caller does not pass
# `all` (per-trajectory plots see only the arms present in that trajectory).
# app.R registers a function returning the fitted data's treatment levels.
set_arm_universe <- function(session, levels_fn) {
  session$userData$cyclo_arm_levels <- levels_fn
  invisible(NULL)
}
session_arm_universe <- function() {
  s <- shiny::getDefaultReactiveDomain()
  f <- if (!is.null(s)) tryCatch(s$userData$cyclo_arm_levels, error = function(e) NULL)
  if (!is.function(f)) return(NULL)
  tryCatch(as.character(shiny::isolate(f())), error = function(e) NULL)
}

# ---- dark mode -----------------------------------------------------------------
DARK_BG <- "#1D1F21"        # bslib (Bootstrap 5) dark body background
DARK_PANEL <- "#26292C"     # slightly lighter sheet for tables
DARK_INK <- "#E6E8EA"       # light text on DARK_BG
DARK_GRID <- "#3A3F44"      # gridlines on DARK_BG
DARK_REF_GREY <- "#9A9A9A"  # reference arm colour in dark mode (see arm_palette)

# WCAG relative luminance and contrast ratio of two hex colours.
rel_luminance <- function(hex) {
  v <- grDevices::col2rgb(hex)[, 1] / 255
  v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  sum(c(0.2126, 0.7152, 0.0722) * v)
}
contrast_ratio <- function(a, b) {
  l <- sort(c(rel_luminance(a), rel_luminance(b)), decreasing = TRUE)
  (l[1] + 0.05) / (l[2] + 0.05)
}

# Named vector for selectInput: names are display labels, values are raw codes,
# in the arm display order.
arm_choices <- function(levels, ref = NULL) {
  levels <- arm_display_order(levels, ref)
  stats::setNames(levels, arm_label(levels, ref))
}

# Badge fill with white text at WCAG AA (4.5:1): the arm colour itself when it
# already passes, otherwise the same hue darkened just enough (#009E73 becomes
# about #008460, #D95F02 about #C15401), so chips stay recognisable.
badge_fill <- function(hex, min_ratio = 4.6) {
  rgb0 <- grDevices::col2rgb(hex)[, 1]
  for (s in seq(1, 0.2, by = -0.01)) {
    col <- grDevices::rgb(t(rgb0 * s), maxColorValue = 255)
    if (contrast_ratio(col, "#FFFFFF") >= min_ratio) return(col)
  }
  "#000000"
}

# A colour of the same hue readable as text on `bg` (at least `min_ratio`:1):
# darkened toward black on a light background, lightened toward white on a
# dark one. Unchanged when it already passes.
readable_col <- function(hex, bg = "#FFFFFF", min_ratio = 4.5) {
  if (contrast_ratio(hex, bg) >= min_ratio) return(hex)
  rgb0 <- grDevices::col2rgb(hex)[, 1]
  light_bg <- rel_luminance(bg) > 0.18
  for (s in seq(0.01, 1, by = 0.01)) {
    v <- if (light_bg) rgb0 * (1 - s) else rgb0 + (255 - rgb0) * s
    col <- grDevices::rgb(t(round(v)), maxColorValue = 255)
    if (contrast_ratio(col, bg) >= min_ratio) return(col)
  }
  if (light_bg) "#000000" else "#FFFFFF"
}

# Mixed numeric sort ("Cluster 2" before "Cluster 10").
natural_order <- function(x) {
  x <- unique(as.character(x))
  if (!length(x)) return(x)
  num <- suppressWarnings(as.numeric(regmatches(x, regexpr("[0-9]+(\\.[0-9]+)?", x))))
  key_num <- rep(NA_real_, length(x))
  has <- grepl("[0-9]", x)
  key_num[has] <- num
  prefix <- sub("[0-9].*$", "", x)
  x[order(prefix, key_num, x, na.last = TRUE)]
}

# P formatting as in the Summary figure: "< 0.001", otherwise 2 significant figures.
fmt_p <- function(p) {
  p <- suppressWarnings(as.numeric(p))
  out <- formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")
  out <- sub("\\.$", "", trimws(out))
  out[!is.na(p) & p < 0.001] <- "< 0.001"
  out[is.na(p)] <- "NA"
  out
}

# Odds ratios / ratios of odds ratios: 2 decimals (3 significant when tiny).
fmt_or <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  out <- ifelse(abs(x) < 0.1, formatC(signif(x, 2), format = "fg", digits = 2),
                formatC(x, format = "f", digits = 2))
  out[is.na(x)] <- "NA"
  trimws(out)
}

fmt_ci <- function(lo, hi) {
  ifelse(is.na(lo) | is.na(hi), "NA", paste0(fmt_or(lo), " to ", fmt_or(hi)))
}

# Significance rule metadata.
SIG_RULES <- c("Holm-adjusted" = "holm",
               "Unadjusted" = "raw")
rule_label <- function(rule) {
  if (identical(rule, "raw")) "unadjusted P < 0.05" else "Holm P < 0.05"
}
# Legend keys for significance (sentence case).
sig_legend <- function(rule) {
  if (identical(rule, "raw")) "Unadjusted P < 0.05" else "Holm P < 0.05"
}
NOT_SIG_LABEL <- "Not significant"

# Degrees of freedom of the omnibus tests in a fitted analysis, by model:
# c(continuous = , did = ), NA where they vary or are missing. test = "int"
# (interaction terms only) or "pkg" (also the reference-week difference).
omni_df <- function(res, test = "int") {
  om <- res$omnibus
  col <- if (identical(test, "int")) "df_int" else "df_pkg"
  one <- function(m) {
    if (is.null(om) || !nrow(om) || !col %in% names(om)) return(NA)
    v <- unique(stats::na.omit(om[[col]][om$model == m]))
    if (length(v) == 1) v else NA
  }
  c(continuous = one("continuous"), did = one("did"))
}
# "df: 1 continuous-time, 3 DiD" from the fitted tests (no nested parentheses
# when shown inside a parenthesis); generic text when unknown.
omni_df_text <- function(res, test = "int") {
  d <- omni_df(res, test)
  if (anyNA(d)) return(if (identical(test, "int"))
    sprintf("df: 1 continuous-time, one per post-reference %s DiD", tu()$pt)
    else sprintf("df: 2 continuous-time, one more than the post-reference %s DiD", tu()$pts))
  sprintf("df: %s continuous-time, %s DiD", d[["continuous"]], d[["did"]])
}

# Note shown wherever the cyclotraj joint Wald test appears; the df are read
# from the fitted analysis (they depend on the number of timepoints).
joint_wald_note <- function(res = NULL) paste0(
  "Joint Wald test of each arm's treatment-by-time terms (",
  omni_df_text(res, "int"), "); level and shape adds the reference-", tu()$pt, " difference.")

PATIENT_RE_NOTE <- paste(
  "Subject random effect estimated at about 0; with treatment assigned per",
  "subject, P values may be optimistic.")

FREQ_YLAB <- "Fitted frequency (%),\ntypical unit"
SUBJECT_FREQ_YLAB <- "Fitted frequency (%),\ntypical subject"

# Words for the tracked unit: units when they are nested in subjects (the UI
# says unit and subject throughout, whatever the data hold), subjects when each
# subject has one series (counts then say "subjects", never "series"). n = 1
# gives the singular.
unit_noun <- function(structure = "nested", n = 2) {
  subject <- identical(structure, "subject")
  if (subject) { if (n == 1) "subject" else "subjects" }
  else { if (n == 1) "unit" else "units" }
}

# ---- subject-level demo and data sources ------------------------------------
# Column mapping of the bundled synthetic subject-level demo.
SUBJECT_DEMO_COLS <- list(clone = NULL, patient = "patient", treatment = "treatment",
                          timepoint = "week", count = "marker_pos", total = "cells_total",
                          trajectory = NULL)
SUBJECT_DEMO_PATH <- file.path("data", "example_subject_level.csv")

DATA_SOURCES <- c("Example data (synthetic)" = "example",
                  "Subject-level demo (synthetic)" = "subject_demo",
                  "Synthetic continuous example" = "continuous_example",
                  "Upload file" = "upload")

# File-name safe text (no spaces or special characters).
safe_filename <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x)

HOLM_RULE_TEXT <- "Holm-adjusted within model and cluster"

# Display name of the single group fitted when there is no cluster column (the
# package labels it "all" internally).
ALL_UNITS_LABEL <- "All units"

# reactable's default page info reads "1\u201315 of 200 rows" (an en dash, set
# in its JavaScript); the app's text has no dashes, so every table gets
# "1 to 15 of 200 rows" (app.R sets this as the reactable.language option).
REACTABLE_PAGE_INFO <- "{rowStart} to {rowEnd} of {rows} rows"
app_reactable_lang <- function() reactable::reactableLang(pageInfo = REACTABLE_PAGE_INFO)
# Display names of cluster labels: "all" (no cluster column) reads "All units".
cluster_label <- function(x) {
  x <- as.character(x)
  x[x %in% "all"] <- ALL_UNITS_LABEL
  x
}

# Package messages shown in the app, in the app's words: the package calls a
# cluster a trajectory (its argument names keep that word).
app_wording <- function(msg) {
  msg <- gsub("after trajectory filtering; check `trajectory_exclude`",
              "after excluding cluster labels; check the excluded labels", msg, fixed = TRUE)
  msg <- gsub("trajectories", "clusters", msg, fixed = TRUE)
  msg <- gsub("trajectory", "cluster", msg, fixed = TRUE)
  msg <- gsub("Trajectories", "Clusters", msg, fixed = TRUE)
  gsub("Trajectory", "Cluster", msg, fixed = TRUE)
}

# "1 cluster", "6 clusters"; "All units" when the only group is "all" (no
# cluster column), given its `labels`.
n_trajectories <- function(n, labels = NULL) {
  if (identical(as.character(labels), "all")) return(ALL_UNITS_LABEL)
  sprintf("%d cluster%s", n, if (n == 1) "" else "s")
}
rule_text <- function(rule) if (identical(rule, "raw")) "unadjusted" else HOLM_RULE_TEXT

# ---- outcome family (binomial counts or a Gaussian continuous outcome) -------
# Column mapping of the synthetic continuous example bundled with cyclotraj
# (read_example_data("continuous")).
CONTINUOUS_EXAMPLE_COLS <- list(clone = "unit_id", patient = "subject_id",
                                treatment = "treatment", timepoint = "week",
                                outcome = "volume", trajectory = "cluster",
                                time_exact = NULL)

OUTCOME_TYPES <- c("Counts out of a total (binomial)" = "binomial",
                   "Continuous measurement (Gaussian)" = "gaussian")

TRANSFORM_CHOICES <- c("none" = "none", "log(y + offset)" = "log")

# Required mapped fields for each family. REQUIRED_FIELDS (above, in
# mod_data.R) is the binomial set.
REQUIRED_FIELDS_GAUSSIAN <- c("clone", "patient", "treatment", "timepoint", "outcome")

# Family and effect scale of an analysis (older objects, such as the
# precomputed example, carry neither and are binomial).
res_family <- function(res) res$family %|0|% "binomial"
res_scale <- function(res) res$scale %|0|% "odds_ratio"
is_gaussian <- function(res) identical(res_family(res), "gaussian")

# Labels on the active effect scale (cyclotraj::effect_label()), in the
# chosen time unit ("Odds ratio per week" becomes "Odds ratio per day").
eff_label <- function(scale, what = "slope")
  sub("per week", paste("per", tu()$unit),
      cyclotraj::effect_label(scale %|0|% "odds_ratio", what), fixed = TRUE)
null_of <- function(scale) cyclotraj::null_value(scale %|0|% "odds_ratio")
is_ratio_scale <- function(scale) !identical(scale, "difference")
# Short slope label for compact headers ("OR/wk", "OR/d", ...).
eff_short <- function(scale) paste0(switch(scale %|0|% "odds_ratio",
  odds_ratio = "OR", ratio = "Ratio", difference = "Diff"), "/", tu()$abbr)
# Standard error label and test statistic name for coefficient tables.
se_label <- function(scale) switch(scale %|0|% "odds_ratio",
  odds_ratio = "SE (log odds)", ratio = "SE (log scale)", difference = "SE")
stat_name <- function(family) if (identical(family, "gaussian")) "t" else "z"
omni_stat_label <- function(family) if (identical(family, "gaussian")) "F" else "Chi-square"
# Joint-test note for the active family.
joint_note <- function(family = "binomial", res = NULL) {
  if (!identical(family, "gaussian")) return(joint_wald_note(res))
  paste("Joint F test (Satterthwaite) of each arm's treatment-by-time terms;",
        sprintf("level and shape adds the reference-%s difference.", tu()$pt))
}

# Outcome name and transform recorded on a prepared data set.
outcome_info <- function(prepared) {
  tr <- attr(prepared, "cyclotraj_transform") %|0|% list(type = "none", offset = 0)
  list(name = attr(prepared, "cyclotraj_outcome") %|0|% "outcome",
       type = tr$type %|0|% "none", offset = tr$offset %|0|% 0)
}
# y-axis label of the model scale (Gaussian fits).
model_scale_label <- function(prepared) {
  oi <- outcome_info(prepared)
  if (identical(oi$type, "log")) sprintf("log(%s + %s)", oi$name, format(oi$offset))
  else oi$name
}
# Label of the marginal means (Gaussian fits): back-transformed when logged.
emm_scale_label <- function(prepared) {
  oi <- outcome_info(prepared)
  if (identical(oi$type, "log")) sprintf("Geometric mean of %s", oi$name)
  else sprintf("Mean of %s", oi$name)
}

GAUSSIAN_METHODS_TEXT <- paste(
  "Both models were fitted by restricted maximum likelihood, and their F and t tests used",
  "Satterthwaite denominator degrees of freedom; on the log scale, exponentiated effects are",
  "ratios of geometric means.")

# ---- time unit -----------------------------------------------------------------
# The unit of the timepoint column, chosen next to its mapping (mod_data.R) and
# guessed from the column name (guess_time_unit(), io.R). Labels only: time is
# never rescaled, so a model fitted on days reports effects per day. The bundled
# examples are in weeks.
TIME_UNIT_CHOICES <- c("Weeks" = "weeks", "Days" = "days", "Months" = "months",
                       "Generic time units" = "units")
DEFAULT_TIME_UNIT <- "weeks"
# Word forms of each unit. unit/units: a duration ("per day", "time units");
# abbr: the rate abbreviation ("OR/d"); pt/pts: a timepoint ("day 63", "days 0
# to 63", "reference day"); pt_abbr: a compact timepoint ("Peak day 63"); adv:
# how often a series is measured.
TIME_UNIT_FORMS <- list(
  weeks  = list(unit = "week", units = "weeks", abbr = "wk", pt = "week", pts = "weeks",
                pt_abbr = "wk", adv = "weekly"),
  days   = list(unit = "day", units = "days", abbr = "d", pt = "day", pts = "days",
                pt_abbr = "day", adv = "daily"),
  months = list(unit = "month", units = "months", abbr = "mo", pt = "month", pts = "months",
                pt_abbr = "month", adv = "monthly"),
  units  = list(unit = "time unit", units = "time units", abbr = "unit", pt = "time",
                pts = "times", pt_abbr = "time", adv = "at each time unit"))

# A valid unit code ("weeks" for anything else).
time_unit_code <- function(unit) {
  u <- as.character(unit %|0|% DEFAULT_TIME_UNIT)[1]
  if (u %in% names(TIME_UNIT_FORMS)) u else DEFAULT_TIME_UNIT
}

# The time unit labels are drawn in. Precedence: with_time_unit() (exports,
# tests), then the session's unit (app.R registers set_time_unit_source(), so a
# render reading it is invalidated when the unit changes), then weeks.
time_unit_current <- function() {
  o <- getOption("cyclotraj_app.time_unit")
  if (!is.null(o)) return(time_unit_code(o))
  s <- shiny::getDefaultReactiveDomain()
  f <- if (!is.null(s)) tryCatch(s$userData$cyclo_time_unit, error = function(e) NULL)
  if (is.function(f)) {
    u <- tryCatch(f(), error = function(e) NULL)
    if (!is.null(u)) return(time_unit_code(u))
  }
  DEFAULT_TIME_UNIT
}
set_time_unit_source <- function(session, unit_fn) {
  session$userData$cyclo_time_unit <- unit_fn
  invisible(NULL)
}
# Evaluate `expr` with labels in `unit` (restored afterwards).
with_time_unit <- function(unit, expr) {
  old <- options(cyclotraj_app.time_unit = time_unit_code(unit))
  on.exit(options(old), add = TRUE)
  force(expr)
}

# Word forms of a unit, plus capitalised versions (Unit, Units, Pt, Pts):
# tu()$pt is "week", tu()$Pt "Week", tu("days")$abbr "d".
tu <- function(unit = time_unit_current()) {
  f <- TIME_UNIT_FORMS[[time_unit_code(unit)]]
  cap <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  c(f, list(Unit = cap(f$unit), Units = cap(f$units), Pt = cap(f$pt), Pts = cap(f$pts),
            Pt_abbr = cap(f$pt_abbr), code = time_unit_code(unit)))
}

# Fill unit placeholders in text: {unit} {units} {abbr} {pt} {pts} {pt_abbr}
# {adv} and the capitalised {Unit} {Units} {Pt} {Pts} {Pt_abbr}.
# Text without a placeholder is returned as is, without reading the unit, so a
# renderUI holding an input (the column mapping) does not depend on the unit.
tu_sub <- function(x, unit = NULL) {
  if (is.null(x) || !length(x) || !any(grepl("{", x, fixed = TRUE))) return(x)
  f <- tu(unit %|0|% time_unit_current())
  for (k in setdiff(names(f), "code"))
    x <- gsub(paste0("{", k, "}"), f[[k]], x, fixed = TRUE)
  x
}

# A unit word in static UI text, updated in the browser when the unit changes
# (www/time_unit.js; app.R sends the forms). `form` is a name of tu().
tu_span <- function(form = "pt") {
  shiny::span(class = "tu-word", `data-tu` = form, tu(DEFAULT_TIME_UNIT)[[form]],
              .noWS = "outside")
}
