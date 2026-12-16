# =============================================================================
# Small shared UI builders. Definitions only.
# =============================================================================

# Dismissible list of clusters that could not be fitted (NULL if none).
failed_notice <- function(res) {
  f <- res$failed
  if (is.null(f) || !nrow(f)) return(NULL)
  shiny::div(class = "alert alert-warning alert-dismissible fade show mb-2", role = "status",
    shiny::tags$b(fontawesome::fa("triangle-exclamation", a11y = "deco"),
                  sprintf(" %d %s could not be fitted and %s excluded:", nrow(f),
                          if (nrow(f) == 1) "cluster" else "clusters", if (nrow(f) == 1) "is" else "are")),
    shiny::tags$ul(class = "mb-0", lapply(seq_len(nrow(f)), function(i)
      shiny::tags$li(shiny::tags$b(cluster_label(f$trajectory[i])), ": ", f$reason[i]))),
    shiny::tags$button(type = "button", class = "btn-close", `data-bs-dismiss` = "alert",
                       `aria-label` = "Close"))
}

# Verdict chips for one cluster from agreement tags. `bad_models` names the
# models of the cluster that failed lme4's convergence checks ("continuous",
# "did"); `converged = FALSE` without it means every model. A chip whose tag
# rests on a non-converged model (tag_unconverged()) is drawn as an outline
# with a warning tooltip, so it does not read as a settled result; chips
# decided by a converged model stay solid.
# Each chip is a short plain-words phrase giving the direction relative to the
# reference, in the Across tab's words, e.g. "Drug A declines relative to
# Control (slope model only)" or "Combination rises relative to Control by
# week 6 (DiD model only)", with no good or bad judgment; `eff` (the
# cluster's effects_vs_ref() rows) supplies that week, the first one where
# the DiD effect is significant. When both models find a difference but in
# opposite directions (a transient spike on a falling slope), the chip says so.
# Returns list(text, icon, tip); the tooltip spells out both readings.
verdict_info <- function(arm, tag, direction, eff = NULL, rule = "holm", ref = NULL) {
  up <- !identical(direction, "down")
  # DiD: direction of the significant weeks, and the first such week
  d_up <- up; wk <- NA_real_
  if (tag %in% c("both", "DiD only") && !is.null(eff) && nrow(eff)) {
    e <- apply_rule(eff, rule)
    e <- e[e$arm == arm & e$model == "did" & e$sig & !is.na(e$time), , drop = FALSE]
    if (nrow(e)) {
      d_up <- sum(e$log_or) >= 0
      e <- e[(e$log_or > 0) == d_up, , drop = FALSE]
      if (nrow(e)) wk <- min(e$time)
    }
  }
  by_wk <- if (is.na(wk)) "" else paste(" by", tu()$pt, format(wk))
  # Worded relative to the reference arm, never as absolute motion: an arm that
  # "declines relative to" the reference may still rise (just more slowly than
  # the reference). The verbs match the Across tab ("rises relative to" /
  # "declines relative to").
  r <- if (is.null(ref)) "the reference" else arm_label(ref)
  verb <- function(u) if (u) "rises relative to" else "declines relative to"
  slope_txt <- function(u) sprintf("%s %s", verb(u), r)
  did_txt <- function(u) sprintf("%s %s%s", verb(u), r, by_wk)
  slope_s <- sprintf("over time it %s than %s.", if (up) "rises faster (or falls more slowly)"
                     else "falls faster (or rises more slowly)", r)
  did_s <- sprintf("since the reference %s it changed %s than %s.", tu()$pt,
                   if (d_up) "more upward (or less downward)" else "more downward (or less upward)", r)
  cap1 <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  slope_tip <- cap1(slope_s); did_tip <- cap1(did_s)
  a <- arm_label(arm)
  if (identical(tag, "DiD only"))
    return(list(text = sprintf("%s %s (DiD model only)", a, did_txt(d_up)),
                icon = if (d_up) "arrow-up" else "arrow-down", tip = did_tip))
  if (identical(tag, "both") && d_up != up)
    return(list(text = sprintf("%s %s (slope model) but %s (DiD model)", a, slope_txt(up), did_txt(d_up)),
                icon = "arrows-up-down",
                tip = paste("Slope model:", slope_s, "DiD model:", did_s,
                            "Opposite directions point to non-linear dynamics.")))
  list(text = sprintf("%s %s (%s)", a, slope_txt(up),
                      if (identical(tag, "both")) "both models" else "slope model only"),
       icon = if (up) "arrow-up" else "arrow-down", tip = slope_tip)
}
verdict_phrase <- function(arm, tag, direction, eff = NULL, rule = "holm")
  verdict_info(arm, tag, direction, eff, rule)$text

verdict_chips <- function(tags, ref, rule, converged = TRUE, bad_models = NULL, eff = NULL) {
  if (is.null(bad_models)) bad_models <- if (isTRUE(converged)) character(0) else c("continuous", "did")
  unconv <- length(bad_models) > 0
  conv_txt <- if (unconv) sprintf("; %s fit not converged",
                                  paste(model_words(bad_models, short = TRUE), collapse = " and ")) else ""
  # Palette over every arm (reference included) before filtering, so arms
  # without a fixed colour get the same hcl colour here as in the plots.
  all_arms <- unique(c(ref, as.character(tags$arm)))
  tags <- tags[!is.na(tags$tag), , drop = FALSE]
  rule_txt <- if (identical(rule, "raw")) "unadjusted" else "Holm"
  if (!nrow(tags)) return(shiny::span(class = "text-muted",
    fontawesome::fa(if (unconv) "triangle-exclamation" else "circle-check", a11y = "deco"),
    sprintf(" No arm differs from %s in either model (%s P < 0.05%s).",
            arm_label(ref), rule_txt, conv_txt)))
  tags <- order_by_arm(tags, "arm", ref)
  # White text needs 4.5:1, so arm colours that fall short (#009E73, #D95F02)
  # are darkened within the same hue (badge_fill).
  pal <- vapply(arm_palette(all_arms)[tags$arm], badge_fill, character(1))
  names(pal) <- tags$arm
  chips <- lapply(seq_len(nrow(tags)), function(i) {
    a <- tags$arm[i]
    bad <- tag_unconverged(tags$tag[i], bad_models)
    v <- verdict_info(a, tags$tag[i], tags$direction[i], eff, rule, ref)
    shiny::span(class = paste("badge rounded-pill me-1 mb-1 text-wrap text-start",
                              if (bad) "chip-unconverged"),
      style = if (bad)
        sprintf("background:transparent;color:var(--bs-body-color);border:2px dashed %s;font-size:0.85rem;", pal[[a]])
      else sprintf("background:%s;color:#fff;font-size:0.85rem;", pal[[a]]),
      title = if (bad) paste("Fit not converged: interpret with caution.", v$tip) else v$tip,
      fontawesome::fa(v$icon, fill = if (bad) "currentColor" else "#fff", a11y = "deco"), " ",
      v$text)
  })
  shiny::tagList(
    shiny::tags$b(sprintf("Differs from %s (", arm_label(ref)),
      if (identical(rule, "raw")) rule_txt else
        shiny::span(class = "th-tip", title = tu_sub(TIPS$holm), rule_txt, .noWS = "outside"),
      sprintf(" P < 0.05%s):", conv_txt),
      .noWS = c("after-begin", "before-end")),
    info_tip(TIPS$tags),
    shiny::br(), chips)
}

# Badge shown when any model of the cluster failed lme4's convergence checks
# (diagnostics `converged`, recomputed by fix_diagnostics()); the full note is
# in an info tooltip. NULL when every model converged.
convergence_badge <- function(dg) {
  if (is.null(dg) || !nrow(dg) || all(dg$converged %in% TRUE)) return(NULL)
  bad <- unique(as.character(dg$model[!(dg$converged %in% TRUE)]))
  what <- paste(c(continuous = "continuous-time", did = "difference-in-differences")[bad], collapse = " and ")
  shiny::span(class = "badge text-bg-warning text-wrap text-start convergence-badge",
              style = "font-size:0.8rem;font-weight:500;",
              fontawesome::fa("triangle-exclamation", a11y = "deco"),
              sprintf(" Not converged: %s fit (see Diagnostics)", what),
              info_tip(TIPS$convergence))
}

# One-line warning naming the fits that did not converge (NULL when every fit
# converged). `dagger = TRUE` starts it with the dagger the Summary table uses.
convergence_note_ui <- function(res, dagger = FALSE) {
  txt <- nonconverged_note(res)
  if (!nzchar(txt)) return(NULL)
  shiny::div(class = "small text-warning-emphasis mt-1 mb-1 convergence-note", role = "status",
    fontawesome::fa("triangle-exclamation", a11y = "deco"),
    sprintf(" %s%s. See Explore, Diagnostics.", if (dagger) "\u2020 " else "", txt),
    info_tip(TIPS$convergence))
}

# Warning badges of one cluster, side by side (NULL when there are none).
trajectory_badges <- function(dg) {
  b <- list(convergence_badge(dg), patient_re_badge(dg))
  b <- b[!vapply(b, is.null, logical(1))]
  if (!length(b)) return(NULL)
  shiny::div(class = "d-flex flex-wrap gap-1 mt-1", b)
}

# Note shown when any fit of the cluster has a near-zero patient variance:
# a neutral info badge (not a warning: with few subjects per arm this is
# expected), with the full note in an info tooltip. The subtle info classes
# follow the light/dark theme.
patient_re_badge <- function(dg) {
  if (is.null(dg) || !nrow(dg)) return(NULL)
  if (!any(dg$singular %in% TRUE | dg$patient_sd_zero %in% TRUE)) return(NULL)
  shiny::span(class = paste("badge bg-info-subtle text-info-emphasis border border-info-subtle",
                            "text-wrap text-start subject-variance-note"),
              style = "font-size:0.8rem;font-weight:500;",
              "Subject variance about 0, expected with few subjects per arm",
              info_tip(PATIENT_RE_NOTE))
}

# Info icon with a one-sentence tooltip; keyboard focusable, labelled for
# screen readers (the icon itself is decorative).
info_tip <- function(text, placement = "auto", id = NULL) {
  if (is.character(text)) text <- tu_sub(text)   # unit placeholders ({pt}, ...)
  bslib::tooltip(id = id,
    shiny::tags$span(class = "info-tip ms-1", tabindex = "0", role = "img",
                     `aria-label` = text, fontawesome::fa("circle-info", a11y = "deco")),
    text, placement = placement)
}

# Label text followed by an info icon (for input labels and tab titles).
label_tip <- function(label, text) shiny::tagList(label, info_tip(text))

# "How to read this" card, open by default (the panels are short).
how_to_read <- function(...) {
  bslib::accordion(open = TRUE, class = "how-to-read mb-2",
    bslib::accordion_panel("How to read this", icon = fontawesome::fa("book-open", a11y = "deco"),
                           value = "how", ...))
}

# Flex-wrap row for inline controls inside a card body (wraps at phone width).
controls_row <- function(...) {
  shiny::div(class = "d-flex flex-wrap align-items-center gap-3 mb-2 controls-row", ...)
}

TIPS <- list(
  time_unit = "The unit of the timepoint values (guessed from the column name). Labels only: nothing is rescaled, so day-coded time gives effects per day.",
  sig_rule = "Holm adjusts the P values of each model and cluster together, so that testing several arms and timepoints does not inflate false positives; Unadjusted uses raw P values.",
  omnibus = "Joint test of an arm's treatment-by-time terms versus the reference.",
  sensitivity = "Refits every model without the subject random intercept, to check whether conclusions depend on it.",
  structure = "Choose nested when many units are tracked within each subject, or one series per subject when each subject has a single measurement series.",
  ref_week = "The difference-in-differences (DiD) model measures change from this timepoint, so its effects read {pt} t versus this {pt}.",
  # Jargon, one sentence each (header tooltips and info icons).
  holm = "Holm-adjusted P: corrected for testing several arms (and {pts}) within the same model and cluster; this is the primary test.",
  tukey = "Tukey-adjusted P: corrected for comparing every pair of arms.",
  or_week = "Odds ratio per {unit}: how much faster the arm's odds change each {unit} than the reference arm's (1 = same rate).",
  ror = "Ratio of odds ratios: the arm's change in odds from the reference {pt}, divided by the reference arm's change (1 = same change).",
  joint_wald = "Joint (omnibus) Wald test: one test of all of an arm's treatment-by-time terms at once; secondary to the Holm-adjusted 1-df tests.",
  tags = "Which model finds a difference: slope = continuous-time model, DiD = difference-in-differences model, both = both models.",
  fits = "Model-based frequency of a typical unit over time in each arm, from both models, with 95% confidence bands.",
  # continuous outcomes (Explore swaps it in, fits_tip()): not a frequency
  fits_gauss = "Modeled outcome of a typical unit over time in each arm, on the model scale, from both models, with 95% confidence bands.",
  effects = "How much faster each arm changes than the reference arm, overall (slope) and at each timepoint (difference-in-differences).",
  tables = "Every numeric result for this cluster, with a CSV download of the table shown.",
  convergence = "lme4 flagged this fit in its convergence checks, so its estimates and P values may be unreliable.",
  diagnostics = "Convergence, random-effect sizes, warnings raised while fitting, and the design check for this cluster. Converged is recomputed: a 'boundary (singular) fit' message alone is not a convergence failure.",
  figure3 = "Row A: observed series and model means by arm. Row B: how much more each arm changed since the reference timepoint than the reference arm did (1, or 0 for differences, = the same change)."
)

# Tooltip of the Explore Fits tab for the analysis' family.
fits_tip <- function(gauss = FALSE) if (isTRUE(gauss)) TIPS$fits_gauss else TIPS$fits

about_panel <- function() {
  shiny::tagList(
    shiny::h4("About cyclotraj"),
    shiny::p(shiny::tags$b("cyclotraj"), "tests whether treatment arms differ in the",
      "longitudinal dynamics of tracked units. Its input is any long-format table with",
      "counts out of a sample total (or a continuous measurement), measured on units",
      "within subjects at repeated timepoints and compared across arms. The app calls",
      "each tracked item a unit, the individual who carries it a subject and each",
      "treatment group an arm:",
      "T-cell clones within patients during cancer immunotherapy",
      "(the motivating application) or mice within patient-derived xenograft models;",
      "flow cytometry proportions or",
      "other counts tracked over time fit the same framework. A cluster is a group of",
      "units that change in a similar way over time, for example from a clustering step.",
      "Each cluster is analyzed separately; without a cluster column, all units are",
      "analyzed together. The bundled example data are",
      "synthetic, with generic arm names."),
    shiny::h5("Models"),
    shiny::p("Within each cluster the app fits two binomial generalized linear mixed",
      "models with a logit link (or linear mixed models for continuous outcomes). The",
      "response is the count out of the sample total, so samples sequenced more deeply",
      "carry more weight. The reference arm and reference ", tu_span("pt"), " are set in the sidebar;",
      "after a settings change, press Refit."),
    shiny::p(shiny::tags$b("Random effects."), "With units nested in subjects, each model",
      "has random intercepts for unit and for subject; with one series per subject, only a",
      "subject intercept is fitted. A sidebar switch refits without the subject intercept",
      "as a sensitivity check."),
    shiny::p(shiny::tags$b("Continuous-time model:"), "time is numeric; the treatment by",
      "time interaction is each arm's odds ratio per ", tu_span("unit"), " relative to the reference arm."),
    shiny::p(shiny::tags$b("Difference-in-differences (DiD) model:"), "time is a factor; the",
      "treatment by timepoint interaction is how much more an arm changes from the",
      "reference ", tu_span("pt"), " to ", tu_span("pt"), " t than the reference arm does (a ratio of odds ratios)."),
    shiny::p(shiny::tags$b("Reading the two together."), "Agreement between the models",
      "indicates a steady trend; a difference found by only one model points to",
      "non-linear dynamics, such as a transient spike (difference-in-differences only)",
      "or a gradual drift that no single ", tu_span("pt"), " shows (slope only). The Summary table's",
      "Tag column (both, slope only, DiD only) and the Explore result labels record this."),
    shiny::h5("Inference"),
    shiny::p("Effects versus the reference arm are the interaction coefficients, with Wald",
      "z tests and unadjusted 95% confidence intervals. By default significance uses",
      "Holm adjustment within each model and cluster (on the example, 3 slope terms",
      "and 9 difference-in-differences terms per cluster).",
      "The sidebar can switch to unadjusted P values. Tables of all pairwise contrasts",
      "keep the Tukey adjustment from emmeans and say so in their headers."),
    shiny::p(shiny::tags$b("Joint Wald test (secondary)."), "The omnibus test asks whether an arm",
      "changes differently over time than the reference, using its treatment-by-time interaction terms",
      "(df 1 continuous, 3 difference-in-differences on the example). The Explore tables",
      "also give a level-and-shape version that adds the difference at the reference ",
      tu_span("pt"), " (df 2 and 4)."),
    shiny::p(shiny::tags$b("Fitted curves."), "Curves and marginal means describe a typical",
      "unit (random effects set to 0), with pointwise 95% confidence intervals."),
    shiny::h5("Continuous outcomes"),
    shiny::p("Choosing 'Continuous measurement (Gaussian)' as the outcome type (or the",
      "synthetic continuous example) fits the same two models as linear mixed models,",
      "fitted by REML with Satterthwaite degrees of freedom (t and F tests). On the log",
      "scale, effects are ratios of geometric means; without the transform they are",
      "differences. Optional uncorrelated random slopes for unit and subject and a",
      "subject-level random treatment-by-time term can be added in the sidebar. The",
      "Summary figure shows effects on the same scale; the percentage guard applies to",
      "counts only."),
    shiny::h5("Limitations"),
    shiny::p("Treatment is assigned per subject and there are few subjects per arm (3 to 7",
      "in the example). The subject variance is often estimated at or near 0 in such",
      "designs (see Explore, Diagnostics), so Wald inference on the treatment by time",
      "terms may be anti-conservative; a robust variance that accounts for correlation",
      "within subjects, or a small-sample correction, has",
      "not been applied. When clusters are formed by clustering the same data that",
      "are then tested, differences between arms can be overstated. Counts must be raw",
      "counts out of a total: percentages entered as counts misstate precision, and the",
      "app warns when the data look like percentages."),
    shiny::p(class = "text-muted small", "Built on lme4, emmeans and car. Part of the",
      "cyclotraj R package and reproducible analysis pipeline."))
}

# ---- plot sizing ---------------------------------------------------------------
# Plots sit in fillable bslib cards, where a plotOutput is a flex item and can be
# squeezed to a sliver. fixed_plot() opts out of filling (fill = FALSE) and gives
# the output an explicit pixel height. Heights that depend on the data (facet or
# row counts) are updated from the server with set_plot_height(), which sets the
# element height in the browser (www/plot_size.js); Shiny then re-renders the plot
# at the new size. renderPlot(height = ) is not used because bindCache() takes
# the plot size from the browser.
fixed_plot <- function(id, height = 440, ...) {
  shiny::div(class = "fixed-plot",
    shiny::plotOutput(id, height = sprintf("%dpx", as.integer(height)), fill = FALSE, ...))
}

set_plot_height <- function(session, id, px) {
  session$sendCustomMessage("cyclo-plot-height",
                            list(id = session$ns(id), px = as.integer(round(px))))
}

# facet_wrap() default layout: ncol = ceiling(sqrt(n)), so rows = ceiling(n / ncol).
facet_rows <- function(n) {
  n <- max(1L, as.integer(n))
  ceiling(n / ceiling(sqrt(n)))
}

# Fitted-curve panels (one facet per arm, half-width plot).
fit_plot_height <- function(n_arms) max(420, 120 + 230 * facet_rows(n_arms))

# Forest of effects, from the labels as drawn at `width_px` (forest_layout()):
# each panel's rows are spaced for its tallest label (30 px for one line, about
# 12 px more per extra line), plus the strip, subtitle and x-title lines.
forest_plot_height <- function(eff, ref = NULL, rule = "holm", ref_week = 0,
                               scale = "odds_ratio", width_px = NULL) {
  lay <- if (is.null(eff) || !nrow(eff)) NULL else
    tryCatch(forest_layout(eff, ref %|0|% "", rule, ref_week, scale, width_px),
             error = function(e) NULL)
  if (is.null(lay)) {
    n <- if (is.null(eff) || !nrow(eff)) 3 else max(table(eff$model))
    return(max(360, 150 + 30 * n))
  }
  e <- lay$e
  panel_px <- max(vapply(split(e$row, e$panel, drop = TRUE), function(r) {
    r <- unique(r)
    max(30, 12 + 12 * n_lines(r)) * (length(r) + 0.2)
  }, numeric(1)))
  max(360, round(105 + panel_px + 16 * n_lines(lay$subtitle) + 17 * n_lines(lay$x_lab) +
                   14 * n_lines(levels(e$panel))))
}

# One row per trajectory (heatmap, across-trajectories forest).
heatmap_plot_height <- function(n_traj) max(360, 140 + 50 * max(1, n_traj))
across_plot_height <- function(n_traj) max(360, 160 + 50 * max(1, n_traj))

# Size policy for bindCache() on renderPlot: render at the element's exact size.
# The default policy rounds both dimensions up to steps of 20%, and the browser
# then scales the image to the element width, so the plot overflowed or fell
# short of its box and its aspect ratio was off by up to 20%.
exact_plot_size <- function(dims) pmax(round(dims), 100)
