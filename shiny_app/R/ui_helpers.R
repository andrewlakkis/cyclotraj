# =============================================================================
# Small shared UI builders. Definitions only.
# =============================================================================

# Dismissible list of trajectories that could not be fitted (NULL if none).
failed_notice <- function(res) {
  f <- res$failed
  if (is.null(f) || !nrow(f)) return(NULL)
  shiny::div(class = "alert alert-warning alert-dismissible fade show mb-2", role = "status",
    shiny::tags$b(fontawesome::fa("triangle-exclamation", a11y = "deco"),
                  sprintf(" %d trajectory(ies) could not be fitted and are excluded:", nrow(f))),
    shiny::tags$ul(class = "mb-0", lapply(seq_len(nrow(f)), function(i)
      shiny::tags$li(shiny::tags$b(f$trajectory[i]), ": ", f$reason[i]))),
    shiny::tags$button(type = "button", class = "btn-close", `data-bs-dismiss` = "alert",
                       `aria-label` = "Close"))
}

# Verdict chips for one trajectory from agreement tags.
verdict_chips <- function(tags, ref, rule) {
  # Palette over every arm (reference included) before filtering, so arms
  # without a fixed colour get the same hcl colour here as in the plots.
  all_arms <- unique(c(ref, as.character(tags$arm)))
  tags <- tags[!is.na(tags$tag), , drop = FALSE]
  rule_txt <- if (identical(rule, "raw")) "unadjusted" else "Holm"
  if (!nrow(tags)) return(shiny::span(class = "text-muted",
    fontawesome::fa("circle-check", a11y = "deco"),
    sprintf(" No arm differs from %s in either model (%s P < 0.05).",
            arm_label(ref), rule_txt)))
  tags <- order_by_arm(tags, "arm", ref)
  # White text needs 4.5:1, so arm colours that fall short (#009E73, #D95F02)
  # are darkened within the same hue (badge_fill).
  pal <- vapply(arm_palette(all_arms)[tags$arm], badge_fill, character(1))
  names(pal) <- tags$arm
  chips <- lapply(seq_len(nrow(tags)), function(i) {
    a <- tags$arm[i]
    shiny::span(class = "badge rounded-pill me-1 mb-1",
      style = sprintf("background:%s;color:#fff;font-size:0.85rem;", pal[[a]]),
      arm_label(a), ": ", tags$tag[i], " ",
      fontawesome::fa(if (identical(tags$direction[i], "down")) "arrow-down" else "arrow-up",
                      fill = "#fff", a11y = "sem",
                      title = if (identical(tags$direction[i], "down")) "lower" else "higher"))
  })
  shiny::tagList(
    shiny::tags$b(sprintf("Differs from %s (%s P < 0.05):", arm_label(ref), rule_txt)),
    shiny::br(), chips)
}

# Badge shown when any fit of the trajectory has a near-zero patient variance:
# a short label, with the full note in an info tooltip.
patient_re_badge <- function(dg) {
  if (is.null(dg) || !nrow(dg)) return(NULL)
  if (!any(dg$singular %in% TRUE | dg$patient_sd_zero %in% TRUE)) return(NULL)
  shiny::span(class = "badge text-bg-warning text-wrap text-start",
              style = "font-size:0.8rem;font-weight:500;",
              fontawesome::fa("triangle-exclamation", a11y = "deco"),
              " Subject variance about 0 (see Diagnostics)", info_tip(PATIENT_RE_NOTE))
}

# Info icon with a one-sentence tooltip; keyboard focusable, labelled for
# screen readers (the icon itself is decorative).
info_tip <- function(text, placement = "auto") {
  bslib::tooltip(
    shiny::tags$span(class = "info-tip ms-1", tabindex = "0", role = "img",
                     `aria-label` = text, fontawesome::fa("circle-info", a11y = "deco")),
    text, placement = placement)
}

# Label text followed by an info icon (for input labels and tab titles).
label_tip <- function(label, text) shiny::tagList(label, info_tip(text))

# Collapsed "How to read this" card.
how_to_read <- function(...) {
  bslib::accordion(open = FALSE, class = "how-to-read mb-2",
    bslib::accordion_panel("How to read this", icon = fontawesome::fa("book-open", a11y = "deco"),
                           value = "how", ...))
}

# Flex-wrap row for inline controls inside a card body (wraps at phone width).
controls_row <- function(...) {
  shiny::div(class = "d-flex flex-wrap align-items-center gap-3 mb-2 controls-row", ...)
}

TIPS <- list(
  sig_rule = "Holm adjusts P values within each model and trajectory; Unadjusted uses raw P values.",
  omnibus = "Joint test of an arm's treatment-by-time terms versus the reference.",
  sensitivity = "Refits every model without the patient random intercept, to check whether conclusions depend on it.",
  structure = "Choose nested when many units (such as clones) are tracked within each subject, or one series per subject when each subject has a single measurement series.",
  ref_week = "The difference-in-differences model measures change from this timepoint, so its effects read week t versus this week.",
  fits = "Model-based frequency of a typical unit over time in each arm, from both models, with 95% confidence bands.",
  effects = "How much faster each arm changes than the reference arm, overall (slope) and at each week (difference-in-differences).",
  tables = "Every numeric result for this trajectory, with a CSV download of the table shown.",
  diagnostics = "Convergence, random-effect sizes, warnings raised while fitting, and the design check for this trajectory. Converged is recomputed: a 'boundary (singular) fit' message alone is not a convergence failure.",
  figure3 = "A two-row publication-style figure (fitted trajectories over a significance grid) rebuilt from the current fit."
)

about_panel <- function() {
  shiny::tagList(
    shiny::h4("About cyclotraj"),
    shiny::p(shiny::tags$b("cyclotraj"), "tests whether treatment groups differ in the",
      "longitudinal dynamics of tracked units. Its input is any long-format table with",
      "counts out of a sample total, measured on units within subjects at repeated",
      "timepoints and compared across groups. T-cell clones tracked in the blood of",
      "patients during cancer immunotherapy are the motivating application, not the",
      "scope: flow cytometry proportions or other counts tracked over time fit the",
      "same framework. The bundled example data are synthetic."),
    shiny::h5("Models"),
    shiny::p("Within each trajectory (or the whole dataset when there is no trajectory",
      "column) the app fits two binomial generalized linear mixed models with a logit",
      "link (or linear mixed models for continuous outcomes). The response is the count out of the sample total, so samples sequenced",
      "more deeply carry more weight."),
    shiny::p(shiny::tags$b("Random effects."), "With units nested in subjects, each model",
      "has random intercepts for unit and for subject; with one series per subject, only a",
      "subject intercept is fitted."),
    shiny::p(shiny::tags$b("Continuous-time model:"), "time is numeric; the treatment by",
      "time interaction is each arm's odds ratio per week relative to the reference arm."),
    shiny::p(shiny::tags$b("Difference-in-differences model:"), "time is a factor; the",
      "treatment by timepoint interaction is how much more an arm changes from the",
      "reference week to week t than the reference arm does (a ratio of odds ratios)."),
    shiny::p(shiny::tags$b("Reading the two together."), "Agreement between the models",
      "indicates a steady trend; a difference found by only one model points to",
      "non-linear dynamics, such as a transient spike (difference-in-differences only)",
      "or a gradual drift that no single week shows (slope only). The tags both, slope",
      "only and DiD only record this."),
    shiny::h5("Inference"),
    shiny::p("Effects versus the reference arm are the interaction coefficients, with Wald",
      "z tests and unadjusted 95% confidence intervals. By default significance uses",
      "Holm adjustment within each model and trajectory (on the example, 3 slope terms",
      "and 9 difference-in-differences terms per trajectory).",
      "The sidebar can switch to unadjusted P values. Tables of all pairwise contrasts",
      "keep the Tukey adjustment from emmeans and say so in their headers."),
    shiny::p(shiny::tags$b("Joint Wald test."), "The omnibus test asks whether an arm",
      "changes differently over time than the reference, using its treatment-by-time interaction terms",
      "(df 1 continuous, 3 difference-in-differences on the example). The Explore tables",
      "also give a level-and-shape version that adds the reference-week difference (df 2 and 4)."),
    shiny::p(shiny::tags$b("Fitted curves."), "Curves and marginal means describe a typical",
      "unit (random effects set to 0), with pointwise 95% confidence intervals."),
    shiny::h5("Continuous outcomes"),
    shiny::p("Choosing 'Continuous measurement (Gaussian)' as the outcome type (or the",
      "synthetic continuous example) fits the same two models as linear mixed models,",
      "fitted by REML with Satterthwaite degrees of freedom; on the log scale, effects are",
      "ratios of geometric means. Optional uncorrelated random slopes for unit and subject",
      "and a subject-level random treatment-by-time term can be added in the sidebar.",
      "The Summary figure and the percentage guard apply to counts only and are hidden."),
    shiny::h5("Limitations"),
    shiny::p("Treatment is assigned per subject and there are few subjects per arm (3 to 7",
      "in the example). The subject variance is often estimated at or near 0 in such",
      "designs (check the Diagnostics tab), so Wald inference on the treatment by time terms may be",
      "anti-conservative; a cluster-robust or small-sample correction has not been",
      "applied. Trajectories are formed by clustering the same data that are then",
      "tested, which can overstate differences between groups. Counts must be cell counts",
      "out of a total: percentages entered as counts misstate precision, and the app",
      "warns when the data look like percentages."),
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
