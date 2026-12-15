# =============================================================================
# One-sentence alt text for every plot, generated from the same numbers the
# plot shows. Definitions only.
# =============================================================================

# Alt text of the Overview pipeline schematic (www/pipeline.svg).
PIPELINE_ALT <- paste(
  "Pipeline in four steps: each unit's frequency over time within subjects, by",
  "treatment group; two mixed models, one with time as a line and one with time by",
  "week; each group's effect against the reference with a 95% CI; fitted curves,",
  "effects and tables. Run separately for each trajectory.")

ALT_TYPES <- c("heatmap", "fit_cont", "fit_did", "emm", "forest", "did_week",
               "across", "figure3")

# "A", "A and B", "A, B and C".
and_list <- function(x) {
  x <- as.character(x)
  if (length(x) <= 1) return(paste(x, collapse = ""))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

rule_phrase <- function(rule) {
  if (identical(rule, "raw")) "at unadjusted P < 0.05" else "after Holm adjustment"
}

traj_name <- function(traj) if (identical(traj, "all")) "all data" else traj

# Dispatcher. `res` is an enriched analysis; `traj` a fitted trajectory name.
plot_alt_text <- function(type, res, traj = NULL, rule = "holm", model = "continuous",
                          test = "pkg", arm = NULL) {
  type <- match.arg(type, ALT_TYPES)
  if (is.null(res) || !length(res$trajectories)) return("Plot area: no fitted trajectories to show.")
  ref <- levels(res$data$treatment)[1]
  ref_lab <- arm_label(ref, ref)
  if (is.null(traj)) traj <- names(res$trajectories)[1]
  subject <- identical(analysis_structure(res), "subject")
  unit <- if (subject) "subject" else "unit"
  eff <- res$effects[res$effects$trajectory == traj, , drop = FALSE]
  gauss <- is_gaussian(res)
  sc <- res_scale(res)
  slope_q <- if (gauss) tolower(eff_label(sc, "slope")) else "odds ratio per week"
  did_q <- if (gauss) tolower(eff_label(sc, "did")) else "ratio of odds ratios"
  y_q <- if (gauss) "the modelled outcome" else sprintf("typical-%s frequency", unit)
  test_w <- if (gauss) "F" else "Wald"
  out <- switch(type,
    heatmap = {
      d <- heatmap_df(res, model, test, rule)
      n_sig <- if (is.null(d)) 0 else sum(d$sig)
      # Tiles show the primary 1-df test (heatmap_df in plots.R).
      sprintf(paste0("Heatmap of 1-df %s tests for each arm versus %s in %d trajector%s ",
                     "(%s model, %s); %d of %d tiles significant %s."),
              if (gauss) "t" else "Wald",
              ref_lab, length(res$trajectories), if (length(res$trajectories) == 1) "y" else "ies",
              if (model == "did") "difference-in-differences" else "continuous-time",
              if (model == "did") "smallest P over the arm's week terms" else "slope term",
              n_sig, if (is.null(d)) 0L else nrow(d),
              if (identical(rule, "raw")) rule_phrase(rule) else
                "after Holm adjustment within each model and trajectory")
    },
    fit_cont = , fit_did = {
      sprintf(paste0("Line chart of the %s fit for %s: %s over weeks in ",
                     "each arm with pointwise 95%% confidence bands over the observed %s series."),
              if (type == "fit_cont") "continuous-time" else "difference-in-differences",
              traj_name(traj), y_q, unit)
    },
    emm = {
      sprintf("Line chart of difference-in-differences marginal means for %s: %s by week for %s.",
              traj_name(traj), if (gauss) "the marginal mean outcome" else sprintf("typical-%s frequency", unit),
              and_list(arm_label(arm_display_order(levels(res$data$treatment), ref), ref)))
    },
    forest = {
      e <- apply_rule(eff, rule)
      s <- e$arm[e$model == "slope" & e$sig]
      nd <- sum(e$model == "did" & e$sig)
      sprintf("Forest plot of %s versus %s for %s; %s; %d of %d difference-in-differences week effects significant %s.",
              slope_q, ref_lab, traj_name(traj),
              if (length(s)) paste(and_list(arm_label(s)), "significant", rule_phrase(rule))
              else paste("no slope effect significant", rule_phrase(rule)),
              nd, sum(e$model == "did"), rule_phrase(rule))
    },
    did_week = {
      e <- apply_rule(eff, rule)
      e <- e[e$model == "did", , drop = FALSE]
      s <- e[e$sig, , drop = FALSE]
      sprintf("Chart of the %s by week versus %s for %s, one panel per arm; %s.",
              did_q, ref_lab, traj_name(traj),
              if (nrow(s)) paste0("significant ", rule_phrase(rule), ": ",
                                  and_list(sprintf("%s week %s", arm_label(s$arm), format(s$time))))
              else paste("no week significant", rule_phrase(rule)))
    },
    across = {
      if (is.null(arm)) arm <- arm_display_order(levels(res$data$treatment), ref)[2]
      d <- arm_across_df(res, arm, rule)
      n_sig <- if (is.null(d)) 0L else sum(d$sig)
      sprintf("Forest plot of the slope %s of %s versus %s in each trajectory; significant %s in %d of %d.",
              if (gauss) slope_q else "odds ratio per week", arm_label(arm), ref_lab, rule_phrase(rule), n_sig, if (is.null(d)) 0L else nrow(d))
    },
    figure3 = {
      tg <- agreement_tags(res$effects, rule)
      sprintf(paste0("Two-row figure across %d trajector%s: observed series with marginal means, ",
                     "then each arm versus %s as %s; %d arm and trajectory pairs ",
                     "differ %s in at least one model."),
              length(res$trajectories), if (length(res$trajectories) == 1) "y" else "ies",
              ref_lab, if (gauss) sub("^ratio", "ratios", sub("^difference", "differences", did_q))
                       else "ratios of odds ratios", sum(!is.na(tg$tag)), rule_phrase(rule))
    })
  gsub(DASH_CLASS, "-", out)
}
