# =============================================================================
# ggplot builders. Every arm label/colour goes through arm_label/arm_palette.
# Every builder takes `dark` (FALSE for downloads and exports, which are
# always light). Definitions only.
# =============================================================================

.ink <- "#1c2b2b"
.grey <- "#7F7F7F"
.teal <- "#16736B"
GLYPH_UP <- "▲"
GLYPH_DOWN <- "▼"

# Text colour, muted text colour and neutral line colour for each mode.
ink_col <- function(dark = FALSE) if (isTRUE(dark)) DARK_INK else .ink
muted_col <- function(dark = FALSE) if (isTRUE(dark)) "#B5BBC1" else "grey30"
line_col <- function(dark = FALSE) if (isTRUE(dark)) "#8C949C" else .grey
obs_col <- function(dark = FALSE) if (isTRUE(dark)) "#5A6066" else "grey80"
bg_col <- function(dark = FALSE) if (isTRUE(dark)) DARK_BG else "white"

# Plot and panel backgrounds match the page: white in light mode, bslib's dark
# body background (#1D1F21) in dark mode, with light text and gridlines.
theme_cyclo <- function(base = 13, dark = FALSE) {
  dark <- isTRUE(dark)
  th <- ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = muted_col(dark)),
      plot.caption = ggplot2::element_text(colour = muted_col(dark)),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      plot.background = ggplot2::element_rect(fill = bg_col(dark), colour = NA),
      panel.background = ggplot2::element_rect(fill = bg_col(dark), colour = NA))
  if (dark) th <- th + ggplot2::theme(
    text = ggplot2::element_text(colour = DARK_INK),
    axis.text = ggplot2::element_text(colour = "#C9CED3"),
    strip.text = ggplot2::element_text(colour = DARK_INK, face = "bold"),
    panel.grid.major = ggplot2::element_line(colour = DARK_GRID),
    legend.background = ggplot2::element_rect(fill = DARK_BG, colour = NA),
    legend.key = ggplot2::element_rect(fill = DARK_BG, colour = NA))
  th
}

empty_plot <- function(msg, dark = FALSE) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = msg, colour = muted_col(dark)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = bg_col(dark), colour = NA))
}

# Log-scale y helpers for frequencies (%). Zeros are drawn at a floor (half the
# decade below the smallest positive value), as in the Summary figure.
log_floor <- function(x) {
  pos <- x[is.finite(x) & x > 0]
  if (length(pos)) 10^floor(log10(min(pos))) / 2 else 0.01
}
scale_y_freq <- function(log_y = FALSE) {
  if (!isTRUE(log_y)) return(NULL)
  ggplot2::scale_y_log10(labels = function(x) format(x, drop0trailing = TRUE,
                                                     scientific = FALSE, trim = TRUE))
}

# ---- Overview heatmap: omnibus test per trajectory x arm ---------------------
# test = "int" (cyclotraj joint Wald, interaction terms only) or "pkg"
# (also includes the week-0 difference). Significance outline follows the rule: Holm across the
# arms within each trajectory x model, or unadjusted.
heatmap_df <- function(res, model = "continuous", test = "int", rule = "holm") {
  om <- res$omnibus
  if (is.null(om) || !nrow(om)) return(NULL)
  om <- om[om$model == model, , drop = FALSE]
  if (!nrow(om)) return(NULL)
  om$p <- if (test == "int") om$p_int else om$p_pkg
  om$df <- if (test == "int") om$df_int else om$df_pkg
  om$p_adj <- stats::ave(om$p, om$trajectory, FUN = function(p)
    stats::p.adjust(p, method = "holm"))
  om$sig <- !is.na(om$p) & (if (rule == "raw") om$p else om$p_adj) < 0.05
  eff <- res$effects
  sl <- eff[eff$model == "slope", c("trajectory", "arm", "or", "log_or")]
  key <- match(paste(om$trajectory, om$treatment), paste(sl$trajectory, sl$arm))
  om$slope_or <- sl$or[key]
  # Arrow: sign(effect - null). On the model scale that is the sign of the
  # estimate, for odds ratios, ratios and differences alike.
  sl_est <- sl$log_or[key]
  om$glyph <- ifelse(is.na(sl_est), "", ifelse(sl_est >= 0, GLYPH_UP, GLYPH_DOWN))
  om$neglogp <- -log10(pmax(om$p, 1e-16))
  arms <- arm_display_order(levels(res$data$treatment), levels(res$data$treatment)[1])[-1]
  om$arm_lab <- factor(arm_label(om$treatment),
                       levels = unique(arm_label(arms)))
  om$trajectory <- factor(om$trajectory, levels = rev(natural_order(om$trajectory)))
  om$lab <- sprintf("%s P %s\ndf %s%s", om$glyph,
                    ifelse(fmt_p(om$p) == "< 0.001", "< 0.001", paste("=", fmt_p(om$p))),
                    ifelse(is.na(om$df), "NA", om$df),
                    ifelse(om$sig, " *", ""))
  om
}

# Map a plotOutput click (x, y in data coordinates of the discrete axes) to the
# tile's trajectory and arm. NULL when the click falls outside every tile.
heatmap_tile_at <- function(d, x, y) {
  if (is.null(d) || is.null(x) || is.null(y)) return(NULL)
  xi <- round(as.numeric(x)); yi <- round(as.numeric(y))
  tl <- levels(d$trajectory); al <- levels(d$arm_lab)
  if (!is.finite(xi) || !is.finite(yi) || yi < 1 || yi > length(tl) ||
      xi < 1 || xi > length(al)) return(NULL)
  list(trajectory = tl[yi], arm_label = al[xi])
}

plot_omnibus_heatmap <- function(res, model = "continuous", test = "int",
                                 rule = "holm", dark = FALSE) {
  d <- heatmap_df(res, model, test, rule)
  if (is.null(d)) return(empty_plot("No fitted trajectories to show.", dark))
  ref <- levels(res$data$treatment)[1]
  gauss <- is_gaussian(res)
  test_txt <- if (gauss) {
    if (test == "int") "cyclotraj joint F test (Satterthwaite; interaction terms)"
    else "Joint F test including the week-0 difference (level and shape; sensitivity)"
  } else if (test == "int")
    "cyclotraj joint Wald test (interaction terms; df 1 continuous / 3 DiD)"
  else "Joint Wald test including the week-0 difference (df 2 continuous / 4 DiD; sensitivity)"
  dir_txt <- if (gauss) sprintf("direction of the slope effect (%s) vs reference",
                                tolower(eff_label(res_scale(res), "slope")))
             else "direction of the slope odds ratio vs reference"
  model_txt <- if (model == "did") "Difference-in-differences model" else "Continuous-time model"
  sig_txt <- if (rule == "raw") "unadjusted P < 0.05" else
    "Holm P < 0.05 across arms within trajectory"
  lo <- if (dark) "#25302F" else "#EAF2F1"
  hi <- if (dark) "#5CC8BA" else .teal
  strong_txt <- if (dark) "#0E1414" else "white"
  weak_txt <- ink_col(dark)
  ggplot2::ggplot(d, ggplot2::aes(.data$arm_lab, .data$trajectory, fill = .data$neglogp)) +
    ggplot2::geom_tile(colour = bg_col(dark), linewidth = 1.1) +
    ggplot2::geom_tile(data = d[d$sig, , drop = FALSE], fill = NA,
                       colour = ink_col(dark), linewidth = 0.9, width = 0.94, height = 0.9) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lab), size = 3.2, lineheight = 0.95,
                       colour = ifelse(d$neglogp > 3, strong_txt, weak_txt)) +
    ggplot2::scale_fill_gradient(low = lo, high = hi, limits = c(0, NA),
                                 name = "stronger evidence\n(-log10 P)") +
    ggplot2::labs(x = sprintf("Arm versus %s", arm_label(ref, ref)), y = NULL,
                  title = model_txt, subtitle = test_txt,
                  caption = sprintf(paste0(
                    "%s / %s: %s. ",
                    "Outlined, *: %s.\nPrinted P values are unadjusted. Click a tile to open that trajectory."),
                    GLYPH_UP, GLYPH_DOWN, dir_txt, sig_txt)) +
    theme_cyclo(12, dark) +
    ggplot2::theme(legend.position = "right",
                   plot.caption = ggplot2::element_text(hjust = 0, colour = muted_col(dark)),
                   axis.text.x = ggplot2::element_text(angle = 15, hjust = 1))
}

# ---- Fitted trajectories -----------------------------------------------------
# Built from cyclotraj::predict_with_ci (via cyclotraj::plot_trajectory, whose
# layer data are reused). Bands and lines are coloured by arm; the model is
# distinguished by the panel title and the line type (solid = continuous-time,
# dashed with points = difference-in-differences). `color` is kept for
# backward compatibility and ignored. Layer order: 1 observed series,
# 2 band, 3 fitted line, 4 fitted points (DiD only).
plot_fit <- function(sub_data, model_obj, title, color = NULL, ylab = FREQ_YLAB,
                     log_y = FALSE, dark = FALSE) {
  ref <- levels(sub_data$treatment)[1]
  gauss <- identical(attr(model_obj, "cyclotraj_family"), "gaussian")
  # Reference week other than 0: timepoint_num is shifted. predict_with_ci()
  # builds its grid from the timepoint_cat labels, so give it labels on the
  # model's own time scale and shift the x positions back afterwards.
  rw <- ref_week_of(sub_data); if (is.na(rw)) rw <- 0
  is_cont <- identical(attr(model_obj, "cyclotraj_time"), "timepoint_num")
  pd <- sub_data
  back <- 0
  if (rw != 0) {
    if (is_cont) {
      pd$timepoint_cat <- factor(pd$timepoint_num, levels = sort(unique(pd$timepoint_num)))
      back <- rw
    } else pd$timepoint_num <- pd$timepoint_num + rw
  }
  p0 <- cyclotraj::plot_trajectory(pd, model_obj)
  obs <- as.data.frame(p0$layers[[1]]$data)
  pred <- as.data.frame(p0$layers[[2]]$data)
  obs$timepoint_num <- obs$timepoint_num + back
  pred$timepoint_num <- pred$timepoint_num + back

  sd <- droplevels(as.data.frame(sub_data))
  ncl <- tapply(as.character(sd$clone_id), sd$treatment, function(x) length(unique(x)))
  levs <- arm_display_order(levels(sd$treatment), ref)
  newlab <- stats::setNames(sprintf("%s (n=%d)", arm_label(levs, ref), as.integer(ncl[levs])),
                            levs)
  relab <- function(x) factor(newlab[as.character(x)], levels = unname(newlab[levs]))
  obs$treatment_label <- relab(obs$treatment)
  pred$treatment_label <- relab(pred$treatment)
  obs$treatment <- factor(as.character(obs$treatment), levels = levs)
  pred$treatment <- factor(as.character(pred$treatment), levels = levs)

  # Gaussian fits are drawn on the model scale (log(outcome + offset) when
  # logged), with no log axis and no floor.
  if (gauss) {
    obs$perc <- obs$.yplot
    log_y <- FALSE
    ylab <- model_scale_label(sub_data)
  }
  fl <- NA_real_
  if (isTRUE(log_y)) {
    fl <- log_floor(c(obs$perc, pred$lower))
    obs$perc <- pmax(obs$perc, fl)
    pred$lower <- pmax(pred$lower, fl)
  }
  pal <- arm_palette(levs, dark)
  lt <- if (is_cont) "solid" else "dashed"
  model_word <- if (is_cont) "solid line" else "dashed line, a point per week"
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(data = obs,
      ggplot2::aes(.data$timepoint_num, .data$perc, group = .data$clone_id),
      alpha = 0.35, colour = obs_col(dark)) +
    ggplot2::geom_ribbon(data = pred,
      ggplot2::aes(.data$timepoint_num, ymin = .data$lower, ymax = .data$upper,
                   fill = .data$treatment), alpha = 0.22) +
    ggplot2::geom_line(data = pred,
      ggplot2::aes(.data$timepoint_num, .data$fitted, colour = .data$treatment),
      linewidth = 1.1, linetype = lt)
  if (!is_cont) p <- p + ggplot2::geom_point(data = pred,
      ggplot2::aes(.data$timepoint_num, .data$fitted, colour = .data$treatment), size = 2.2)
  p + ggplot2::facet_wrap(~ treatment_label) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_x_continuous(breaks = fit_x_breaks(obs$timepoint_num, sub_data)) +
    scale_y_freq(log_y) +
    ggplot2::labs(title = title,
      subtitle = sprintf("Model fit (%s), pointwise 95%% CI\nReference %s, week %s",
                         model_word, arm_label(ref), levels(sub_data$timepoint_cat)[1]),
      caption = if (isTRUE(log_y)) sprintf("Log scale; zero values drawn at %s%%.",
                                          format(signif(fl, 2))) else NULL,
      x = "Time (weeks)", y = ylab) +
    theme_cyclo(12, dark)
}

# ---- Explore forest: arm vs reference, slope OR/week and DiD per week ---------
forest_df <- function(eff, rule = "holm", ref_week = 0, scale = "odds_ratio") {
  binom <- identical(scale %|0|% "odds_ratio", "odds_ratio")
  did_panel <- if (binom) sprintf("DiD: ratio of ORs, week t vs week %s", format(ref_week))
    else sprintf("DiD: %s, week t vs week %s", tolower(eff_label(scale, "did")), format(ref_week))
  slope_panel <- if (binom) "Continuous-time: OR per week"
    else sprintf("Continuous-time: %s", tolower(eff_label(scale, "slope")))
  if (is.null(eff) || !nrow(eff)) return(NULL)
  e <- apply_rule(eff, rule)
  e$panel <- ifelse(e$model == "slope", slope_panel, did_panel)
  e$panel <- factor(e$panel, levels = c(slope_panel, did_panel))
  e$row <- ifelse(e$model == "slope", arm_label(e$arm),
                  sprintf("%s, wk %s", arm_label(e$arm), format(e$time)))
  e
}

sig_factor <- function(sig, rule) {
  factor(ifelse(sig, sig_legend(rule), NOT_SIG_LABEL),
         levels = c(sig_legend(rule), NOT_SIG_LABEL))
}
# Legend keys are drawn in the text colour so they stay visible in dark mode.
# Both keys always render: the scales keep unused levels (drop = FALSE) and the
# layers that use them set show.legend = TRUE, because ggplot2 (>= 3.5) draws
# no glyph for a level absent from a layer's data (for example when nothing in
# the chart is significant).
sig_scales <- function(levels, dark = FALSE) list(
  ggplot2::scale_shape_manual(values = stats::setNames(c(16, 21), levels),
                              name = NULL, drop = FALSE),
  ggplot2::scale_alpha_manual(values = stats::setNames(c(1, 0.45), levels),
                              name = NULL, drop = FALSE),
  ggplot2::guides(shape = ggplot2::guide_legend(override.aes = list(
    colour = ink_col(dark), fill = bg_col(dark)))))

plot_forest_vs_ref <- function(eff, ref, rule = "holm", ref_week = 0, dark = FALSE,
                               scale = "odds_ratio") {
  scale <- scale %|0|% "odds_ratio"
  e <- forest_df(eff, rule, ref_week, scale)
  if (is.null(e)) return(empty_plot("No effects to show.", dark))
  arms <- arm_display_order(e$arm, ref)
  pal <- arm_palette(c(ref, arms), dark)   # full arm set: colours match the other plots
  e$row <- factor(e$row, levels = rev(unique(e$row[order(match(e$arm, arms), e$model != "slope", e$time)])))
  e$sig_lab <- sig_factor(e$sig, rule)
  x_lab <- switch(scale,
    odds_ratio = "Odds ratio vs reference (log scale; 1 = no difference)",
    ratio = "Ratio vs reference (log scale; 1 = no difference)",
    difference = "Difference vs reference (0 = no difference)")
  stat_txt <- if (identical(scale, "odds_ratio")) "unadjusted Wald 95% CI" else
    "unadjusted Satterthwaite 95% CI"
  ggplot2::ggplot(e, ggplot2::aes(.data$or, .data$row, colour = .data$arm)) +
    ggplot2::geom_vline(xintercept = null_of(scale), linetype = "dashed", colour = line_col(dark)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lo, xmax = .data$hi,
                                         alpha = .data$sig_lab), linewidth = 0.9,
                            show.legend = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$sig_lab), size = 2.8,
                        fill = bg_col(dark), stroke = 1, show.legend = TRUE) +
    sig_scales(levels(e$sig_lab), dark) +
    ggplot2::scale_colour_manual(values = pal, labels = arm_label(names(pal)),
                                 guide = "none") +
    (if (is_ratio_scale(scale)) ggplot2::scale_x_log10() else NULL) +
    ggplot2::facet_wrap(~ panel, scales = "free", ncol = 2) +
    ggplot2::labs(x = x_lab, y = NULL,
                  subtitle = sprintf("Each arm versus %s (reference week %s), %s; filled = %s",
                                     arm_label(ref), format(ref_week), stat_txt, rule_label(rule))) +
    theme_cyclo(12, dark)
}

# ---- DiD ratio of odds ratios by week (one panel per arm) ---------------------
plot_did_by_week <- function(eff, ref, rule = "holm", ref_week = 0, dark = FALSE,
                             scale = "odds_ratio") {
  scale <- scale %|0|% "odds_ratio"
  nul <- null_of(scale)
  if (is.null(eff) || !nrow(eff)) return(empty_plot("No effects to show.", dark))
  e <- apply_rule(eff, rule)
  e <- e[e$model == "did", , drop = FALSE]
  if (!nrow(e)) return(empty_plot("No difference-in-differences effects.", dark))
  arms <- arm_display_order(e$arm, ref)
  pal <- arm_palette(c(ref, arms), dark)   # full arm set: colours match the other plots
  e$arm_lab <- factor(sprintf("%s vs %s", arm_label(e$arm), arm_label(ref)),
                      levels = sprintf("%s vs %s", arm_label(arms), arm_label(ref)))
  anchor <- data.frame(arm_lab = levels(e$arm_lab), time = as.numeric(ref_week), or = nul)
  anchor$arm_lab <- factor(anchor$arm_lab, levels = levels(e$arm_lab))
  e$sig_lab <- sig_factor(e$sig, rule)
  ggplot2::ggplot(e, ggplot2::aes(.data$time, .data$or, colour = .data$arm)) +
    ggplot2::geom_hline(yintercept = nul, linetype = "dashed", colour = line_col(dark)) +
    ggplot2::geom_line(colour = line_col(dark), linewidth = 0.4, alpha = 0.6) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi,
                                         alpha = .data$sig_lab), linewidth = 0.9,
                            show.legend = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$sig_lab), size = 2.8,
                        fill = bg_col(dark), stroke = 1, show.legend = TRUE) +
    ggplot2::geom_point(data = anchor, ggplot2::aes(.data$time, .data$or), inherit.aes = FALSE,
                        shape = 23, size = 2.2, colour = line_col(dark), fill = bg_col(dark)) +
    sig_scales(levels(e$sig_lab), dark) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_x_continuous(breaks = sort(unique(c(e$time, as.numeric(ref_week))))) +
    (if (is_ratio_scale(scale)) ggplot2::scale_y_log10() else NULL) +
    ggplot2::facet_wrap(~ arm_lab, nrow = 1) +
    ggplot2::labs(x = "Week",
                  y = switch(scale,
                    odds_ratio = sprintf("Ratio of ORs vs week %s (log scale)", format(ref_week)),
                    ratio = sprintf("%s vs week %s (log scale)", eff_label(scale, "did"), format(ref_week)),
                    difference = sprintf("%s vs week %s", eff_label(scale, "did"), format(ref_week))),
                  subtitle = sprintf(paste0("Change from week %s in each arm relative to the change in %s.\n",
                                            "Diamond: reference week (%s by definition)."),
                                     format(ref_week), arm_label(ref), format(nul))) +
    theme_cyclo(12, dark)
}

# ---- Marginal means over time (DiD model) ------------------------------------
plot_emm <- function(tr, ylab = FREQ_YLAB, log_y = FALSE, dark = FALSE) {
  e <- as.data.frame(tr$emmeans)
  if (!nrow(e)) return(empty_plot("No marginal means.", dark))
  ref <- levels(tr$did@frame$treatment)[1]
  e$week <- as.numeric(as.character(e$timepoint_cat))
  e$treatment <- factor(as.character(e$treatment),
                        levels = arm_display_order(levels(tr$did@frame$treatment), ref))
  pal <- arm_palette(levels(e$treatment), dark)
  labs <- arm_label(names(pal), ref)
  shapes <- stats::setNames(c(16, 17, 15, 18, 3, 4, 8)[seq_along(pal)], names(pal))
  if (is.null(e$prob)) {
    # Gaussian fits: outcome-scale means (geometric means when logged), no floor
    e$y <- if (!is.null(e$response)) e$response else e$emmean
    e$lo <- e$lower.CL; e$hi <- e$upper.CL
    log_y <- FALSE
  } else {
    e$y <- 100 * e$prob; e$lo <- 100 * e$asymp.LCL; e$hi <- 100 * e$asymp.UCL
  }
  fl <- NA_real_
  if (isTRUE(log_y)) { fl <- log_floor(c(e$y, e$lo)); e$lo <- pmax(e$lo, fl); e$y <- pmax(e$y, fl) }
  ggplot2::ggplot(e, ggplot2::aes(.data$week, .data$y,
                                  colour = .data$treatment, fill = .data$treatment)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                         alpha = 0.12, colour = NA) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$treatment), size = 2.4) +
    ggplot2::scale_colour_manual(values = pal, labels = labs, name = NULL) +
    ggplot2::scale_fill_manual(values = pal, labels = labs, name = NULL) +
    ggplot2::scale_shape_manual(values = shapes, labels = labs, name = NULL) +
    ggplot2::scale_x_continuous(breaks = sort(unique(e$week))) +
    scale_y_freq(log_y) +
    ggplot2::labs(x = "Week", y = ylab,
                  title = "Marginal means",
                  subtitle = "Estimated marginal means (DiD model), pointwise 95% CI",
                  caption = if (isTRUE(log_y)) sprintf("Log scale; values below %s%% drawn at the floor.",
                                                      format(signif(fl, 2))) else NULL) +
    theme_cyclo(12, dark) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2))
}

# ---- One arm's slope effect across trajectories -----------------------------
arm_across_df <- function(res, arm, rule = "holm") {
  eff <- res$effects
  if (is.null(eff) || !nrow(eff)) return(NULL)
  e <- apply_rule(eff, rule)
  e <- e[e$model == "slope" & e$arm == arm, , drop = FALSE]
  if (!nrow(e)) return(NULL)
  tags <- agreement_tags(eff, rule)
  tags <- tags[tags$arm == arm, , drop = FALSE]
  e$tag <- tags$tag[match(e$trajectory, tags$trajectory)]
  e$trajectory <- factor(e$trajectory, levels = rev(natural_order(e$trajectory)))
  e
}

plot_arm_across <- function(res, arm, rule = "holm", dark = FALSE) {
  d <- arm_across_df(res, arm, rule)
  ref <- levels(res$data$treatment)[1]
  if (is.null(d)) return(empty_plot(sprintf("No slope effects available for %s.",
                                            arm_label(arm)), dark))
  col <- arm_palette(unique(c(levels(res$data$treatment), arm)), dark)[[arm]]
  scale <- res_scale(res)
  ratio <- is_ratio_scale(scale)
  d$sig_lab <- sig_factor(d$sig, rule)
  d$tag_txt <- ifelse(is.na(d$tag), "", d$tag)
  xmax <- max(d$hi, na.rm = TRUE)
  # Tag text just right of the widest interval (multiplicative on a log axis).
  xr <- range(c(d$lo, d$hi), na.rm = TRUE)
  d$tag_x <- if (ratio) xmax * 1.03 else xmax + 0.03 * diff(xr)
  x_lab <- switch(scale,
    odds_ratio = "Slope odds ratio per week vs reference (log scale)",
    ratio = sprintf("%s vs reference (log scale)", eff_label(scale, "slope")),
    difference = sprintf("%s vs reference", eff_label(scale, "slope")))
  ggplot2::ggplot(d, ggplot2::aes(.data$or, .data$trajectory)) +
    ggplot2::geom_vline(xintercept = null_of(scale), linetype = "dashed", colour = line_col(dark)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lo, xmax = .data$hi,
                                         alpha = .data$sig_lab),
                            colour = col, linewidth = 1, show.legend = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$sig_lab), colour = col,
                        fill = bg_col(dark), size = 3.2, stroke = 1.1, show.legend = TRUE) +
    ggplot2::geom_text(ggplot2::aes(x = .data$tag_x, label = .data$tag_txt),
                       hjust = 0, size = 3.3, colour = muted_col(dark)) +
    sig_scales(levels(d$sig_lab), dark) +
    (if (ratio) ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.05, 0.3)))
     else ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.3)))) +
    ggplot2::labs(
      x = x_lab, y = NULL,
      subtitle = sprintf(paste0("%s versus %s: right of %s = steeper rise, left = steeper decline.\n",
                                "Text: model(s) with %s."),
                         arm_label(arm), arm_label(ref), format(null_of(scale)), rule_label(rule))) +
    theme_cyclo(12, dark)
}

# x breaks for the fit plots: one per observed time when time is on the nominal
# grid (unchanged behaviour); when an exact-time column is mapped there can be
# hundreds of distinct times, so fall back to pretty breaks over the range.
fit_x_breaks <- function(x, sub_data) {
  u <- sort(unique(x[is.finite(x)]))
  if (length(u) <= max(nlevels(sub_data$timepoint_cat), 1L)) return(u)
  pretty(range(u), n = min(10L, max(4L, nlevels(sub_data$timepoint_cat))))
}
