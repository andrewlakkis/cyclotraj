# =============================================================================
# "Summary figure" tab: a two-row publication-style layout rebuilt from the live fit.
# One column per trajectory (natural order). Row A: observed series (thin grey)
# with the DiD marginal means per arm and week (95% CI). Row B: each
# non-reference arm versus the reference, ratio of odds ratios (week t vs the
# reference week) on a log scale: continuous-time line exp(beta * t) with its
# delta-method band, DiD estimates as points. Significance follows the selected
# rule. Definitions only.
# =============================================================================

# Column headers: name, direction from the pooled observed mean perc by week
# (a peak at the first week means contracting), and
# clone counts (total and in the reference arm).
fig3_headers <- function(res) {
  d <- as.data.frame(res$data)
  d$week <- original_week(res$data)
  trajs <- names(res$trajectories)
  ref <- levels(res$data$treatment)[1]
  has_traj <- "trajectory" %in% names(d)
  unit <- if (identical(analysis_structure(res), "subject")) "series" else "clones"
  rows <- lapply(trajs, function(tv) {
    s <- if (has_traj) d[as.character(d$trajectory) == tv, , drop = FALSE] else d
    # Gaussian data have no perc; use the modelled outcome y.
    m <- tapply(if ("perc" %in% names(s)) s$perc else s$y, s$week, mean)
    wk <- as.numeric(names(m))
    pk <- wk[which.max(m)]
    dir <- if (pk == min(wk)) "Contracting" else sprintf("Expanding, peak wk %s", format(pk))
    n <- length(unique(s$clone_id))
    n_ref <- length(unique(s$clone_id[s$treatment == ref]))
    data.frame(trajectory = tv, direction = dir, peak_week = pk, n_units = n,
               n_ref = n_ref,
               header = sprintf("%s\n%s\n%d %s, %d reference",
                                if (tv == "all") "All data" else tv, dir, n, unit, n_ref),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(data.frame(trajectory = character(0), direction = character(0),
                                      peak_week = numeric(0), n_units = integer(0),
                                      n_ref = integer(0), header = character(0)))
  out[match(natural_order(out$trajectory), out$trajectory), , drop = FALSE]
}

# Data behind both rows (also used by the tests).
fig3_data <- function(res, rule = "holm", arms = NULL) {
  ref <- levels(res$data$treatment)[1]
  rw <- ref_week_of(res$data); if (is.na(rw)) rw <- 0
  hdr <- fig3_headers(res)
  trajs <- hdr$trajectory
  lev <- levels(res$data$treatment)
  non_ref <- setdiff(arm_display_order(lev, ref), ref)   # display order (rows, legend)
  if (!is.null(arms)) non_ref <- intersect(non_ref, arms)
  show_arms <- c(ref, non_ref)

  d <- as.data.frame(res$data)
  d$week <- original_week(res$data)
  if (!"trajectory" %in% names(d)) d$trajectory <- "all"
  d <- d[as.character(d$trajectory) %in% trajs, , drop = FALSE]
  pos <- d$perc[d$perc > 0]
  floor_y <- if (length(pos)) 10^floor(log10(min(pos))) / 2 else 0.01
  d$y_log <- ifelse(d$perc > 0, d$perc, floor_y)

  emm <- do.call(rbind, lapply(trajs, function(tv) {
    e <- as.data.frame(res$trajectories[[tv]]$emmeans)
    data.frame(trajectory = tv, treatment = as.character(e$treatment),
               week = as.numeric(as.character(e$timepoint_cat)),
               fit = 100 * e$prob, lo = 100 * e$asymp.LCL, hi = 100 * e$asymp.UCL,
               stringsAsFactors = FALSE)
  }))
  emm <- emm[emm$treatment %in% show_arms, , drop = FALSE]
  dodge_w <- 0.09 * diff(range(d$week)) / max(1, length(show_arms) - 1)
  emm$x <- emm$week + (match(emm$treatment, show_arms) - (length(show_arms) + 1) / 2) * dodge_w

  eff <- apply_rule(res$effects[res$effects$trajectory %in% trajs, , drop = FALSE], rule)
  eff <- eff[eff$arm %in% non_ref, , drop = FALSE]
  tags <- agreement_tags(res$effects[res$effects$trajectory %in% trajs, , drop = FALSE], rule)
  tags <- tags[tags$arm %in% non_ref, , drop = FALSE]

  grid_t <- seq(min(d$week), max(d$week), length.out = 61)
  sl <- eff[eff$model == "slope", , drop = FALSE]
  z <- stats::qnorm(0.975)
  curve <- do.call(rbind, lapply(seq_len(nrow(sl)), function(i) {
    tt <- grid_t - rw
    data.frame(trajectory = sl$trajectory[i], arm = sl$arm[i], week = grid_t,
               est = exp(sl$log_or[i] * tt),
               lo = exp(sl$log_or[i] * tt - z * sl$se[i] * abs(tt)),
               hi = exp(sl$log_or[i] * tt + z * sl$se[i] * abs(tt)),
               sig = sl$sig[i], stringsAsFactors = FALSE)
  }))
  dd <- eff[eff$model == "did", , drop = FALSE]
  did <- data.frame(trajectory = dd$trajectory, arm = dd$arm, week = dd$time,
                    or = dd$or, lo = dd$lo, hi = dd$hi, sig = dd$sig,
                    stringsAsFactors = FALSE)
  anchor <- unique(data.frame(trajectory = sl$trajectory, arm = sl$arm, week = rw,
                              stringsAsFactors = FALSE))
  # Cell text: a label only where something is
  # significant. Slope significant: "OR/wk, P"; otherwise, for a DiD-only cell,
  # the significant DiD week(s) "wk t: ratio, P". The agreement tag and the unit
  # count of that arm go at the bottom of the cell (tag left, count right).
  p_txt <- function(p) ifelse(fmt_p(p) == "< 0.001", "P < 0.001", paste("P =", fmt_p(p)))
  lab <- merge(sl[, c("trajectory", "arm", "or", "p_rule", "sig")],
               tags[, c("trajectory", "arm", "tag")], by = c("trajectory", "arm"), all.x = TRUE)
  ds <- dd[dd$sig, , drop = FALSE]
  ds <- ds[order(ds$trajectory, ds$arm, ds$time), , drop = FALSE]
  did_txt <- vapply(seq_len(nrow(lab)), function(i) {
    r <- ds[ds$trajectory == lab$trajectory[i] & ds$arm == lab$arm[i], , drop = FALSE]
    if (!nrow(r)) return(NA_character_)
    paste(sprintf("wk %s: %s, %s", format(r$time), fmt_or(r$or), p_txt(r$p_rule)), collapse = "\n")
  }, character(1))
  did_only <- !is.na(lab$tag) & grepl("^DiD only", lab$tag)
  lab$show <- lab$sig | (did_only & !is.na(did_txt))
  lab$label <- ifelse(lab$sig, sprintf("%s/wk, %s", fmt_or(lab$or), p_txt(lab$p_rule)),
                      ifelse(lab$show, did_txt, ""))
  cnt <- stats::aggregate(clone_id ~ trajectory + treatment,
                          data = unique(d[, c("trajectory", "treatment", "clone_id")]),
                          FUN = length)
  names(cnt) <- c("trajectory", "arm", "n_units")
  lab <- merge(lab, cnt, by = c("trajectory", "arm"), all.x = TRUE)
  lab$n_units[is.na(lab$n_units)] <- 0L
  list(ref = ref, ref_week = rw, headers = hdr, obs = d, floor_y = floor_y, emm = emm,
       curve = curve, did = did, anchor = anchor, labels = lab, tags = tags,
       arms = show_arms, non_ref = non_ref)
}

plot_figure3 <- function(res, rule = "holm", arms = NULL, log_y = TRUE, base_size = 10,
                         dark = FALSE, width_px = current_plot_width()) {
  if (is.null(res) || !length(res$trajectories)) return(empty_plot("No fitted trajectories to show.", dark))
  fd <- fig3_data(res, rule, arms)
  ref <- fd$ref; rw <- fd$ref_week
  trajs <- fd$headers$trajectory
  n_tr <- length(trajs)
  # Text is fitted to the column width: the on-screen width when drawn in the
  # app, else the export width (fig3_size(), 100 px per inch).
  W <- width_px %|0|% (fig3_size(n_tr, length(fd$non_ref))[["width"]] * PLOT_RES)
  col_px <- (W - 100) / max(1, n_tr) - 14
  hdr_lab <- stats::setNames(wrap_px(fd$headers$header, col_px, base_size * 0.8, TRUE,
                                     commas = TRUE), trajs)
  ftraj <- function(x) factor(x, levels = trajs)
  pal <- arm_palette(fd$arms, dark)
  arm_labs <- arm_label(names(pal), ref)
  # Legend on as many rows as the arm names need.
  leg_px <- sum(text_px(arm_labs, base_size * 0.8)) + 45 * length(arm_labs)
  leg_rows <- min(length(arm_labs), ceiling(leg_px / max(1, W - 40)))
  weeks <- sort(unique(fd$obs$week))
  subject <- identical(analysis_structure(res), "subject")
  unit_word <- if (subject) "series" else "clone"

  obs <- fd$obs; obs$trajectory <- ftraj(obs$trajectory)
  obs$yy <- if (log_y) obs$y_log else obs$perc
  emm <- fd$emm; emm$trajectory <- ftraj(emm$trajectory)
  emm$treatment <- factor(emm$treatment, levels = fd$arms)
  if (log_y) {
    emm$lo <- pmax(emm$lo, fd$floor_y)
  }
  pA <- ggplot2::ggplot() +
    ggplot2::geom_line(data = obs, ggplot2::aes(.data$week, .data$yy, group = .data$clone_id),
                       colour = if (isTRUE(dark)) "#4A5056" else "grey85", linewidth = 0.25) +
    ggplot2::geom_linerange(data = emm, ggplot2::aes(.data$x, ymin = .data$lo, ymax = .data$hi,
                                                     colour = .data$treatment), linewidth = 0.55) +
    ggplot2::geom_line(data = emm, ggplot2::aes(.data$x, .data$fit, colour = .data$treatment,
                                                group = .data$treatment), linewidth = 0.7) +
    ggplot2::geom_point(data = emm, ggplot2::aes(.data$x, .data$fit, colour = .data$treatment),
                        size = 1.6) +
    ggplot2::facet_grid(~ trajectory, labeller = ggplot2::as_labeller(hdr_lab)) +
    ggplot2::scale_colour_manual(values = pal, labels = arm_labs, name = NULL, drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = weeks) +
    ggplot2::labs(x = NULL, y = if (subject) {
                    if (log_y) "% of cells (log scale)" else "% of cells"
                  } else {
                    if (log_y) "Clone size (% of sample, log scale)" else "Clone size (% of sample)"
                  }) +
    theme_cyclo(base_size, dark) +
    ggplot2::theme(legend.position = "top", strip.text = ggplot2::element_text(face = "bold"))
  if (leg_rows > 1) pA <- pA + ggplot2::guides(colour = ggplot2::guide_legend(nrow = leg_rows))
  if (log_y) pA <- pA + ggplot2::scale_y_log10(labels = function(x) format(x, drop0trailing = TRUE,
                                                                             scientific = FALSE))

  if (!length(fd$non_ref)) return(pA)
  # Row B: one ggplot per arm with the arm named above it in its own colour
  # so no right-hand strip labels can be clipped.
  rowlab <- stats::setNames(sprintf("%s versus %s", arm_label(fd$non_ref), arm_label(ref)), fd$non_ref)
  cv <- fd$curve; cv$trajectory <- ftraj(cv$trajectory)
  cv$sig_lab <- ifelse(cv$sig, "sig", "ns")
  dd <- fd$did; dd$trajectory <- ftraj(dd$trajectory)
  dd$sig_lab <- ifelse(dd$sig, "sig", "ns")
  an <- fd$anchor; an$trajectory <- ftraj(an$trajectory)
  lb <- fd$labels; lb$trajectory <- ftraj(lb$trajectory)
  arm_pal <- pal[fd$non_ref]
  sig_shape <- c(sig = 16, ns = 21)

  # Cell text is fitted to the column: the top label wraps (after its comma),
  # and the unit count shortens to "n=k", or moves below the tag, when the
  # tag and the count would otherwise overlap at the bottom.
  txt <- base_size * 0.30
  txt_pt <- txt * ggplot2::.pt
  lb$label <- wrap_px(lb$label, col_px - 6, txt_pt, TRUE, commas = TRUE)
  unit_noun <- function(n) if (subject) "series" else ifelse(n == 1, "clone", "clones")
  tag_w <- ifelse(is.na(lb$tag), 0, text_px(ifelse(is.na(lb$tag), "", lb$tag), txt_pt))
  clash <- function(lab) any(tag_w + 10 + text_px(lab, txt_pt) > col_px - 6)
  compact <- clash(sprintf("%d %s", lb$n_units, unit_noun(lb$n_units)))
  unit_lab <- function(n) if (compact) sprintf("n=%d", n) else sprintf("%d %s", n, unit_noun(n))
  stack <- compact && clash(sprintf("n=%d", lb$n_units))

  # Shared y range for every arm row (log2), padded for the cell text: the top
  # pad grows with the number of label lines (panel height as on screen,
  # fig3_height_px()).
  yr <- log2(range(c(cv$lo, cv$hi, dd$lo, dd$hi, 1), na.rm = TRUE, finite = TRUE))
  yr <- pmin(pmax(yr, -6), 6)
  span <- max(diff(yr), 1)
  panel_px <- 1.1 * min(330, W / max(1, n_tr))
  line_px <- txt_pt * PLOT_RES / 72
  pad_for <- function(lines) {
    f <- min(0.5, (lines * line_px + 6) / panel_px)
    max(0.30, 1.30 * f / (1 - f))
  }
  top_pad <- pad_for(n_lines(lb$label[lb$show]))
  bot_pad <- if (stack) pad_for(2) else 0.30
  ylim <- 2^c(yr[1] - bot_pad * span, yr[2] + top_pad * span)
  step <- if (span > 6) 2 else 1
  ybreaks <- 2^seq(floor(yr[1]), ceiling(yr[2]), by = step)
  if (span < 2.5) {   # narrow range: add intermediate ratios so the axis has ticks
    fine <- c(0.25, 1 / 3, 0.5, 2 / 3, 0.8, 1, 1.25, 1.5, 2, 3, 4)
    ybreaks <- fine[log2(fine) >= yr[1] - 0.1 & log2(fine) <= yr[2] + 0.1]
  }
  xr <- range(weeks); xpad <- 0.06 * max(diff(xr), 1)
  x_left <- xr[1] - xpad; x_right <- xr[2] + xpad
  ytitle <- sprintf("Ratio of odds ratios\n(week t vs week %s, log scale)", format(rw))

  row_plot <- function(a, last) {
    col <- arm_pal[[a]]
    c1 <- cv[cv$arm == a, , drop = FALSE]; d1 <- dd[dd$arm == a, , drop = FALSE]
    l1 <- lb[lb$arm == a, , drop = FALSE]
    ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 1, colour = line_col(dark), linewidth = 0.35) +
      ggplot2::geom_ribbon(data = c1, ggplot2::aes(.data$week, ymin = .data$lo, ymax = .data$hi,
                                                   alpha = .data$sig_lab), fill = col) +
      ggplot2::geom_line(data = c1, ggplot2::aes(.data$week, .data$est, linetype = .data$sig_lab),
                         colour = col, linewidth = 0.75) +
      ggplot2::geom_linerange(data = d1[d1$sig, , drop = FALSE],
                              ggplot2::aes(.data$week, ymin = .data$lo, ymax = .data$hi),
                              colour = col, linewidth = 0.7) +
      ggplot2::geom_linerange(data = d1[!d1$sig, , drop = FALSE],
                              ggplot2::aes(.data$week, ymin = .data$lo, ymax = .data$hi),
                              colour = col, linewidth = 0.55, alpha = 0.5) +
      ggplot2::geom_point(data = d1, ggplot2::aes(.data$week, .data$or, shape = .data$sig_lab),
                          colour = col, fill = bg_col(dark), size = 2.1, stroke = 0.8) +
      ggplot2::geom_point(data = an[an$arm == a, , drop = FALSE], ggplot2::aes(.data$week, 1),
                          colour = line_col(dark), shape = 21, fill = bg_col(dark), size = 1.5) +
      ggplot2::geom_text(data = l1[l1$show, , drop = FALSE],
                         ggplot2::aes(x = x_left, y = ylim[2], label = .data$label),
                         colour = col, fontface = "bold", hjust = 0, vjust = 1.15,
                         size = txt, lineheight = 0.95) +
      ggplot2::geom_text(data = l1[!is.na(l1$tag), , drop = FALSE],
                         ggplot2::aes(x = x_left, y = ylim[1], label = .data$tag),
                         colour = col, hjust = 0, vjust = if (stack) -1.5 else -0.4,
                         size = txt) +
      ggplot2::geom_text(data = l1, ggplot2::aes(x = x_right, y = ylim[1],
                                                 label = unit_lab(.data$n_units)),
                         colour = muted_col(dark), hjust = 1, vjust = -0.4, size = txt) +
      ggplot2::facet_grid(~ trajectory) +
      ggplot2::scale_alpha_manual(values = c(sig = 0.30, ns = 0.12), guide = "none") +
      ggplot2::scale_linetype_manual(values = c(sig = "solid", ns = "dashed"), guide = "none") +
      ggplot2::scale_shape_manual(values = sig_shape, guide = "none") +
      ggplot2::scale_x_continuous(breaks = weeks, expand = ggplot2::expansion(0)) +
      ggplot2::scale_y_continuous(trans = "log2", breaks = ybreaks,
                                  labels = function(x) format(signif(x, 2), drop0trailing = TRUE,
                                                              trim = TRUE)) +
      ggplot2::coord_cartesian(xlim = c(x_left, x_right), ylim = ylim, expand = FALSE,
                               clip = "on") +
      ggplot2::labs(title = rowlab[[a]], x = if (last) "Week" else NULL, y = ytitle) +
      theme_cyclo(base_size, dark) +
      ggplot2::theme(strip.text.x = ggplot2::element_blank(),
                     plot.title.position = "panel",
                     plot.title = ggplot2::element_text(colour = col, face = "bold",
                                                        size = base_size * 1.05,
                                                        margin = ggplot2::margin(b = 2)),
                     panel.spacing.x = grid::unit(10, "pt"))
  }
  rowsB <- lapply(seq_along(fd$non_ref), function(i)
    row_plot(fd$non_ref[i], i == length(fd$non_ref)))

  re <- analysis_re_label(res)
  # patchwork annotations do not wrap: wrap them to the drawn (or export)
  # width. Their text sizes come from the default theme (title 13.2 pt bold,
  # subtitle 11 pt, caption 8.8 pt), whatever base_size is.
  wrap <- function(x, pt = 11) wrap_px(x, W - 30, pt)
  any_zero <- any(fd$obs$perc == 0)
  patchwork::wrap_plots(c(list(pA), rowsB), ncol = 1,
                        heights = c(1.6, rep(1, length(rowsB)))) +
    patchwork::plot_layout(axis_titles = "collect") +
    patchwork::plot_annotation(
      title = wrap_px(sprintf("Treatment effects across %d trajector%s, reference %s, week\u00a0%s",
                              n_tr, if (n_tr == 1) "y" else "ies", arm_label(ref), format(rw)),
                      W - 30, 13.2, TRUE),
      subtitle = wrap(paste0(
        "A: observed ", unit_word, " frequencies (grey) with DiD marginal means per arm and week, 95% CI. ",
        "B: each arm versus ", arm_label(ref), ": continuous-time line with delta-method 95% band, ",
        "DiD points with 95% CI.")),
      caption = wrap(paste0(
        "Significance: ", if (identical(rule, "raw")) "unadjusted P < 0.05" else
          paste0(HOLM_RULE_TEXT, ", P < 0.05"),
        " (filled / solid = significant, open / dashed = not). Reference arm: ",
        arm_label(ref), "; reference week: ", format(rw), ". Text, shown only where significant: ",
        "the slope OR per week and its P, or for DiD-only cells the significant week(s); bottom left: ",
        "model(s) detecting a difference (both / slope only / DiD only); bottom right: units in that arm.",
        if (log_y && any_zero) sprintf("\nZero counts are drawn at a floor of %s%% on the log scale.",
                           format(signif(fd$floor_y, 2))) else "",
        " Model: ", re, "."), 8.8),
      theme = ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, colour = muted_col(dark)),
                             plot.title = ggplot2::element_text(face = "bold", colour = ink_col(dark)),
                             plot.subtitle = ggplot2::element_text(colour = muted_col(dark)),
                             plot.background = ggplot2::element_rect(fill = bg_col(dark), colour = NA)))
}

# On-screen size of the Figure-3 view. The print layout is 7.0 x 7.8 in for six
# trajectories and three arms (height about 1.1 x width); a column narrower
# than 330 px drives the height, so few trajectories do not give a huge figure.
FIG3_MIN_WIDTH <- 900
fig3_height_px <- function(width, n_traj, n_arms) {
  col_w <- min(330, width / max(1, n_traj))
  round(230 + 1.8 * col_w + max(1, n_arms) * (1.1 * col_w + 30))
}

# Suggested device size (inches) for a figure with n trajectories and k arms.
fig3_size <- function(n_traj, n_arms) {
  # Same layout as the on-screen view at 100 px per inch (fig3_height_px).
  w <- max(FIG3_MIN_WIDTH, 220 * max(1, n_traj) + 110)
  c(width = w / 100, height = fig3_height_px(w, n_traj, n_arms) / 100)
}

# Save the Figure-3 view as PNG (ragg, 300 dpi) or PDF (cairo_pdf, else pdf()).
save_figure3 <- function(p, file, n_traj, n_arms, type = c("png", "pdf")) {
  type <- match.arg(type)
  sz <- fig3_size(n_traj, n_arms)
  save_plot(p, file, sz[["width"]], sz[["height"]], type)
}

save_plot <- function(p, file, width, height, type = c("png", "pdf"), dpi = 300) {
  type <- match.arg(type)
  if (type == "png") {
    ragg::agg_png(file, width = width, height = height, units = "in", res = dpi,
                  background = "white")
  } else {
    ok <- capabilities("cairo") &&
      !inherits(try(grDevices::cairo_pdf(file, width = width, height = height), silent = TRUE),
                "try-error")
    if (!ok) grDevices::pdf(file, width = width, height = height)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
  invisible(file)
}
