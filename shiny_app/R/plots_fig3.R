# =============================================================================
# "Summary figure" tab: a two-row publication-style layout rebuilt from the live fit.
# One column per cluster (natural order). Row A: observed series (thin grey)
# with the DiD marginal means per arm and week (95% CI). Row B: each
# non-reference arm versus the reference, ratio of odds ratios (week t vs the
# reference week) on a log scale: continuous-time line exp(beta * t) with its
# delta-method band, DiD estimates as points. Significance follows the selected
# rule. Gaussian fits use their own effect scale (res$scale, as in Explore):
# ratios of geometric-mean fold changes (log outcome, log axis) or differences
# in differences (untransformed outcome, linear axis through 0); row A then
# shows the outcome as measured with the DiD marginal (geometric) means.
# Definitions only.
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
  rows <- lapply(trajs, function(tv) {
    s <- if (has_traj) d[as.character(d$trajectory) == tv, , drop = FALSE] else d
    # Gaussian data have no perc; use the modelled outcome y.
    m <- tapply(if ("perc" %in% names(s)) s$perc else s$y, s$week, mean)
    wk <- as.numeric(names(m))
    pk <- wk[which.max(m)]
    dir <- if (pk == min(wk)) "Contracting" else sprintf("Expanding, peak %s %s", tu()$pt_abbr, format(pk))
    n <- length(unique(s$clone_id))
    n_ref <- length(unique(s$clone_id[s$treatment == ref]))
    data.frame(trajectory = tv, direction = dir, peak_week = pk, n_units = n,
               n_ref = n_ref,
               header = fig3_header_text(tv, dir, n, n_ref, ref, analysis_structure(res)),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(data.frame(trajectory = character(0), direction = character(0),
                                      peak_week = numeric(0), n_units = integer(0),
                                      n_ref = integer(0), header = character(0)))
  out[match(natural_order(out$trajectory), out$trajectory), , drop = FALSE]
}

# Column header text, two or three short lines: "Cluster 3: peak wk 9" (or
# "Cluster 1: contracting"; "All units: ..." without a cluster column), then the counts "104 units (24 reference)".
# form 1 is the full text; narrower columns take the first form that fits
# (plot_figure3()): 2 abbreviates "(24 ref.)", 3 also puts the pattern on its
# own line, 4 also drops the noun ("104 (24 ref.)"). Non-breaking spaces keep
# "wk 9" and "24 ref." together.
fig3_header_text <- function(traj, direction, n, n_ref, ref, structure = "nested", form = 1L) {
  nouns <- vapply(n, function(v) unit_noun(structure, v), character(1))
  name <- cluster_label(traj)
  what <- ifelse(direction == "Contracting", "contracting",
                 gsub(" ", "\u00a0", sub("^Expanding, ", "", direction)))
  refs <- if (form >= 2) sprintf("(%d\u00a0ref.)", n_ref) else sprintf("(%d\u00a0reference)", n_ref)
  counts <- if (form >= 4) sprintf("%d %s", n, refs) else sprintf("%d %s %s", n, nouns, refs)
  sprintf(if (form >= 3) "%s\n%s\n%s" else "%s: %s\n%s", name, what, counts)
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

  gauss <- is_gaussian(res)
  scale <- res_scale(res)
  d <- as.data.frame(res$data)
  d$week <- original_week(res$data)
  if (!"trajectory" %in% names(d)) d$trajectory <- "all"
  d <- d[as.character(d$trajectory) %in% trajs, , drop = FALSE]
  # Row A values: % of the sample (binomial) or the outcome as measured
  # (Gaussian, untransformed). A log axis needs no negative values.
  d$val <- if (gauss) d$y_raw else d$perc
  log_ok <- !any(d$val < 0, na.rm = TRUE)
  pos <- d$val[is.finite(d$val) & d$val > 0]
  floor_y <- if (length(pos)) 10^floor(log10(min(pos))) / 2 else 0.01
  d$y_log <- ifelse(d$val > 0, d$val, floor_y)

  # Marginal means of the DiD model: % (binomial), or the outcome-scale mean
  # (Gaussian; geometric means when the outcome was log-transformed).
  # Means in degenerate arm-by-week cells (complete separation) are not
  # estimable: left out, so their 0 to 100% interval cannot stretch the axis.
  emm <- do.call(rbind, lapply(trajs, function(tv) {
    e <- emmeans_flagged(res$trajectories[[tv]])
    e <- e[row_estimable(e), , drop = FALSE]
    if (gauss) {
      m <- if (!is.null(e$response)) e$response else e$emmean
      lo <- e$lower.CL; hi <- e$upper.CL
    } else {
      m <- 100 * e$prob; lo <- 100 * e$asymp.LCL; hi <- 100 * e$asymp.UCL
    }
    data.frame(trajectory = tv, treatment = as.character(e$treatment),
               week = as.numeric(as.character(e$timepoint_cat)),
               fit = m, lo = lo, hi = hi, stringsAsFactors = FALSE)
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
  # Continuous-time line on the effect scale: exp(beta * t) for odds ratios
  # and ratios of geometric means, beta * t for differences, with the band
  # beta * t +/- q * se * |t|. q is the critical value of the slope's own CI
  # (Wald z for binomial fits, Satterthwaite t for Gaussian fits), so the band
  # at one week from the reference equals the slope CI shown in Explore.
  ratio <- is_ratio_scale(scale)
  ef <- if (ratio) exp else identity
  z <- stats::qnorm(0.975)
  q_of <- function(i) {
    if (!gauss) return(z)
    q <- ((if (ratio) log(sl$hi[i]) else sl$hi[i]) - sl$log_or[i]) / sl$se[i]
    if (is.finite(q) && q > 0) q else z
  }
  # (not estimable slopes have no line; see effects_vs_ref())
  curve <- do.call(rbind, lapply(which(row_estimable(sl)), function(i) {
    tt <- grid_t - rw
    q <- q_of(i)
    data.frame(trajectory = sl$trajectory[i], arm = sl$arm[i], week = grid_t,
               est = ef(sl$log_or[i] * tt),
               lo = ef(sl$log_or[i] * tt - q * sl$se[i] * abs(tt)),
               hi = ef(sl$log_or[i] * tt + q * sl$se[i] * abs(tt)),
               sig = sl$sig[i], stringsAsFactors = FALSE)
  }))
  if (is.null(curve))
    curve <- data.frame(trajectory = character(0), arm = character(0), week = numeric(0),
                        est = numeric(0), lo = numeric(0), hi = numeric(0), sig = logical(0))
  dd <- eff[eff$model == "did", , drop = FALSE]
  did <- data.frame(trajectory = dd$trajectory, arm = dd$arm, week = dd$time,
                    or = dd$or, lo = dd$lo, hi = dd$hi, sig = dd$sig,
                    stringsAsFactors = FALSE)[row_estimable(dd), , drop = FALSE]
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
    paste(sprintf("%s %s: %s, %s", tu()$pt_abbr, format(r$time), fmt_or(r$or), p_txt(r$p_rule)), collapse = "\n")
  }, character(1))
  did_only <- !is.na(lab$tag) & grepl("^DiD only", lab$tag)
  lab$show <- lab$sig | (did_only & !is.na(did_txt))
  # The slope estimate names its scale: "OR 0.95/wk" (Gaussian: "Ratio" or
  # "Diff"), with a non-breaking space so it never wraps apart.
  eff_word <- sub("/[^/]*$", "", eff_short(scale))
  lab$label <- ifelse(lab$sig, sprintf("%s\u00a0%s/%s, %s", eff_word, fmt_or(lab$or), tu()$abbr,
                                       p_txt(lab$p_rule)),
                      ifelse(lab$show, did_txt, ""))
  cnt <- stats::aggregate(clone_id ~ trajectory + treatment,
                          data = unique(d[, c("trajectory", "treatment", "clone_id")]),
                          FUN = length)
  names(cnt) <- c("trajectory", "arm", "n_units")
  lab <- merge(lab, cnt, by = c("trajectory", "arm"), all.x = TRUE)
  lab$n_units[is.na(lab$n_units)] <- 0L
  list(ref = ref, ref_week = rw, headers = hdr, obs = d, floor_y = floor_y, emm = emm,
       curve = curve, did = did, anchor = anchor, labels = lab, tags = tags,
       arms = show_arms, non_ref = non_ref, gauss = gauss, scale = scale,
       null = null_of(scale), log_ok = log_ok)
}

plot_figure3 <- function(res, rule = "holm", arms = NULL, log_y = TRUE, base_size = 13,
                         dark = FALSE, width_px = current_plot_width()) {
  if (is.null(res) || !length(res$trajectories)) return(empty_plot("No fitted clusters to show.", dark))
  fd <- fig3_data(res, rule, arms)
  ref <- fd$ref; rw <- fd$ref_week
  gauss <- fd$gauss; scale <- fd$scale; nul <- fd$null
  ratio <- is_ratio_scale(scale)
  if (!fd$log_ok) log_y <- FALSE   # negative outcome values: linear axis
  trajs <- fd$headers$trajectory
  n_tr <- length(trajs)
  # Text is fitted to the column width: the on-screen width when drawn in the
  # app, else the export width (fig3_size(), 100 px per inch).
  W <- width_px %|0|% (fig3_size(n_tr, length(fd$non_ref))[["width"]] * PLOT_RES)
  col_px <- (W - 100) / max(1, n_tr) - 14
  strip_pt <- base_size * 0.85
  # A dagger after the name marks a trajectory with a fit that did not
  # converge; the caption's dagger note names the fit.
  # Column headers: the first (fullest) form whose lines all fit the column,
  # the same form for every column (fig3_header_text()).
  hd <- fd$headers
  nc_traj <- fd$headers$trajectory %in% nonconverged_trajectories(res)
  hdr_form <- function(form) {
    h <- fig3_header_text(hd$trajectory, hd$direction, hd$n_units, hd$n_ref, ref,
                          analysis_structure(res), form = form)
    h[nc_traj] <- sub("^([^:\n]*)", "\\1\u2020", h[nc_traj])
    h
  }
  fits_col <- function(h) all(text_px(unlist(strsplit(h, "\n", fixed = TRUE)), strip_pt, TRUE) <= col_px)
  hdr <- hdr_form(4L)
  for (form in 1:3) if (fits_col(h <- hdr_form(form))) { hdr <- h; break }
  hdr_lab <- stats::setNames(wrap_px(hdr, col_px, strip_pt, TRUE, commas = TRUE), trajs)
  ftraj <- function(x) factor(x, levels = trajs)
  # Colours over every arm of the data, so hiding an arm never recolours the
  # others (the same colours as every other tab).
  pal <- arm_palette(fd$arms, dark, all = levels(res$data$treatment))
  arm_labs <- arm_label(names(pal), ref)
  # Legend on as many rows as the arm names need.
  leg_px <- sum(text_px(arm_labs, base_size * 0.8)) + 45 * length(arm_labs)
  leg_rows <- min(length(arm_labs), ceiling(leg_px / max(1, W - 40)))
  weeks <- sort(unique(fd$obs$week))
  subject <- identical(analysis_structure(res), "subject")
  unit_word <- unit_noun(analysis_structure(res), 1)
  # Row letters "A" and "B" drawn on the figure (the subtitle refers to them).
  tag_el <- ggplot2::element_text(face = "bold", size = base_size * 1.35, colour = ink_col(dark),
                                  margin = ggplot2::margin(r = 4))

  obs <- fd$obs; obs$trajectory <- ftraj(obs$trajectory)
  obs$yy <- if (log_y) obs$y_log else obs$val
  emm <- fd$emm; emm$trajectory <- ftraj(emm$trajectory)
  emm$treatment <- factor(emm$treatment, levels = fd$arms)
  # A log axis cannot show CI limits at or below zero (an untransformed
  # Gaussian outcome can have them): they are cut at the floor and the
  # caption says so.
  ci_cut <- log_y && any(emm$lo < fd$floor_y, na.rm = TRUE)
  if (log_y) {
    emm$lo <- pmax(emm$lo, fd$floor_y)
  }
  # Observed series: faint lines under the means; on the log axis zeros are
  # faint points at the floor, not joined to the line (obs_layers()).
  ol <- obs_layers(obs, "week", "yy", "clone_id", if (log_y) obs$val <= 0 else NULL, dark)
  pA <- ggplot2::ggplot() +
    ol$line +
    ggplot2::geom_linerange(data = emm, ggplot2::aes(.data$x, ymin = .data$lo, ymax = .data$hi,
                                                     colour = .data$treatment), linewidth = 0.55) +
    ggplot2::geom_line(data = line_rows(emm, "fit", c("trajectory", "treatment")),
                       ggplot2::aes(.data$x, .data$fit, colour = .data$treatment,
                                                group = .data$treatment), linewidth = 0.7) +
    ggplot2::geom_point(data = emm, ggplot2::aes(.data$x, .data$fit, colour = .data$treatment),
                        size = 1.6) +
    ggplot2::facet_grid(~ trajectory, labeller = ggplot2::as_labeller(hdr_lab)) +
    ggplot2::scale_colour_manual(values = pal, labels = arm_labs, name = NULL, drop = FALSE) +
    ol$points +
    ggplot2::scale_x_continuous(breaks = weeks) +
    ggplot2::labs(x = x_time_lab(), tag = "A", y = if (gauss) {
                    paste0(outcome_info(res$data)$name, if (log_y) " (log scale)" else "")
                  } else if (subject) {
                    if (log_y) "% of cells (log scale)" else "% of cells"
                  } else {
                    if (log_y) "Unit frequency (% of sample, log scale)" else "Unit frequency (% of sample)"
                  }) +
    theme_cyclo(base_size, dark) +
    ggplot2::theme(legend.position = "top",
                   legend.text = ggplot2::element_text(size = strip_pt),
                   axis.text = ggplot2::element_text(size = strip_pt * 0.95),
                   strip.text = ggplot2::element_text(face = "bold", size = strip_pt),
                   plot.tag = tag_el, plot.tag.position = "topleft")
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

  # Cell text sits in a strip above each panel, never over the data: the
  # significant estimate where there is one (wrapped after its comma), then the
  # model(s) detecting a difference and the units (subjects) in that arm (shortened to
  # "n=k" when the column is narrow). Every strip in a row has the same number
  # of lines, so the counts line up across the row.
  cell_pt <- strip_pt
  cell_px <- col_px - 4
  # A dagger marks text that rests on a fit that did not converge (caption).
  bad <- lapply(as.character(lb$trajectory), function(tv) nonconverged_models(res, tv))
  dag <- "\u2020"
  tag_bad <- vapply(seq_len(nrow(lb)), function(i) tag_unconverged(lb$tag[i], bad[[i]]), logical(1))
  slope_bad <- vapply(bad, function(b) "continuous" %in% b, logical(1))
  ab <- paste0("/", tu()$abbr)
  lb$label <- ifelse(lb$show & lb$sig & slope_bad, sub(paste0(ab, ","), paste0(ab, dag, ","), lb$label,
                                                         fixed = TRUE), lb$label)
  # Several significant DiD weeks share one line where the column is wide
  # enough ("wk 3: 1.83, P < 0.001; wk 6: ..."), else one week per line.
  joined <- gsub("\n", "; ", lb$label, fixed = TRUE)
  one_line <- lb$show & grepl("\n", lb$label, fixed = TRUE) & text_px(joined, cell_pt) <= cell_px
  lb$label[one_line] <- joined[one_line]
  lb$label <- ifelse(lb$show, wrap_px(lb$label, cell_px, cell_pt, FALSE, commas = TRUE), "")
  nouns <- vapply(lb$n_units, function(n) unit_noun(analysis_structure(res), n), character(1))
  tag_pre <- ifelse(is.na(lb$tag), "", paste0(lb$tag, ifelse(tag_bad, dag, ""), ", "))
  foot <- paste0(tag_pre, sprintf("%d %s", lb$n_units, nouns))
  if (any(text_px(foot, cell_pt) > cell_px)) foot <- paste0(tag_pre, sprintf("n=%d", lb$n_units))
  lb$foot <- wrap_px(foot, cell_px, cell_pt, FALSE, commas = TRUE)
  split_lines <- function(x) if (!nzchar(x)) character(0) else strsplit(x, "\n", fixed = TRUE)[[1]]
  n_of <- function(x) vapply(x, function(v) length(split_lines(v)), integer(1))
  # Pad at the top, per arm row: the counts share the bottom line and each
  # estimate sits directly above its count.
  lb$strip <- NA_character_
  for (a in unique(lb$arm)) {
    i <- which(lb$arm == a)
    n_tot <- max(n_of(lb$label[i]) + n_of(lb$foot[i]))
    lb$strip[i] <- vapply(i, function(j) {
      l <- c(split_lines(lb$label[j]), split_lines(lb$foot[j]))
      paste(c(rep("", n_tot - length(l)), l), collapse = "\n")
    }, character(1))
  }

  # Shared y range for every arm row (log2), with a small margin: no text is
  # drawn inside the panels.
  if (ratio) {
    yr <- log2(range(c(cv$lo, cv$hi, dd$lo, dd$hi, 1), na.rm = TRUE, finite = TRUE))
    yr <- pmin(pmax(yr, -6), 6)
    span <- max(diff(yr), 1)
    ylim <- 2^(yr + c(-0.06, 0.06) * span)
    step <- if (span > 6) 2 else 1
    ybreaks <- 2^seq(floor(yr[1]), ceiling(yr[2]), by = step)
    if (span < 2.5) {   # narrow range: add intermediate ratios so the axis has ticks
      fine <- c(0.25, 1 / 3, 0.5, 2 / 3, 0.8, 1, 1.25, 1.5, 2, 3, 4)
      ybreaks <- fine[log2(fine) >= yr[1] - 0.1 & log2(fine) <= yr[2] + 0.1]
    }
  } else {
    # Differences (untransformed Gaussian outcome): linear axis through 0.
    yr <- range(c(cv$lo, cv$hi, dd$lo, dd$hi, 0), na.rm = TRUE, finite = TRUE)
    span <- max(diff(yr), 1e-8)
    ylim <- yr + c(-0.06, 0.06) * span
    ybreaks <- pretty(yr, n = 5)
  }
  xr <- range(weeks); xpad <- 0.06 * max(diff(xr), 1)
  x_left <- xr[1] - xpad; x_right <- xr[2] + xpad
  # Row B y title (fig3_axis_title()), shared by the arm rows (collected by
  # patchwork): wrapped at word boundaries to about the height of those rows.
  ytitle <- fig3_axis_title(scale, rw, fig3_rows_span(W, n_tr, length(fd$non_ref)), base_size)

  row_plot <- function(a, first, last) {
    col <- arm_pal[[a]]
    # Text in the arm's hue, darkened (light mode) or lightened (dark mode)
    # to at least 4.5:1 on the background; the marks keep the arm colour.
    txt_col <- readable_col(col, bg_col(dark))
    c1 <- cv[cv$arm == a, , drop = FALSE]; d1 <- dd[dd$arm == a, , drop = FALSE]
    l1 <- lb[lb$arm == a, , drop = FALSE]
    strip_lab <- stats::setNames(l1$strip, as.character(l1$trajectory))
    strip_lab <- strip_lab[trajs]
    strip_lab[is.na(strip_lab)] <- ""
    names(strip_lab) <- trajs
    ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = nul, colour = line_col(dark), linewidth = 0.35) +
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
                          colour = col, fill = bg_col(dark), size = 2.3, stroke = 0.8) +
      ggplot2::geom_point(data = an[an$arm == a, , drop = FALSE], ggplot2::aes(.data$week, nul),
                          colour = line_col(dark), shape = 21, fill = bg_col(dark), size = 1.6) +
      ggplot2::facet_grid(~ trajectory, labeller = ggplot2::as_labeller(strip_lab), drop = FALSE) +
      ggplot2::scale_alpha_manual(values = c(sig = 0.30, ns = 0.12), guide = "none") +
      ggplot2::scale_linetype_manual(values = c(sig = "solid", ns = "dashed"), guide = "none") +
      ggplot2::scale_shape_manual(values = sig_shape, guide = "none") +
      ggplot2::scale_x_continuous(breaks = weeks, expand = ggplot2::expansion(0)) +
      (if (ratio) ggplot2::scale_y_continuous(trans = "log2", breaks = ybreaks,
                                  labels = function(x) format(signif(x, 2), drop0trailing = TRUE,
                                                              trim = TRUE))
       else ggplot2::scale_y_continuous(breaks = ybreaks)) +
      ggplot2::coord_cartesian(xlim = c(x_left, x_right), ylim = ylim, expand = FALSE,
                               clip = "on") +
      ggplot2::labs(title = rowlab[[a]], tag = if (first) "B" else NULL,
                    x = if (last) x_time_lab() else NULL, y = ytitle) +
      theme_cyclo(base_size, dark) +
      ggplot2::theme(strip.text.x = ggplot2::element_text(colour = txt_col, face = "plain",
                                                          size = cell_pt, hjust = 0, vjust = 1,
                                                          lineheight = 0.95,
                                                          margin = ggplot2::margin(2, 0, 3, 0)),
                     plot.title.position = "panel",
                     plot.title = ggplot2::element_text(colour = txt_col, face = "bold",
                                                        size = base_size * 1.05,
                                                        margin = ggplot2::margin(b = 3)),
                     plot.tag = tag_el, plot.tag.position = "topleft",
                     axis.text = ggplot2::element_text(size = strip_pt * 0.95),
                     # Extra room above row B so its "B" sits clear of row A's
                     # x axis and y title.
                     plot.margin = ggplot2::margin(if (first) 26 else 5.5, 5.5, 5.5, 5.5),
                     panel.spacing.x = grid::unit(10, "pt"))
  }
  rowsB <- lapply(seq_along(fd$non_ref), function(i)
    row_plot(fd$non_ref[i], i == 1, i == length(fd$non_ref)))

  # Random effects in words ("random intercepts for unit and subject"), no
  # model code.
  re <- sub("^Random (intercepts?): ", "random \\1 for ", sub(" \\[.*\\]$", "", analysis_re_label(res)))
  # patchwork annotations do not wrap: wrap them to the drawn (or export)
  # width at the sizes set in the annotation theme below.
  title_pt <- base_size * 1.15; sub_pt <- base_size * 0.92; cap_pt <- base_size * 0.8
  wrap <- function(x, pt) wrap_px(x, W - 30, pt)
  any_zero <- any(fd$obs$val == 0, na.rm = TRUE)
  floor_txt <- format(signif(fd$floor_y, 2))
  oi <- outcome_info(res$data)
  a_txt <- if (gauss) paste0("A:\u00a0observed ", oi$name, " per ", unit_word,
                             " (grey) with difference-in-differences (DiD) marginal ",
                             if (identical(oi$type, "log")) "geometric means" else "means",
                             " per arm and ", tu()$pt, ", 95%\u00a0CI. ")
           else paste0("A:\u00a0observed ", unit_word, " frequencies (grey) with difference-in-differences (DiD) marginal means per arm and ", tu()$pt, ", 95%\u00a0CI. ")
  slope_txt <- if (gauss) paste("the", tolower(eff_label(scale, "slope"))) else paste("the slope OR per", tu()$unit)
  zero_txt <- if (gauss) "\nIn A, zero values are drawn as points at a floor of %s on the log scale."
              else "\nIn A, zero counts are drawn as points at a floor of %s%% on the log scale."
  patchwork::wrap_plots(c(list(pA), rowsB), ncol = 1,
                        heights = c(1.6, rep(1, length(rowsB)))) +
    patchwork::plot_layout(axis_titles = "collect") +
    patchwork::plot_annotation(
      title = wrap_px(sprintf("Treatment effects across %s, reference %s, %s\u00a0%s",
                              clusters_phrase(res), arm_label(ref), tu()$pt, format(rw)),
                      W - 30, title_pt, TRUE),
      subtitle = wrap(paste0(
        a_txt,
        "B,\u00a0one row per arm: that arm versus ", arm_label(ref),
        ", continuous-time line with delta-method 95%\u00a0band, DiD points with 95%\u00a0CI."), sub_pt),
      caption = wrap(paste0(
        "Significance: ", if (identical(rule, "raw")) "unadjusted P < 0.05" else
          paste0(HOLM_RULE_TEXT, ", P < 0.05"),
        " (filled / solid = significant, open / dashed = not). Reference arm: ",
        arm_label(ref), "; reference ", tu()$pt, ":\u00a0", format(rw), ". Column headers: number of ",
        unit_noun(analysis_structure(res)), " (number in the reference arm).",
        " Above each panel in B: ",
        slope_txt, " and its P where significant (for DiD-only cells, the significant ",
        tu()$pt, "(s)), then the model(s) detecting a difference (both / slope only / DiD only) and the ",
        unit_noun(analysis_structure(res)), " in that arm.",
        if (nzchar(nc_note <- nonconverged_note(res))) paste0("\n", dag, " ", nc_note, ".") else "",
        if (log_y && any_zero) sprintf(zero_txt, format(signif(fd$floor_y, 2))) else "",
        if (ci_cut) sprintf(" In A, CI limits below %s are cut at %s on the log scale.",
                            floor_txt, floor_txt) else "",
        " Model: ", re, "."), cap_pt),
      theme = ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, colour = muted_col(dark),
                                                                  size = cap_pt),
                             plot.title = ggplot2::element_text(face = "bold", colour = ink_col(dark),
                                                                size = title_pt),
                             plot.subtitle = ggplot2::element_text(colour = muted_col(dark),
                                                                   size = sub_pt),
                             plot.background = ggplot2::element_rect(fill = bg_col(dark), colour = NA)))
}

# Plain-words reading of the row B effect for the "How to read this" panel,
# on the analysis's effect scale (the y-axis title of row B).
fig3_effect_gloss <- function(scale = "odds_ratio") {
  scale <- scale %|0|% "odds_ratio"
  what <- if (identical(scale, "odds_ratio")) "frequency" else "outcome"
  nul <- format(null_of(scale))
  sprintf(paste("In row B, a %s above %s means the %s grew more (or fell less) under that arm",
                "than under the reference arm since the reference %s; below %s, the opposite."),
          tolower(eff_label(scale, "did")), nul, what, tu()$pt, nul)
}

# Row B y title: the DiD effect named as everywhere else in the app
# (eff_label()), then "(week t vs week 0, log scale)". Where the full name
# does not fit `span_px` (the height of the arm rows) on one line, the shorter
# "Ratio of fold changes" moves "geometric means" into the parenthesis. Each
# part wraps at word boundaries only.
fig3_axis_title <- function(scale, ref_week = 0, span_px = NULL, base_size = 13) {
  scale <- scale %|0|% "odds_ratio"
  name <- eff_label(scale, "did")
  gm <- ""
  if (identical(scale, "ratio") && !is.null(span_px) && text_px(name, base_size) > span_px) {
    name <- "Ratio of fold changes"; gm <- "geometric means, "
  }
  paren <- sprintf("(%s%s t vs %s %s%s)", gm, tu()$pt, tu()$pt, format(ref_week),
                   if (is_ratio_scale(scale)) ", log scale" else "")
  paste0(wrap_px(name, span_px, base_size), "\n", wrap_px(paren, span_px, base_size, commas = TRUE))
}
# Height in px of the arm rows' panels (with the gaps between rows), along
# which the shared row B y title runs.
fig3_rows_span <- function(width, n_traj, n_arms) {
  k <- max(1, n_arms)
  k * 1.05 * fig3_col_w(width, n_traj) + (k - 1) * 100
}

# On-screen size of the Figure-3 view. The column width drives the panel
# height up to FIG3_PANEL_CAP px (FIG3_FEW_CAP px with 2 trajectories and
# FIG3_ONE_CAP px with 1, whose wide columns take flatter panels), so few (wide) trajectories give
# compact panels rather than a very tall figure. Row A adds the title, legend and its
# two- or three-line column headers (300 px with the caption); each arm row
# adds its title and the text strips above its panels to the panel itself:
# about FIG3_ROW_TEXT px (up to four strip lines in narrow columns), or
# FIG3_ROW_TEXT_WIDE px in columns at least FIG3_WIDE_COL px wide, whose
# strips take one or two lines.
# www/plot_size.js uses the same formula.
FIG3_MIN_WIDTH <- 900
FIG3_PANEL_CAP <- 240
FIG3_FEW_CAP <- 140
FIG3_ONE_CAP <- 110
FIG3_ROW_TEXT <- 200
FIG3_ROW_TEXT_WIDE <- 150
FIG3_WIDE_COL <- 300
fig3_col_w <- function(width, n_traj)
  min(if (n_traj <= 1) FIG3_ONE_CAP else if (n_traj == 2) FIG3_FEW_CAP else FIG3_PANEL_CAP,
      width / max(1, n_traj))
fig3_height_px <- function(width, n_traj, n_arms) {
  col_w <- fig3_col_w(width, n_traj)
  row_text <- if (width / max(1, n_traj) >= FIG3_WIDE_COL) FIG3_ROW_TEXT_WIDE else FIG3_ROW_TEXT
  round(300 + 1.7 * col_w + max(1, n_arms) * (1.05 * col_w + row_text))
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
