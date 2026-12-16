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
obs_col <- function(dark = FALSE) if (isTRUE(dark)) "#8C949C" else "grey55"
bg_col <- function(dark = FALSE) if (isTRUE(dark)) DARK_BG else "white"
# Observed unit series sit faintly under the fits, so the coloured fits
# dominate: thin lines at low alpha in both modes.
OBS_ALPHA <- 0.16
OBS_LINEWIDTH <- 0.25
# x-axis title of every plot with time on the x axis: the time unit's
# timepoint word ("Week", "Day", "Month", "Time"; tu()).
x_time_lab <- function() tu()$Pt

# Observed series layers. On a log axis a zero has no position: it is drawn
# as a faint point at the floor and the line is not drawn through it, so the
# floor does not read as data trending to zero. A positive value with no
# positive neighbour (no segment to draw) is also a faint point. `d` has the
# columns named by x, y, group; `zero` flags the rows drawn at the floor.
# Returns list(line =, points =): the line layer goes first (under the fits);
# the points layer (NULL when there are none) is added last, so the layer
# indices of the fits do not depend on the data. The points are tiny, faint
# and at the floor, below the fits.
# Rows of a line layer whose series (`group`: one or more columns) has at
# least two drawn values. A series with one value draws no line anyway, and
# ggplot2 says "Each group consists of only one observation" when every
# series in a panel is like that (an arm seen at one week only, or a mean
# left out as not estimable); its point is drawn by a point layer.
line_rows <- function(d, y, group) {
  d <- as.data.frame(d)
  if (!nrow(d)) return(d)
  g <- interaction(d[group], drop = TRUE)
  n <- stats::ave(as.numeric(!is.na(d[[y]])), g, FUN = sum)
  d[n >= 2, , drop = FALSE]
}

obs_layers <- function(d, x, y, group, zero = NULL, dark = FALSE) {
  d <- as.data.frame(d)
  if (is.null(zero)) zero <- rep(FALSE, nrow(d))
  d$.zero <- zero %in% TRUE
  d$.yl <- ifelse(d$.zero, NA_real_, d[[y]])
  d <- d[order(d[[group]], d[[x]]), , drop = FALSE]
  g <- as.character(d[[group]])
  nb <- function(k) {   # does the row k steps away (same series) carry a line value?
    i <- seq_len(nrow(d)) + k
    ok <- i >= 1 & i <= nrow(d)
    out <- rep(FALSE, nrow(d))
    out[ok] <- g[i[ok]] == g[ok] & !is.na(d$.yl[i[ok]])
    out
  }
  d$.lone <- !d$.zero & !is.na(d$.yl) & !nb(-1) & !nb(1)
  pts <- d[d$.zero | d$.lone, , drop = FALSE]
  col <- obs_col(dark)
  list(
    line = ggplot2::geom_line(data = line_rows(d, ".yl", group),
                              ggplot2::aes(.data[[x]], .data$.yl, group = .data[[group]]),
                              colour = col, alpha = OBS_ALPHA, linewidth = OBS_LINEWIDTH, na.rm = TRUE),
    points = if (nrow(pts)) ggplot2::geom_point(data = pts, ggplot2::aes(.data[[x]], .data[[y]]),
                                                colour = col, alpha = 2 * OBS_ALPHA, size = 0.8,
                                                stroke = 0))
}

# ---- text that fits the rendered plot ------------------------------------------
# On screen every plot is drawn at its output's CSS size with res = 100, so
# 1 pt = 100/72 px. Long text (facet strips, titles, cell labels, legend keys)
# is wrapped to the room it gets, so nothing is clipped in a narrow window.
# Downloads are built outside an output, where the drawn size is unknown: each
# builder then fits its text to its fixed export size (plot_width_or()).
PLOT_RES <- 100

current_plot_dim <- function(which = "width") {
  info <- tryCatch(shiny::getCurrentOutputInfo(), error = function(e) NULL)
  v <- tryCatch(if (is.function(info[[which]])) info[[which]]() else NULL,
                error = function(e) NULL)
  if (is.numeric(v) && length(v) == 1L && is.finite(v) && v > 50) v else NULL
}
current_plot_width <- function() current_plot_dim("width")
current_plot_height <- function() current_plot_dim("height")
# Width (height) to fit text to: the drawn size on screen, else the size the
# plot is exported at (inches x 100: the download handlers and export bundle).
plot_width_or <- function(export_px) current_plot_width() %|0|% export_px
plot_height_or <- function(export_px) current_plot_height() %|0|% export_px

# Width in px of each (single-line) string at `pt` points, measured with the
# font ragg draws with (systemfonts), plus 6% for hinting; a 0.55 em (0.62 em
# bold) per-character estimate if the font cannot be measured.
text_px <- function(x, pt, bold = FALSE) {
  x <- as.character(x)
  if (!length(x)) return(numeric(0))
  w <- tryCatch(suppressWarnings(systemfonts::string_width(
    x, size = pt, res = PLOT_RES, weight = if (isTRUE(bold)) "bold" else "normal")),
    error = function(e) NULL)
  if (is.numeric(w) && length(w) == length(x) && all(is.finite(w))) return(as.numeric(w) * 1.06)
  nchar(x) * pt * PLOT_RES / 72 * (if (isTRUE(bold)) 0.62 else 0.55)
}

# Wrap every line of every string to `px` pixels at `pt` points: break at
# spaces, and split a single word (after a hyphen, underscore or slash only)
# if it is wider than px on its own.
# Lines are balanced, not filled greedily: the fewest lines that fit, with the
# breaks chosen so the lines are as even as possible. So a short last word
# ("ORs,", "0") is never left alone on a line when a more even split fits.
# commas = TRUE (short labels) prefers breaks after commas, so
# "Expanding, peak wk 6" wraps as "Expanding," / "peak wk 6". px = NULL (size
# unknown, as for downloads) returns x unchanged.
wrap_px <- function(x, px, pt, bold = FALSE, commas = FALSE) {
  if (is.null(x) || !length(x) || is.null(px) || !length(px) || !is.finite(px)) return(x)
  px <- max(px, 30)
  wd <- function(s) text_px(s, pt, bold)
  sp <- wd("a a") - wd("aa")
  # Tokens: the words, with a word wider than px split after a hyphen,
  # underscore or slash (a piece is glued to the one before, no space). A word
  # with no such break stays whole and may overflow on a line of its own.
  pieces_of <- function(s) {
    if (wd(s) <= px) return(s)
    p <- strsplit(s, "(?<=[-_/])(?=[^-_/])", perl = TRUE)[[1]]
    if (length(p) < 2) s else p
  }
  # Balanced breaks: the fewest lines, then the least sum of squared slack
  # over every line (the last included, so it is not left nearly empty), plus
  # a penalty for a break that is not after a comma when commas = TRUE.
  balance <- function(words) {
    tok <- character(0); glued <- logical(0)
    for (w in words) {
      p <- pieces_of(w)
      tok <- c(tok, p); glued <- c(glued, FALSE, rep(TRUE, length(p) - 1L))
    }
    n <- length(tok)
    if (n < 2) return(tok)
    tw <- wd(tok)
    gap <- ifelse(glued, 0, sp)          # space before token i on the same line
    comma_end <- grepl(",$", tok)
    pen <- if (commas) (0.45 * px)^2 else 0
    lines_best <- c(0, rep(Inf, n)); cost_best <- c(0, rep(Inf, n)); from <- integer(n + 1)
    for (j in seq_len(n)) {
      w <- 0
      for (i in j:1) {
        w <- w + tw[i] + (if (i < j) gap[i + 1] else 0)
        if (w > px && i < j) break
        prev_l <- lines_best[i]; if (!is.finite(prev_l)) next
        c_line <- max(0, px - w)^2 +
          (if (j < n && !comma_end[j]) pen else 0)
        l <- prev_l + 1; cst <- cost_best[i] + c_line
        if (l < lines_best[j + 1] || (l == lines_best[j + 1] && cst < cost_best[j + 1])) {
          lines_best[j + 1] <- l; cost_best[j + 1] <- cst; from[j + 1] <- i
        }
      }
    }
    out <- character(0); j <- n
    while (j > 0) {
      i <- from[j + 1]
      seg <- tok[i:j]; g <- glued[i:j]
      s <- seg[1]
      for (k in seq_along(seg)[-1]) s <- paste0(s, if (g[k]) "" else " ", seg[k])
      out <- c(s, out); j <- i - 1
    }
    out
  }
  # Never leave punctuation alone on a line: join it to the line above.
  glue_punct <- function(lines) {
    out <- character(0)
    for (l in lines) {
      if (length(out) && grepl("^[[:punct:]]+$", l)) out[length(out)] <- paste0(out[length(out)], l)
      else out <- c(out, l)
    }
    out
  }
  one_line <- function(l) {
    if (!nzchar(l) || wd(l) <= px) return(l)
    words <- strsplit(l, " ", fixed = TRUE)[[1]]
    words <- words[nzchar(words)]
    glue_punct(balance(words))
  }
  out <- vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return(s)
    paste(unlist(lapply(strsplit(s, "\n", fixed = TRUE)[[1]], one_line)), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
  names(out) <- names(x)
  out
}
n_lines <- function(x) if (!length(x)) 0L else
  max(1L, lengths(regmatches(x, gregexpr("\n", x, fixed = TRUE))) + 1L)

# Plot and panel backgrounds match the page: white in light mode, bslib's dark
# body background (#1D1F21) in dark mode, with light text and gridlines.
# Titles and captions start at the plot's left edge, so their room is the
# whole plot width whatever the axis labels.
theme_cyclo <- function(base = 13, dark = FALSE) {
  dark <- isTRUE(dark)
  th <- ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.caption.position = "plot",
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

# ---- drawing at the final size ---------------------------------------------------
# Plot heights are set in the browser (set_plot_height(), www/plot_size.js);
# a render that starts before the browser has applied the new height would
# draw at the old size and then snap to the new one. These guards hold the
# render (req(cancelOutput = TRUE): the output keeps what it shows) until the
# output reports the height it was given, so the first image is final. If the
# browser never reports that height (for example an outdated cached
# plot_size.js), the plot is drawn anyway after `wait_ms`.
plot_height_ready <- function(session, id, px) {
  h <- session$clientData[[paste0("output_", session$ns(id), "_height")]]
  is.numeric(h) && length(h) == 1L && is.finite(px) && abs(h - round(px)) <= 2
}
plot_size_guard <- function(session, id, px, wait_ms = 1500) {
  # No browser behind a test session (shiny::testServer): nothing to wait for.
  root <- tryCatch(session$rootScope(), error = function(e) session)
  if (inherits(root, "MockShinySession")) return(invisible(TRUE))
  waits <- session$userData$cyclo_size_wait
  if (is.null(waits)) waits <- session$userData$cyclo_size_wait <- new.env()
  key <- paste(session$ns(id), round(px))
  if (plot_height_ready(session, id, px)) {
    if (exists(key, envir = waits, inherits = FALSE)) rm(list = key, envir = waits)
    return(invisible(TRUE))
  }
  # A wait left over from an earlier visit (tab hidden meanwhile) starts anew.
  t0 <- get0(key, envir = waits, inherits = FALSE)
  el <- if (is.null(t0)) Inf else as.numeric(difftime(Sys.time(), t0, units = "secs")) * 1000
  if (el > wait_ms + 3000) { assign(key, t0 <- Sys.time(), envir = waits); el <- 0 }
  if (el >= wait_ms) return(invisible(TRUE))
  shiny::invalidateLater(250)
  shiny::req(FALSE, cancelOutput = TRUE)
}

# ---- random effects in words ---------------------------------------------------
# Plain words for an lme4 random-effects string as fitted by cyclotraj, e.g.
# "(1 | clone_id) + (1 | patient_id)" -> "Intercepts for unit and subject".
# subject = TRUE: one series per subject, so clone_id is the subject. A term
# the app does not build returns the string unchanged.
re_words <- function(re, subject = FALSE) {
  vapply(as.character(re), function(r) {
    if (is.na(r) || !nzchar(r)) return(r)
    terms <- regmatches(r, gregexpr("\\([^()]*\\)", r))[[1]]
    if (!length(terms)) return(r)
    who <- c(clone_id = if (isTRUE(subject)) "subject" else "unit", patient_id = "subject")
    int <- character(0); slp <- character(0); tt <- FALSE
    for (t in terms) {
      m <- regmatches(t, regexec("^\\(\\s*(.*?)\\s*\\|\\s*([A-Za-z_.]+)\\s*\\)$", t))[[1]]
      if (length(m) != 3 || !m[3] %in% names(who)) return(r)
      g <- who[[m[3]]]; lhs <- gsub("\\s+", "", m[2])
      if (identical(lhs, "1")) int <- c(int, g)
      else if (identical(lhs, "0+timepoint_num")) slp <- c(slp, g)
      else if (grepl("^0\\+\\.tt_", lhs)) tt <- TRUE
      else return(r)
    }
    and <- function(x) paste(unique(x), collapse = " and ")
    parts <- c(if (length(int)) sprintf("%s for %s", if (length(unique(int)) > 1) "intercepts" else "intercept", and(int)),
               if (length(slp)) sprintf("%s for %s", if (length(unique(slp)) > 1) "slopes" else "slope", and(slp)),
               if (tt) "subject-level treatment by time")
    out <- paste(parts, collapse = "; ")
    paste0(toupper(substr(out, 1, 1)), substr(out, 2, nchar(out)))
  }, character(1), USE.NAMES = FALSE)
}

# ---- Summary-table heatmap: the primary test per cluster x arm -------------
# Each tile prints and marks ONE P value: the primary 1-df Wald (Gaussian: t)
# test of the arm-versus-reference interaction term, under the active rule
# (Holm within each model and trajectory, or unadjusted). So the tiles agree
# with the Summary table's P column and its Tag:
#   continuous: the slope term (Holm family K-1), the table's P column exactly;
#   did: the arm's week terms (Holm family (K-1)(T-1)); the tile shows the
#        smallest P and its week, significant exactly when the Tag counts DiD.
# The joint (omnibus) tests are secondary and stay in the tables. `test` is
# kept for backward compatibility and ignored.
rule_p_head <- function(rule) if (identical(rule, "raw")) "P (raw)" else "P (Holm)"
heatmap_df <- function(res, model = "continuous", test = "int", rule = "holm") {
  eff <- res$effects
  if (is.null(eff) || !nrow(eff)) return(NULL)
  did <- identical(model, "did")
  e <- eff[eff$model == (if (did) "did" else "slope"), , drop = FALSE]
  if (!nrow(e)) return(NULL)
  e <- apply_rule(e, if (identical(rule, "raw")) "raw" else "holm")
  # One row per trajectory x arm: its smallest P under the rule (ties: smaller
  # raw P, then earlier week).
  e <- e[order(e$trajectory, e$arm, e$p_rule, e$p_raw, e$time), , drop = FALSE]
  om <- e[!duplicated(e[, c("trajectory", "arm")]), , drop = FALSE]
  om$treatment <- om$arm
  om$p <- om$p_rule
  om$week <- if (did) om$time else NA
  # Arrow: sign(effect - null) of the term shown. On the model scale that is
  # the sign of the estimate, for odds ratios, ratios and differences alike.
  om$glyph <- ifelse(is.na(om$log_or), "", ifelse(om$log_or >= 0, GLYPH_UP, GLYPH_DOWN))
  om$neglogp <- -log10(pmax(om$p, 1e-16))
  arms <- arm_display_order(levels(res$data$treatment), levels(res$data$treatment)[1])[-1]
  om$arm_lab <- factor(arm_label(om$treatment),
                       levels = unique(arm_label(arms)))
  om$trajectory <- factor(om$trajectory, levels = rev(natural_order(om$trajectory)))
  om$p_txt <- ifelse(!row_estimable(om), NE_TEXT, paste(rule_p_head(rule),
                    ifelse(fmt_p(om$p) == "< 0.001", "< 0.001", paste("=", fmt_p(om$p)))))
  om$star <- ifelse(om$sig, " *", "")
  om$wk_txt <- if (did) ifelse(is.na(om$week), "", paste0("\n", tu()$pt, " ", format(om$week))) else ""
  # Tiles from a model that did not converge carry a dagger (caption note).
  om$unconv <- vapply(as.character(om$trajectory), function(tv)
    (if (did) "did" else "continuous") %in% nonconverged_models(res, tv), logical(1),
    USE.NAMES = FALSE)
  om$star <- paste0(om$star, ifelse(om$unconv, " \u2020", ""))
  om$lab <- paste0(trimws(paste(om$glyph, om$p_txt)), om$star, om$wk_txt)
  rownames(om) <- NULL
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
                                 rule = "holm", dark = FALSE, width_px = plot_width_or(800)) {
  d <- heatmap_df(res, model, test, rule)
  if (is.null(d)) return(empty_plot("No fitted clusters to show.", dark))
  # Tile width: the plot less the trajectory labels and the colour legend. A
  # tile too narrow for "glyph P (Holm) = x *" puts the P on its own line;
  # arm names wrap.
  tile_px <- if (is.null(width_px)) NULL else (width_px - 70 - 150) / max(1, nlevels(d$arm_lab))
  first_line <- sub("\n.*$", "", d$lab)
  if (!is.null(tile_px) && any(text_px(first_line, 9.1) > tile_px - 8))
    d$lab <- paste0(trimws(paste0(d$glyph, d$star)), "\n", d$p_txt, d$wk_txt)
  levels(d$arm_lab) <- wrap_px(levels(d$arm_lab), tile_px, 9.6)
  tw <- if (is.null(width_px)) NULL else width_px - 16
  ref <- levels(res$data$treatment)[1]
  test_w <- if (is_gaussian(res)) "t" else "Wald"
  p_head <- rule_p_head(rule)
  raw <- identical(rule, "raw")
  # Short subtitle naming the one test every tile prints and marks.
  test_txt <- if (model == "did")
    sprintf("Arm-by-%s terms: 1-df %s tests, %s; each tile shows the smallest P", tu()$pt, test_w,
            if (raw) "unadjusted" else paste("Holm across arms and", tu()$pts))
  else sprintf("Slope versus reference: 1-df %s test, %s", test_w,
               if (raw) "unadjusted" else "Holm across arms")
  model_txt <- if (model == "did") "Difference-in-differences model" else "Continuous-time model"
  lo <- if (dark) "#25302F" else "#EAF2F1"
  hi <- if (dark) "#5CC8BA" else .teal
  # Tile text: whichever of the two inks contrasts more with the tile's fill.
  # Colour scale from P = 1 (palest) to the smallest P shown, but never
  # shorter than P = 0.01: when nothing is significant (e.g. every P = 1) a
  # zero-width scale would paint every tile the middle shade.
  top <- suppressWarnings(max(d$neglogp, na.rm = TRUE))
  fill_hi <- max(if (is.finite(top)) top else 0, 2)
  fills <- scales::seq_gradient_pal(lo, hi)(pmin(1, pmax(0, d$neglogp / fill_hi)))
  inks <- c(if (dark) "#0E1414" else "white", ink_col(dark))
  txt_col <- vapply(seq_len(nrow(d)), function(i) {
    if (is.na(fills[i])) return(inks[2])
    inks[which.max(vapply(inks, contrast_ratio, numeric(1), b = fills[i]))]
  }, character(1))
  ggplot2::ggplot(d, ggplot2::aes(.data$arm_lab, .data$trajectory, fill = .data$neglogp)) +
    ggplot2::geom_tile(colour = bg_col(dark), linewidth = 1.1) +
    # outline of the significant tiles (none: no layer, which would warn
    # about an empty linetype)
    (if (any(d$sig)) ggplot2::geom_tile(data = d[d$sig, , drop = FALSE], fill = NA,
                       colour = ink_col(dark), linewidth = 0.9, width = 0.94, height = 0.9,
                       linetype = ifelse(d$unconv[d$sig], "dashed", "solid"))) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lab), size = 3.2, lineheight = 0.95,
                       colour = txt_col) +
    ggplot2::scale_fill_gradient(low = lo, high = hi, limits = c(0, fill_hi),
                                 name = sprintf("stronger evidence\n(-log10 %s)", p_head)) +
    ggplot2::scale_y_discrete(labels = cluster_label) +
    ggplot2::labs(x = sprintf("Arm versus %s", arm_label(ref, ref)), y = NULL,
                  title = model_txt, subtitle = wrap_px(test_txt, tw, 12),
                  caption = wrap_px(paste0(sprintf("%s higher / %s lower than reference.  Outlined, *: %s < 0.05.",
                                            GLYPH_UP, GLYPH_DOWN, p_head),
                                            if (any(d$unconv)) {
                                              nct <- setdiff(natural_order(unique(as.character(d$trajectory[d$unconv]))), "all")
                                              sprintf("  \u2020 Not converged%s.",
                                                      if (length(nct)) paste0(": ", paste(nct, collapse = ", ")) else "")
                                            } else ""), tw, 9.6)) +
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
                     log_y = FALSE, dark = FALSE, width_px = plot_width_or(700)) {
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
  # Facet strips: "arm (n=k)" on one line when every strip fits its panel,
  # otherwise the arm name wrapped to the panel with the count on its own line.
  ncol_f <- ceiling(sqrt(length(levs)))
  strip_px <- if (is.null(width_px)) NULL else (width_px - 85) / ncol_f - 10
  arm_txt <- arm_label(levs, ref); n_txt <- sprintf("(n=%d)", as.integer(ncl[levs]))
  one <- paste(arm_txt, n_txt)
  newlab <- stats::setNames(if (is.null(strip_px) || all(text_px(one, 9.6, TRUE) <= strip_px)) one
                            else paste0(wrap_px(arm_txt, strip_px, 9.6, TRUE), "\n", n_txt), levs)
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
  # Difference-in-differences fit: nothing drawn in a degenerate arm-by-week
  # cell (complete separation; its interval spans 0 to 100%), so it cannot
  # stretch the axis, and no point at the floor reads as a real collapse
  # (the Summary figure leaves it out too). The line breaks there.
  ne_cell <- rep(FALSE, nrow(pred))
  if (!is_cont) {
    cells <- tryCatch(model_degenerate_cells(model_obj), error = function(e) NULL)
    if (!is.null(cells) && nrow(cells))
      ne_cell <- paste(pred$treatment, as.character(pred$timepoint_num), sep = "\r") %in%
        paste(cells$treatment, cells$timepoint, sep = "\r")
    pred$lower[ne_cell] <- NA; pred$upper[ne_cell] <- NA; pred$fitted[ne_cell] <- NA
  }
  fl <- NA_real_
  zero <- NULL
  if (isTRUE(log_y)) {
    fl <- log_floor(c(obs$perc, pred$lower, pred$fitted[!ne_cell]))
    zero <- !is.na(obs$perc) & obs$perc <= 0
    obs$perc <- pmax(obs$perc, fl)
    pred$lower <- pmax(pred$lower, fl)
    pred$fitted <- pmax(pred$fitted, fl)
  }
  pal <- arm_palette(levs, dark)
  lt <- if (is_cont) "solid" else "dashed"
  ol <- obs_layers(obs, "timepoint_num", "perc", "clone_id", zero, dark)
  p <- ggplot2::ggplot() +
    ol$line +
    ggplot2::geom_ribbon(data = pred,
      ggplot2::aes(.data$timepoint_num, ymin = .data$lower, ymax = .data$upper,
                   fill = .data$treatment), alpha = 0.22, na.rm = TRUE) +
    ggplot2::geom_line(data = line_rows(pred, "fitted", "treatment"),
      ggplot2::aes(.data$timepoint_num, .data$fitted, colour = .data$treatment),
      linewidth = 1.1, linetype = lt, na.rm = TRUE)
  if (!is_cont) p <- p + ggplot2::geom_point(data = pred,
      ggplot2::aes(.data$timepoint_num, .data$fitted, colour = .data$treatment), size = 2.2,
      na.rm = TRUE)
  if (!is.null(ol$points)) p <- p + ol$points
  tw <- if (is.null(width_px)) NULL else width_px - 16
  p + ggplot2::facet_wrap(~ treatment_label, ncol = ncol_f) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_x_continuous(breaks = fit_x_breaks(obs$timepoint_num, sub_data)) +
    scale_y_freq(log_y) +
    ggplot2::labs(title = wrap_px(title, tw, 14.4, TRUE),
      subtitle = wrap_px(sprintf("Pointwise 95%% CI; reference %s, %s %s",
                                 arm_label(ref), tu()$pt, levels(sub_data$timepoint_cat)[1]), tw, 12),
      caption = {
        cap <- c(if (isTRUE(log_y)) sprintf("Log scale; zero values drawn as points at %s%%.",
                                            format(signif(fl, 2))),
                 if (any(ne_cell)) sprintf("Nothing drawn where an arm's counts are all 0 (or all at the total) at a %s: not estimable.", tu()$pt))
        if (length(cap)) wrap_px(paste(cap, collapse = " "), tw, 9.6) else NULL
      },
      x = x_time_lab(), y = ylab) +
    theme_cyclo(12, dark)
}

# ---- Explore forest: arm vs reference, slope OR/week and DiD per week ---------
forest_df <- function(eff, rule = "holm", ref_week = 0, scale = "odds_ratio") {
  binom <- identical(scale %|0|% "odds_ratio", "odds_ratio")
  f <- tu()
  did_panel <- if (binom) sprintf("Difference-in-differences (DiD): ratio of ORs, %s t vs %s %s", f$pt, f$pt, format(ref_week))
    else sprintf("Difference-in-differences (DiD): %s, %s t vs %s %s", tolower(eff_label(scale, "did")), f$pt, f$pt, format(ref_week))
  slope_panel <- if (binom) paste("Continuous-time: OR per", f$unit)
    else sprintf("Continuous-time: %s", tolower(eff_label(scale, "slope")))
  if (is.null(eff) || !nrow(eff)) return(NULL)
  e <- apply_rule(eff, rule)
  e$panel <- ifelse(e$model == "slope", slope_panel, did_panel)
  e$panel <- factor(e$panel, levels = c(slope_panel, did_panel))
  e$row <- ifelse(e$model == "slope", arm_label(e$arm),
                  sprintf("%s, %s %s", arm_label(e$arm), f$pt_abbr, trimws(format(e$time))))
  e
}

# Breaks of a ratio (log) axis in the forests. scales' log breaks can leave a
# whole side of 1 unlabeled on a narrow range (0.78 to 1.45 gets 0.7, 0.8,
# 0.9, 1, 2: nothing between 1 and the right edge), so then, on a range of
# less than a factor of 10, pretty breaks are used instead (0.8, 1, 1.2, 1.4).
log_axis_breaks <- function(lims) {
  lims <- lims[is.finite(lims) & lims > 0]
  if (length(lims) < 2) return(numeric(0))
  lims <- range(lims)
  b <- scales::breaks_log(n = 6)(lims)
  inside <- b[b >= lims[1] & b <= lims[2]]
  bare <- (lims[2] > 1.02 && !any(inside > 1)) || (lims[1] < 1 / 1.02 && !any(inside < 1))
  if (bare && lims[2] / lims[1] <= 10) {
    p <- pretty(lims, n = 5)
    b <- p[p > 0]
  }
  b
}

# x position of a "not estimable" label in a forest panel: the middle of the
# estimable intervals and the null line (geometric middle on a ratio scale),
# so the words sit inside the panel.
ne_label_x <- function(ok, scale = "odds_ratio") {
  nul <- null_of(scale)
  v <- c(nul, ok$lo, ok$hi)
  ratio <- is_ratio_scale(scale)
  v <- v[is.finite(v) & (!ratio | v > 0)]
  if (ratio) exp(mean(range(log(v)))) else mean(range(v))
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

# Rows, wrapped labels and titles of the forest, shared by the plot and its
# height (forest_plot_height()), so the height follows the label line count.
# Row labels get at most 30% of the width each (both panels carry their own);
# each facet strip gets what is left of its half. Too wide: the arm name
# wraps, and DiD rows put the week on a line of its own under it.
forest_layout <- function(eff, ref, rule = "holm", ref_week = 0, scale = "odds_ratio",
                          width_px = NULL) {
  scale <- scale %|0|% "odds_ratio"
  e <- forest_df(eff, rule, ref_week, scale)
  if (is.null(e)) return(NULL)
  if (!is.null(width_px)) {
    lim <- 0.3 * width_px
    sl <- e$model == "slope"
    e$row[sl] <- wrap_px(e$row[sl], lim, 9.6)
    if (any(text_px(e$row[!sl], 9.6) > lim))
      e$row[!sl] <- sprintf("%s\n%s %s", wrap_px(arm_label(e$arm[!sl]), lim, 9.6),
                            tu()$pt_abbr, format(e$time[!sl]))
  }
  ylab_px <- 10 + max(vapply(strsplit(e$row, "\n", fixed = TRUE),
                             function(l) max(text_px(l, 9.6)), numeric(1)))
  panel_px <- if (is.null(width_px)) NULL else (width_px - 2 * ylab_px - 20) / 2
  levels(e$panel) <- wrap_px(levels(e$panel), panel_px, 9.6, TRUE, commas = TRUE)
  x_lab <- switch(scale,
    odds_ratio = "Odds ratio vs reference (log scale; 1 = no difference)",
    ratio = "Ratio vs reference (log scale; 1 = no difference)",
    difference = "Difference vs reference (0 = no difference)")
  stat_txt <- if (identical(scale, "odds_ratio")) "unadjusted Wald 95% CI" else
    "unadjusted Satterthwaite 95% CI"
  list(e = e, scale = scale,
       x_lab = wrap_px(x_lab, if (is.null(width_px)) NULL else width_px - ylab_px - 20, 12),
       subtitle = wrap_px(sprintf("Each arm versus %s (reference %s %s), %s; filled = %s",
                                  arm_label(ref), tu()$pt, format(ref_week), stat_txt, rule_label(rule)),
                          if (is.null(width_px)) NULL else width_px - 16, 12))
}

plot_forest_vs_ref <- function(eff, ref, rule = "holm", ref_week = 0, dark = FALSE,
                               scale = "odds_ratio", width_px = plot_width_or(1000)) {
  lay <- forest_layout(eff, ref, rule, ref_week, scale, width_px)
  if (is.null(lay)) return(empty_plot("No effects to show.", dark))
  e <- lay$e; scale <- lay$scale
  arms <- arm_display_order(e$arm, ref)
  pal <- arm_palette(c(ref, arms), dark)   # full arm set: colours match the other plots
  e$row <- factor(e$row, levels = rev(unique(e$row[order(match(e$arm, arms), e$model != "slope", e$time)])))
  e$sig_lab <- sig_factor(e$sig, rule)
  # Not estimable rows: no point or interval, the words at the null line.
  est <- row_estimable(e)
  ne <- e[!est, , drop = FALSE]
  ne$or <- vapply(as.character(ne$panel), function(pn)
    ne_label_x(e[est & as.character(e$panel) == pn, , drop = FALSE], scale), numeric(1))
  e_ok <- e[est, , drop = FALSE]
  # The blank layer trains the y scale on every row before the other layers
  # (the line at the null has no y), so a not estimable row keeps its place
  # (by arm, then time) instead of going to the top.
  ggplot2::ggplot(e_ok, ggplot2::aes(.data$or, .data$row, colour = .data$arm)) +
    ggplot2::geom_vline(xintercept = null_of(scale), linetype = "dashed", colour = line_col(dark)) +
    ggplot2::geom_blank(data = rbind(e_ok, ne), ggplot2::aes(.data$or, .data$row),
                        inherit.aes = FALSE) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lo, xmax = .data$hi,
                                         alpha = .data$sig_lab), linewidth = 0.9,
                            show.legend = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$sig_lab), size = 2.8,
                        fill = bg_col(dark), stroke = 1, show.legend = TRUE) +
    (if (nrow(ne)) ggplot2::geom_text(data = ne, ggplot2::aes(.data$or, .data$row, label = NE_TEXT),
                                       inherit.aes = FALSE, size = 3,
                                       colour = muted_col(dark))) +
    sig_scales(levels(e$sig_lab), dark) +
    ggplot2::scale_colour_manual(values = pal, labels = arm_label(names(pal)),
                                 guide = "none") +
    (if (is_ratio_scale(scale)) ggplot2::scale_x_log10(breaks = log_axis_breaks) else NULL) +
    ggplot2::facet_wrap(~ panel, scales = "free", ncol = 2) +
    ggplot2::labs(x = lay$x_lab, y = NULL, subtitle = lay$subtitle) +
    theme_cyclo(12, dark) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(lineheight = 0.85))
}

# ---- DiD ratio of odds ratios by week (one panel per arm) ---------------------
plot_did_by_week <- function(eff, ref, rule = "holm", ref_week = 0, dark = FALSE,
                             scale = "odds_ratio", width_px = plot_width_or(1000),
                             height_px = plot_height_or(380)) {
  scale <- scale %|0|% "odds_ratio"
  nul <- null_of(scale)
  if (is.null(eff) || !nrow(eff)) return(empty_plot("No effects to show.", dark))
  e <- apply_rule(eff, rule)
  e <- e[e$model == "did", , drop = FALSE]
  if (!nrow(e)) return(empty_plot("No difference-in-differences effects.", dark))
  arms <- arm_display_order(e$arm, ref)
  pal <- arm_palette(c(ref, arms), dark)   # full arm set: colours match the other plots
  # One panel per arm in a single row: strips wrap to the panel width.
  strip_px <- if (is.null(width_px)) NULL else (width_px - 80) / max(1, length(arms)) - 10
  strip <- function(a) wrap_px(sprintf("%s vs %s", arm_label(a), arm_label(ref)), strip_px, 9.6, TRUE)
  e$arm_lab <- factor(strip(e$arm), levels = strip(arms))
  anchor <- data.frame(arm_lab = levels(e$arm_lab), time = as.numeric(ref_week), or = nul)
  anchor$arm_lab <- factor(anchor$arm_lab, levels = levels(e$arm_lab))
  e$sig_lab <- sig_factor(e$sig, rule)
  # Not estimable weeks: no point or interval, the words at the null line.
  est <- row_estimable(e)
  # (vertically in the middle of the estimable intervals and the null line)
  ne <- e[!est, , drop = FALSE]; ne$or <- rep(ne_label_x(e[est, , drop = FALSE], scale), nrow(ne))
  # right-aligned at the last week, so the words stay inside the panel
  ne$hj <- ifelse(ne$time >= max(e$time, na.rm = TRUE), 1, 0.5)
  e <- e[est, , drop = FALSE]
  ggplot2::ggplot(e, ggplot2::aes(.data$time, .data$or, colour = .data$arm)) +
    ggplot2::geom_hline(yintercept = nul, linetype = "dashed", colour = line_col(dark)) +
    (if (nrow(ne)) ggplot2::geom_text(data = ne, ggplot2::aes(.data$time, .data$or, label = "not\nestimable", hjust = .data$hj),
                                       inherit.aes = FALSE, size = 2.8, lineheight = 0.9,
                                       colour = muted_col(dark))) +
    ggplot2::geom_line(data = line_rows(e, "or", "arm"),
                       colour = line_col(dark), linewidth = 0.4, alpha = 0.6) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi,
                                         alpha = .data$sig_lab), linewidth = 0.9,
                            show.legend = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$sig_lab), size = 2.8,
                        fill = bg_col(dark), stroke = 1, show.legend = TRUE) +
    ggplot2::geom_point(data = anchor, ggplot2::aes(.data$time, .data$or), inherit.aes = FALSE,
                        shape = 23, size = 2.2, colour = line_col(dark), fill = bg_col(dark)) +
    sig_scales(levels(e$sig_lab), dark) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_x_continuous(breaks = sort(unique(c(e$time, ne$time, as.numeric(ref_week))))) +
    (if (is_ratio_scale(scale)) ggplot2::scale_y_log10() else NULL) +
    ggplot2::facet_wrap(~ arm_lab, nrow = 1) +
    ggplot2::labs(x = x_time_lab(),
                  y = wrap_px(switch(scale,
                    odds_ratio = sprintf("Ratio of ORs vs %s %s (log scale)", tu()$pt, format(ref_week)),
                    ratio = sprintf("%s vs %s %s (log scale)", eff_label(scale, "did"), tu()$pt, format(ref_week)),
                    difference = sprintf("%s vs %s %s", eff_label(scale, "did"), tu()$pt, format(ref_week))),
                    if (is.null(height_px)) NULL else height_px - 150, 12),
                  subtitle = wrap_px(sprintf(paste0("Change from %s %s in each arm relative to the change in %s.\n",
                                                    "Diamond: reference %s (%s by definition)."),
                                             tu()$pt, format(ref_week), arm_label(ref), tu()$pt, format(nul)),
                                     if (is.null(width_px)) NULL else width_px - 16, 12)) +
    theme_cyclo(12, dark)
}

# ---- Marginal means over time (DiD model) ------------------------------------
plot_emm <- function(tr, ylab = FREQ_YLAB, log_y = FALSE, dark = FALSE,
                     width_px = plot_width_or(700)) {
  e <- as.data.frame(tr$emmeans)
  if (!nrow(e)) return(empty_plot("No marginal means.", dark))
  ref <- levels(tr$did@frame$treatment)[1]
  e$week <- as.numeric(as.character(e$timepoint_cat))
  e$treatment <- factor(as.character(e$treatment),
                        levels = arm_display_order(levels(tr$did@frame$treatment), ref))
  pal <- arm_palette(levels(e$treatment), dark)
  # Legend in two rows: each key gets its share of the width (less the glyph).
  leg_cols <- ceiling(length(pal) / 2)
  labs <- wrap_px(arm_label(names(pal), ref),
                  if (is.null(width_px)) NULL else (width_px - 20) / leg_cols - 45, 9.6)
  tw <- if (is.null(width_px)) NULL else width_px - 16
  shapes <- stats::setNames(c(16, 17, 15, 18, 3, 4, 8)[seq_along(pal)], names(pal))
  if (is.null(e$prob)) {
    # Gaussian fits: outcome-scale means (geometric means when logged), no floor
    e$y <- if (!is.null(e$response)) e$response else e$emmean
    e$lo <- e$lower.CL; e$hi <- e$upper.CL
    log_y <- FALSE
  } else {
    e$y <- 100 * e$prob; e$lo <- 100 * e$asymp.LCL; e$hi <- 100 * e$asymp.UCL
  }
  # Degenerate arm-by-week cells (complete separation): no band and no point,
  # so the 0 to 100% interval cannot stretch the axis and the mean is left
  # out as in the Summary figure; the line breaks there.
  ne_cell <- !tryCatch(emm_estimable(tr), error = function(err) rep(TRUE, nrow(e)))
  if (length(ne_cell) != nrow(e)) ne_cell <- rep(FALSE, nrow(e))
  e$lo[ne_cell] <- NA; e$hi[ne_cell] <- NA; e$y[ne_cell] <- NA
  fl <- NA_real_
  if (isTRUE(log_y)) {
    fl <- log_floor(c(e$y[!ne_cell], e$lo))
    e$lo <- pmax(e$lo, fl); e$y <- pmax(e$y, fl)
  }
  ggplot2::ggplot(e, ggplot2::aes(.data$week, .data$y,
                                  colour = .data$treatment, fill = .data$treatment)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                         alpha = 0.12, colour = NA, na.rm = TRUE) +
    ggplot2::geom_line(data = line_rows(e, "y", "treatment"), linewidth = 1.1, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$treatment), size = 2.4, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = pal, labels = labs, name = NULL) +
    ggplot2::scale_fill_manual(values = pal, labels = labs, name = NULL) +
    ggplot2::scale_shape_manual(values = shapes, labels = labs, name = NULL) +
    ggplot2::scale_x_continuous(breaks = sort(unique(e$week))) +
    scale_y_freq(log_y) +
    ggplot2::labs(x = x_time_lab(), y = ylab,
                  title = "Marginal means",
                  subtitle = wrap_px("Estimated marginal means (difference-in-differences model), pointwise 95% CI", tw, 12),
                  caption = {
                    cap <- c(if (isTRUE(log_y)) sprintf("Log scale; values below %s%% drawn at the floor.",
                                                        format(signif(fl, 2))),
                             if (any(ne_cell)) "Not drawn where a mean is not estimable (all counts 0 or all at the total).")
                    if (length(cap)) wrap_px(paste(cap, collapse = " "), tw, 9.6) else NULL
                  }) +
    theme_cyclo(12, dark) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2))
}

# ---- One arm's slope effect across clusters --------------------------------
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

plot_arm_across <- function(res, arm, rule = "holm", dark = FALSE,
                            width_px = plot_width_or(800)) {
  d <- arm_across_df(res, arm, rule)
  ref <- levels(res$data$treatment)[1]
  if (is.null(d)) return(empty_plot(sprintf("No slope effects available for %s.",
                                            arm_label(arm)), dark))
  col <- arm_palette(unique(c(levels(res$data$treatment), arm)), dark)[[arm]]
  scale <- res_scale(res)
  ratio <- is_ratio_scale(scale)
  d$sig_lab <- sig_factor(d$sig, rule)
  d$tag_txt <- ifelse(is.na(d$tag), "", d$tag)
  # Not estimable rows: no point or interval, the words at the null line.
  est <- row_estimable(d)
  ne <- d[!est, , drop = FALSE]; ne$or <- rep(ne_label_x(d[est, , drop = FALSE], scale), nrow(ne))
  # Tag text just right of the widest interval, 3% of the axis range beyond it
  # on the axis's own (log or linear) scale, inside the 30% right expansion.
  tf <- if (ratio) log10 else identity
  itf <- if (ratio) function(v) 10^v else identity
  xv <- tf(c(d$lo, d$hi)); xv <- xv[is.finite(xv)]
  xr <- if (length(xv)) range(xv) else rep(tf(null_of(scale)), 2)
  d$tag_x <- itf(xr[2] + 0.03 * max(diff(xr), 1e-6))
  x_lab <- switch(scale,
    odds_ratio = sprintf("Slope odds ratio per %s vs reference (log scale)", tu()$unit),
    ratio = sprintf("%s vs reference (log scale)", eff_label(scale, "slope")),
    difference = sprintf("%s vs reference", eff_label(scale, "slope")))
  d_ok <- d[est, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(.data$or, .data$trajectory)) +
    ggplot2::geom_vline(xintercept = null_of(scale), linetype = "dashed", colour = line_col(dark)) +
    ggplot2::geom_linerange(data = d_ok, ggplot2::aes(xmin = .data$lo, xmax = .data$hi,
                                         alpha = .data$sig_lab),
                            colour = col, linewidth = 1, show.legend = TRUE) +
    ggplot2::geom_point(data = d_ok, ggplot2::aes(shape = .data$sig_lab), colour = col,
                        fill = bg_col(dark), size = 3.2, stroke = 1.1, show.legend = TRUE) +
    (if (nrow(ne)) ggplot2::geom_text(data = ne, ggplot2::aes(.data$or, .data$trajectory, label = NE_TEXT),
                                       inherit.aes = FALSE, size = 3,
                                       colour = muted_col(dark))) +
    ggplot2::geom_text(ggplot2::aes(x = .data$tag_x, label = .data$tag_txt),
                       hjust = 0, size = 3.3, colour = muted_col(dark)) +
    sig_scales(levels(d$sig_lab), dark) +
    (if (ratio) ggplot2::scale_x_log10(breaks = log_axis_breaks,
                                       expand = ggplot2::expansion(mult = c(0.05, 0.3)))
     else ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.3)))) +
    ggplot2::labs(
      x = x_lab, y = NULL,
      # The DiD abbreviation is spelled out on the same line, and only when a
      # "DiD only" label is drawn.
      subtitle = wrap_px(sprintf(paste0("%s versus %s: right of %s = rises relative to %s over time; ",
                                        "left = declines relative to it.\n",
                                        "Text: model(s) with %s%s."),
                                 arm_label(arm), arm_label(ref), format(null_of(scale)),
                                 arm_label(ref), rule_label(rule),
                                 if (any(grepl("DiD", d$tag_txt, fixed = TRUE)))
                                   " (DiD: difference-in-differences)" else ""),
                         if (is.null(width_px)) NULL else width_px - 16, 12)) +
    ggplot2::scale_y_discrete(labels = cluster_label) +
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
