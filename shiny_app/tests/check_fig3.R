# Summary figure and arm colour checks on the SYNTHETIC example. Run from the
# repository root:
#   Rscript shiny_app/tests/check_fig3.R
# Regression tests for: (1) arm colours changing when an arm is hidden (the
# palette must be keyed to every arm of the data, on every tab); (2) the
# Summary figure's rows "A" and "B" being labelled on the plot, with the cell
# text above the panels rather than over the data; (3) the figure height
# formula agreeing between R and www/plot_size.js.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
lev <- levels(res$data$treatment)
full <- arm_palette(lev)
ok(length(unique(full)) == length(lev), "every arm has its own colour")

## ---- 1. palette keyed to the full arm set ------------------------------------------
sub <- c("arm_B", "arm_D")
ok(identical(arm_palette(sub, all = lev), full[sub]), "subset with all = levels keeps the full-set colours")
ok(identical(names(arm_palette(sub, all = lev)), sub), "palette is named by the arms drawn only")
ok(identical(arm_palette(rev(lev), all = lev), full[rev(lev)]), "order of the arms drawn does not matter")
ok(identical(arm_palette(sub, dark = TRUE, all = lev), arm_palette(lev, dark = TRUE)[sub]),
   "dark-mode subset keeps the full-set colours")
# Inside the app, plots that see only some arms (one trajectory, one arm) read
# the arm set of the current fit from the session.
s <- shiny::MockShinySession$new()
set_arm_universe(s, function() lev)
in_session <- shiny::withReactiveDomain(s, arm_palette(sub))
ok(identical(in_session, full[sub]), "session arm set: a subset gets the full-set colours")
ok(identical(shiny::withReactiveDomain(s, arm_palette(lev)), full), "session arm set: full set unchanged")
ok(identical(arm_palette(c("aPD1", "Combination"), all = c("aCTLA-4", "aPD1", "Combination", "Zed")),
             arm_palette(c("aCTLA-4", "aPD1", "Combination", "Zed"))[c("aPD1", "Combination")]),
   "known codes keep their fixed colours")
ok(any(grepl("set_arm_universe(session", readLines("shiny_app/app.R"), fixed = TRUE)),
   "app.R registers the fitted arm set for the palette")

## ---- 2. Summary figure: hiding an arm does not recolour the others ------------------
arm_cols <- function(p) {
  b <- ggplot2::ggplot_build(p[[1]])
  pts <- b$data[[4]]                         # geom_point of the marginal means
  emm <- p[[1]]$layers[[4]]$data
  stats::setNames(unique(pts$colour[order(pts$group)]),
                  levels(droplevels(emm$treatment)))
}
p_all <- plot_figure3(res, "holm")
p_sub <- plot_figure3(res, "holm", arms = sub)
ca <- arm_cols(p_all); cs <- arm_cols(p_sub)
ok(identical(cs[c("arm_A", sub)], ca[c("arm_A", sub)]),
   "Summary figure row A: arm_B and arm_D keep their colours when arm_C is hidden")
ok(identical(unname(ca[lev]), unname(full[lev])), "Summary figure row A uses the shared palette")
title_col <- function(p, i) p[[i]]$theme$plot.title$colour
ok(identical(title_col(p_sub, 2), readable_col(unname(full["arm_B"]))) &&
   identical(title_col(p_sub, 3), readable_col(unname(full["arm_D"]))),
   "Summary figure row B titles keep the full-set colours (made readable) with an arm hidden")
## row B text (titles and strips) reaches 4.5:1 on the background in both modes;
## the marks keep the arm colour
for (dk in c(FALSE, TRUE)) {
  pd <- plot_figure3(res, "holm", dark = dk)
  for (i in 2:4) {
    bg <- bg_col(dk)
    ok(contrast_ratio(pd[[i]]$theme$strip.text.x$colour, bg) >= 4.5 &&
       contrast_ratio(pd[[i]]$theme$plot.title$colour, bg) >= 4.5,
       sprintf("%s mode: arm row %d strip and title text reach 4.5:1", if (dk) "dark" else "light", i - 1))
  }
}
ok(identical(ggplot2::ggplot_build(p_all[[2]])$data[[3]]$colour[1], unname(full["arm_B"])),
   "row B lines keep the arm colour itself")
ok(readable_col("#00AD9A") != "#00AD9A" && contrast_ratio(readable_col("#00AD9A"), "#FFFFFF") >= 4.5 &&
   identical(readable_col("#1c2b2b"), "#1c2b2b"), "readable_col darkens only colours that fall short")
ok(identical(title_col(p_all, 4), title_col(p_sub, 3)), "arm_D row colour identical with and without arm_C")

## ---- 3. rows A and B labelled; cell text above the panels -----------------------------
ok(identical(p_all[[1]]$labels$tag, "A"), "row A is tagged 'A' on the plot")
ok(identical(p_all[[2]]$labels$tag, "B"), "first arm row is tagged 'B' on the plot")
ok(is.null(p_all[[3]]$labels$tag), "later arm rows carry no extra tag")
sub_txt <- gsub("[\n\u00a0]", " ", p_all$patches$annotation$subtitle)   # wrapping is incidental
ok(grepl("^A: ", sub_txt) && grepl("B, one row per arm", sub_txt), "subtitle names rows A and B")
for (i in 2:4) {
  geoms <- vapply(p_all[[i]]$layers, function(l) class(l$geom)[1], character(1))
  ok(!any(geoms %in% c("GeomText", "GeomLabel")), sprintf("arm row %d draws no text over the data", i - 1))
}
fd <- fig3_data(res, "holm")
strip_of <- function(p, traj) {
  lab <- p$facet$params$labeller
  as.character(lab(data.frame(trajectory = traj))[[1]])
}
sig <- fd$labels[fd$labels$show, , drop = FALSE]
ok(nrow(sig) > 0, "example has significant cells")
for (k in seq_len(nrow(sig))) {
  i <- 1 + match(sig$arm[k], fd$non_ref)
  st <- strip_of(p_all[[i]], sig$trajectory[k])
  first <- strsplit(sig$label[k], "[,\n]")[[1]][1]
  ok(grepl(first, st, fixed = TRUE),
     sprintf("%s / %s: estimate '%s' is in the strip above the panel", sig$arm[k], sig$trajectory[k], first))
}
n_lines_row <- vapply(as.character(fd$headers$trajectory), function(t)
  length(strsplit(strip_of(p_all[[2]], t), "\n", fixed = TRUE)[[1]]), integer(1))
ok(length(unique(n_lines_row)) == 1, "every strip in a row has the same number of lines")
# Export sizes still render (wrapping fitted to the export width).
tmp <- tempfile(fileext = ".png")
save_figure3(p_sub, tmp, 6, 2, "png")
ok(file.exists(tmp) && file.size(tmp) > 10000, "subset figure exports to PNG")
# Narrow screen width: labels still fit (no error, wrapped text).
p_narrow <- plot_figure3(res, "holm", width_px = 900)
ok(inherits(p_narrow, "patchwork"), "figure builds at the minimum width")

## ---- 4. height formula: R and www/plot_size.js agree --------------------------------
js <- paste(readLines("shiny_app/www/plot_size.js"), collapse = "\n")
ret <- regmatches(js, regexpr("return Math\\.round\\([^;]*;", js))
cap <- as.numeric(sub(".*Math\\.min\\(([0-9.]+),.*", "\\1", js))
k <- as.numeric(regmatches(ret, gregexpr("[0-9]+(\\.[0-9]+)?", ret))[[1]])
k <- k[k != 1]                  # drop Math.max(1, nArms)
ok(length(k) == 4 && cap == 330, "plot_size.js height constants parsed")
js_h <- function(w, nt, na) {
  colw <- min(cap, w / max(1, nt))
  round(k[1] + k[2] * colw + max(1, na) * (k[3] * colw + k[4]))
}
for (cfg in list(c(950, 6, 3), c(1250, 6, 2), c(900, 1, 1), c(2000, 3, 4)))
  ok(js_h(cfg[1], cfg[2], cfg[3]) == fig3_height_px(cfg[1], cfg[2], cfg[3]),
     sprintf("height formula matches plot_size.js at %s", paste(cfg, collapse = "/")))
ok(fig3_height_px(900, 6, 3) - fig3_height_px(900, 6, 1) >= 2 * 340,
   "narrow columns: each arm row gets room for four strip lines and a usable panel")
ui <- as.character(htmltools::renderTags(mod_figure3_ui("figure3"))$html)
ok(grepl("fig3-wrap", ui, fixed = TRUE) && grepl("fig3-nav fig3-right", ui, fixed = TRUE),
   "narrow cards: the scrolling figure has a scroll cue (edge fade and chevron button)")
ok(grepl("fig3Cue", js, fixed = TRUE), "plot_size.js toggles the scroll cue")

## ---- 5. row B spacing, plain-words gloss ------------------------------------------
top_pt <- function(p) grid::convertUnit(p$theme$plot.margin[1], "pt", valueOnly = TRUE)
ok(top_pt(p_all[[2]]) >= 20 && top_pt(p_all[[3]]) < 10,
   "the first arm row (tag B) has extra room above it; later rows do not")
gl <- fig3_effect_gloss("odds_ratio")
ok(grepl("ratio of odds ratios above 1", gl) && grepl("reference arm", gl) &&
   lengths(regmatches(gl, gregexpr("[.;] [A-Z]", gl))) == 0 && !grepl(DASH_CLASS, gl),
   "How to read: one plain-words sentence on the ratio of odds ratios")
ok(grepl("difference in differences above 0", fig3_effect_gloss("difference")) &&
   grepl("geometric-mean fold changes above 1", fig3_effect_gloss("ratio")),
   "How to read: the gloss follows the Gaussian effect scale")
ui_txt <- paste(readLines("shiny_app/R/mod_figure3.R"), collapse = "\n")
ok(grepl('textOutput(ns("gloss")', ui_txt, fixed = TRUE), "the gloss sits in the existing How to read panel")

## ---- 6. Gaussian (continuous) outcomes ------------------------------------------------
app_txt <- paste(readLines("shiny_app/app.R"), collapse = "\n")
ok(!grepl('nav_hide("main_nav", "figure3"', app_txt, fixed = TRUE),
   "the Summary figure tab is not hidden for Gaussian fits")
ok(!grepl("req(!is_gaussian", ui_txt, fixed = TRUE), "the Summary figure renders for Gaussian fits")
raw_g <- cyclotraj::read_example_data("continuous")
g1 <- function(tf) {
  p <- prepare_for_app(raw_g, CONTINUOUS_EXAMPLE_COLS, treatment_ref = "ctrl", family = "gaussian",
                       transform = tf, offset = 1)
  p <- p[p$trajectory == "G1", , drop = FALSE]; p$trajectory <- droplevels(p$trajectory)
  enrich_analysis(safe_run_analysis(p))
}
for (tf in c("log", "none")) {
  rg <- g1(tf)
  sc <- res_scale(rg)
  ok(identical(sc, if (tf == "log") "ratio" else "difference"), sprintf("%s outcome: scale %s", tf, sc))
  fg <- fig3_data(rg, "holm")
  sl <- rg$effects[rg$effects$model == "slope", , drop = FALSE]
  # Band at one week from the reference = the slope CI of Explore and the tables.
  for (a in sl$arm) {
    cv <- fg$curve[fg$curve$arm == a, , drop = FALSE]
    i <- which.min(abs(cv$week - 1))
    s1 <- sl[sl$arm == a, ]
    ok(abs(cv$week[i] - 1) < 1e-9 &&
       isTRUE(all.equal(c(cv$est[i], cv$lo[i], cv$hi[i]), c(s1$or, s1$lo, s1$hi), tolerance = 1e-6)),
       sprintf("%s outcome, %s: row B line and band at week 1 equal the slope effect and CI", tf, a))
  }
  dd <- rg$effects[rg$effects$model == "did", , drop = FALSE]
  ok(isTRUE(all.equal(sort(fg$did$or), sort(dd$or))), sprintf("%s outcome: DiD points are the DiD effects", tf))
  e <- as.data.frame(rg$trajectories$G1$emmeans)
  ok(isTRUE(all.equal(sort(fg$emm$fit), sort(if (tf == "log") e$response else e$emmean))),
     sprintf("%s outcome: row A means are the outcome-scale marginal means", tf))
  pg <- plot_figure3(rg, "holm", width_px = 1000)
  ok(inherits(pg, "patchwork"), sprintf("%s outcome: Summary figure builds", tf))
  ytl <- pg[[2]]$labels$y
  ok(grepl(sub(" .*", "", eff_label(sc, "did")), ytl) && !grepl("odds", ytl),
     sprintf("%s outcome: row B axis names the Explore DiD effect (%s)", tf, gsub("\n", " ", ytl)))
  ok(identical(pg[[2]]$layers[[1]]$aes_params$yintercept %||% pg[[2]]$layers[[1]]$data$yintercept,
               null_of(sc)), sprintf("%s outcome: no-difference line at %s", tf, null_of(sc)))
  is_log2 <- identical(pg[[2]]$scales$get_scales("y")$trans$name, "log-2")
  ok(is_log2 == (tf == "log"), sprintf("%s outcome: row B axis %s", tf, if (tf == "log") "log" else "linear"))
  ok(!grepl("odds", pg$patches$annotation$caption) && !grepl("OR per week", pg$patches$annotation$caption),
     sprintf("%s outcome: caption names no odds ratios", tf))
  ok(grepl("volume", pg[[1]]$labels$y), sprintf("%s outcome: row A axis names the outcome", tf))
  tmp_g <- tempfile(fileext = ".png")
  save_figure3(pg, tmp_g, 1, 2, "png")
  ok(file.size(tmp_g) > 10000, sprintf("%s outcome: Summary figure exports", tf))
  ok(!grepl("odds", plot_alt_text("figure3", rg)), sprintf("%s outcome: alt text names no odds ratios", tf))
}
# Negative outcome values: the log switch falls back to a linear axis.
rn <- g1("none"); rn$data$y_raw[1] <- -5
pn <- plot_figure3(rn, "holm", log_y = TRUE, width_px = 1000)
ok(!grepl("log", pn[[1]]$labels$y), "negative outcome values: row A stays on a linear axis")
# Untransformed outcome on a log axis: CI limits below the floor are cut there,
# and the caption says so; on a linear axis, or for binomial fits, it does not.
rz <- enrich_analysis(safe_run_analysis(prepare_for_app(raw_g, CONTINUOUS_EXAMPLE_COLS,
        treatment_ref = "ctrl", family = "gaussian", transform = "none", offset = 1)))
ez <- fig3_data(rz, "holm")
ok(any(ez$emm$lo < ez$floor_y), "untransformed continuous example: some CI limits fall below the log floor")
cap_of <- function(p) gsub("[\n\u00a0]", " ", p$patches$annotation$caption)
ok(grepl("CI limits below .* are cut at", cap_of(plot_figure3(rz, "holm", log_y = TRUE, width_px = 1000))),
   "untransformed outcome, log axis: caption notes CI limits cut at the floor")
ok(!grepl("are cut at", cap_of(plot_figure3(rz, "holm", log_y = FALSE, width_px = 1000))),
   "untransformed outcome, linear axis: no cut note")
ok(!grepl("are cut at", cap_of(p_all)), "binomial fit: no cut note")
ok(grepl('update_switch("log_y", value = !identical(sc, "difference")', ui_txt, fixed = TRUE),
   "Summary figure: the log switch defaults off for an untransformed outcome")
# Labels stay with their values when wrapped.
for (w in c(900, 1000, 1100, 1290)) {
  pw <- plot_figure3(rz, "holm", log_y = FALSE, width_px = w)
  an <- pw$patches$annotation
  ok(!grepl("week:\n", an$caption, fixed = TRUE) && !grepl("95%\n", an$subtitle, fixed = TRUE),
     sprintf("at %d px: 'week:' and '95%%' stay with their values", w))
}

## ---- 7. wrapping: balanced lines, no orphaned last word -----------------------------
did_t <- "Difference-in-differences (DiD): ratio of ORs, week t vs week 0"
for (px in seq(180, 420, by = 10)) {
  l <- strsplit(wrap_px(did_t, px, 9.6, TRUE, commas = TRUE), "\n", fixed = TRUE)[[1]]
  ok(!any(l %in% c("ORs,", "0", "week 0", "t", "vs")) && all(text_px(l, 9.6, TRUE) <= px | !grepl(" ", l)),
     sprintf("forest DiD title at %d px: %s", px, paste(l, collapse = " | ")))
}
w2 <- strsplit(wrap_px("Expanding, peak wk 6", 90, 11, TRUE, commas = TRUE), "\n", fixed = TRUE)[[1]]
ok(identical(w2, c("Expanding,", "peak wk 6")), "commas = TRUE still prefers the break after the comma")
ok(identical(wrap_px("short", 500, 12), "short") && is.null(wrap_px(NULL, 100, 12)) &&
   identical(wrap_px("a b", NULL, 12), "a b"), "wrap_px: fitting text, NULL text and unknown width unchanged")
# Every title and subtitle of the app's plots, at plot widths of 1024 and 1290 px
# windows: the last line is never a lone short word when the text has 4+ words.
lone <- function(s) {
  if (is.null(s)) return(FALSE)
  any(vapply(strsplit(as.character(s), "\n\n", fixed = TRUE)[[1]], function(par) {
    l <- strsplit(par, "\n", fixed = TRUE)[[1]]
    length(l) > 1 && !grepl(" ", l[length(l)]) && nchar(l[length(l)]) <= 5 &&
      length(strsplit(par, "[ \n]")[[1]]) >= 4
  }, logical(1)))
}
tv <- names(res$trajectories)[1]; tr <- res$trajectories[[tv]]
sub_d <- droplevels(res$data[res$data$trajectory == tv, ])
eff1 <- res$effects[res$effects$trajectory == tv, ]
for (w in c(420, 500, 640, 700, 820, 960, 1000, 1200)) {
  ps <- list(heat = plot_omnibus_heatmap(res, "did", width_px = w),
             fit = plot_fit(sub_d, tr$did, "Difference-in-differences model: fitted frequency", width_px = w),
             forest = plot_forest_vs_ref(eff1, "arm_A", width_px = w),
             didwk = plot_did_by_week(eff1, "arm_A", width_px = w),
             emm = plot_emm(tr, width_px = w),
             across = plot_arm_across(res, "arm_B", width_px = w))
  for (nm in names(ps)) {
    L <- ps[[nm]]$labels
    strips <- tryCatch(unlist(lapply(ggplot2::ggplot_build(ps[[nm]])$layout$layout,
                                     function(x) if (is.factor(x)) as.character(x))), error = function(e) NULL)
    bad <- Filter(lone, c(list(L$title, L$subtitle, L$caption, L$x), as.list(grep("^DiD|^Diff|^Cont", strips, value = TRUE))))
    ok(!length(bad), sprintf("%s at %d px: no orphaned last word in titles", nm, w))
  }
}
cat("all Summary figure checks passed\n")
