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
grDevices::pdf(NULL)   # text measured off-screen must not leave an Rplots.pdf behind
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
lev <- levels(res$data$treatment)
full <- arm_palette(lev)
ok(length(unique(full)) == length(lev), "every arm has its own colour")

## ---- 1. palette keyed to the full arm set ------------------------------------------
sub <- c("Drug A", "Combination")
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
ok(identical(cs[c("Control", sub)], ca[c("Control", sub)]),
   "Summary figure row A: Drug A and Combination keep their colours when Drug B is hidden")
ok(identical(unname(ca[lev]), unname(full[lev])), "Summary figure row A uses the shared palette")
title_col <- function(p, i) p[[i]]$theme$plot.title$colour
ok(identical(title_col(p_sub, 2), readable_col(unname(full["Combination"]))) &&
   identical(title_col(p_sub, 3), readable_col(unname(full["Drug A"]))),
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
ok(identical(ggplot2::ggplot_build(p_all[[2]])$data[[3]]$colour[1], unname(full["Combination"])),
   "row B lines keep the arm colour itself")
ok(readable_col("#00AD9A") != "#00AD9A" && contrast_ratio(readable_col("#00AD9A"), "#FFFFFF") >= 4.5 &&
   identical(readable_col("#1c2b2b"), "#1c2b2b"), "readable_col darkens only colours that fall short")
ok(identical(title_col(p_all, 3), title_col(p_sub, 3)), "Drug A row colour identical with and without Drug B")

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
caps <- as.numeric(regmatches(js, regexec("nTraj <= 1 \\? ([0-9.]+) : nTraj <= 2 \\? ([0-9.]+) : ([0-9.]+)", js))[[1]][2:4])
rt <- as.numeric(regmatches(js, regexec("perCol >= ([0-9.]+) \\? ([0-9.]+) : ([0-9.]+)", js))[[1]][2:4])
k <- as.numeric(regmatches(ret, gregexpr("[0-9]+(\\.[0-9]+)?", ret))[[1]])
k <- k[k != 1]                  # drop Math.max(1, nArms)
ok(length(k) == 3 && identical(caps, c(FIG3_ONE_CAP, FIG3_FEW_CAP, FIG3_PANEL_CAP)) &&
   identical(rt, c(FIG3_WIDE_COL, FIG3_ROW_TEXT_WIDE, FIG3_ROW_TEXT)),
   "plot_size.js height constants parsed (panel caps and row text as in R)")
js_h <- function(w, nt, na) {
  colw <- min(if (nt <= 1) caps[1] else if (nt <= 2) caps[2] else caps[3], w / max(1, nt))
  row_text <- if (w / max(1, nt) >= rt[1]) rt[2] else rt[3]
  round(k[1] + k[2] * colw + max(1, na) * (k[3] * colw + row_text))
}
for (cfg in list(c(950, 6, 3), c(1250, 6, 2), c(900, 1, 1), c(2000, 3, 4), c(888, 2, 2), c(888, 1, 3),
                 c(1900, 6, 3)))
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
  p <- prepare_for_app(raw_g, CONTINUOUS_EXAMPLE_COLS, treatment_ref = "Control", family = "gaussian",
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
        treatment_ref = "Control", family = "gaussian", transform = "none", offset = 1)))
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
             forest = plot_forest_vs_ref(eff1, "Control", width_px = w),
             didwk = plot_did_by_week(eff1, "Control", width_px = w),
             emm = plot_emm(tr, width_px = w),
             across = plot_arm_across(res, "Drug A", width_px = w))
  for (nm in names(ps)) {
    L <- ps[[nm]]$labels
    strips <- tryCatch(unlist(lapply(ggplot2::ggplot_build(ps[[nm]])$layout$layout,
                                     function(x) if (is.factor(x)) as.character(x))), error = function(e) NULL)
    bad <- Filter(lone, c(list(L$title, L$subtitle, L$caption, L$x), as.list(grep("^DiD|^Diff|^Cont", strips, value = TRUE))))
    ok(!length(bad), sprintf("%s at %d px: no orphaned last word in titles", nm, w))
  }
}

## ---- 6. reviewer fixes: labels, daggers, faint observed series ---------------------
cap_txt <- gsub("[\n ]", " ", p_all$patches$annotation$caption)
ok(!grepl("clone_id|patient_id|\\(1 \\|", cap_txt) && grepl("random intercepts for unit and subject", cap_txt),
   "Summary figure caption names the random effects in words, no model code")
ok(grepl("Column headers: number of units (number in the reference arm).", cap_txt, fixed = TRUE),
   "Summary figure caption says what the column-header counts are")
ok(identical(re_words("(1 | clone_id) + (1 | patient_id)"), "Intercepts for unit and subject") &&
   identical(re_words("(1 | clone_id)", subject = TRUE), "Intercept for subject"),
   "Diagnostics random effects in words")
ok(all(grepl("^OR ", fd$labels$label[fd$labels$sig])), "slope cell labels say OR: 'OR 0.95/wk'")
hd1 <- as.character(p_all[[1]]$facet$params$labeller(data.frame(trajectory = names(res$trajectories)))[[1]])
ok(all(lengths(strsplit(hd1, "\n", fixed = TRUE)) <= 3) &&
   all(grepl("^Cluster [0-9]+: (contracting|peak\u00a0wk\u00a0[0-9]+)\n[0-9]+ units \\([0-9]+\u00a0ref(erence|\\.)\\)$", hd1)),
   "column headers: two short lines, 'Cluster 3: peak wk 9' and '104 units (24 ref.)'")
hd_narrow <- as.character(plot_figure3(res, "holm", width_px = 900)[[1]]$facet$params$labeller(
  data.frame(trajectory = names(res$trajectories)))[[1]])
ok(all(lengths(strsplit(hd_narrow, "\n", fixed = TRUE)) <= 3) && all(grepl("ref.)", hd_narrow, fixed = TRUE)),
   "narrow columns: column headers at most three lines, reference count kept")
ok(identical(fig3_axis_title("ratio", 0, 400), "Ratio of geometric-mean fold changes\n(week t vs week 0, log scale)") &&
   !grepl("-\n", fig3_axis_title("ratio", 0, 120)) &&
   identical(fig3_axis_title("odds_ratio", 0, 600), "Ratio of odds ratios\n(week t vs week 0, log scale)"),
   "row B y title: two lines where it fits, never broken inside 'geometric-mean'")
ok(fig3_height_px(888, 1, 3) <= 1300 && fig3_height_px(1500, 1, 3) == fig3_height_px(888, 1, 3),
   "1 trajectory: compact figure at any width")
res_nc <- res
res_nc$diagnostics$converged[res_nc$diagnostics$trajectory == "Cluster 2" &
                             res_nc$diagnostics$model == "continuous"] <- FALSE
res_nc$convergence <- NULL
p_nc <- plot_figure3(res_nc, "holm")
hd_nc <- as.character(p_nc[[1]]$facet$params$labeller(data.frame(trajectory = "Cluster 2"))[[1]])
ok(grepl("^Cluster 2†", hd_nc) && grepl("† Not converged", p_nc$patches$annotation$caption),
   "the caption's dagger note is matched by a dagger on the trajectory header")
for (nm in c("fig3", "fit")) {
  pl <- if (nm == "fig3") p_all[[1]] else plot_fit(sub_d, tr$did, "f", log_y = TRUE)
  ln <- pl$layers[[1]]
  ok(inherits(ln$geom, "GeomLine") && ln$aes_params$alpha <= 0.2 && ln$aes_params$linewidth <= 0.3,
     sprintf("%s: observed series are a faint thin first layer, under the fits", nm))
  ok(any(is.na(ln$data$.yl)) && any(vapply(pl$layers, function(l) inherits(l$geom, "GeomPoint") &&
                                             isTRUE(all(l$data$.zero | l$data$.lone)), logical(1))),
     sprintf("%s: zero counts are points at the floor, not joined by the line", nm))
}
ok(identical(p_all[[1]]$labels$x, "Week") && identical(plot_fit(sub_d, tr$did, "f")$labels$x, "Week") &&
   identical(plot_emm(tr)$labels$x, "Week"), "time axis titled 'Week' on every plot")
did_tags <- function(r, a) any(grepl("DiD", arm_across_df(r, a)$tag, fixed = TRUE))
for (a in fd$non_ref) {
  st <- plot_arm_across(res, a)$labels$subtitle
  ok(grepl("DiD: difference-in-differences", st, fixed = TRUE) == did_tags(res, a),
     sprintf("Across (%s): 'DiD' spelled out only when a 'DiD only' label is drawn", a))
}
ok(fig3_height_px(1300, 2, 2) < fig3_height_px(1300, 6, 2) + 200 &&
   fig3_height_px(1300, 1, 3) == fig3_height_px(3000, 1, 3),
   "few trajectories: panel height capped (FIG3_PANEL_CAP)")
ok(fig3_height_px(888, 2, 2) <= 1400 && fig3_height_px(888, 1, 3) <= 1750 &&
   fig3_height_px(888, 2, 2) < fig3_height_px(888, 6, 2),
   "1-2 trajectories: flatter panels, figure no taller than the 6-trajectory one")

## ---- Arms shown: switching datasets must not drop an arm ----
# Reviewer path: example (4 arms) -> continuous example (no Combination) ->
# example again left Combination unticked. A new arm set now ticks every arm;
# the user's ticks survive only while the arm set is unchanged.
ex_fit <- readRDS("shiny_app/data/example_fit.rds")
ex_fit <- if (inherits(ex_fit, "cyclotraj_analysis")) ex_fit else ex_fit$analysis
three <- ex_fit
three$data <- droplevels(ex_fit$data[ex_fit$data$treatment != "Combination", , drop = FALSE])
ticked <- function(html) {
  m <- regmatches(html, gregexpr('value="[^"]+"( checked="checked")?', html))[[1]]
  sub('value="([^"]+)".*', "\\1", m[grepl("checked", m)])
}
cur <- shiny::reactiveVal(ex_fit)
shiny::testServer(mod_figure3_server, args = list(
  fit = list(analysis = shiny::reactive(cur()), key = shiny::reactive(digest::digest(names(cur()$data))),
             stale = shiny::reactive(FALSE), state = shiny::reactive("fitted"),
             template_structure = shiny::reactive("nested"), family = shiny::reactive("binomial")),
  rule = shiny::reactive("holm")), {
    t1 <- ticked(output$arms_ui$html)
    ok(setequal(t1, c("Combination", "Drug A", "Drug B")), "Arms shown: every arm ticked on first showing")
    session$setInputs(arms = t1)
    cur(three); session$flushReact()
    t2 <- ticked(output$arms_ui$html)
    ok(setequal(t2, c("Drug A", "Drug B")), "Arms shown: other dataset ticks its own arms")
    session$setInputs(arms = t2)
    cur(ex_fit); session$flushReact()
    t3 <- ticked(output$arms_ui$html)
    ok(setequal(t3, c("Combination", "Drug A", "Drug B")),
       "Arms shown: back on the example, Combination is ticked again")
    session$setInputs(arms = c("Combination", "Drug A"))
    ex_b <- ex_fit; attr(ex_b, "refit") <- TRUE
    cur(ex_b); session$flushReact()
    ok(setequal(ticked(output$arms_ui$html), c("Combination", "Drug A")),
       "Arms shown: an untick survives a refit with the same arms")
  })
cat("all Summary figure checks passed\n")
