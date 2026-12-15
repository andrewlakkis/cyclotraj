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
sub_txt <- p_all$patches$annotation$subtitle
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
cat("all Summary figure checks passed\n")
