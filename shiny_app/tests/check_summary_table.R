# Summary-table tab checks: per-arm P highlighting, heatmap test consistency,
# P-cell colours (key + contrast) and the compact wide table. Uses the
# SYNTHETIC example fit bundled with the app.
# Run from the repository root:
#   Rscript shiny_app/tests/check_summary_table.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
ok(inherits(res, "cyclotraj_analysis"), "example fit loads")

cols_of <- function(rt) {
  cols <- rt$x$tag$attribs$columns
  stats::setNames(cols, vapply(cols, function(c) c$id, ""))
}
bold_rows <- function(col) which(vapply(col$style, function(s) isTRUE(s$fontWeight >= 700), logical(1)))

## ---- (1) each arm's P column is highlighted by its OWN P (regression) -------
# The style closures used to be built in a for loop over arms and all read the
# loop's last vector, so every arm showed the last arm's pattern.
for (rule in c("holm", "raw")) {
  st <- summary_table(res, rule)
  cols <- cols_of(summary_reactable(st))
  for (a in attr(st, "arms")) {
    want <- which(!is.na(st[[paste0("pnum__", a)]]) & st[[paste0("pnum__", a)]] < 0.05)
    ok(identical(bold_rows(cols[[paste0("p__", a)]]), want),
       sprintf("%s rule, %s: bold P cells are exactly the rows with P < 0.05 (%s)", rule, a,
               paste(st$trajectory[want], collapse = ", ")))
  }
}
st <- summary_table(res, "holm")
cols <- cols_of(summary_reactable(st))
b <- bold_rows(cols[["p__Drug A"]])
ok(!any(c("Cluster 3", "Cluster 5") %in% st$trajectory[b]) && "Cluster 4" %in% st$trajectory[b],
   "Drug A: 0.84 (Cluster 3) and 0.088 (Cluster 5) plain, Cluster 4 (< 0.001) bold")
ok(!identical(bold_rows(cols[["p__Drug A"]]), bold_rows(cols[["p__Combination"]])),
   "Drug A and Combination columns no longer share one highlight pattern")
# The factory binds its vector at call time, even when built in a loop.
fns <- list(); for (v in list(c(0.01, 0.5), c(0.5, 0.01))) fns[[length(fns) + 1]] <- p_sig_style_fn(v)
ok(length(fns[[1]](NA, 1)) > 0 && length(fns[[1]](NA, 2)) == 0 &&
   length(fns[[2]](NA, 1)) == 0 && length(fns[[2]](NA, 2)) > 0,
   "p_sig_style_fn keeps each loop iteration's own P vector")

## ---- (3) heatmap: the printed number and the marking are one test -----------
for (rule in c("holm", "raw")) {
  e <- apply_rule(res$effects, rule)
  head_txt <- if (rule == "raw") "P (raw)" else "P (Holm)"
  # continuous: the table's P column exactly
  hc <- heatmap_df(res, "continuous", "int", rule)
  st_r <- summary_table(res, rule)
  for (a in attr(st_r, "arms")) {
    h <- hc[hc$treatment == a, , drop = FALSE]
    tp <- st_r[[paste0("pnum__", a)]][match(as.character(h$trajectory), st_r$trajectory)]
    ok(isTRUE(all.equal(h$p, tp)), sprintf("%s rule, %s: continuous tile P = table P column", rule, a))
  }
  ok(identical(hc$sig, !is.na(hc$p) & hc$p < 0.05), sprintf("%s rule: tile marking follows the printed P", rule))
  ok(all(grepl(head_txt, hc$lab, fixed = TRUE)), sprintf("%s rule: every tile names its P (%s)", rule, head_txt))
  ok(identical(grepl("*", hc$lab, fixed = TRUE), hc$sig), sprintf("%s rule: star iff significant", rule))
  # did: smallest P over the arm's week terms; significant exactly when the tag counts DiD
  hd <- heatmap_df(res, "did", "int", rule)
  ed <- e[e$model == "did", , drop = FALSE]
  minp <- mapply(function(tv, a) min(ed$p_rule[ed$trajectory == tv & ed$arm == a]),
                 as.character(hd$trajectory), hd$treatment)
  ok(isTRUE(all.equal(unname(minp), hd$p)), sprintf("%s rule: DiD tile P = smallest week P", rule))
  tg <- agreement_tags(res$effects, rule)
  dsig <- tg$d_sig[match(paste(hd$trajectory, hd$treatment), paste(tg$trajectory, tg$arm))]
  ok(identical(hd$sig, dsig), sprintf("%s rule: DiD tile significance = the Tag's DiD component", rule))
  ok(all(grepl("week", hd$lab)), sprintf("%s rule: DiD tiles name the week", rule))
  for (m in c("continuous", "did")) for (dk in c(FALSE, TRUE)) {
    g <- plot_omnibus_heatmap(res, m, "int", rule, dk)
    ok(inherits(g, "ggplot") && grepl(head_txt, g$labels$caption, fixed = TRUE),
       sprintf("heatmap builds (%s, %s rule, dark = %s) and its caption names %s", m, rule, dk, head_txt))
  }
}
t5 <- hc <- heatmap_df(res, "continuous", "int", "holm")
t5 <- t5[t5$trajectory == "Cluster 5" & t5$treatment == "Drug A", ]
ok(!t5$sig && !grepl("0.044", t5$lab, fixed = TRUE) && grepl("P (Holm) = 0.088", t5$lab, fixed = TRUE),
   "Cluster 5 x Drug A prints P (Holm) = 0.088, unmarked (was raw 0.044 with no star)")
ok(grepl("1-df Wald", plot_alt_text("heatmap", res, rule = "holm", model = "did", test = "int")),
   "heatmap alt text names the test the tiles show")

## ---- (4) P-cell colours: keyed, and readable in both modes ------------------
pc <- p_coldef("P (Holm)", dark = TRUE)
ok(length(pc$style(0.5)) == 0 && length(pc$style(NA)) == 0,
   "non-significant P cells keep the table ink (no muted grey)")
ok(isTRUE(pc$style(0.01)$fontWeight >= 700) && identical(pc$style(0.0001), pc$style(0.01)),
   "one significance style (no second teal level)")
ok(!is.null(pc$footer) && grepl("&lt; 0.05", as.character(pc$footer), fixed = TRUE),
   "highlighted P columns carry a one-line key in the footer")
ok(is.null(p_coldef("P", highlight = FALSE)$footer), "no key when a column is not highlighted")
ok(all(vapply(attr(st, "arms"), function(a) !is.null(cols[[paste0("p__", a)]]$footer), logical(1))),
   "summary table P columns carry the key")
blend <- function(rgba, bg) {
  a <- strtoi(substr(rgba, 8, 9), 16L) / 255
  f <- grDevices::col2rgb(substr(rgba, 1, 7))[, 1]; b <- grDevices::col2rgb(bg)[, 1]
  grDevices::rgb(t(round(a * f + (1 - a) * b)), maxColorValue = 255)
}
for (bg in c(DARK_PANEL, "#2C3034", "#33393E"))
  ok(contrast_ratio(DARK_INK, blend(SIG_TINT, bg)) >= 4.5 && contrast_ratio(DARK_INK, bg) >= 4.5,
     sprintf("dark: text on %s (plain and tinted) reaches 4.5:1", bg))
for (bg in c("#ffffff", "#f6f8f9", "#eaf2f1"))
  ok(contrast_ratio("#1c2b2b", blend(SIG_TINT, bg)) >= 4.5 && contrast_ratio("#1c2b2b", bg) >= 4.5,
     sprintf("light: text on %s (plain and tinted) reaches 4.5:1", bg))

## ---- (6) compact wide table --------------------------------------------------
sticky <- names(cols)[vapply(cols, function(c) identical(c$sticky, "left"), logical(1))]
ok(identical(sticky, "cluster"), "only the Cluster column is pinned")
ok(isFALSE(cols[["clones_ref"]]$show) && grepl("(ref.)", cols[["clones_total"]]$name, fixed = TRUE),
   "unit counts share one column on screen")
ok(all(vapply(cols[grepl("^omni_int__", names(cols))], function(c) nchar(c$name) <= 22, logical(1))),
   "joint-test header is short (definition in its tooltip)")
ok(identical(summary_display(st)$clones_ref, st$clones_ref), "downloads keep the reference count column")
rtg <- htmltools::renderTags(mod_summary_ui("summary")); ui <- paste(rtg$head, rtg$html)
ok(grepl("cyclo-hscroll", ui, fixed = TRUE) && grepl("::-webkit-scrollbar", ui, fixed = TRUE),
   "table sits in the scroll wrapper with a visible scrollbar that takes its own space")
cat("all summary-table checks passed\n")
