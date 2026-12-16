# Display fixes: table page info without a dash, Summary headings without a
# cluster column, "All data" in reproduce.R output, readable log axes in the
# forests, and the Fits tooltip for continuous outcomes.
# SYNTHETIC / bundled example data only. Run from the repository root:
#   Rscript shiny_app/tests/check_display_fixes.R
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
dash <- DASH_CLASS   # en and em dash (export_utils.R)

## ---- reactable page info: "1 to 15 of 200 rows", no en dash ----
lang <- app_reactable_lang()
ok(identical(lang$pageInfo, "{rowStart} to {rowEnd} of {rows} rows") && !grepl(dash, lang$pageInfo),
   "page info text has no dash")
app_src <- readLines("shiny_app/app.R")
ok(any(grepl("options(reactable.language = app_reactable_lang())", app_src, fixed = TRUE)),
   "app.R sets the page info for every table")
old <- options(reactable.language = lang)
w <- reactable::reactable(data.frame(x = 1:40))
ok(identical(w$x$tag$attribs$language$pageInfo, REACTABLE_PAGE_INFO),
   "a reactable built under the option carries the dash-free page info")
options(old)
ok(!any(grepl("language\\s*=", unlist(lapply(list.files("shiny_app/R", "[.]R$", full.names = TRUE),
                                               readLines)))),
   "no table overrides the language option")

## ---- Summary tab headings ----
ex <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
h_ex <- summary_headings(ex)
ok(identical(unname(h_ex), c("Which arms differ from the reference, by cluster", "One row per cluster")),
   "Summary headings with clusters")
one <- list(trajectories = list(all = list()))
h_all <- summary_headings(one)
ok(!any(grepl("cluster", h_all, ignore.case = TRUE)) && grepl("all data", h_all[["table"]]),
   sprintf("Summary headings without a cluster column: %s", paste(h_all, collapse = " / ")))
ui <- as.character(mod_summary_ui("summary"))
ok(grepl('id="summary-hm_head"', ui, fixed = TRUE) && grepl('id="summary-table_head"', ui, fixed = TRUE) &&
     grepl("by cluster", ui, fixed = TRUE), "Summary headings are text outputs with a default")
ok(all(!grepl(dash, c(h_ex, h_all))), "Summary headings have no dashes")
heads <- function(r) {
  out <- NULL
  shiny::testServer(mod_summary_server, args = list(
    fit = list(analysis = shiny::reactive(r), key = shiny::reactive("k"),
               stale = shiny::reactive(FALSE), state = shiny::reactive("fitted"),
               template_structure = shiny::reactive("nested"), family = shiny::reactive("binomial")),
    rule = shiny::reactive("holm"), settings = shiny::reactive(list())), {
      out <<- c(heat = output$hm_head, table = output$table_head)
    })
  out
}
ok(identical(unname(heads(ex)), unname(h_ex)) && identical(unname(heads(one)), unname(h_all)),
   "Summary server sends the headings for the fitted data")

## ---- reproduce.R: the single group of data without a cluster column ----
settings <- list(source = "upload", data_file = "x.csv", cols = DEFAULT_COLS, structure = "nested",
                 treatment_ref = "Control", ref_week = NULL, trajectory_exclude = "Other",
                 trajectories = NULL, drop_patient = FALSE, family = "binomial")
scr <- reproduce_script(settings)
exprs <- parse(text = scr)
cc <- Filter(function(x) is.call(x) && identical(as.character(x[[1]]), "<-") &&
               identical(as.character(x[[2]]), "cluster_col"), as.list(exprs))
ok(length(cc) == 1, "reproduce.R defines cluster_col()")
env <- new.env(); eval(cc[[1]], env)
d <- env$cluster_col(data.frame(trajectory = c("all", "Cluster 1"), x = 1:2))
ok(identical(names(d), c("cluster", "x")) && identical(d$cluster, c("All data", "Cluster 1")),
   "reproduce.R writes 'All data' for the single group, like the app's exports")
ok(identical(export_cluster_col(data.frame(trajectory = "all"))$cluster, ALL_UNITS_LABEL),
   "the app's exports write the same label")
ok(any(grepl("omnibus_flag_estimable(omni_pkg, eff)", scr, fixed = TRUE)) &&
     any(grepl("omnibus_flag_estimable(omni_base, eff)", scr, fixed = TRUE)),
   "reproduce.R flags not estimable joint tests")

## ---- forests: log axes labelled on both sides of 1 ----
lb <- function(l) { b <- log_axis_breaks(l); b[b >= min(l) & b <= max(l)] }
for (l in list(c(0.78, 1.45), c(0.6, 1.25), c(0.3, 1.5), c(0.9, 1.3), c(0.7, 1.4))) {
  b <- lb(l)
  ok(any(b > 1) && any(b < 1), sprintf("log breaks on %s to %s label both sides of 1 (%s)",
                                       l[1], l[2], paste(b, collapse = ", ")))
}
ok(identical(log_axis_breaks(c(0.1, 10)), scales::breaks_log(n = 6)(c(0.1, 10))),
   "wide ranges keep log breaks")
ok(length(log_axis_breaks(c(NA, -1))) == 0, "no breaks without a positive range")
# The Across forest on the bundled example: an arm with an effect above 1 gets
# a labelled tick above 1.
arms <- setdiff(levels(ex$data$treatment), levels(ex$data$treatment)[1])
hit <- FALSE
for (a in arms) {
  d <- arm_across_df(ex, a)
  if (is.null(d) || max(d$hi, na.rm = TRUE) <= 1.05) next
  pb <- ggplot2::ggplot_build(plot_arm_across(ex, a))
  br <- pb$layout$panel_params[[1]]$x$get_breaks()
  lim <- 10^pb$layout$panel_params[[1]]$x.range
  br <- br[!is.na(br)]
  br <- 10^br   # panel breaks are on the log10 scale
  ok(any(br > 1 & br <= lim[2]), sprintf("Across forest (%s): a tick label above 1", a))
  hit <- TRUE
}
ok(hit, "Across check ran on an arm with effects above 1")

## ---- Explore Fits tooltip follows the family ----
ok(grepl("frequency", fits_tip(FALSE)) && !grepl("frequency", fits_tip(TRUE)) &&
     grepl("outcome", fits_tip(TRUE)), "Fits tooltip: frequency for counts, outcome for continuous")
ui_x <- as.character(mod_explore_ui("explore"))
ok(grepl('id="explore-fits_tip"', ui_x, fixed = TRUE), "Fits tooltip has an id the server updates")
mx <- readLines("shiny_app/R/mod_explore.R")
ok(any(grepl('update_tooltip("fits_tip"', mx, fixed = TRUE)) &&
     any(grepl('"cyclo-tip-aria"', mx, fixed = TRUE)) &&
     any(grepl("'cyclo-tip-aria'", readLines("shiny_app/www/time_unit.js"), fixed = TRUE)),
   "Explore server updates the Fits tooltip and its accessible name")
ok(!any(grepl(dash, c(fits_tip(FALSE), fits_tip(TRUE)))), "Fits tooltips have no dashes")

## ---- Heatmap colours when nothing is significant ----
ex <- readRDS("shiny_app/data/example_fit.rds")
ex <- if (inherits(ex, "cyclotraj_analysis")) ex else ex$analysis
e1 <- ex; e1$effects$p_raw <- 1; e1$effects$p_holm <- 1
hm1 <- plot_omnibus_heatmap(e1, "continuous", rule = "holm")
fb <- ggplot2::ggplot_build(hm1)
lim <- fb$plot$scales$get_scales("fill")$get_limits()
ok(isTRUE(all.equal(lim, c(0, 2))), "all P = 1: colour scale runs to P = 0.01, not zero width")
pale <- toupper(unique(fb$data[[1]]$fill))
ok(length(pale) == 1 && pale == toupper("#EAF2F1"), "all P = 1: every tile gets the palest fill")
hmx <- plot_omnibus_heatmap(ex, "continuous", rule = "holm")
ok(ggplot2::ggplot_build(hmx)$plot$scales$get_scales("fill")$get_limits()[2] >= 2,
   "example heatmap scale reaches at least P = 0.01")

## ---- Across clusters tab hidden for a single group; About wording ----
ok(any(grepl('nav_hide("main_nav", "across"', app_src, fixed = TRUE)) &&
     any(grepl('nav_show("main_nav", "across"', app_src, fixed = TRUE)),
   "app.R hides Across clusters for one group and shows it otherwise")
ab <- as.character(about_panel())
ok(!grepl("cluster-robust", ab, ignore.case = TRUE) && grepl("within subjects", ab),
   "About limitations avoid 'cluster-robust'")
cat("all display-fix checks passed\n")
