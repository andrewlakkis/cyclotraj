# Complete separation and other non-estimable cells (stats.R, fitting.R).
# SYNTHETIC data only, generated here. Run from the repository root:
#   Rscript shiny_app/tests/check_separation.R
# An arm whose counts are all 0 at a week (complete separation) must be listed
# as a design-check warning, its estimates shown as "not estimable" (no OR, CI
# or P) and left out of the Holm family; every view and export must cope.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
# Warnings raised while drawing or exporting. lme4's own note that a
# separated model's Hessian is not positive definite comes from the model
# (vcov), not from the app, and is expected here.
no_warn <- function(expr) {
  w <- character(0)
  withCallingHandlers(force(expr), warning = function(cw) {
    w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
  w[!grepl("variance-covariance matrix computed from finite-difference Hessian", w)]
}

## ---- synthetic counts: 3 arms x 3 subjects x 8 units, weeks 0/3/6/9, 2 clusters ----
set.seed(11)
make_counts <- function() {
  g <- expand.grid(week = c(0, 3, 6, 9), unit = 1:8, subject = 1:3,
                   arm = c("Control", "Drug A", "Drug B"), cluster = c("Cluster 1", "Cluster 2"),
                   stringsAsFactors = FALSE)
  g$subject_id <- paste(g$arm, g$subject, sep = "_")
  g$unit_id <- paste(g$cluster, g$subject_id, g$unit, sep = "_")
  g$total <- sample(800:3000, nrow(g), replace = TRUE)
  ue <- stats::setNames(stats::rnorm(length(unique(g$unit_id)), 0, 0.5), unique(g$unit_id))
  slope <- c(Control = 0.02, "Drug A" = -0.08, "Drug B" = 0.05)[g$arm]
  eta <- -5 + ue[g$unit_id] + slope * g$week
  g$count <- stats::rbinom(nrow(g), g$total, stats::plogis(eta))
  # Cluster 1: Drug A drops to all zeros at week 9 (complete separation, DiD)
  g$count[g$cluster == "Cluster 1" & g$arm == "Drug A" & g$week == 9] <- 0
  # Cluster 2: Drug B is seen at week 0 only (slope and every DiD week)
  g$count[g$cluster == "Cluster 2" & g$arm == "Drug B" & g$week > 0] <- 0
  g
}
raw <- make_counts()
cols <- list(clone = "unit_id", patient = "subject_id", treatment = "arm", timepoint = "week",
             count = "count", total = "total", trajectory = "cluster")
prep <- prepare_for_app(raw, cols, treatment_ref = "Control")

## ---- detection before fitting (Data tab validation) ----
dc <- design_check(prep)
w <- dc[dc$level == "warning", , drop = FALSE]
ok(any(w$scope == "Cluster 1" & grepl("Drug A has all-zero counts at week 9", w$message) &
         grepl("complete separation", w$message)),
   "design_check: all-zero arm-by-week cell listed as a warning")
ok(any(w$scope == "Cluster 2" & grepl("Drug B has all-zero counts at weeks 3, 6, and 9", w$message)),
   "design_check: several weeks of one arm in one message (serial comma)")
ok(!any(dc$level == "error"), "design_check: separation is a warning, not an error")
ok(all(grepl("not estimable", w$message)), "design_check: the warning says the estimates are not estimable")
vc <- as.character(validation_card(list(rows = nrow(prep), units = 1, subjects = 1, timepoints = 4,
                                        arms = 3, trajectories = 2, dropped_excluded = 0,
                                        subject = FALSE, messages = w)))
ok(!grepl("No warnings or errors", vc) && grepl("Ready, with warnings", vc),
   "validation card no longer says 'No warnings or errors'")
# all equal to the total is separation too
raw_t <- raw; i <- raw_t$cluster == "Cluster 1" & raw_t$arm == "Drug B" & raw_t$week == 6
raw_t$count[i] <- raw_t$total[i]
dct <- design_check(prepare_for_app(raw_t, cols, treatment_ref = "Control"))
ok(any(grepl("Drug B has counts equal to the total at week 6", dct$message)),
   "design_check: counts all equal to the total are flagged")
# an empty cell is an error (the DiD model needs every arm at every week)
raw_e <- raw[!(raw$cluster == "Cluster 1" & raw$arm == "Drug B" & raw$week == 6), ]
dce <- design_check(prepare_for_app(raw_e, cols, treatment_ref = "Control"))
ok(any(dce$level == "error" & dce$scope == "Cluster 1" & grepl("Drug B has no rows at week 6", dce$message)),
   "design_check: an empty arm-by-week cell is an error")

## ---- the generic guard ----
ok(identical(estimate_guard(c(0.5, -12, 1, 2, NA), c(0.1, 1, 6, Inf, 0.1)),
             c(TRUE, FALSE, FALSE, FALSE, FALSE)), "estimate_guard: |log OR| > 10, SE > 5, non-finite")
ok(identical(estimate_guard(c(50, -40), c(20, 8), count = FALSE), c(TRUE, TRUE)),
   "estimate_guard: continuous outcomes only need finite numbers")

## ---- fitted: not estimable, NA, out of Holm ----
fit_cache_clear()
res <- suppressWarnings(enrich_analysis(safe_run_analysis(prep, FALSE)))
ok(length(res$trajectories) == 2, "both clusters fitted")
e <- res$effects
ne1 <- e$trajectory == "Cluster 1" & e$model == "did" & e$arm == "Drug A" & e$time == 9
ok(sum(ne1) == 1 && !e$estimable[ne1], "Cluster 1, Drug A, week 9 is not estimable")
ok(all(is.na(unlist(e[ne1, c("log_or", "se", "or", "lo", "hi", "p_raw", "p_holm")]))),
   "not estimable row has no estimate, CI or P")
ok(grepl("Drug A at {pt} 9: all counts are 0", e$note[ne1], fixed = TRUE) &&
     grepl("Drug A at week 9: all counts are 0", tu_sub(e$note[ne1]), fixed = TRUE),
   "note names the cell (its timepoint word filled in from the time unit)")
ok(all(e$estimable[e$trajectory == "Cluster 1" & !ne1]), "other Cluster 1 terms stay estimable")
fam <- e[e$trajectory == "Cluster 1" & e$model == "did", , drop = FALSE]
ok(isTRUE(all.equal(fam$p_holm[fam$estimable], p.adjust(fam$p_raw[fam$estimable], "holm"))),
   "Holm runs over the estimable terms only (family of 5, not 6)")
s2 <- e[e$trajectory == "Cluster 2" & e$arm == "Drug B", , drop = FALSE]
ok(nrow(s2) == 4 && !any(s2$estimable), "Cluster 2, Drug B: slope and every DiD week not estimable")
ok(all(e$estimable[e$trajectory == "Cluster 2" & e$arm == "Drug A"]), "Cluster 2, Drug A still estimable")
ok(all(abs(e$log_or[e$estimable]) <= 10 & e$se[e$estimable] <= 5), "no absurd estimate survives")
ok(!any(e$sig_holm[!e$estimable]), "not estimable rows are never significant")

om <- res$omnibus
bad_om <- om$trajectory == "Cluster 1" & om$model == "did" & om$treatment == "Drug A"
ok(!om$estimable[bad_om] && is.na(om$p_int[bad_om]) && is.na(om$p_pkg[bad_om]),
   "joint test of an arm with a not estimable term is not estimable")
ok(om$estimable[om$trajectory == "Cluster 1" & om$model == "continuous" & om$treatment == "Drug A"],
   "the slope joint test of the same arm stays")

## ---- tables, summary and exports ----
st <- summary_table(res)
sd <- summary_display(st)
ok(sd[["effect__Drug B"]][sd$cluster == "Cluster 2"] == NE_TEXT &&
     sd[["p__Drug B"]][sd$cluster == "Cluster 2"] == NE_TEXT,
   "summary table: not estimable slope reads 'not estimable'")
ok(grepl("not estimable", sd[["omni_int__Drug A"]][sd$cluster == "Cluster 1"]),
   "summary table: not estimable joint test reads 'not estimable'")
ok(!any(grepl("\\bNA\\b", unlist(sd[, grepl("__", names(sd))]))), "summary table: no bare NA")
tr1 <- res$trajectories[["Cluster 1"]]; tr2 <- res$trajectories[["Cluster 2"]]
dref <- did_ref_table_df(did_vs_ref(tr1, "Control"), "Control")
ok(!dref$estimable[dref$Arm == arm_label("Drug A") & dref$Week == 9] &&
     dref$ci[dref$Arm == arm_label("Drug A") & dref$Week == 9] == "",
   "DiD table: blank CI on the not estimable row")
html <- function(x) paste(as.character(htmltools::as.tags(x)), collapse = "")
ok(grepl("not estimable", html(did_ref_reactable(dref))), "DiD reactable prints 'not estimable'")
sl2 <- slopes_vs_ref(tr2, "Control")
ok(all(!sl2$estimable[sl2$arm == "Drug B" | sl2$versus == "Drug B"]) &&
     all(is.na(sl2$p_tukey[!sl2$estimable])), "all-pairs slopes: pairs with Drug B not estimable")
dce1 <- did_contrast_estimable(tr1)
ok(length(dce1) == nrow(as.data.frame(tr1$did_contrasts)) && !all(dce1) && any(dce1),
   "all-pairs DiD contrasts: rows touching the cell flagged")
emm1 <- emm_table_df(tr1$emmeans, "Control", est = emm_estimable(tr1))
ok(sum(!emm1$estimable) == 1 && is.na(emm1$pct[!emm1$estimable]),
   "marginal means: the separated cell is not estimable")
for (nm in c("wald", "slopes", "did_all", "emm", "effects", "slopes_ref")) {
  r <- switch(nm,
    wald = wald_reactable(wald_table_df(om, "Cluster 1", "Control")),
    slopes = slopes_reactable(slopes_table_df(sl2, "Control")),
    did_all = did_all_reactable(did_all_table_df(tr1$did_contrasts, levels(tr1$did@frame$treatment),
                                                 "Control", est = dce1)),
    emm = emm_reactable(emm1),
    effects = effects_reactable(effects_table_df(e[e$trajectory == "Cluster 2", ], "Control")),
    slopes_ref = slopes_ref_reactable(slopes_ref_table_df(e[e$trajectory == "Cluster 2", ], "Control")))
  ok(grepl("not estimable", html(r)), sprintf("%s table renders and prints 'not estimable'", nm))
}
dcl <- data.frame(treatments = c("aPD1 - (aPD1+aCTLA4)", "(Drug A) - Combination"),
                  timepoints = "timepoint_cat0 - timepoint_cat21", estimate = 1, SE = 1,
                  z.ratio = 1, p.value = 0.5)
ok(identical(did_all_table_df(dcl, c("aPD1", "aPD1+aCTLA4", "Drug A", "Combination"), "aPD1")$Arms,
             c("aPD1 minus aPD1+aCTLA4", "Drug A minus Combination")),
   "all-pairs DiD labels: an arm name inside another is not mangled")
note <- as.character(not_estimable_note(e[e$trajectory == "Cluster 1", ], tr1))
ok(grepl("Not estimable", note) && grepl("Drug A at week 9", note) &&
     grepl("left out of the Holm adjustment", note) && grepl("complete separation", note),
   "Explore note names the cell, says not estimable and out of Holm")
ok(is.null(not_estimable_note(e[e$trajectory == "Cluster 1" & e$estimable, ], tr1)),
   "Explore note: none when every estimate is estimable")
tabs <- export_tables(res)
ok(all(c("estimable", "note") %in% names(tabs$effects_vs_ref)) &&
     "estimable" %in% names(tabs$did_contrasts_all_pairs) && "estimable" %in% names(tabs$emmeans),
   "exports carry the estimable column")
ok(all(abs(tabs$did_contrasts_all_pairs$estimate) <= 10, na.rm = TRUE),
   "exported all-pairs contrasts have no absurd estimate")
mt <- methods_text(res, list(source = "upload", cols = cols, structure = "nested",
                             family = "binomial"), "holm")
ok(grepl("not estimable and excluded from the Holm adjustment", mt), "Methods text names the exclusion")
tex <- latex_tabular(st)
ok(grepl("not estimable", tex), "LaTeX summary table shows 'not estimable'")
zf <- tempfile(fileext = ".zip")
settings <- list(source = "upload", data_file = "synthetic.csv", cols = cols, structure = "nested",
                 treatment_ref = "Control", ref_week = NULL, trajectory_exclude = "Other",
                 trajectories = NULL, drop_patient = FALSE, family = "binomial")
wz <- no_warn(write_export_zip(res, settings, zf, figures = TRUE))
if (length(wz)) print(unique(wz))
ok(file.exists(zf) && !length(wz), "zip export (tables and figures) without warnings")

## ---- plots: no errors, no warnings, the words drawn ----
ref <- "Control"
e1 <- e[e$trajectory == "Cluster 1", ]; e2 <- e[e$trajectory == "Cluster 2", ]
sub1 <- droplevels(prep[prep$trajectory == "Cluster 1", ])
plots <- list(
  fit_did = plot_fit(sub1, tr1$did, "DiD", log_y = TRUE),
  emm = plot_emm(tr1, log_y = TRUE),
  forest = plot_forest_vs_ref(e2, ref, "holm", 0),
  did_week = plot_did_by_week(e2, ref, "holm", 0),
  heat_s = plot_omnibus_heatmap(res, "continuous"),
  heat_d = plot_omnibus_heatmap(res, "did"),
  across = plot_arm_across(res, "Drug B"),
  fig3 = plot_figure3(res, "holm"))
for (nm in names(plots)) {
  wv <- no_warn(ggplot2::ggsave(tempfile(fileext = ".png"), plots[[nm]], width = 9, height = 7, dpi = 60))
  ok(!length(wv), sprintf("%s plot draws without warnings", nm))
}
lab_of <- function(p) unlist(lapply(ggplot2::ggplot_build(p)$data, function(d) d$label))
ok(any(grepl("not", lab_of(plots$forest))) && any(grepl("not", lab_of(plots$did_week))) &&
     any(grepl("not estimable", lab_of(plots$across))), "forests draw 'not estimable'")
hd <- heatmap_df(res, "continuous")
ok(grepl("not estimable", hd$lab[hd$trajectory == "Cluster 2" & hd$treatment == "Drug B"]),
   "heatmap tile of a not estimable slope reads 'not estimable'")
pb <- ggplot2::ggplot_build(plots$fit_did)
rib <- pb$data[[2]]
ok(all(is.finite(pb$layout$panel_params[[1]]$y.range)) &&
     diff(pb$layout$panel_params[[1]]$y.range) < 6,
   "DiD fit: the separated cell does not stretch the log axis (no 0 to 100% band)")
f3 <- fig3_data(res, "holm")
ok(all(is.finite(f3$emm$lo)) && !any(f3$emm$trajectory == "Cluster 1" & f3$emm$treatment == "Drug A" &
                                     f3$emm$week == 9), "Summary figure: no mean drawn in the separated cell")

## ---- fit cache: a derived or cached fit is flagged the same way ----
prep_b <- prepare_for_app(raw, cols, treatment_ref = "Drug A")
r0 <- fit_cache_stats()
res_b <- suppressWarnings(enrich_analysis(safe_run_analysis(prep_b, FALSE)))
rt <- fit_cache_stats() - r0
ok(rt[["fit"]] + rt[["derived"]] == 2, "reference change goes through the fit cache")
eb <- res_b$effects
ok(!any(eb$estimable[eb$trajectory == "Cluster 1" & eb$model == "did" & eb$time == 9]),
   "reference arm with the separated cell: every week-9 DiD term not estimable")
r0 <- fit_cache_stats()
res_c <- suppressWarnings(enrich_analysis(safe_run_analysis(prep, FALSE)))
ok((fit_cache_stats() - r0)[["hit"]] == 2 && identical(res_c$effects$estimable, e$estimable),
   "cache hit gives the same not estimable rows")

## ---- the reproduce script applies the same rule ----
csv <- tempfile(fileext = ".csv"); utils::write.csv(raw, csv, row.names = FALSE)
scr <- tempfile(fileext = ".R"); writeLines(reproduce_script(settings), scr)
outd <- tempfile("repro_")
log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(scr, csv, "cyclotraj"),
                                stdout = TRUE, stderr = TRUE,
                                env = c(paste0("CYCLOTRAJ_OUT=", outd))))
re <- tryCatch(utils::read.csv(file.path(outd, "effects_vs_ref.csv")), error = function(err) NULL)
ok(!is.null(re) && sum(!re$estimable) == sum(!e$estimable) && any(grepl("Not estimable", log)),
   "reproduce.R flags the same rows as the app")
# Joint tests too: an arm whose model has a not estimable term gets NA (as in
# the app's omnibus table and the ZIP's tables/omnibus.csv), not a number.
op <- tryCatch(utils::read.csv(file.path(outd, "omnibus_package.csv")), error = function(err) NULL)
ob <- tryCatch(utils::read.csv(file.path(outd, "omnibus_with_baseline.csv")), error = function(err) NULL)
app_om <- res$omnibus
bad_key <- with(app_om[!app_om$estimable, ], paste(trajectory, model, treatment))
ok(!is.null(op) && !is.null(ob) && length(bad_key) > 0 &&
     setequal(with(op[!op$estimable, ], paste(cluster, model, treatment)), bad_key) &&
     setequal(with(ob[!ob$estimable, ], paste(cluster, model, treatment)), bad_key) &&
     all(is.na(op$chisq[!op$estimable])) && all(is.na(op$p_value[!op$estimable])) &&
     all(is.na(ob$p_value[!ob$estimable])) && all(!is.na(op$p_value[op$estimable])),
   "reproduce.R: joint tests of a separated arm are not estimable, as in the app")
ok("Cluster 1 did Drug A" %in% bad_key, "app: the separated DiD joint test is the one flagged")

## ---- Methods: the Holm count is over the estimable coefficients ----
n_est <- sum(e$estimable)
ok(grepl(sprintf("of %d estimable coefficients had Holm-adjusted P", n_est), mt, fixed = TRUE) &&
     !grepl(sprintf("of %d coefficients had Holm-adjusted P", nrow(e)), mt, fixed = TRUE) &&
     grepl("(at most 2 slope and 6 difference-in-differences coefficients per cluster)", mt, fixed = TRUE),
   "Methods: Holm count over estimable coefficients; families 'at most' their full size")
mt_x <- methods_text(ex_fit <- load_example_fit("shiny_app/data/example_fit.rds")$analysis,
                     list(source = "example", cols = DEFAULT_COLS, structure = "nested",
                          family = "binomial"), "holm")
ok(!grepl("estimable", mt_x) && !grepl("at most", mt_x) &&
     grepl(sprintf("of %d coefficients had Holm-adjusted P", nrow(ex_fit$effects)), mt_x, fixed = TRUE),
   "Methods (all estimable): wording unchanged")

## ---- Explore forest: a not estimable row keeps its place in time order ----
fe <- e[e$trajectory == "Cluster 1", ]
pf <- plot_forest_vs_ref(fe, ref, "holm", 0, width_px = 1000)
pbf <- ggplot2::ggplot_build(pf)
did_pan <- which(grepl("Difference", as.character(pbf$layout$layout$panel)))
ylabs <- gsub("\n", ", ", pbf$layout$panel_params[[did_pan]]$y$get_labels())
want <- with(fe[fe$model == "did", ][order(match(fe$arm[fe$model == "did"], c("Drug A", "Drug B")),
                                          fe$time[fe$model == "did"]), ],
             sprintf("%s, wk %s", arm, time))
ok(identical(rev(ylabs), want),
   sprintf("forest DiD rows in arm then time order, top to bottom (got %s)", paste(rev(ylabs), collapse = " | ")))
ok(!fe$estimable[fe$model == "did" & fe$arm == "Drug A" & fe$time == 9],
   "forest order check covers a not estimable row (Drug A, wk 9)")

## ---- fits and marginal means: the separated cell is left out, not drawn at the floor ----
n_ne_cell <- nrow(model_degenerate_cells(tr1$did))
pbe <- ggplot2::ggplot_build(plots$emm)
pt_layer <- which(vapply(plots$emm$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))
ok(n_ne_cell == 1 && sum(is.finite(pbe$data[[pt_layer]]$y)) == nrow(as.data.frame(tr1$emmeans)) - n_ne_cell,
   "marginal means: no point in the not estimable cell")
pbd <- ggplot2::ggplot_build(plots$fit_did)
fit_pt <- which(vapply(plots$fit_did$layers, function(l)
  inherits(l$geom, "GeomPoint") && identical(l$aes_params$size, 2.2), logical(1)))
n_cells <- nlevels(droplevels(sub1$treatment)) * nlevels(droplevels(sub1$timepoint_cat))
ok(length(fit_pt) == 1 && sum(is.finite(pbd$data[[fit_pt]]$y)) == n_cells - n_ne_cell,
   "DiD fit: no fitted point in the not estimable cell")
flat <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))
ok(grepl("Nothing drawn where", flat(plots$fit_did$labels$caption)) &&
     grepl("Not drawn where a mean is not estimable", flat(plots$emm$labels$caption)),
   "fit and marginal-means captions say the cell is not drawn")

## ---- no "only one observation" messages (an arm seen at one week only) ----
msgs <- character(0)
withCallingHandlers(suppressWarnings(write_export_figures(res, "holm", tempfile("figs_"))),
  message = function(cm) { msgs <<- c(msgs, conditionMessage(cm)); invokeRestart("muffleMessage") })
ok(!any(grepl("only one observation", msgs)),
   sprintf("export figures print no 'only one observation' message (%d seen)", sum(grepl("only one observation", msgs))))
for (nm in names(plots)) {
  m <- character(0)
  withCallingHandlers(suppressWarnings(ggplot2::ggsave(tempfile(fileext = ".png"), plots[[nm]],
                                                       width = 9, height = 7, dpi = 60)),
    message = function(cm) { m <<- c(m, conditionMessage(cm)); invokeRestart("muffleMessage") })
  ok(!length(m), sprintf("%s plot draws without messages", nm))
}
ok(identical(nrow(line_rows(data.frame(g = c("a", "a", "b"), y = c(1, NA, 2)), "y", "g")), 0L) &&
     identical(nrow(line_rows(data.frame(g = c("a", "a", "b"), y = c(1, 3, 2)), "y", "g")), 2L),
   "line_rows keeps only series with two or more drawn values")

## ---- continuous outcomes: a cell with no variation; bundled examples clean ----
gr <- raw; gr$value <- stats::rnorm(nrow(gr), 10, 2)
gr$value[gr$cluster == "Cluster 1" & gr$arm == "Drug B" & gr$week == 3] <- 5
gcols <- list(clone = "unit_id", patient = "subject_id", treatment = "arm", timepoint = "week",
              outcome = "value", trajectory = "cluster")
gp <- prepare_for_app(gr, gcols, treatment_ref = "Control", family = "gaussian")
gdc <- design_check(gp)
ok(any(gdc$level == "warning" & grepl("Drug B has the same value in every row at week 3", gdc$message)),
   "gaussian: a constant arm-by-week cell is flagged")
gres <- suppressWarnings(enrich_analysis(safe_run_analysis(gp, FALSE)))
ge <- gres$effects
ok(!ge$estimable[ge$trajectory == "Cluster 1" & ge$model == "did" & ge$arm == "Drug B" & ge$time == 3] &&
     all(ge$estimable[ge$trajectory == "Cluster 2"]), "gaussian: the constant cell's DiD term not estimable")
craw <- utils::read.csv(system.file("extdata", "example_continuous.csv", package = "cyclotraj"))
cdc <- design_check(prepare_for_app(craw, CONTINUOUS_EXAMPLE_COLS, treatment_ref = "Control",
                                    family = "gaussian", transform = "log", offset = 1))
ok(!any(cdc$level == "warning"), "continuous example: no separation warnings")
xdc <- design_check(prepare_for_app(read_example_data(), DEFAULT_COLS))
ok(!any(xdc$level %in% c("warning", "error")), "count example: no separation warnings")
ex <- load_example_fit("shiny_app/data/example_fit.rds")
xe <- all_effects(ex$analysis)
ok(all(xe$estimable) && isTRUE(all.equal(xe$p_holm, ex$analysis$effects$p_holm)),
   "precomputed example: everything estimable, Holm P values unchanged")
cat("all separation checks passed\n")
