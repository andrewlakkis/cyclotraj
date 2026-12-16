# WP2 checks (Summary figure, summary table, subject-level data, reference week,
# export) on the SYNTHETIC example data. Run from the repository root:
#   Rscript shiny_app/tests/check_wp2.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
has_dash <- function(x) any(grepl(DASH_CLASS, x))
tmp <- tempfile("wp2_"); dir.create(tmp)

ex <- load_example_fit("shiny_app/data/example_fit.rds")
res <- ex$analysis
REF <- "Control"
example_settings <- list(source = "example", data_file = "example_trajectories.csv",
  cols = DEFAULT_COLS, structure = "nested", treatment_ref = REF, ref_week = "0",
  trajectory_exclude = "Other", trajectories = NULL, drop_patient = FALSE, guard = NULL)

## ---- default preparation path is unchanged (precomputed key still matches) ----
raw <- read_example_data()
prep_default <- prepare_for_app(raw, DEFAULT_COLS, "nested", REF, "Other", "0", NULL)
ok(identical(make_data_key(prep_default, FALSE), ex$key), "prepare_for_app default key equals precomputed key")

## ---- 1. Figure 3 ---------------------------------------------------------------
p3 <- plot_figure3(res, "holm")
ok(inherits(p3, "patchwork") || inherits(p3, "ggplot"), "Figure-3 builder returns a ggplot/patchwork")
f3 <- file.path(tmp, "fig3.png")
save_figure3(p3, f3, 6, 3, "png")
ok(file.exists(f3) && file.size(f3) > 10000, "Figure 3 renders to PNG via ragg")
save_figure3(p3, file.path(tmp, "fig3.pdf"), 6, 3, "pdf")
ok(file.size(file.path(tmp, "fig3.pdf")) > 5000, "Figure 3 renders to PDF")
hd <- fig3_headers(res)
ok(all(hd$direction[hd$trajectory %in% c("Cluster 1", "Cluster 2")] == "Contracting"), "Cluster 1-2 Contracting")
ok(all(grepl("^Expanding, peak wk [0-9]+$", hd$direction[hd$trajectory %in% paste("Cluster", 3:6)])),
   "Cluster 3-6 Expanding with a peak week")
obs <- aggregate(perc ~ trajectory + timepoint_num, data = as.data.frame(res$data), FUN = mean)
pk <- vapply(split(obs, obs$trajectory), function(o) o$timepoint_num[which.max(o$perc)], numeric(1))
ok(all(hd$peak_week == pk[as.character(hd$trajectory)]), "header peak week is the week of the highest pooled mean")
ok(identical(hd$n_units, as.integer(table(res$data$trajectory[res$data$timepoint_num == 0])[hd$trajectory])),
   "header clone counts match the data")
p3b <- plot_figure3(res, "raw", arms = "Combination", log_y = FALSE)
save_figure3(p3b, file.path(tmp, "fig3b.png"), 6, 1, "png")
ok(TRUE, "Figure 3 arm subset + linear y renders")

## ---- 2. summary table ------------------------------------------------------------
st <- summary_table(res, "holm")
ok(nrow(st) == 6, "summary table has 6 rows")
tg <- agreement_tags(res$effects, "holm")
tg <- tg[tg$arm == "Combination", ]
ok(identical(st$tag__Combination, tg$tag[match(st$trajectory, tg$trajectory)]),
   "summary Combination tag column matches agreement_tags")
d0 <- res$data[res$data$timepoint_num == 0, ]
ok(identical(st$clones_total, as.integer(table(d0$trajectory)[st$trajectory])), "summary clone totals match the data")
ok(identical(st$clones_ref, as.integer(table(d0$trajectory[d0$treatment == REF])[st$trajectory])),
   "summary reference-arm clone counts match the data")
tex <- latex_tabular(st)
ok(grepl("\\begin{tabular}", tex, fixed = TRUE) && !has_dash(tex), "LaTeX has tabular, no em/en dash")
ok(grepl("$<$0.001", tex, fixed = TRUE), "LaTeX uses $<$0.001")
xl <- file.path(tmp, "sum.xlsx"); writexl::write_xlsx(list(summary = summary_display(st)), xl)
ok(file.size(xl) > 0, "summary XLSX writes")

## ---- 3. subject-level (non-nested) data ---------------------------------------------
subj <- utils::read.csv("shiny_app/data/example_subject_level.csv", stringsAsFactors = FALSE)
ok(length(unique(subj$treatment)) == 4 && all(table(unique(subj[, c("patient", "treatment")])$treatment) == 6) &&
   setequal(unique(subj$week), c(0, 3, 6, 9, 12)) && all(subj$marker_pos == round(subj$marker_pos)),
   "subject example: 4 arms, 6 subjects each, weeks 0-12, integer counts")
ok(nrow(subj) < 24 * 5, "subject example has attrition")
ps <- prepare_for_app(subj, SUBJECT_DEMO_COLS, "subject", REF, character(0), NULL, NULL)
ok(identical(as.character(ps$clone_id), as.character(ps$patient_id)), "subject mode: clone_id identical to patient_id")
rs <- safe_run_analysis(ps, drop_patient = FALSE, structure = "subject")
ok(isTRUE(rs$drop_patient), "subject mode forces drop_patient = TRUE")
ok(identical(names(rs$trajectories), "all") && nrow(rs$failed) == 0, "subject mode: 1 trajectory ('all'), 0 failed")
bars <- lme4::findbars(formula(rs$trajectories$all$continuous))
ok(length(bars) == 1, "subject mode: exactly one random term")
ok(identical(re_label("subject", TRUE), "Random intercept: subject only (no unit level)"), "subject RE label")
ok(isTRUE(nested_one_to_one(prepare_for_app(subj, modifyList(SUBJECT_DEMO_COLS, list(clone = "patient")),
                                            "nested", REF, character(0)))),
   "1:1 clone/patient nesting detected")
ok(!nested_one_to_one(prep_default), "nested example data is not 1:1")
ok(all(grepl("^subj_[0-9]+$", subj$patient)) && all(subj$treatment %in% c("Control", "Drug A", "Drug B", "Combination")),
   "subject example uses synthetic subj_ identifiers and the generic arm names only")
pct <- subj; pct$marker_pos <- round(100 * pct$marker_pos / pct$cells_total, 1); pct$cells_total <- 100
ok(identical(percentage_guard(pct$marker_pos, pct$cells_total), PERCENT_GUARD_MSG), "percentage guard fires")
ok(is.null(percentage_guard(subj$marker_pos, subj$cells_total)), "percentage guard silent on counts")
ok(grepl("^Counts look like percentages", PERCENT_GUARD_MSG), "guard wording")
rs <- enrich_analysis(rs)
p3s <- plot_figure3(rs, "holm"); save_figure3(p3s, file.path(tmp, "f3s.png"), 1, 3, "png")
ok(nrow(summary_table(rs)) == 1, "subject mode: Figure 3 and summary table work")

## ---- 4. reference week 3 -----------------------------------------------------------
p3w <- prepare_for_app(raw, DEFAULT_COLS, "nested", REF, "Other", "3", "Cluster 1")
ok(levels(p3w$timepoint_cat)[1] == "3" && all(sort(unique(p3w$timepoint_num)) == c(-3, 0, 3, 6)),
   "reference week 3: releveled and shifted")
r3 <- enrich_analysis(safe_run_analysis(p3w, FALSE))
ok(length(r3$trajectories) == 1 && nrow(r3$failed) == 0, "reference week 3: fit succeeds")
e3 <- r3$effects[r3$effects$model == "did", ]
ok(setequal(unique(e3$time), c(0, 6, 9)), "reference week 3: DiD coefficients for weeks 0, 6, 9")
sl0 <- res$effects[res$effects$trajectory == "Cluster 1" & res$effects$model == "slope", ]
sl3 <- r3$effects[r3$effects$model == "slope", ]
ok(max(abs(sl0$log_or[order(sl0$arm)] - sl3$log_or[order(sl3$arm)])) < 1e-4, "slopes invariant to reference week")
om0 <- res$omnibus[res$omnibus$trajectory == "Cluster 1", ]; om3 <- r3$omnibus
ok(max(abs(om0$p_pkg - om3$p_pkg[match(paste(om0$model, om0$treatment), paste(om3$model, om3$treatment))])) < 1e-4,
   "package joint Wald invariant to reference week")
pf <- plot_fit(droplevels(p3w), r3$trajectories[[1]]$continuous, "c", "#2166AC")
ok(min(ggplot2::layer_data(pf, 3)$x) == 0, "fit plot keeps original weeks after shift")
ok(nrow(subset_trajectories(prep_default, c("Cluster 2", "Cluster 5"))) == (29 + 64) * 4, "trajectory subset")

## ---- 5. export --------------------------------------------------------------------
zf <- file.path(tmp, "export.zip")
write_export_zip(res, example_settings, zf, "holm")
zl <- zip::zip_list(zf)$filename
need <- c("tables/effects_vs_ref.csv", "tables/omnibus.csv", "settings.txt", "reproduce.R", "methods_text.txt")
ok(all(need %in% zl) && any(startsWith(zl, "figures/")), "ZIP listing has tables, figures/, settings, reproduce, methods")
ok(all(c("figures/summary_figure.png", "figures/heatmap_did.pdf", "figures/Cluster_1_fits.png",
         "figures/Cluster_6_forest.pdf", "tables/summary_table.csv", "tables/failed_clusters.csv",
         "tables/did_contrasts_all_pairs.csv", "tables/slopes_all_pairs_tukey.csv") %in% zl),
   "ZIP has figure/table detail files")
xf <- file.path(tmp, "all.xlsx"); write_export_xlsx(res, example_settings, xf, "holm")
ok(file.size(xf) > 0 && "settings" %in% readxl::excel_sheets(xf), "XLSX with a settings sheet")
mt <- methods_text(res, example_settings, "holm")
dg <- do.call(rbind, lapply(res$trajectories, function(t) fix_diagnostics(t$diagnostics)))
n_flag <- sum(dg$singular %in% TRUE | dg$patient_sd_zero %in% TRUE)
n_holm <- sum(res$effects$p_holm < 0.05)
flag_txt <- if (n_flag) sprintf("%d of %d", n_flag, nrow(dg)) else "None of the"
ok(grepl(flag_txt, mt, fixed = TRUE) && !has_dash(mt), sprintf("methods text: '%s' fits flagged, no em dash", flag_txt))
ok(grepl(sprintf("%d of 72", n_holm), mt) && grepl("df = 1 in the continuous-time model", mt) && grepl("df = 2 and 4", mt),
   "methods text has the computed survivor count and df")
mtx <- methods_text(res, example_settings, "holm", latex = TRUE)
ok(grepl("$<$", mtx, fixed = TRUE) && !has_dash(mtx), "LaTeX methods variant escaped")
ok(safe_filename("a b/c(1).zip") == "a_b_c_1_.zip", "safe_filename")
ok(!grepl(" ", export_stem(example_settings)) && grepl(REF, export_stem(example_settings)) &&
   grepl(format(Sys.Date()), export_stem(example_settings)), "export names: no spaces, ref arm, date")
for (nm in c("settings.txt", "reproduce.R", "methods_text.txt")) {
  zip::unzip(zf, files = nm, exdir = tmp)
  ok(!has_dash(readLines(file.path(tmp, nm), warn = FALSE)), paste(nm, "has no em/en dash"))
}

## reproduce.R in a fresh process
rp <- file.path(tmp, "reproduce.R")
out_dir <- file.path(tmp, "repro_out")
data_path <- normalizePath(file.path("cyclotraj", "inst", "extdata", "example_trajectories.csv"))
log <- suppressWarnings(system2("Rscript", c(shQuote(rp)), stdout = TRUE, stderr = TRUE,
  env = c(paste0("CYCLOTRAJ_DATA=", data_path), paste0("CYCLOTRAJ_PKG_PATH=", normalizePath("cyclotraj")),
          paste0("CYCLOTRAJ_OUT=", out_dir))))
st_code <- attr(log, "status") %|0|% 0L
ok(st_code == 0, sprintf("generated reproduce.R exits 0 (status %s)", st_code))
ok(any(grepl(sprintf("Holm survivors (P < 0.05): %d", n_holm), log, fixed = TRUE)),
   sprintf("reproduce.R reproduces the app's %d Holm survivors", n_holm))
ok(file.exists(file.path(out_dir, "effects_vs_ref.csv")), "reproduce.R writes effects_vs_ref.csv")

## ---- testServer ---------------------------------------------------------------------
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  for (o in c("figure3-plot", "figure3-caption", "figure3-arms_ui", "summary-table", "summary-caption",
              "summary-tex", "export-settings", "export-methods", "export-repro", "fit-status")) {
    v <- tryCatch({ output[[o]]; TRUE }, error = function(e) conditionMessage(e))
    ok(isTRUE(v), sprintf("example: output %s renders (%s)", o, if (isTRUE(v)) "ok" else v))
  }
  session$setInputs(`figure3-log_y` = FALSE, `figure3-arms` = c("Combination", "Drug A"))
  ok(isTRUE(tryCatch({ output[["figure3-plot"]]; TRUE }, error = function(e) FALSE)), "Figure 3 toggles render")
  zp <- output[["export-dl_all"]]
  ok(is.character(zp) && file.exists(zp) && file.size(zp) > 1000, "Download all writes a non-empty ZIP")
  ok("reproduce.R" %in% zip::zip_list(zp)$filename, "Download all ZIP contains reproduce.R")
  x <- output[["summary-dl_tex"]]
  ok(file.exists(x) && any(grepl("tabular", readLines(x))), "summary LaTeX download")

  ## subject-level demo, then Fit
  session$setInputs(`data-source` = "subject_demo")
  ok(identical(data$structure(), "subject") && isTRUE(data$drop_patient()), "demo: subject structure, drop_patient forced")
  ok(identical(as.character(data$prepared()$clone_id), as.character(data$prepared()$patient_id)),
     "demo: clone_id = patient_id")
  session$setInputs(`data-fit` = 1)
  a <- analysis()
  ok(identical(names(a$trajectories), "all") && identical(a$structure, "subject"), "demo: fitted one series group")
  for (o in c("overview-cta", "summary-heatmap", "datatab-validation",
              "explore-fit_cont", "explore-fit_did", "explore-forest", "explore-tbl_did", "explore-re_struct",
              "figure3-plot", "summary-table", "fit-status", "datatab-design")) {
    v <- tryCatch({ output[[o]]; TRUE }, error = function(e) conditionMessage(e))
    ok(isTRUE(v), sprintf("demo: output %s renders (%s)", o, if (isTRUE(v)) "ok" else v))
  }
  ok(grepl("Subjects", output[["datatab-validation"]]$html) &&
     !grepl("Series|Units", output[["datatab-validation"]]$html),
     "validation card counts subjects only (no 'Series' or 'Units' item)")
  ok(grepl("subject intercept only", output[["fit-status"]]$html), "sidebar status labels the subject-only random intercept")
  ok(grepl("Explore results", output[["overview-cta"]]$html), "demo: Overview CTA reads Explore results after the fit")

  ## percentage upload fires the guard in the validation panel
  tf <- tempfile(fileext = ".csv"); utils::write.csv(pct, tf, row.names = FALSE)
  session$setInputs(`data-source` = "upload", `data-structure` = "subject",
                    `data-file` = list(datapath = tf, name = "pct.csv"),
                    `data-c_count` = "marker_pos", `data-c_total` = "cells_total", `data-c_timepoint` = "week")
  dg <- data$design()
  ok(any(dg$message == PERCENT_GUARD_MSG), "percentage guard appears in the validation panel")

  ## reference week + exclusion feed data_key
  session$setInputs(`data-source` = "example", `data-structure` = "nested")
  k0 <- data$data_key()
  session$setInputs(`data-ref_week` = "3")
  ok(!identical(data$data_key(), k0) && levels(data$prepared()$timepoint_cat)[1] == "3", "ref week feeds data_key")
  session$setInputs(`data-ref_week` = "0", `data-traj_keep` = c("Cluster 1", "Cluster 2"))
  ok(nlevels(data$prepared()$trajectory) == 2, "trajectory subset feeds prepared data")
  session$setInputs(`data-traj_keep` = character(0))
  ok(identical(data$data_key(), k0), "clearing the subset returns to the default key")
})
cat("ALL WP2 CHECKS PASSED\n")
