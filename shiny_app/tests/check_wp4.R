# WP4 checks: arm display order, log-scale default, significance legend keys,
# chip contrast, unit-aware wording, reference-arm synonyms, stale exports and
# stale arm selections. Uses the SYNTHETIC example data. Run from the
# repository root:
#   Rscript shiny_app/tests/check_wp4.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
ref <- levels(res$data$treatment)[1]
want <- c("Control", "Combination", "Drug A", "Drug B")

## ---- 1. arm display order ------------------------------------------------------------
ok(identical(arm_display_order(levels(res$data$treatment), ref), want),
   "display order: reference, then Combination (fixed order), then other arms in natural order")
## the fixed order for the recognised checkpoint-blockade codes (ARM_MAP)
icb <- c("aCTLA-4", "Combination", "aPD1", "aPD-1 (naive)")
ok(identical(arm_display_order(rev(icb), "aCTLA-4"), icb),
   "display order for recognised codes: reference, Combination, prior ipi, naive")
ok(identical(arm_display_order(c("Zeta", "Arm 10", "Combination", "Arm 2", "aPD1"), "Zeta"),
             c("Zeta", "Combination", "aPD1", "Arm 2", "Arm 10")),
   "display order: unknown arms last, in natural order")
ok(identical(arm_display_order(icb, "aPD1"), c("aPD1", "Combination", "aPD-1 (naive)", "aCTLA-4")),
   "display order: another reference arm comes first")
ok(identical(levels(res$data$treatment), c("Control", "Drug A", "Drug B", "Combination")),
   "model factor levels are unchanged (display only)")
ok(identical(unname(arm_choices(levels(res$data$treatment)[-1], ref)), want[-1]), "selector choices in display order")
hd <- heatmap_df(res, "continuous", "pkg", "holm")
ok(identical(levels(hd$arm_lab), arm_label(want[-1])), "heatmap columns in display order")
fd <- fig3_data(res, "holm")
ok(identical(fd$arms, want), "Figure 3 legend and rows in display order")
ok(identical(attr(summary_table(res, "holm"), "arms"), want[-1]), "summary table arm groups in display order")
e1 <- res$effects[res$effects$trajectory == "Cluster 1", , drop = FALSE]
ok(identical(slopes_ref_table_df(e1, ref)$Arm, arm_label(want[-1])), "slope table rows in display order")
ok(identical(unique(did_ref_table_df(did_vs_ref(res$trajectories[["Cluster 1"]], ref), ref)$Arm),
             arm_label(want[-1])), "DiD table rows in display order")
ok(identical(unique(emm_table_df(res$trajectories[["Cluster 1"]]$emmeans, ref)$Arm), arm_label(want, ref)),
   "marginal means table rows in display order")
ok(identical(unique(wald_table_df(res$omnibus, "Cluster 1", ref)$Arm), arm_label(want[-1])),
   "omnibus table rows in display order")
sub1 <- droplevels(res$data[res$data$trajectory == "Cluster 1", , drop = FALSE])
pf <- plot_fit(sub1, res$trajectories[["Cluster 1"]]$continuous, "c")
ok(identical(sub(" \\(n=.*$", "", levels(pf$layers[[3]]$data$treatment_label)), arm_label(want, ref)),
   "fitted-curve facets in display order")
pe <- plot_emm(res$trajectories[["Cluster 1"]])
ok(identical(levels(pe$data$treatment), want), "marginal means legend in display order")
pal1 <- arm_palette(c("Zed", "Alpha")); pal2 <- arm_palette(c("Alpha", "Zed"))
ok(identical(pal1[["Zed"]], pal2[["Zed"]]), "unknown arm colours do not depend on display order")

## ---- 2. log scale default in Explore ------------------------------------------------
ui <- as.character(mod_explore_ui("explore"))
sw <- regmatches(ui, regexpr('<input[^>]*id="explore-log_y"[^>]*>', ui))
ok(length(sw) == 1 && grepl("checked", sw), "Explore log-scale switch is on by default")

## ---- 3. significance legend keys always render --------------------------------------
e3 <- res$effects[res$effects$trajectory == "Cluster 2", , drop = FALSE]
ok(!any(apply_rule(e3[e3$model == "did", ], "holm")$sig), "Cluster 2 DiD has no Holm-significant week (test case)")
for (nm in c("did_week", "forest", "across")) {
  p <- switch(nm, did_week = plot_did_by_week(e3, ref, "holm"), forest = plot_forest_vs_ref(e3, ref, "holm"),
              across = plot_arm_across(res, "Drug B", "holm"))
  sl <- Filter(function(l) "shape" %in% names(l$mapping) || "alpha" %in% names(l$mapping), p$layers)
  ok(length(sl) >= 2 && all(vapply(sl, function(l) isTRUE(l$show.legend), logical(1))),
     sprintf("%s: significance layers force their legend keys", nm))
  gd <- ggplot2::get_guide_data(p, "shape")
  ok(!is.null(gd) && nrow(gd) == 2, sprintf("%s: shape legend has both keys", nm))
}

## ---- 4. chip contrast ---------------------------------------------------------------
for (h in unique(c(ARM_MAP$colour, grDevices::hcl.colors(4, "Dark 3"))))
  ok(contrast_ratio(badge_fill(h), "#FFFFFF") >= 4.5, sprintf("badge fill for %s reaches 4.5:1 (%s)", h, badge_fill(h)))
ok(badge_fill("#0072B2") == "#0072B2" && badge_fill("#4D4D4D") == "#4D4D4D", "passing colours are unchanged")
vc <- as.character(verdict_chips(agreement_tags(e1, "holm"), ref, "holm"))
pal <- arm_palette(levels(res$data$treatment))
sig_arms <- agreement_tags(e1, "holm"); sig_arms <- sig_arms$arm[!is.na(sig_arms$tag)]
ok(length(sig_arms) > 0 && all(vapply(pal[sig_arms], function(h) grepl(badge_fill(h), vc, ignore.case = TRUE),
                                      logical(1))), "verdict chips use the WCAG-passing badge fills")
pos <- vapply(sig_arms, function(a) regexpr(a, vc, fixed = TRUE)[1], integer(1))
ok(all(pos > 0) && !is.unsorted(pos[order(match(sig_arms, want))]), "verdict chips in display order")

## ---- 5. unit-aware wording ------------------------------------------------------------
subj <- utils::read.csv(file.path("shiny_app", SUBJECT_DEMO_PATH), stringsAsFactors = FALSE)
one <- subj[subj$patient == subj$patient[1], ]
dc_s <- design_check(prepare_for_app(one, SUBJECT_DEMO_COLS, structure = "subject"), "subject")
ok(any(grepl("Only 1 subject;", dc_s$message)) && !any(grepl("clone", dc_s$message)),
   "subject mode design check says subject, never clone")
ok(any(grepl("subjects, reference arm", dc_s$message)), "subject mode info line counts subjects")
dc_n <- design_check(prepare_for_app(one, modifyList(SUBJECT_DEMO_COLS, list(clone = "patient")),
                                     structure = "nested"))
ok(any(grepl("Only 1 unit;", dc_n$message)) && !any(grepl("clone|patient", dc_n$message)),
   "nested mode says unit and subject, never clone or patient")
prep_s <- prepare_for_app(subj, SUBJECT_DEMO_COLS, structure = "subject")
res_s <- enrich_analysis(safe_run_analysis(prep_s, TRUE, structure = "subject"))
p3s <- plot_figure3(res_s, "holm")
ok(identical(p3s[[1]]$labels$y, "% of cells (log scale)"), "subject Figure 3 y axis: % of cells (log scale)")
ok(identical(plot_figure3(res_s, "holm", log_y = FALSE)[[1]]$labels$y, "% of cells"), "subject linear axis")
ok(identical(plot_figure3(res, "holm")[[1]]$labels$y, "Unit frequency (% of sample, log scale)"), "nested axis says unit")

## ---- 6. reference arm synonyms --------------------------------------------------------
cases <- list(list(c("PD1 naive", "Ipi", "Combo"), "Ipi"), list(c("x", "anti-CTLA-4"), "anti-CTLA-4"),
              list(c("Pembro", "CTLA4"), "CTLA4"), list(c("ipilimumab", "Combo"), "ipilimumab"),
              list(c("b", "ipi", "aCTLA-4"), "aCTLA-4"), list(c("Combo", "IPI"), "IPI"),
              list(c("Combo", "Anti_CTLA.4"), "Anti_CTLA.4"))
for (cs in cases)
  ok(identical(default_reference_arm(cs[[1]]), cs[[2]]),
     sprintf("default reference for {%s} is %s", paste(cs[[1]], collapse = ", "), cs[[2]]))
ok(default_reference_arm(c("Zeta", "Arm 2", "Arm 10")) == "Arm 2", "no CTLA-4 arm: first in natural order")
ok(default_reference_arm(c("Drug A", "Combination", "Control", "Drug B")) == "Control",
   "a control arm is the default reference (example arms)")
ok(default_reference_arm(c("Ipi", "Placebo")) == "Placebo" && default_reference_arm(c("b", "ctrl")) == "ctrl",
   "control synonyms (placebo, ctrl) win over anti-CTLA-4 and natural order")
ok(default_reference_arm(c("ipi_combo", "B")) == "B", "partial matches are not synonyms")

## ---- 7. removed parameters --------------------------------------------------------------
ok(identical(names(formals(slopes_reactable)), c("df", "dark")) &&
   identical(names(formals(did_ref_reactable)), c("df", "dark")), "unused table parameters removed")

## ---- 8 and 9: testServer ------------------------------------------------------------------
renamed <- subj
# relabel the synthetic arms with codes that exercise the reference-arm synonyms
renamed$treatment <- c(Control = "Ipi", `Drug A` = "PD1 naive", `Drug B` = "Pembro",
                       Combination = "Combo")[subj$treatment]
tf <- tempfile(fileext = ".csv"); utils::write.csv(renamed, tf, row.names = FALSE)
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  ok(identical(export$downloads_disabled(), FALSE), "example: downloads enabled")
  session$setInputs(`across-arm` = "Drug B", `figure3-arms` = "Drug B")
  ok(isTRUE(tryCatch({ output[["across-forest"]]; TRUE }, error = function(e) FALSE)), "across renders Drug B")

  ## upload with other arm names: Ipi is the default reference; stale selections recover
  session$setInputs(`data-source` = "upload", `data-structure` = "subject",
                    `data-file` = list(datapath = tf, name = "renamed.csv"),
                    `data-c_count` = "marker_pos", `data-c_total` = "cells_total", `data-c_timepoint` = "week")
  ok(identical(data$ref(), "Ipi"), "upload: anti-CTLA-4 synonym 'Ipi' is the default reference")
  session$setInputs(`data-fit` = 1)
  a <- analysis()
  ok(identical(levels(a$data$treatment)[1], "Ipi"), "upload fitted with reference Ipi")
  fr <- tryCatch(output[["across-forest"]], error = function(e) e)
  ok(!inherits(fr, "error") && grepl("Combo", fr$alt), "stale Across arm (Drug B) falls back to a valid arm")
  ok(!inherits(tryCatch(output[["figure3-plot"]], error = function(e) e), "error"),
     "stale Figure 3 arm selection falls back to every arm")
  dc <- data$design()
  ok(!any(grepl("clone", dc$message, ignore.case = TRUE)), "subject upload: design messages never say clone")
  ok(identical(export$downloads_disabled(), FALSE), "fresh fit: downloads enabled")
  zp <- tryCatch(output[["export-dl_repro"]], error = function(e) e)
  ok(!inherits(zp, "error") && file.exists(zp), "fresh fit: reproduce.R downloads")

  ## change a setting without refitting: downloads disabled until refit
  session$setInputs(`data-ref_week` = "3")
  ok(isTRUE(fit$stale()) && isTRUE(export$downloads_disabled()), "stale fit: downloads disabled")
  ok(grepl("disabled", output[["export-methods"]]$html), "stale fit: Export tab says downloads are disabled")
  blocked <- tryCatch({ output[["export-dl_methods"]]; FALSE }, error = function(e) TRUE)
  ok(blocked, "stale fit: server refuses the download")
  session$setInputs(`data-fit` = 2)
  invisible(analysis())
  ok(!isTRUE(fit$stale()) && identical(export$downloads_disabled(), FALSE), "after refit: downloads enabled")
})

## ---- house style ----------------------------------------------------------------------
ok(!any(grepl(DASH_CLASS, readLines("shiny_app/www/export.js", warn = FALSE))), "export.js has no em/en dash")
cat("ALL WP4 CHECKS PASSED\n")
