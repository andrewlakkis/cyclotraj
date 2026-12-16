# WP1 checks (helpers, fitting, inference, testServer) on the SYNTHETIC
# example bundled with cyclotraj. Run from the repository root:
#   Rscript shiny_app/tests/check_wp1.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}

## ---- helpers ------------------------------------------------------------------
ok(arm_label("aPD1", ref = "aCTLA-4") == "aPD1", "arm_label keeps an uploaded arm name (aPD1)")
ok(arm_label("aCTLA-4", "aCTLA-4") == "aCTLA-4 (reference)", "arm_label reference")
ok(arm_label("Foo") == "Foo", "arm_label unknown arm keeps raw value")
ok(natural_order(c("Cluster 10", "Cluster 2"))[1] == "Cluster 2", "natural_order")
ok(fmt_p(NA) == "NA", "fmt_p(NA)")
ok(fmt_p(0.0004) == "< 0.001" && fmt_p(0.0456) == "0.046", "fmt_p values")
g <- guess_columns(c("Clone_ID", "patient", "Arm", "Week", "count", "total"))
ok(is.na(g$trajectory), "guess_columns: no trajectory column gives NA")
ok(identical(g$clone, "Clone_ID") && identical(g$treatment, "Arm"), "guess_columns synonyms")
ok(all(names(arm_palette(c("aPD1", "X"))) == c("aPD1", "X")), "arm_palette keyed by raw code")

## ---- fitting ---------------------------------------------------------------------
raw <- read_example_data()
REF <- default_reference_arm(raw$treatment)
ok(identical(REF, "Control"), "default reference arm of the synthetic example is Control")
prep <- prepare_clone_data(raw, treatment_ref = REF)
res <- safe_run_analysis(prep, FALSE)
ok(length(res$trajectories) == 6 && nrow(res$failed) == 0, "6 trajectories, 0 failed")
ok(nrow(results_table(res)) == 36, "cyclotraj::results_table still works")

eff <- all_effects(res)
ok(nrow(eff) == 72, "72 effects (6 trajectories x (3 slope + 9 DiD))")
ok(all(eff$p_holm >= eff$p_raw - 1e-12) && all(eff$p_holm <= 1),
   "Holm P values are never below raw P values and never above 1")
ok(sum(eff$p_holm < 0.05) <= sum(eff$p_raw < 0.05), "Holm survivors are a subset of raw survivors")
ok(all(eff$sig_holm[eff$p_holm < 0.05]) && !any(eff$sig_holm[eff$p_holm >= 0.05]),
   "sig_holm flag agrees with p_holm < 0.05")
## Holm recomputed independently within each model x trajectory family
fam <- split(eff, paste(eff$trajectory, eff$model))
ok(all(vapply(fam, function(f) isTRUE(all.equal(f$p_holm, stats::p.adjust(f$p_raw, "holm"))),
              logical(1))), "p_holm equals p.adjust(holm) within each model x trajectory family")
ok(all(abs(eff$or - exp(eff$log_or)) < 1e-10) && all(eff$lo <= eff$or & eff$or <= eff$hi),
   "odds ratios are exp(log OR) and lie inside their 95% CI")
## simulation truths of the synthetic generator (data-raw/make_example_data.R)
ok(!any(eff$p_holm[eff$trajectory == "Cluster 2"] < 0.05), "Cluster 2 (simulated null) has no Holm-significant effect")
ok(any(eff$trajectory == "Cluster 3" & eff$arm == "Combination" & eff$model == "did" & eff$time == 3 &
       eff$p_holm < 0.05), "Cluster 3 Combination week 3 spike is Holm-significant in the DiD model")
ok(all(table(eff$trajectory, eff$model)[, "slope"] == 3) &&
   all(table(eff$trajectory, eff$model)[, "did"] == 9), "families of 3 and 9")

tg <- agreement_tags(eff, rule = "holm")
ok(nrow(tg) == 18, "agreement tags: one row per trajectory x non-reference arm")
## tags follow from the per-model significance flags
s_sig <- tapply(eff$p_holm[eff$model == "slope"] < 0.05,
                paste(eff$trajectory, eff$arm)[eff$model == "slope"], any)
d_sig <- tapply(eff$p_holm[eff$model == "did"] < 0.05,
                paste(eff$trajectory, eff$arm)[eff$model == "did"], any)
key <- paste(tg$trajectory, tg$arm); s_sig <- c(s_sig); d_sig <- c(d_sig)
want_tag <- ifelse(s_sig[key] & d_sig[key], "both", ifelse(s_sig[key], "slope only",
                   ifelse(d_sig[key], "DiD only", NA_character_)))
ok(identical(as.vector(tg$tag), as.vector(want_tag)), "agreement tags agree with the slope and DiD significance flags")

for (tv in names(res$trajectories)) {
  w1 <- cyclotraj::joint_wald(res$trajectories[[tv]]$continuous)
  p_sl <- eff$p_raw[eff$trajectory == tv & eff$model == "slope"]
  a_sl <- eff$arm[eff$trajectory == tv & eff$model == "slope"]
  ok(max(abs(w1$p_value[match(a_sl, w1$treatment)] - p_sl)) < 1e-8 && all(w1$df == 1),
     sprintf("%s: package continuous joint Wald (df 1) equals the slope p_raw", tv))
}
om <- omnibus_table(res)
ok(all(om$df_pkg[om$model == "continuous"] == 2) && all(om$df_pkg[om$model == "did"] == 4),
   "omnibus_table keeps df_pkg 2 / 4")
ok(all(om$df_int[om$model == "continuous"] == 1) && all(om$df_int[om$model == "did"] == 3),
   "omnibus_table df_int 1 / 3")

dg <- do.call(rbind, lapply(res$trajectories, function(t) fix_diagnostics(t$diagnostics)))
ok(all(dg$converged) && nrow(dg) == 12, "fix_diagnostics: converged TRUE for all 12")
ok(is.logical(dg$singular) && !anyNA(dg$singular) && all(dg$patient_sd_zero == (dg$sd_patient < 1e-4)),
   "fix_diagnostics: singular flags logical, patient_sd_zero consistent with sd_patient")

sv <- slopes_vs_ref(res$trajectories[["Cluster 4"]], REF)
eB <- eff$log_or[eff$trajectory == "Cluster 4" & eff$arm == "Drug A" & eff$model == "slope"]
ok(sum(sv$vs_reference) == 3 && all(sv$p_tukey >= 0 & sv$p_tukey <= 1) &&
   abs(sv$estimate[sv$arm == "Drug A" & sv$vs_reference] - eB) < 1e-6,
   "slopes_vs_ref reoriented: arm minus reference equals the interaction coefficient")
ok(nrow(did_vs_ref(res$trajectories[["Cluster 1"]], REF)) == 9, "did_vs_ref 9 estimands")

## ---- robustness --------------------------------------------------------------------
extra <- raw[raw$clone_id == raw$clone_id[1], ]
extra$k <- "Cluster 7"; extra$clone_id <- paste0(extra$clone_id, "_x")
r2 <- safe_run_analysis(prepare_clone_data(rbind(raw, extra), treatment_ref = REF), FALSE)
ok("Cluster 7" %in% r2$failed$trajectory && length(r2$trajectories) == 6, "single-clone trajectory listed in failed")
one <- raw[raw$treatment == REF, ]
r3 <- safe_run_analysis(prepare_clone_data(one, treatment_ref = REF), FALSE)
ok(length(r3$trajectories) == 0 && nrow(r3$failed) == 6, "one-arm data: everything failed, no error")
ok(nrow(omnibus_table(r3)) == 0 && nrow(all_effects(r3)) == 0, "empty analysis tables")
noref <- raw[!(raw$k == "Cluster 2" & raw$treatment == REF), ]
r4 <- safe_run_analysis(prepare_clone_data(noref, treatment_ref = REF), FALSE)
ok("Cluster 2" %in% r4$failed$trajectory &&
   grepl("reference", r4$failed$reason[r4$failed$trajectory == "Cluster 2"]), "missing reference arm flagged")
dc <- design_check(prepare_clone_data(noref, treatment_ref = REF))
ok(all(c("level", "scope", "message") %in% names(dc)), "design_check columns")

## ---- precomputed rds key matches ------------------------------------------------------
ex <- load_example_fit("shiny_app/data/example_fit.rds")
ok(!is.null(ex) && identical(ex$key, make_data_key(prep, FALSE)), "example_fit.rds key matches live data_key")

## ---- testServer -----------------------------------------------------------------------
options(cyclotraj_app.fit_count = 0L)
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  a <- analysis()
  ok(levels(a$data$treatment)[1] == REF, "testServer: reference is Control on cold start")
  ok(fit_count() <= 1, sprintf("testServer: fits on cold start = %d (<= 1)", fit_count()))
  session$setInputs(`explore-traj` = "Cluster 1")
  outs <- c("explore-traj_ui", "explore-verdict", "explore-badge", "explore-failed",
            "explore-fit_cont", "explore-fit_did", "explore-forest", "explore-emm",
            "explore-tbl_wald", "explore-tbl_slopes", "explore-tbl_did", "explore-tbl_did_all",
            "explore-tbl_emm", "explore-tbl_diag", "explore-fit_warnings",
            "overview-failed", "overview-cta", "summary-heatmap",
            "across-arm_ui", "across-forest", "across-caption", "datatab-design", "datatab-preview",
            "fit-status")
  for (o in outs) {
    v <- tryCatch({ output[[o]]; TRUE }, error = function(e) conditionMessage(e))
    ok(isTRUE(v), sprintf("output %s renders (%s)", o, if (isTRUE(v)) "ok" else v))
  }
  for (r in c("raw", "holm")) {
    session$setInputs(sig_rule = r, `summary-hm_model` = "did")
    ok(isTRUE(tryCatch({ output[["summary-heatmap"]]; output[["explore-forest"]]; TRUE },
                       error = function(e) FALSE)), paste("rule", r, "and toggles render"))
  }
  session$setInputs(`explore-traj` = "Cluster 99")
  e <- tryCatch({ output[["explore-fit_cont"]]; "rendered" }, error = function(e) e)
  ok(inherits(e, "shiny.silent.error"), "nonexistent trajectory is a silent req")
  ok(fit_count() <= 1, "no extra fits after interaction")

  ## Refit is offered only when it does something (fit$refit, output fit-refit)
  ok(identical(fit$refit(), "") && identical(output[["fit-refit"]], ""),
     "Refit hidden: example fitted and up to date")

  ## sensitivity switch: marks the fit stale; Refit refits once live
  n0 <- fit_count()
  session$setInputs(`data-drop_patient` = TRUE)
  ok(isTRUE(fit$stale()) && fit_count() == n0 && !isTRUE(analysis()$drop_patient),
     "setting change marks the fit stale without refitting")
  ok(identical(fit$refit(), "stale") && identical(output[["fit-refit"]], "stale"),
     "Refit shown: settings changed since the last fit")
  ok(grepl("from the last fit", output[["fit-status"]]$html), "stale: sidebar status marks the last fit")
  session$setInputs(`data-fit` = 1)
  a2 <- analysis()
  ok(fit_count() == n0 + 1 && isTRUE(a2$drop_patient) && length(a2$trajectories) == 6,
     "drop_patient refits once live after Refit")
  ok(identical(fit$refit(), ""), "Refit hidden again once the results are up to date")
  session$setInputs(`data-drop_patient` = FALSE, `data-fit` = 2)
  invisible(analysis())
  ok(fit_count() == n0 + 1 && !isTRUE(fit$stale()), "switching back uses the cache / precomputed fit")

  ## a new dataset resets the settings (sig_rule, sensitivity switch) and
  ## Upload with no file shows the same empty state on every result tab
  session$setInputs(sig_rule = "raw", `data-drop_patient` = TRUE)
  session$setInputs(`data-source` = "upload")
  ok(identical(fit$state(), "no_file"), "Upload with no file: state no_file")
  ok(identical(fit$refit(), "") && identical(output[["fit-refit"]], ""),
     "Refit hidden: Upload with no file")
  for (o in c("explore-nofit", "across-nofit", "summary-nofit", "figure3-nofit", "export-nofit",
              "datatab-nofit"))
    ok(grepl("Upload a data file", output[[o]]$html), paste(o, "shows the upload card"))
  session$setInputs(sig_rule = "holm")   # what the browser echoes after the reset
  session$setInputs(`data-source` = "example")
  invisible(analysis())
  ok(!isTRUE(data$drop_patient()) && identical(fit$state(), "fitted") && !isTRUE(fit$stale()) &&
     fit_count() == n0 + 1, "back to the example: settings reset, auto-fitted from cache")

  ## upload without a trajectory column, renamed columns: fits automatically
  up <- raw[raw$k == "Cluster 1", c("clone_id", "patient_alias", "treatment", "timepoint", "n", "n_tcells_tp")]
  names(up) <- c("Clone", "Subject", "Arm", "Week", "count", "total")
  tf <- tempfile(fileext = ".csv"); utils::write.csv(up, tf, row.names = FALSE)
  n1 <- fit_count()
  session$setInputs(`data-source` = "upload", `data-file` = list(datapath = tf, name = "up.csv"))
  ok(nrow(data$prepared()) == nrow(up) && levels(data$prepared()$treatment)[1] == REF,
     "upload: guessed mapping prepares data with default reference")
  r_up <- analysis()
  ok(identical(names(r_up$trajectories), "all") && fit_count() == n1 + 1,
     "upload: a complete mapping fits automatically, once")
  ok(identical(fit$refit(), ""), "Refit hidden: upload auto-fitted and up to date")
  ok(identical(output[["fit-exportable"]], "yes") && identical(export$downloads_disabled(), FALSE),
     "upload fitted: Download all shown and enabled")
  ok(isTRUE(tryCatch({ output[["explore-fit_cont"]]; output[["summary-heatmap"]]; TRUE },
                     error = function(e) FALSE)), "upload outputs render")
  ## duplicate mapping is a blocking, plain-language error
  session$setInputs(`data-c_total` = "count")
  e <- tryCatch(data$prepared(), error = function(e) conditionMessage(e))
  ok(is.character(e) && grepl("more than one field", e), "duplicate mapping blocked with a message")
  ok(identical(fit$refit(), ""), "Refit hidden: invalid column mapping")
  ok(identical(output[["fit-exportable"]], "no") && isTRUE(export$downloads_disabled()),
     "invalid mapping after a fit: Download all hidden, downloads disabled")
  ## patient-level data: clone '(none)'
  session$setInputs(`data-c_total` = "total", `data-c_clone` = "(none)")
  ok(isTRUE(data$no_clone()) && isTRUE(data$drop_patient()), "clone (none) drops the clone level")
})

## ---- reset toast: only when a setting was actually changed -----------------------
## The renderUI controls (reference arm and week, trajectory filters) send their
## first, default, values after start-up; that alone must not count as a change.
toasts <- character(0)
suppressMessages(trace("showNotification", where = asNamespace("shiny"), print = FALSE,
  tracer = quote(assign("toasts", c(get("toasts", envir = globalenv()), paste(ui)),
                        envir = globalenv()))))
shiny::testServer(app, {
  session$flushReact()
  invisible(analysis())
  # the first values the browser sends for the renderUI controls
  session$setInputs(`data-ref` = "Control", `data-ref_week` = "0",
                    `data-traj_exclude` = NULL, `data-traj_keep` = NULL)
  session$setInputs(`data-source` = "upload")
  ok(!any(grepl("settings reset", toasts)),
     "fresh session, example to Upload with nothing changed: no reset toast")
  session$setInputs(`data-source` = "example")
  session$setInputs(sig_rule = "raw")
  session$setInputs(`data-source` = "subject_demo")
  ok(sum(grepl("settings reset", toasts)) == 1, "a changed setting: one reset toast")
})
suppressMessages(untrace("showNotification", where = asNamespace("shiny")))
cat("ALL WP1 CHECKS PASSED\n")
