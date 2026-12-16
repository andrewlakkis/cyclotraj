# Diagnostics checks: random-effect SDs sit under the column of their role
# (unit, subject), read from the fitted models' VarCorr groups, and a singular
# fit is never reported as "No warnings were raised". Binomial GLMM and
# Gaussian LMM, nested and one-series-per-subject designs. SYNTHETIC data only.
# Run from the repository root:
#   Rscript shiny_app/tests/check_diag.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
vc_sd <- function(m, g) {
  v <- as.data.frame(lme4::VarCorr(m))
  v$sdcor[v$grp == g & v$var1 %in% "(Intercept)" & is.na(v$var2)][1]
}
html_of <- function(rt) as.character(htmltools::as.tags(rt))
sd_cols <- function(dg) intersect(c("sd_clone", "sd_patient"), names(diag_table_df(dg)))

check_design <- function(res, label, structure, has_subject = TRUE) {
  dg <- res$diagnostics
  ok(!is.null(dg) && nrow(dg) == 2 * length(res$trajectories), paste(label, ": diagnostics rows"))
  tv <- names(res$trajectories)[1]
  tr <- res$trajectories[[tv]]
  d1 <- dg[dg$trajectory == tv, , drop = FALSE]
  for (mod in c("continuous", "did")) {
    m <- if (mod == "did") tr$did else tr$continuous
    r <- d1[d1$model == mod, ]
    if (structure == "subject") {
      ok(is.na(r$sd_clone), sprintf("%s %s: no unit SD (not in model)", label, mod))
      ok(isTRUE(all.equal(r$sd_patient, vc_sd(m, "clone_id"))),
         sprintf("%s %s: subject SD = the model's single grouping SD", label, mod))
    } else {
      ok(isTRUE(all.equal(r$sd_clone, vc_sd(m, "clone_id"))), sprintf("%s %s: unit SD from clone_id", label, mod))
      if (has_subject)
        ok(isTRUE(all.equal(r$sd_patient, vc_sd(m, "patient_id"))),
           sprintf("%s %s: subject SD from patient_id", label, mod))
      else ok(is.na(r$sd_patient), sprintf("%s %s: subject term dropped, no subject SD", label, mod))
    }
  }
  cols <- sd_cols(d1)
  want <- if (structure == "subject") "sd_patient" else if (has_subject) c("sd_clone", "sd_patient") else "sd_clone"
  ok(identical(cols, want), sprintf("%s: SD columns shown = %s", label, paste(want, collapse = ", ")))
  h <- html_of(diag_reactable(diag_table_df(d1)))
  ok(!grepl(">NA<", h, fixed = TRUE), paste(label, ": no NA cells in the diagnostics table"))
  if (structure == "subject") ok(!grepl("SD unit", h) && grepl("SD subject", h),
                                 paste(label, ": header says SD subject, no SD unit"))
  invisible(d1)
}

## ---- binomial, nested (precomputed example) -------------------------------------------
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
check_design(enrich_analysis(res), "binomial nested", "nested")

## ---- binomial, nested with the subject term dropped -------------------------------------
bprep <- cyclotraj::prepare_clone_data(cyclotraj::read_example_data(), treatment_ref = "Control")
b1 <- bprep[bprep$trajectory == "Cluster 1", , drop = FALSE]; b1$trajectory <- droplevels(b1$trajectory)
check_design(enrich_analysis(safe_run_analysis(b1, drop_patient = TRUE)),
             "binomial nested, subject dropped", "nested", has_subject = FALSE)

## ---- binomial, one series per subject -----------------------------------------------------
subj <- utils::read.csv(file.path("shiny_app", SUBJECT_DEMO_PATH), stringsAsFactors = FALSE)
prep_s <- prepare_for_app(subj, SUBJECT_DEMO_COLS, structure = "subject")
res_s <- enrich_analysis(safe_run_analysis(prep_s, TRUE, structure = "subject"))
check_design(res_s, "binomial subject", "subject")

## ---- Gaussian, nested and one series per subject --------------------------------------
raw <- cyclotraj::read_example_data("continuous")
g <- prepare_for_app(raw, CONTINUOUS_EXAMPLE_COLS, treatment_ref = "Control", family = "gaussian",
                     transform = "log", offset = 1)
g1 <- g[g$trajectory == "G1", , drop = FALSE]; g1$trajectory <- droplevels(g1$trajectory)
res_g <- enrich_analysis(safe_run_analysis(g1, FALSE))
check_design(res_g, "gaussian nested", "nested")
ok(grepl("SD unit intercept", html_of(diag_reactable(diag_table_df(res_g$diagnostics)))),
   "gaussian nested: model-scale headers")
# one series per subject: each unit becomes its own subject
gs <- prepare_for_app(raw, modifyList(CONTINUOUS_EXAMPLE_COLS, list(clone = NULL, patient = "unit_id")),
                      treatment_ref = "Control", family = "gaussian", transform = "log", offset = 1,
                      structure = "subject")
res_gs <- enrich_analysis(safe_run_analysis(gs, TRUE, structure = "subject"))
check_design(res_gs, "gaussian subject", "subject")

mix <- res_g$diagnostics; mix$sd_patient[1] <- NA
ok(grepl("not in model", html_of(diag_reactable(diag_table_df(mix)))),
   "a term missing from one fit only shows 'not in model'")

## ---- singular fits are named; "No warnings" only when nothing happened -------------------
dg <- res$diagnostics
ok(any(dg$singular), "example has singular fits (test case)")
sing <- dg[dg$singular, , drop = FALSE][1, , drop = FALSE]
t1 <- as.character(fit_warnings_ui(NULL, sing))
ok(!grepl("No warnings were raised", t1) && grepl("Singular fit", t1) && grepl("variance was estimated at 0", t1),
   "singular fit without warnings: says singular, not 'No warnings were raised'")
t2 <- as.character(fit_warnings_ui(c("some warning"), sing))
ok(grepl("Singular fit", t2) && grepl("some warning", t2), "singular fit with warnings: both shown")
nons <- sing; nons$singular <- FALSE
ok(grepl("No warnings were raised", as.character(fit_warnings_ui(NULL, nons))),
   "non-singular fit without warnings: 'No warnings were raised'")
both <- rbind(sing, transform(sing, model = "did"))
ok(grepl("continuous-time and difference-in-differences models", as.character(fit_warnings_ui(NULL, both))),
   "both models singular: both named")
ok(!any(grepl(DASH_CLASS, c(t1, t2))), "no em/en dash in the new text")
cat("ALL DIAG CHECKS PASSED\n")
