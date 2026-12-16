# Fit cache checks (R/fit_cache.R) on the SYNTHETIC example bundled with
# cyclotraj. Run from the repository root:
#   Rscript shiny_app/tests/check_fitcache.R
# A reference-arm or reference-week change is derived exactly from cached fits;
# it must agree with a genuine refit to within optimizer tolerance.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
routes <- function(expr) { s0 <- fit_cache_stats(); force(expr); fit_cache_stats() - s0 }

raw <- read_example_data()
prep <- function(ref, wk = NULL, ...) prepare_for_app(raw, DEFAULT_COLS, treatment_ref = ref,
                                                     ref_week = wk, ...)
ex <- load_example_fit("shiny_app/data/example_fit.rds")
fit_cache_clear()
ok(fit_cache_register(ex$analysis) == 6, "precomputed example registers 6 trajectories")

## reference arm change: derived, no fit
r_b <- NULL
rt <- routes(r_b <- enrich_analysis(safe_run_analysis(prep("Drug B"), FALSE)))
ok(rt[["derived"]] == 6 && rt[["fit"]] == 0, "reference arm change is derived (no refit)")
ok(levels(r_b$data$treatment)[1] == "Drug B" &&
   all(vapply(r_b$trajectories, function(t) levels(t$did@frame$treatment)[1], "") == "Drug B"),
   "derived fits use the new reference arm")

## agreement with a genuine refit, every trajectory and both models
fit_cache_clear()
rt <- routes(r_g <- enrich_analysis(safe_run_analysis(prep("Drug B"), FALSE)))
ok(rt[["fit"]] == 6, "genuine refit after clearing the cache")
e1 <- r_b$effects; e2 <- r_g$effects
ok(identical(e1[, c("trajectory", "model", "arm", "time")], e2[, c("trajectory", "model", "arm", "time")]),
   "same effect rows")
ok(max(abs(e1$log_or - e2$log_or)) < 1e-3 && max(abs(e1$se - e2$se)) < 1e-3,
   sprintf("estimates and SEs agree (max diff %.1e, %.1e)",
           max(abs(e1$log_or - e2$log_or)), max(abs(e1$se - e2$se))))
ok(max(abs(e1$p_raw - e2$p_raw)) < 1e-3 && max(abs(e1$p_holm - e2$p_holm)) < 1e-3 &&
   identical(e1$sig_holm, e2$sig_holm),
   sprintf("raw and Holm P values agree (max diff %.1e)", max(abs(e1$p_holm - e2$p_holm))))
ok(max(abs(r_b$omnibus$p_int - r_g$omnibus$p_int)) < 1e-3, "joint Wald P values agree")
for (tv in names(r_g$trajectories)) for (m in c("continuous", "did"))
  ok(abs(deviance(r_b$trajectories[[tv]][[m]]) - deviance(r_g$trajectories[[tv]][[m]])) < 1e-3,
     sprintf("%s %s: same deviance", tv, m))
ok(identical(r_b$diagnostics$singular, r_g$diagnostics$singular) &&
   identical(r_b$diagnostics$converged, r_g$diagnostics$converged), "same diagnostics flags")

## reference week change: derived too; switching back is a cache hit
rt <- routes(safe_run_analysis(prep("Drug B", "6"), FALSE))
ok(rt[["derived"]] == 6 && rt[["fit"]] == 0, "reference week change is derived")
rt <- routes(safe_run_analysis(prep("Drug B"), FALSE))
ok(rt[["hit"]] == 6 && rt[["fit"]] == 0, "switching back is a cache hit")

## a trajectory subset reuses cached fits
rt <- routes(safe_run_analysis(prep("Drug B", trajectories = c("Cluster 2", "Cluster 5")), FALSE))
ok(rt[["hit"]] == 2 && rt[["fit"]] == 0, "trajectory subset reuses cached fits")

## a different model (patient random effect dropped) is fitted, not derived
rt <- routes(safe_run_analysis(prep("Drug B"), TRUE))
ok(rt[["fit"]] == 6, "dropping the patient random effect refits")

## the precomputed fits without the patient random effect, registered as in
## app.R, make that switch (and a reference change under it) fast
dp <- ex$extra$drop_patient
ok(length(dp$trajectories) == 6, "example_fit.rds carries the drop-patient fits")
fit_cache_clear()
a_dp <- ex$analysis
a_dp$trajectories <- dp$trajectories; a_dp$warnings <- dp$warnings; a_dp$drop_patient <- TRUE
fit_cache_register(ex$analysis); fit_cache_register(a_dp)
rt <- routes(safe_run_analysis(prep("Control"), TRUE))
ok(rt[["hit"]] == 6 && rt[["fit"]] == 0, "drop patient on the example is a cache hit")
rt <- routes(safe_run_analysis(prep("Drug B"), TRUE))
ok(rt[["derived"]] == 6 && rt[["fit"]] == 0, "reference change without the patient term is derived")

## the cache stays bounded
ok(length(.fit_cache$entries) <= FIT_CACHE_MAX_N, "cache size within its bound")
cat("all fit cache checks passed\n")
