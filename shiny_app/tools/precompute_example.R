# Precompute the example fit so the app's first load is instant.
# Run from the repository root:  Rscript shiny_app/tools/precompute_example.R
# Writes shiny_app/data/example_fit.rds = list(key, analysis, created, versions),
# fitted on the SYNTHETIC example bundled with the cyclotraj package
# (cyclotraj/inst/extdata/example_trajectories.csv). The app uses it only when
# its key matches the live data_key (default reference arm, reference week 0,
# subject random effect kept); otherwise it fits live.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE, export_all = FALSE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)

raw <- cyclotraj::read_example_data()
ref <- default_reference_arm(raw[[DEFAULT_COLS$treatment]])   # arm_A
prepared <- cyclotraj::prepare_clone_data(raw, treatment_ref = ref)
t0 <- Sys.time()
res <- enrich_analysis(safe_run_analysis(prepared, drop_patient = FALSE))
key <- make_data_key(prepared, FALSE)
res$key <- key
stopifnot(length(res$trajectories) == length(unique(raw[[DEFAULT_COLS$trajectory]])),
          nrow(res$failed) == 0)
dir.create("shiny_app/data", showWarnings = FALSE)
saveRDS(list(key = key, analysis = res, created = Sys.time(),
             versions = c(R = as.character(getRversion()),
                          lme4 = as.character(packageVersion("lme4")),
                          emmeans = as.character(packageVersion("emmeans")))),
        "shiny_app/data/example_fit.rds", compress = "xz")
cat(sprintf("Wrote shiny_app/data/example_fit.rds (key %s, reference %s, %.1f s, %.0f KB)\n",
            key, ref, as.numeric(difftime(Sys.time(), t0, units = "secs")),
            file.size("shiny_app/data/example_fit.rds") / 1024))
