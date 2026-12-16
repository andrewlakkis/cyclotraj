# WP5 checks: the Gaussian (continuous-outcome) path. Uses the SYNTHETIC
# continuous example bundled with cyclotraj (read_example_data("continuous")).
# Run from the repository root:
#   Rscript shiny_app/tests/check_wp5.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}

## ---- helpers --------------------------------------------------------------------------
raw <- cyclotraj::read_example_data("continuous")
cols <- CONTINUOUS_EXAMPLE_COLS
prep <- prepare_for_app(raw, cols, treatment_ref = "Control", family = "gaussian",
                        transform = "log", offset = 1)
ok(identical(attr(prep, "cyclotraj_family"), "gaussian"), "prepare_for_app: gaussian family")
ok(all(c("y", "y_raw") %in% names(prep)) && !"perc" %in% names(prep), "prepare_for_app: y columns, no perc")
ok(isTRUE(all.equal(prep$y, log(prep$y_raw + 1))), "prepare_for_app: log(y + 1)")
ok(identical(required_fields("gaussian"), REQUIRED_FIELDS_GAUSSIAN) &&
   identical(required_fields("binomial"), REQUIRED_FIELDS), "required fields depend on the family")
dc <- design_check(prep)
ok(!any(grepl("all-zero", dc$message)), "design_check: no all-zero-count warning for gaussian")

## the data key: unchanged for binomial nested data, family-specific for gaussian
k1 <- make_data_key(prep, FALSE, extra = list(NULL, "gaussian", "log", 1, re_opts_clean(NULL)))
k2 <- make_data_key(prep, FALSE, extra = list(NULL, "gaussian", "log", 1,
                                               re_opts_clean(list(trt_time = TRUE))))
ok(!identical(k1, k2), "data key changes with the random-effect settings")
ex <- load_example_fit("shiny_app/data/example_fit.rds")
bprep <- cyclotraj::prepare_clone_data(cyclotraj::read_example_data(), treatment_ref = "Control")
ok(identical(make_data_key(bprep, FALSE), ex$key), "binomial example key still matches the precomputed fit")

## RE options map onto cyclotraj arguments
ok(identical(fit_re_args(NULL, family = "gaussian"), list()), "no RE options: package defaults")
ok(identical(fit_re_args(list(trt_time = TRUE), family = "binomial"), list()), "binomial ignores RE options")
a <- fit_re_args(list(subject_slope = TRUE, unit_slope = TRUE, trt_time = TRUE), family = "gaussian")
ok(identical(a, list(re_unit = "slope", re_subject = "slope", random_trt_time = TRUE)), "RE options mapped")
ok(identical(fit_re_args(list(trt_time = TRUE, subject_slope = TRUE), "subject", TRUE, "gaussian"),
             list(re_unit = "slope")), "subject structure: subject slope becomes the unit slope")

## fit, enrich, tables
g1 <- prep[prep$trajectory == "G1", , drop = FALSE]
g1$trajectory <- droplevels(g1$trajectory)
res <- enrich_analysis(safe_run_analysis(g1, FALSE,
  re_opts = list(subject_slope = TRUE, unit_slope = TRUE, trt_time = TRUE)))
ok(length(res$trajectories) == 1 && nrow(res$failed) == 0, "G1 fitted")
ok(identical(res$family, "gaussian") && identical(res$scale, "ratio"), "res$family and res$scale stored")
ok(grepl(".tt_1", attr(res$trajectories$G1$continuous, "cyclotraj_re"), fixed = TRUE),
   "random treatment-by-time terms fitted")
ok(grepl("treatment by time", analysis_re_label(res)), paste("RE label:", analysis_re_label(res)))
ok(all(c("F_int", "den_df_int", "F_pkg", "den_df_pkg") %in% names(res$omnibus)), "omnibus carries F and den_df")
ok(all(res$omnibus$df_int[res$omnibus$model == "continuous"] == 1) &&
   all(res$omnibus$df_int[res$omnibus$model == "did"] == 4), "omnibus df 1 / 4")
e <- res$effects
ok(nrow(e) == 2 + 8, "effects: 2 slope + 8 DiD terms")
ok(isTRUE(all.equal(e$or, exp(e$log_or))), "effects: ratio scale (exp of the estimate)")
sA <- e[e$model == "slope" & e$arm == "Drug A", ]
ok(sA$or < 1 && sA$p_raw < 0.01, "Drug A slows growth in G1")
tg <- agreement_tags(e)
ok(identical(tg$direction[tg$arm == "Drug A"], "down"), "agreement direction against the null value")
wt <- wald_table_df(res$omnibus, "G1", "Control")
ok(all(c("F_int", "den_df_int") %in% names(wt)), "Wald table has F and Den. df")
ok(inherits(wald_reactable(wt), "reactable"), "Wald reactable renders")
st <- slopes_table_df(slopes_vs_ref(res$trajectories$G1, "Control"), "Control"); attr(st, "scale") <- "ratio"
ok(inherits(slopes_reactable(st), "reactable"), "slopes reactable renders on the ratio scale")
em <- emm_table_df(res$trajectories$G1$emmeans, "Control")
ok("mean" %in% names(em) && all(em$mean > 0), "marginal means on the outcome scale")
ok(eff_short("ratio") == "Ratio/wk" && eff_label("difference", "did") == "Difference in differences",
   "effect labels from cyclotraj::effect_label")
sm <- summary_table(res)
ok(identical(attr(sm, "scale"), "ratio") && grepl("Ratio/wk", latex_tabular(sm)), "summary table uses the ratio label")

## plots
hm <- heatmap_df(res, "continuous", "int")
ok(identical(hm$glyph[hm$treatment == "Drug A"], GLYPH_DOWN), "heatmap arrow: sign(effect - null)")
ok(inherits(plot_omnibus_heatmap(res), "ggplot"), "heatmap builds")
pf <- plot_fit(droplevels(g1), res$trajectories$G1$continuous, "c", log_y = TRUE)
ok(inherits(pf, "ggplot") && identical(pf$labels$y, "log(volume + 1)") && is.null(pf$labels$caption),
   "fit plot: model-scale label, no log floor")
pfo <- plot_forest_vs_ref(e, "Control", scale = "ratio")
ok(inherits(pfo, "ggplot") && identical(pfo$layers[[1]]$data$xintercept, 1), "forest: vline at 1 (ratio)")
pfd <- plot_forest_vs_ref(transform(e, or = log_or, lo = log(lo), hi = log(hi)), "Control", scale = "difference")
ok(identical(pfd$layers[[1]]$data$xintercept, 0), "forest: vline at 0 (difference)")
has_log_x <- function(p) any(vapply(p$scales$scales, function(s)
  "x" %in% s$aesthetics && grepl("log", s$trans$name %||% ""), logical(1)))
ok(has_log_x(pfo) && !has_log_x(pfd), "forest: log10 x only on the ratio scales")
ok(inherits(plot_did_by_week(e, "Control", scale = "ratio"), "ggplot"), "DiD-by-week builds")
ok(inherits(plot_emm(res$trajectories$G1, "Geometric mean of volume"), "ggplot"), "marginal means plot builds")
ok(inherits(plot_arm_across(res, "Drug A"), "ggplot"), "across plot builds")
ok(grepl("geometric-mean growth", plot_alt_text("forest", res)), "alt text uses the effect label")
mt <- methods_text(res, list(structure = "nested", family = "gaussian"))
ok(grepl("restricted maximum likelihood", mt) && grepl("Satterthwaite", mt) &&
   !grepl("binomial", mt) && !grepl("F/t", mt, fixed = TRUE), "methods text: gaussian paragraph")
ok(grepl("The models included random intercepts for unit and subject", mt) &&
   !grepl("Random effects: Random", mt, fixed = TRUE), "methods text: random effects as a sentence")
ok(grepl("each contributing units to more than one arm", mt) &&
   !grepl("16 subjects (16", mt, fixed = TRUE), "methods text: units per arm when subjects span arms")
xt <- export_tables(res)
ok(all(c("estimate", "effect", "effect_scale") %in% names(xt$effects_vs_ref)) &&
   !any(c("log_or", "or") %in% names(xt$effects_vs_ref)), "export: gaussian effects use neutral names")
ok(all(c("effect", "t") %in% names(xt$slopes_all_pairs_tukey)) &&
   !any(c("or", "z") %in% names(xt$slopes_all_pairs_tukey)), "export: gaussian slopes use neutral names")
ok(any(grepl("percentage guard: not applicable", settings_lines(list(family = "gaussian",
   cols = list(), source = "continuous_example"), res, "holm"))), "settings: guard not applicable for gaussian")

## ---- testServer: upload the continuous example, fit, tables ---------------------------
app <- shiny::shinyAppDir("shiny_app")
tf <- tempfile(fileext = ".csv")
utils::write.csv(raw, tf, row.names = FALSE)
shiny::testServer(app, {
  session$flushReact()
  session$setInputs(`data-source` = "upload", `data-outcome_type` = "gaussian")
  session$setInputs(`data-file` = list(datapath = tf, name = "continuous.csv"))
  session$setInputs(`data-c_clone` = "unit_id", `data-c_patient` = "subject_id",
                    `data-c_treatment` = "treatment", `data-c_timepoint` = "week",
                    `data-c_outcome` = "volume", `data-c_trajectory` = "cluster",
                    `data-c_time_exact` = "(none)", `data-transform` = "log",
                    `data-offset` = 1, `data-ref` = "Control",
                    `data-re_unit_slope` = TRUE, `data-re_trt_time` = TRUE)
  ok(identical(data$family(), "gaussian"), "testServer: family is gaussian")
  ok(is.null(data$settings()$guard), "testServer: percentage guard off")
  p <- data$prepared()
  ok(identical(attr(p, "cyclotraj_family"), "gaussian") && nlevels(p$clone_id) == 144,
     "testServer: prepared 144 units")
  session$setInputs(`data-fit` = 1)
  a <- analysis()
  ok(identical(a$family, "gaussian") && length(a$trajectories) == 2, "testServer: both clusters fitted")
  ok(grepl(".tt_", attr(a$trajectories$G1$continuous, "cyclotraj_re"), fixed = TRUE),
     "testServer: sidebar RE options reach the fit")
  for (o in c("overview-cta", "summary-heatmap", "explore-fit_cont", "explore-fit_did", "explore-emm",
              "explore-forest", "explore-did_week", "across-forest", "across-caption",
              "explore-tbl_slopes_ref", "explore-tbl_did", "explore-tbl_effects", "explore-tbl_wald",
              "explore-tbl_slopes", "explore-tbl_did_all", "explore-tbl_emm", "explore-tbl_diag",
              "summary-table", "datatab-preview", "datatab-design", "export-methods")) {
    r <- tryCatch({ output[[o]]; TRUE }, error = function(e) conditionMessage(e))
    ok(isTRUE(r), sprintf("gaussian: %s renders (%s)", o, if (isTRUE(r)) "ok" else r))
  }
  ok(grepl("joint F test", output[["explore-joint_note"]], ignore.case = TRUE), "joint-test note names the F test")
  # The status block stays short (one line per item, so Download all fits a
  # 768 px screen); the continuous outcome shows as the Transform section.
  ok(grepl("units, [0-9]+ subjects, [0-9]+ arms", output[["fit-status"]]$html) &&
     grepl("unit and subject intercepts", output[["fit-status"]]$html),
     "sidebar status: counts and the short random-effects label")
  ok(grepl("Explore results", output[["overview-cta"]]$html), "gaussian: Overview CTA reads Explore results")
  ok(grepl("Satterthwaite", paste(settings_lines(data$settings(), a, "holm"), collapse = " ")),
     "settings mention the F test")
  rs <- reproduce_script(data$settings())
  ok(grepl("FAMILY <- \"gaussian\"", rs, fixed = TRUE) && grepl("fit_re_args", rs), "reproduce.R carries the family and RE options")

  ## the synthetic continuous example source
  session$setInputs(`data-source` = "continuous_example")
  ok(identical(data$family(), "gaussian") && nlevels(data$prepared()$clone_id) == 144,
     "continuous example source loads")
  ## back to the binomial example: family and the precomputed key
  session$setInputs(`data-source` = "example")
  ok(identical(data$family(), "binomial"), "example source is binomial")
  ok(identical(data$data_key(), ex$key), "binomial example key unchanged in the app")
})

cat("ALL WP5 CHECKS PASSED\n")
