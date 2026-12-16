## Tests for the Gaussian (continuous-outcome) path. The bundled continuous
## example is simulated by data-raw/make_example_continuous.R: on the log scale
## the control arm grows 0.35/week, Drug A lowers the slope by 0.30 in cluster
## G1 (0.10 in G2) and Drug B has no effect at all.
skip_if_not_installed("lmerTest")

.gcache <- new.env(parent = emptyenv())
gcached <- function(key, expr) {
  if (!exists(key, envir = .gcache, inherits = FALSE)) {
    assign(key, suppressWarnings(suppressMessages(expr)), envir = .gcache)
  }
  get(key, envir = .gcache, inherits = FALSE)
}

gprep <- function(transform = "log") {
  gcached(paste0("prep_", transform),
          prepare_clone_data(read_example_data("continuous"),
                             clone = "unit_id", patient = "subject_id",
                             timepoint = "week", trajectory = "cluster",
                             treatment_ref = "Control", family = "gaussian",
                             outcome = "volume", transform = transform))
}
gsub_cluster <- function(cl = "G1") {
  d <- gprep()
  d[d$trajectory == cl, , drop = FALSE]
}
gfit <- function(type = c("continuous", "did"), rtt = FALSE, cl = "G1") {
  type <- match.arg(type)
  gcached(paste(type, rtt, cl, sep = "_"), {
    if (type == "continuous") {
      fit_continuous(gsub_cluster(cl), re_unit = if (rtt) "slope" else "intercept",
                     re_subject = if (rtt) "slope" else "intercept",
                     random_trt_time = rtt)
    } else {
      fit_did(gsub_cluster(cl), re_unit = if (rtt) "slope" else "intercept",
              random_trt_time = rtt)
    }
  })
}

test_that("gaussian preparation returns the outcome columns and attributes", {
  raw <- read_example_data("continuous")
  d <- gprep()
  expect_s3_class(d, "cyclotraj_data")
  expect_true(all(c("clone_id", "patient_id", "treatment", "timepoint_num",
                    "timepoint_cat", "y_raw", "y", "trajectory") %in% names(d)))
  expect_false(any(c("count", "total", "perc") %in% names(d)))
  expect_identical(attr(d, "cyclotraj_family"), "gaussian")
  expect_identical(attr(d, "cyclotraj_transform"), list(type = "log", offset = 1))
  expect_equal(d$y, log(raw$volume + 1))
  expect_equal(d$y_raw, raw$volume)
  expect_identical(levels(d$treatment)[1], "Control")
  ## subsetting keeps the family
  expect_identical(attr(d[d$trajectory == "G1", ], "cyclotraj_family"), "gaussian")

  dn <- gprep("none")
  expect_equal(dn$y, dn$y_raw)
  expect_identical(attr(dn, "cyclotraj_transform")$type, "none")
  ## binomial data carry the family too
  expect_identical(attr(prepare_clone_data(read_example_data()),
                        "cyclotraj_family"), "binomial")
})

test_that("gaussian preparation rejects bad outcomes", {
  raw <- read_example_data("continuous")
  args <- list(clone = "unit_id", patient = "subject_id", timepoint = "week",
               trajectory = "cluster", family = "gaussian", outcome = "volume")
  bad <- raw; bad$volume[3] <- NA
  expect_error(do.call(prepare_clone_data, c(list(bad), args)),
               "drop rows with missing outcome")
  neg <- raw; neg$volume[3] <- -5
  expect_error(do.call(prepare_clone_data, c(list(neg), args, transform = "log")),
               "offset")
  nocol <- raw; nocol$volume <- NULL
  expect_error(do.call(prepare_clone_data, c(list(nocol), args)),
               "Missing required column")
})

test_that("time_exact and keep columns are carried through", {
  raw <- read_example_data("continuous")
  raw$day <- raw$week * 7 + ifelse(raw$week > 0, 1, 0)
  raw$exact <- raw$day / 7
  raw$batch <- substr(raw$subject_id, 6, 7)
  d <- prepare_clone_data(raw, clone = "unit_id", patient = "subject_id",
                          timepoint = "week", trajectory = "cluster",
                          family = "gaussian", outcome = "volume",
                          transform = "log", time_exact = "exact",
                          keep = "batch")
  expect_equal(d$timepoint_num, raw$exact)
  expect_identical(levels(d$timepoint_cat), as.character(0:4))
  expect_identical(d$batch, raw$batch)
  expect_error(prepare_clone_data(read_example_data(), time_exact = "timepoint"),
               "gaussian")
})

test_that("gaussian fits are lmerModLmerTest with the cyclotraj attributes", {
  mc <- gfit("continuous")
  md <- gfit("did")
  expect_s4_class(mc, "lmerModLmerTest")
  expect_s4_class(md, "lmerModLmerTest")
  expect_identical(attr(mc, "cyclotraj_time"), "timepoint_num")
  expect_identical(attr(md, "cyclotraj_time"), "timepoint_cat")
  expect_identical(attr(mc, "cyclotraj_family"), "gaussian")
  expect_identical(attr(mc, "cyclotraj_transform"), list(type = "log", offset = 1))
  expect_identical(effect_scale(mc), "ratio")
  expect_identical(effect_scale(gfit("continuous", cl = "G2")), "ratio")
  dg <- glmm_diagnostics(mc)
  expect_true(all(c("sd_residual", "re_formula") %in% names(dg)))
  expect_equal(dg$sd_residual, 0.15, tolerance = 0.25)
})

test_that("the default random-effects string is unchanged for both families", {
  expect_identical(attr(gfit("continuous"), "cyclotraj_re"),
                   "(1 | clone_id) + (1 | patient_id)")
  expect_identical(attr(gfit("did"), "cyclotraj_re"),
                   "(1 | clone_id) + (1 | patient_id)")
  db <- prepare_clone_data(read_example_data(), treatment_ref = "Control")
  mb <- suppressWarnings(suppressMessages(
    fit_continuous(db[db$trajectory == "Cluster 2", ])))
  expect_identical(attr(mb, "cyclotraj_re"), "(1 | clone_id) + (1 | patient_id)")
  expect_identical(paste(deparse(stats::formula(mb), width.cutoff = 500L), collapse = ""),
                   "cbind(count, total - count) ~ treatment * timepoint_num + (1 | clone_id) + (1 | patient_id)")
  expect_identical(effect_scale(mb), "odds_ratio")
  expect_false("sd_residual" %in% names(glmm_diagnostics(mb)))
})

test_that("random_trt_time adds one variance component per arm (x week)", {
  n_vc <- function(m) nrow(as.data.frame(lme4::VarCorr(m)))
  ## continuous: 2 non-reference arms -> 2 extra terms
  expect_equal(n_vc(gfit("continuous", rtt = TRUE)) -
                 n_vc(gcached("cont_slopes_only",
                              fit_continuous(gsub_cluster(), re_unit = "slope",
                                             re_subject = "slope"))), 2L)
  ## DiD: 2 arms x 4 post-baseline weeks -> 8 extra terms
  expect_equal(n_vc(gfit("did", rtt = TRUE)) -
                 n_vc(gcached("did_slopes_only",
                              fit_did(gsub_cluster(), re_unit = "slope"))), 8L)
  expect_match(attr(gfit("did", rtt = TRUE), "cyclotraj_re"),
               "(0 + .tt_2_4 | patient_id)", fixed = TRUE)
  expect_error(fit_continuous(gsub_cluster(), drop_patient = TRUE,
                              random_trt_time = TRUE), "drop_patient")
})

test_that("a custom `random` string is honoured and validated", {
  re <- "(1 | clone_id) + (0 + timepoint_num | patient_id)"
  m <- gcached("custom_re", fit_continuous(gsub_cluster(), random = re))
  expect_identical(attr(m, "cyclotraj_re"), re)
  expect_true(all(c("clone_id", "patient_id") %in%
                    as.data.frame(lme4::VarCorr(m))$grp))
  expect_error(fit_continuous(gsub_cluster(), random = "(1 | nonexistent)"),
               "not in `data`")
})

test_that("joint F tests have the right df and find the simulated effect", {
  jc <- joint_wald(gfit("continuous", rtt = TRUE))
  jd <- joint_wald(gfit("did", rtt = TRUE))
  expect_identical(names(jc), c("treatment", "df", "den_df", "F", "p_value"))
  expect_equal(jc$df, c(1, 1))
  expect_equal(jd$df, c(4, 4))
  expect_true(all(is.finite(jc$den_df) & jc$den_df > 0))
  expect_true(all(is.finite(jd$den_df)))
  expect_lt(jc$p_value[jc$treatment == "Drug A"], 0.001)
  expect_gt(jc$p_value[jc$treatment == "Drug B"], 0.05)
  expect_lt(jd$p_value[jd$treatment == "Drug A"], 0.001)
  expect_equal(joint_wald(gfit("continuous", rtt = TRUE), include_baseline = TRUE)$df,
               c(2, 2))
  expect_equal(joint_wald(gfit("did", rtt = TRUE), include_baseline = TRUE)$df,
               c(5, 5))
})

test_that("slope contrasts recover the Drug A effect and carry ratio columns", {
  sc <- slope_contrasts(gfit("continuous", rtt = TRUE))
  ac <- sc[sc$contrast == "Control - Drug A", ]
  ## Control - Drug A = +0.30 by construction
  expect_equal(ac$estimate, 0.30, tolerance = 0.25)
  expect_lt(ac$p.value, 0.01)
  expect_equal(sc$ratio, exp(sc$estimate))
  expect_true(all(sc$ratio.LCL < sc$ratio & sc$ratio < sc$ratio.UCL))
  dc <- did_contrasts(gfit("did"))
  expect_equal(dc$ratio, exp(dc$estimate))
  ## no ratio columns without a log transform
  dn <- gprep("none")
  mn <- gcached("cont_none", fit_continuous(dn[dn$trajectory == "G1", ]))
  expect_false("ratio" %in% names(slope_contrasts(mn)))
  expect_identical(effect_scale(mn), "difference")
})

test_that("effect labels and null values follow the scale", {
  expect_identical(effect_label("odds_ratio", "slope"), "Odds ratio per week")
  expect_identical(effect_label("ratio", "slope"),
                   "Ratio of geometric-mean growth per week")
  expect_identical(effect_label("ratio", "did"),
                   "Ratio of geometric-mean fold changes")
  expect_identical(effect_label("difference", "did"), "Difference in differences")
  expect_identical(null_value("ratio"), 1)
  expect_identical(null_value("difference"), 0)
})

test_that("coef_table matches the model summary", {
  m <- gfit("did")
  ct <- coef_table(m)
  expect_equal(nrow(ct), 2L * 4L)
  expect_setequal(unique(ct$arm), c("Drug A", "Drug B"))
  expect_setequal(unique(ct$time), as.character(1:4))
  expect_equal(ct$effect, exp(ct$estimate))
  sm <- stats::coef(summary(m))
  expect_equal(ct$p_value, unname(sm[ct$term, "Pr(>|t|)"]))
  cc <- coef_table(gfit("continuous"))
  expect_true(all(is.na(cc$time)))
})

test_that("emm_means back-transforms to the outcome scale", {
  em <- emm_means(gfit("did"))
  expect_true("response" %in% names(em))
  expect_equal(nrow(em), 3L * 5L)
  expect_true(all(em$response > 0))
})

test_that("predict_with_ci returns ordered bands on both scales", {
  d <- gsub_cluster()
  m <- gfit("continuous")
  pm <- predict_with_ci(m, d)
  pr <- predict_with_ci(m, d, scale = "response")
  expect_identical(names(pm), c("treatment", "timepoint_num", "fitted",
                                "lower", "upper"))
  for (p in list(pm, pr)) {
    expect_true(all(p$lower <= p$fitted + 1e-8))
    expect_true(all(p$fitted <= p$upper + 1e-8))
  }
  expect_true(all(pr$lower >= -1))
  expect_equal(pr$fitted, exp(pm$fitted) - 1)
  pd <- predict_with_ci(gfit("did"), d)
  expect_equal(nrow(pd), 3L * 5L)
})

test_that("plot_trajectory returns a ggplot with the outcome-scale label", {
  p <- plot_trajectory(gsub_cluster(), gfit("continuous"))
  expect_s3_class(p, "ggplot")
  expect_identical(p$labels$y, "log(volume + 1)")
})

test_that("run_clone_analysis runs the gaussian path end to end", {
  res <- gcached("analysis", run_clone_analysis(
    read_example_data("continuous"), clone = "unit_id", patient = "subject_id",
    timepoint = "week", trajectory = "cluster", treatment_ref = "Control",
    family = "gaussian", outcome = "volume", transform = "log",
    re_unit = "slope", random_trt_time = TRUE))
  expect_s3_class(res, "cyclotraj_analysis")
  expect_identical(names(res$trajectories), c("G1", "G2"))
  expect_identical(res$family, "gaussian")
  expect_identical(res$scale, "ratio")
  rt <- results_table(res)
  expect_identical(names(rt), c("trajectory", "model", "treatment", "df",
                                "den_df", "F", "p_value"))
  expect_equal(nrow(rt), 2L * 2L * 2L)
  expect_equal(rt$df[rt$model == "continuous"], rep(1, 4))
  expect_equal(rt$df[rt$model == "did"], rep(4, 4))
  expect_output(summary(res), "Joint F tests (Satterthwaite)", fixed = TRUE)
})

test_that("single-df joint F equals the coefficient t squared", {
  m <- gfit("continuous", rtt = TRUE)
  jc <- joint_wald(m)
  sm <- stats::coef(summary(m))
  for (a in c("Drug A", "Drug B")) {
    term <- paste0("treatment", a, ":timepoint_num")
    expect_equal(jc$F[jc$treatment == a], unname(sm[term, "t value"])^2,
                 tolerance = 1e-6)
    expect_equal(jc$den_df[jc$treatment == a], unname(sm[term, "df"]),
                 tolerance = 1e-6)
  }
})

test_that("ratio intervals are exp of the t interval on the log scale", {
  sc <- slope_contrasts(gfit("continuous", rtt = TRUE))
  q <- stats::qt(0.975, sc$df)
  expect_equal(sc$ratio.LCL, exp(sc$estimate - q * sc$SE))
  expect_equal(sc$ratio.UCL, exp(sc$estimate + q * sc$SE))
  ## coef_table intervals equal exp() of the Satterthwaite t interval
  m <- gfit("did")
  ct <- coef_table(m)
  sm <- stats::coef(summary(m))
  qq <- stats::qt(0.975, sm[ct$term, "df"])
  expect_equal(ct$effect_lower,
               unname(exp(sm[ct$term, "Estimate"] - qq * sm[ct$term, "Std. Error"])))
  ## emm_means: response and limits are exp(log-scale emmean) - offset
  em <- emm_means(m)
  raw <- as.data.frame(emmeans::emmeans(m, ~ treatment | timepoint_cat,
                                        lmer.df = "satterthwaite",
                                        lmerTest.limit = Inf))
  expect_equal(em$response, exp(raw$emmean) - 1)
  expect_equal(em$lower.CL, exp(raw$lower.CL) - 1)
})

test_that("slope and DiD contrast ratios point the same way", {
  ## Drug A slows growth by construction, so Control over Drug A is > 1 in both
  sc <- slope_contrasts(gfit("continuous"))
  dc <- did_contrasts(gfit("did"))
  s_ac <- sc[sc$contrast == "Control - Drug A", ]
  d_ac <- dc[dc$treatments == "Control - Drug A" &
               dc$timepoints == "timepoint_cat4 - timepoint_cat0", ]
  expect_equal(nrow(d_ac), 1L)
  expect_gt(s_ac$ratio, 1)
  expect_gt(d_ac$ratio, 1)
  ## and both are the reciprocal of coef_table's arm-over-reference effect
  cc <- coef_table(gfit("continuous"))
  expect_equal(s_ac$ratio, 1 / cc$effect[cc$arm == "Drug A"], tolerance = 1e-6)
  cd <- coef_table(gfit("did"))
  expect_equal(d_ac$ratio, 1 / cd$effect[cd$arm == "Drug A" & cd$time == "4"],
               tolerance = 1e-6)
})

test_that("an empty arm-by-week cell is refused, not silently dropped", {
  d <- gsub_cluster()
  d <- d[!(d$treatment == "Drug B" & d$timepoint_cat == "4"), , drop = FALSE]
  expect_error(suppressMessages(fit_did(d)), "Drug B at 4")
  ## the continuous model is still estimable (Drug B has four timepoints)
  expect_s4_class(suppressMessages(fit_continuous(d)), "lmerModLmerTest")
  ## predict_with_ci refuses a model that lacks a grid coefficient (fit the
  ## rank-deficient model by hand, as lme4 alone would allow)
  m <- suppressMessages(lmerTest::lmer(
    y ~ treatment * timepoint_cat + (1 | clone_id) + (1 | patient_id),
    data = as.data.frame(d)))
  attr(m, "cyclotraj_time") <- "timepoint_cat"
  attr(m, "cyclotraj_family") <- "gaussian"
  attr(m, "cyclotraj_transform") <- list(type = "log", offset = 1)
  expect_error(predict_with_ci(m, d), "no coefficient")
})

test_that("random treatment-by-time columns that are all zero are skipped", {
  d <- as.data.frame(gsub_cluster())
  d$timepoint_num[d$treatment == "Drug B"] <- 0
  re <- cyclotraj:::.re_terms(d, "timepoint_num", random_trt_time = TRUE)
  expect_match(re$re, ".tt_1 |", fixed = TRUE)
  expect_false(grepl(".tt_2", re$re, fixed = TRUE))
})

test_that("re_did sets the DiD random effects separately", {
  tr <- gcached("re_did", analyze_trajectory(
    gsub_cluster(), re_unit = "slope", re_subject = "slope",
    random_trt_time = TRUE, re_did = list(re_subject = "intercept")))
  expect_match(attr(tr$continuous, "cyclotraj_re"),
               "(0 + timepoint_num | patient_id)", fixed = TRUE)
  expect_false(grepl("(0 + timepoint_num | patient_id)",
                     attr(tr$did, "cyclotraj_re"), fixed = TRUE))
  expect_match(attr(tr$did, "cyclotraj_re"), "(0 + .tt_1_1 | patient_id)",
               fixed = TRUE)
  expect_error(analyze_trajectory(gsub_cluster(), re_did = list(bogus = 1)),
               "re_did")
})

test_that("gaussian bands use a t quantile", {
  m <- gfit("continuous")
  d <- gsub_cluster()
  p <- predict_with_ci(m, d)
  df_min <- min(stats::coef(summary(m))[, "df"])
  X <- stats::model.matrix(~ treatment * timepoint_num,
                           data.frame(treatment = p$treatment,
                                      timepoint_num = p$timepoint_num))
  se <- sqrt(rowSums((X %*% as.matrix(stats::vcov(m))) * X))
  expect_equal(p$upper - p$fitted, unname(stats::qt(0.975, df_min) * se),
               tolerance = 1e-8)
})

test_that("non-convergence is reported by glmm_diagnostics", {
  m <- suppressWarnings(suppressMessages(
    fit_continuous(gsub_cluster(), maxfun = 3)))
  dg <- glmm_diagnostics(m)
  expect_false(dg$converged)
  expect_true(nzchar(dg$message))
})
