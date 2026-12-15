# =============================================================================
# Export and reproducibility writers: stacked tables, LaTeX tabular, ZIP and
# XLSX bundles, a self-contained reproduce.R and a paste-ready methods
# paragraph. Pure functions of (analysis, settings, rule). Definitions only.
# =============================================================================

# ---- small text helpers ---------------------------------------------------------
latex_escape <- function(x) {
  x <- gsub("\\", "\\textbackslash{}", x, fixed = TRUE)
  for (ch in c("&", "%", "$", "#", "_", "{", "}")) {
    x <- gsub(ch, paste0("\\", ch), x, fixed = TRUE)
  }
  x <- gsub("\\textbackslash\\{\\}", "\\textbackslash{}", x, fixed = TRUE)
  x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
  x <- gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
  x <- gsub("< ?", "$<$", x)
  x <- gsub("> ?", "$>$", x)
  x
}

# Character class of the en and em dash, built from code points so the source
# file itself stays free of them.
DASH_CLASS <- paste0("[", intToUtf8(0x2013L), intToUtf8(0x2014L), "]")

# Strip any em/en dash that might sneak in from labels.
no_dashes <- function(x) gsub(DASH_CLASS, "-", x)

export_stem <- function(settings, what = "cyclotraj") {
  safe_filename(sprintf("%s_%s_%s", what, settings$treatment_ref %|0|% "ref",
                        format(Sys.Date(), "%Y-%m-%d")))
}

pkg_versions <- function() {
  v <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
  c(R = as.character(getRversion()), cyclotraj = v("cyclotraj"), lme4 = v("lme4"),
    emmeans = v("emmeans"), car = v("car"), lmerTest = v("lmerTest"))
}

# ---- tables ------------------------------------------------------------------------
stack_traj <- function(res, fun) {
  out <- lapply(names(res$trajectories), function(tv) {
    d <- tryCatch(as.data.frame(fun(res$trajectories[[tv]])), error = function(e) NULL)
    if (is.null(d) || !nrow(d)) return(NULL)
    cbind(trajectory = tv, d, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) data.frame() else { rownames(out) <- NULL; out }
}

# Exported column names on the active scale. Internally the effect tables keep
# the binomial names (log_or, or, z) for every family; on export a Gaussian fit
# gets neutral names so nobody reads a raw difference as a log odds ratio, plus
# an `effect_scale` column ("ratio" or "difference").
EXPORT_GAUSSIAN_NAMES <- c(log_or = "estimate", or = "effect", z = "t",
                           lo = "effect_lower", hi = "effect_upper")
export_names <- function(df, res) {
  if (!is_gaussian(res) || is.null(df) || !is.data.frame(df) || !ncol(df)) return(df)
  n <- names(df)
  hit <- n %in% names(EXPORT_GAUSSIAN_NAMES) & !EXPORT_GAUSSIAN_NAMES[n] %in% n
  n[hit] <- EXPORT_GAUSSIAN_NAMES[n[hit]]
  names(df) <- n
  if (any(hit)) df$effect_scale <- rep(res_scale(res), nrow(df))
  df
}

# Named list of every exported table (names are the CSV/sheet names).
export_tables <- function(res, rule = "holm") {
  ref <- levels(res$data$treatment)[1]
  eff <- apply_rule(res$effects, rule)
  names(eff)[names(eff) == "p_rule"] <- "p_selected_rule"
  names(eff)[names(eff) == "sig"] <- "sig_selected_rule"
  st <- summary_display(summary_table(res, rule))
  list(
    omnibus = res$omnibus,
    effects_vs_ref = export_names(eff, res),
    slopes_all_pairs_tukey = export_names(stack_traj(res, function(tr) slopes_vs_ref(tr, ref)), res),
    did_vs_ref = export_names(stack_traj(res, function(tr) did_vs_ref(tr, ref)), res),
    did_contrasts_all_pairs = stack_traj(res, function(tr) tr$did_contrasts),
    emmeans = stack_traj(res, function(tr) tr$emmeans),
    diagnostics = res$diagnostics %|0|% data.frame(),
    summary_table = st,
    failed_trajectories = res$failed %|0|% data.frame(trajectory = character(0),
                                                       reason = character(0)))
}

# ---- LaTeX tabular (booktabs) -------------------------------------------------------
latex_tabular <- function(st) {
  if (!nrow(st)) return("% no fitted trajectories\n")
  arms <- attr(st, "arms"); ref <- attr(st, "ref"); rule <- attr(st, "rule")
  p_tex <- function(p) ifelse(p == "< 0.001", "$<$0.001", p)
  cell <- function(x) latex_escape(no_dashes(ifelse(is.na(x), "", x)))
  n_col <- 3 + 3 * length(arms)
  head1 <- paste0(" & & ", paste(sprintf("\\multicolumn{3}{c}{%s}", cell(arm_label(arms))),
                                 collapse = " & "), " \\\\")
  rules <- paste(sprintf("\\cmidrule(lr){%d-%d}", 4 + 3 * (seq_along(arms) - 1),
                         6 + 3 * (seq_along(arms) - 1)), collapse = " ")
  sc <- attr(st, "scale") %|0|% "odds_ratio"
  head2 <- paste0("Trajectory & Pattern & ", attr(st, "unit") %|0|% "Units", " (ref.) & ",
                  paste(rep(sprintf("%s [95\\%% CI] & $P$ & Tag", eff_short(sc)), length(arms)),
                        collapse = " & "), " \\\\")
  body <- vapply(seq_len(nrow(st)), function(i) {
    nc_i <- !is.null(st$not_converged) && nzchar(st$not_converged[i] %|0|% "")
    cells <- c(paste0(cell(st$trajectory[i]), if (nc_i) "$^\\dagger$" else ""), cell(st$pattern[i]),
               sprintf("%d (%d)", st$clones_total[i], st$clones_ref[i]))
    for (a in arms) cells <- c(cells, cell(st[[paste0("effect__", a)]][i]),
                               p_tex(st[[paste0("p__", a)]][i]), cell(st[[paste0("tag__", a)]][i]))
    paste0(paste(cells, collapse = " & "), " \\\\")
  }, character(1))
  rule_txt <- if (identical(rule, "raw")) "unadjusted" else "Holm-adjusted within model and trajectory"
  c(sprintf("%% cyclotraj summary table: %s versus %s; P %s.",
            if (identical(sc, "odds_ratio")) "slope odds ratio per week" else tolower(eff_label(sc, "slope")),
            arm_label(ref), rule_txt),
    "% Requires \\usepackage{booktabs}. Omnibus P values are in the CSV/XLSX export.",
    if (any(nzchar(st$not_converged %||% ""))) sprintf("%% $\\dagger$ not converged: %s.",
      paste(sprintf("%s (%s fit)", st$trajectory, st$not_converged)[nzchar(st$not_converged)],
            collapse = "; ")),
    sprintf("\\begin{tabular}{lll%s}", strrep("lrl", length(arms))),
    "\\toprule", head1, rules, head2, "\\midrule", body, "\\bottomrule", "\\end{tabular}") |>
    paste(collapse = "\n")
}

# ---- settings ---------------------------------------------------------------------
settings_lines <- function(settings, res, rule) {
  cc <- settings$cols
  map <- paste(vapply(names(cc), function(n) sprintf("%s=%s", n,
           if (is.null(cc[[n]])) "(none)" else cc[[n]]), character(1)), collapse = ", ")
  v <- pkg_versions()
  c("cyclotraj explorer export",
    sprintf("date: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
    sprintf("data source: %s", settings$source),
    sprintf("data file: %s", settings$data_file %|0|% ""),
    sprintf("column mapping: %s", map),
    sprintf("data structure: %s", settings$structure),
    sprintf("random effects: %s", re_label(settings$structure, settings$drop_patient,
                                           settings$re_opts, settings$family %|0|% "binomial")),
    if (identical(settings$family, "gaussian"))
      sprintf("outcome family: gaussian (transform %s%s)", settings$transform %|0|% "none",
              if (identical(settings$transform, "log")) sprintf(", offset %s", format(settings$offset)) else ""),
    sprintf("reference arm: %s (%s)", settings$treatment_ref, arm_label(settings$treatment_ref)),
    sprintf("reference week: %s", settings$ref_week %|0|% ""),
    sprintf("excluded trajectory labels: %s",
            if (length(settings$trajectory_exclude)) paste(settings$trajectory_exclude, collapse = ", ") else "(none)"),
    sprintf("trajectory subset: %s",
            if (length(settings$trajectories)) paste(settings$trajectories, collapse = ", ") else "(all)"),
    sprintf("drop subject random effect: %s", isTRUE(settings$drop_patient)),
    sprintf("significance rule: %s", rule_text(rule)),
    sprintf("fitted trajectories: %s", paste(names(res$trajectories), collapse = ", ")),
    sprintf("failed trajectories: %s",
            if (nrow(res$failed %|0|% data.frame())) paste(res$failed$trajectory, collapse = ", ") else "(none)"),
    sprintf("percentage guard: %s", if (identical(settings$family, "gaussian"))
      "not applicable (continuous outcome)" else settings$guard %|0|% "not triggered"),
    if (identical(settings$family, "gaussian"))
      "joint test note: the cyclotraj joint F test (Satterthwaite) uses the interaction terms only; the version including the reference-week arm difference is exported alongside."
    else "joint Wald note: the cyclotraj joint Wald test uses the interaction terms only (df 1 / 3); the version including the reference-week arm difference (df 2 / 4) is exported alongside.",
    sprintf("versions: %s", paste(names(v), v, sep = " ", collapse = "; ")))
}

settings_df <- function(settings, res, rule) {
  l <- settings_lines(settings, res, rule)[-1]
  data.frame(setting = sub(":.*$", "", l), value = sub("^[^:]*: ", "", l),
             stringsAsFactors = FALSE)
}

# ---- methods paragraph ---------------------------------------------------------
num_word <- function(n) {
  w <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
  ifelse(n >= 1 & n <= 10, w[pmax(1, pmin(10, n))], as.character(n))
}

methods_text <- function(res, settings, rule = "holm", latex = FALSE) {
  d <- as.data.frame(res$data)
  ref <- levels(res$data$treatment)[1]
  arms <- arm_display_order(levels(res$data$treatment), ref)
  rw <- levels(res$data$timepoint_cat)[1]
  weeks <- sort(as.numeric(levels(res$data$timepoint_cat)))
  subject <- identical(analysis_structure(res), "subject")
  trajs <- names(res$trajectories)
  has_traj <- "trajectory" %in% names(d)
  n_subj <- length(unique(d$patient_id))
  per_arm <- tapply(as.character(d$patient_id), d$treatment, function(x) length(unique(x)))
  arm_txt <- paste(sprintf("%d %s", as.integer(per_arm[arms]), arm_label(arms)), collapse = ", ")
  wk_txt <- paste(paste(head(weeks, -1), collapse = ", "), "and", tail(weeks, 1))
  # When subjects contribute to more than one arm (e.g. units within a subject
  # randomised to different arms) per-arm subject counts add up to more than
  # the subjects; report units per arm instead.
  subj_sentence <- if (sum(per_arm[arms], na.rm = TRUE) > n_subj) {
    u_arm <- tapply(as.character(d$clone_id), d$treatment, function(x) length(unique(x)))
    sprintf("We analysed %d subjects, each contributing units to more than one arm (%s), observed at weeks %s. ",
            n_subj, paste(sprintf("%d %s %s", as.integer(u_arm[arms]),
                                  "units",
                                  arm_label(arms)), collapse = ", "), wk_txt)
  } else sprintf("We analysed %d subjects (%s) observed at weeks %s. ", n_subj, arm_txt, wk_txt)

  traj_sent <- vapply(trajs, function(tv) {
    s <- if (has_traj) d[as.character(d$trajectory) == tv, , drop = FALSE] else d
    u <- tapply(as.character(s$clone_id), s$treatment, function(x) length(unique(x)))
    u <- u[!is.na(u)]
    u <- u[order(match(names(u), arms))]
    sprintf("%s comprised %d %s (%s) and %d observations",
            if (tv == "all") "The analysed data" else tv,
            length(unique(s$clone_id)), if (subject) "subjects" else "units",
            paste(sprintf("%d %s", as.integer(u), arm_label(names(u))), collapse = ", "),
            nrow(s))
  }, character(1))

  om <- res$omnibus
  dfp <- function(col, model) paste(sort(unique(om[[col]][om$model == model])), collapse = "/")
  eff <- res$effects
  n_holm <- sum(eff$p_holm < 0.05, na.rm = TRUE); n_raw <- sum(eff$p_raw < 0.05, na.rm = TRUE)
  fam_s <- length(arms) - 1; fam_d <- (length(arms) - 1) * (length(weeks) - 1)
  dg <- res$diagnostics
  n_fit <- if (is.null(dg)) 0 else nrow(dg)
  n_flag <- if (is.null(dg)) 0 else sum(dg$singular %in% TRUE | dg$patient_sd_zero %in% TRUE)
  v <- pkg_versions()
  re_sentence <- if (subject) {
    paste0("Each subject contributed a single series with no unit level, so the models",
           " included one random intercept, for subject (", tolower(substr(SUBJECT_RE_LABEL, 1, 1)),
           substring(SUBJECT_RE_LABEL, 2), ")")
  } else if (isTRUE(res$drop_patient)) {
    "The models included a random intercept for unit only; the subject random intercept was omitted as a sensitivity analysis"
  } else "The models included random intercepts for unit and for subject"
  flag_sentence <- if (n_fit && n_flag == 0) sprintf(
    "None of the %d fits was singular or had a %s random-effect standard deviation of about 0.",
    n_fit, "subject") else if (n_fit) sprintf(paste0(
    "%d of %d fits were singular or had a %s random-effect standard deviation of about 0;",
    " because treatment is assigned at the %s level, Wald inference on the treatment-by-time",
    " terms may then be anti-conservative."), n_flag, n_fit,
    "subject", "subject") else ""

  gauss <- is_gaussian(res)
  model_sentence <- if (gauss) {
    oi <- outcome_info(res$data)
    paste0(sprintf("The outcome (%s) was modelled %s with two linear mixed models (Gaussian LMM, REML):",
                   oi$name, if (identical(oi$type, "log"))
                     sprintf("on the log scale, log(%s + %s),", oi$name, format(oi$offset)) else "on its original scale"),
           " a continuous-time model with time as a numeric covariate,",
           " in which the treatment-by-time interaction is each arm's difference in slope from the reference arm,",
           " and a difference-in-differences model with time as a factor, in which the treatment-by-timepoint",
           " interaction is how much more an arm changed from the reference week than the reference arm. ",
           GAUSSIAN_METHODS_TEXT, " ")
  } else paste0(
    "Counts were modelled as binomial outcomes out of the sample totals with a logit link in two",
    " generalized linear mixed models: a continuous-time model with time as a numeric covariate,",
    " in which the treatment-by-time interaction is each arm's difference in slope from the reference arm,",
    " and a difference-in-differences model with time as a factor, in which the treatment-by-timepoint",
    " interaction is how much more an arm changed from the reference week than the reference arm. ")
  if (gauss) {
    re_sentence <- gaussian_re_sentence(res)
    if (nzchar(flag_sentence))
      flag_sentence <- sub("Wald inference", "inference",
                           gsub("patient", "subject", flag_sentence, fixed = TRUE), fixed = TRUE)
  }
  test_w <- if (gauss) "joint F test (Satterthwaite denominator degrees of freedom)" else "joint Wald test"
  sens_w <- if (gauss) "an F test" else "a Wald test"
  coef_w <- if (gauss) "Satterthwaite t tests" else "Wald z tests"
  txt <- paste0(
    subj_sentence,
    if (length(trajs) > 1 || trajs[1] != "all")
      sprintf("Models were fitted separately within each of %d trajectories. ", length(trajs)) else "",
    paste0(paste(traj_sent, collapse = "; "), ". "),
    model_sentence,
    sprintf("The reference arm was %s and the reference week was week %s, with time centred at the reference week. ",
            arm_label(ref), rw),
    re_sentence, ". ",
    sprintf(paste0("For each non-reference arm we report the cyclotraj %s of",
                   " that arm's treatment-by-time interaction terms (df = %s in the continuous-time model and %s in the",
                   " difference-in-differences model) and, as a sensitivity analysis, %s that also includes",
                   " the arm difference at the reference week (df = %s and %s). "),
            test_w, dfp("df_int", "continuous"), dfp("df_int", "did"), sens_w,
            dfp("df_pkg", "continuous"), dfp("df_pkg", "did")),
    "Pairwise slope contrasts (emtrends) and difference-in-differences contrasts (emmeans) were",
    " Tukey-adjusted. Arm-versus-reference interaction coefficients were tested with ", coef_w, " and",
    sprintf(" Holm-adjusted within each model and trajectory (%d slope and %d difference-in-differences",
            fam_s, fam_d),
    sprintf(" coefficients per trajectory); %d of %d coefficients had Holm-adjusted P < 0.05 (%d unadjusted). ",
            n_holm, nrow(eff), n_raw),
    flag_sentence,
    sprintf(" Analyses used R %s with cyclotraj %s, lme4 %s, emmeans %s and %s.",
            v[["R"]], v[["cyclotraj"]], v[["lme4"]], v[["emmeans"]],
            if (gauss) sprintf("lmerTest %s", v[["lmerTest"]] %|0|% "") else sprintf("car %s", v[["car"]])))
  txt <- no_dashes(gsub("  +", " ", txt))
  if (latex) latex_escape(txt) else txt
}

# Full-sentence description of the Gaussian random effects (no trailing period).
gaussian_re_sentence <- function(res) {
  st <- analysis_structure(res)
  args <- fit_re_args(res$re_opts, st, isTRUE(res$drop_patient), "gaussian")
  base <- if (identical(st, "subject")) "a random intercept for subject only (one series per subject, no unit level)"
    else if (isTRUE(res$drop_patient)) "a random intercept for unit only (the subject random effect was omitted)"
    else "random intercepts for unit and subject"
  extra <- c(if (identical(args$re_unit, "slope"))
               sprintf("a random slope on time for %s", if (identical(st, "subject")) "subject" else "unit"),
             if (identical(args$re_subject, "slope")) "a random slope on time for subject",
             if (isTRUE(args$random_trt_time)) "a subject-level random treatment-by-time effect for each non-reference arm")
  txt <- paste0("The models included ", base)
  if (length(extra)) txt <- paste0(txt, ", plus ", paste(extra, collapse = " and "),
                                   ", all uncorrelated")
  if (length(res$trajectories)) {
    tr <- res$trajectories[[1]]
    rc <- attr(tr$continuous, "cyclotraj_re"); rd <- attr(tr$did, "cyclotraj_re")
    if (!is.null(rc)) txt <- paste0(txt, if (identical(rc, rd))
      sprintf(" (in lme4 notation, %s)", rc) else
      sprintf(" (in lme4 notation, %s in the continuous-time model and %s in the difference-in-differences model)", rc, rd))
  }
  txt
}

# ---- reproduce.R ----------------------------------------------------------------
.dep_fun <- function(name, env) {
  f <- get(name, envir = env)
  nm <- if (grepl("^[A-Za-z.][A-Za-z0-9._]*$", name)) name else paste0("`", name, "`")
  paste0(nm, " <- ", paste(deparse(f, width.cutoff = 100L), collapse = "\n"))
}
.dep <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = " ")

reproduce_script <- function(settings, rule = "holm") {
  env <- environment(reproduce_script)
  v <- pkg_versions()
  data_default <- switch(settings$source,
    example = 'system.file("extdata", "example_trajectories.csv", package = "cyclotraj")',
    subject_demo = '"shiny_app/data/example_subject_level.csv"',
    continuous_example = 'system.file("extdata", "example_continuous.csv", package = "cyclotraj")',
    sprintf('"PATH/TO/%s"', gsub('"', "", settings$data_file %|0|% "your_data.csv")))
  fun_names <- c("%|0|%", ".coef_arm", ".empty_effects", "effects_vs_ref",
                 "wald_with_baseline", "apply_reference_week", "subset_trajectories",
                 "prepare_for_app", "re_opts_clean", "fit_re_args")
  fam <- settings$family %|0|% "binomial"
  c("# reproduce.R: generated by the cyclotraj explorer app.",
    sprintf("# Generated %s. Reproduces the fitted analysis from the raw data file.", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "#",
    "# Versions used to generate this script:",
    sprintf("#   %s", paste(names(v), v, sep = " ", collapse = ", ")),
    "#",
    "# Usage:  Rscript reproduce.R [path/to/data] [path/to/cyclotraj source]",
    "#   or set CYCLOTRAJ_DATA, CYCLOTRAJ_PKG_PATH (source tree for pkgload) and",
    "#   CYCLOTRAJ_OUT (output folder) as environment variables.",
    "#",
    "# The app may reuse a fit made under another reference arm or week (the same",
    "# model, reparameterised exactly), so P values refitted here can differ from",
    "# the exported tables in about the 4th decimal (optimiser tolerance).",
    "",
    "args <- commandArgs(trailingOnly = TRUE)",
    "PKG_PATH <- if (length(args) >= 2) args[2] else Sys.getenv(\"CYCLOTRAJ_PKG_PATH\")",
    "if (nzchar(PKG_PATH)) {",
    "  # Development fallback: load the package source tree with pkgload.",
    "  suppressMessages(pkgload::load_all(PKG_PATH, quiet = TRUE))",
    "} else {",
    "  library(cyclotraj)   # or: pkgload::load_all(\"path/to/cyclotraj\")",
    "}",
    "",
    sprintf("DATA_PATH <- if (length(args) >= 1) args[1] else Sys.getenv(\"CYCLOTRAJ_DATA\", unset = %s)", data_default),
    "OUT_DIR <- Sys.getenv(\"CYCLOTRAJ_OUT\", unset = \"cyclotraj_reproduce_out\")",
    "dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)",
    "",
    "read_data <- function(path) {",
    "  ext <- tolower(tools::file_ext(path))",
    "  if (ext %in% c(\"xlsx\", \"xls\")) return(as.data.frame(readxl::read_excel(path)))",
    "  if (ext == \"rds\") return(as.data.frame(readRDS(path)))",
    "  if (ext == \"csv\") return(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE))",
    "  as.data.frame(data.table::fread(path, data.table = FALSE, check.names = FALSE))",
    "}",
    "",
    "## ---- helpers inlined from the app (shiny_app/R/stats.R, fitting.R) ----",
    vapply(fun_names, .dep_fun, character(1), env = env, USE.NAMES = FALSE),
    "",
    "## ---- settings captured from the app ----",
    sprintf("cols <- %s", .dep(settings$cols)),
    sprintf("STRUCTURE <- %s   # %s", .dep(settings$structure),
            re_label(settings$structure, settings$drop_patient)),
    sprintf("TREATMENT_REF <- %s", .dep(settings$treatment_ref)),
    sprintf("REF_WEEK <- %s", .dep(settings$ref_week)),
    sprintf("TRAJECTORY_EXCLUDE <- %s", .dep(as.character(settings$trajectory_exclude))),
    sprintf("TRAJECTORIES <- %s   # NULL = all", .dep(settings$trajectories)),
    sprintf("DROP_PATIENT <- %s", .dep(isTRUE(settings$drop_patient) || settings$structure == "subject")),
    sprintf("FAMILY <- %s", .dep(fam)),
    sprintf("TRANSFORM <- %s", .dep(settings$transform %|0|% "none")),
    sprintf("OFFSET <- %s", .dep(settings$offset %|0|% 1)),
    sprintf("RE_OPTS <- %s   # Gaussian random-effect options", .dep(settings$re_opts)),
    "",
    "## ---- prepare and fit ----",
    "raw <- read_data(DATA_PATH)",
    "# One series per subject: clone := patient, so (1 | clone_id) is the subject intercept.",
    "prepared <- prepare_for_app(raw, cols, structure = STRUCTURE, treatment_ref = TREATMENT_REF,",
    "                            trajectory_exclude = TRAJECTORY_EXCLUDE, ref_week = REF_WEEK,",
    "                            trajectories = TRAJECTORIES, family = FAMILY,",
    "                            transform = TRANSFORM, offset = OFFSET)",
    "# Note: run_clone_analysis() skips (with a warning) a trajectory that cannot be fitted.",
    "res <- do.call(cyclotraj::run_clone_analysis, c(list(prepared, prepare = FALSE,",
    "  drop_patient = DROP_PATIENT), fit_re_args(RE_OPTS, STRUCTURE, DROP_PATIENT, FAMILY)))",
    "ref <- levels(prepared$treatment)[1]",
    "",
    "## ---- effects versus the reference arm, Holm within model and trajectory ----",
    "eff <- do.call(rbind, lapply(res$trajectories, effects_vs_ref, ref = ref))",
    "rownames(eff) <- NULL",
    "",
    "## ---- omnibus tests: package joint Wald (interaction terms) and the",
    "## sensitivity version including the reference-week arm difference ----",
    "omni_pkg <- cyclotraj::results_table(res)",
    "omni_base <- do.call(rbind, lapply(names(res$trajectories), function(tv) {",
    "  tr <- res$trajectories[[tv]]",
    "  rbind(cbind(trajectory = tv, model = \"continuous\", wald_with_baseline(tr$continuous)),",
    "        cbind(trajectory = tv, model = \"did\", wald_with_baseline(tr$did)))",
    "}))",
    "",
    "if (identical(FAMILY, \"gaussian\")) {  # neutral names: the estimate is not a log odds ratio",
    "  names(eff)[match(c(\"log_or\", \"or\", \"lo\", \"hi\"), names(eff))] <-",
    "    c(\"estimate\", \"effect\", \"effect_lower\", \"effect_upper\")",
    "  eff$effect_scale <- if (identical(TRANSFORM, \"log\")) \"ratio\" else \"difference\"",
    "}",
    "utils::write.csv(eff, file.path(OUT_DIR, \"effects_vs_ref.csv\"), row.names = FALSE)",
    "utils::write.csv(omni_pkg, file.path(OUT_DIR, \"omnibus_package.csv\"), row.names = FALSE)",
    "utils::write.csv(omni_base, file.path(OUT_DIR, \"omnibus_with_baseline.csv\"), row.names = FALSE)",
    "cat(sprintf(\"Trajectories fitted: %d\\n\", length(res$trajectories)))",
    "cat(sprintf(\"Unadjusted survivors (P < 0.05): %d\\n\", sum(eff$p_raw < 0.05)))",
    "cat(sprintf(\"Holm survivors (P < 0.05): %d\\n\", sum(eff$p_holm < 0.05)))",
    sprintf("# Significance rule selected in the app: %s.", rule_text(rule))) |>
    paste(collapse = "\n")
}

# ---- figures -----------------------------------------------------------------------
write_export_figures <- function(res, rule, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  ref <- levels(res$data$treatment)[1]
  rw <- ref_week_of(res$data)
  both <- function(p, stem, w, h, dpi = 200) {
    for (type in c("png", "pdf")) try(save_plot(p, file.path(dir, paste0(stem, ".", type)),
                                                w, h, type, dpi = dpi), silent = TRUE)
  }
  for (m in c("continuous", "did"))
    both(plot_omnibus_heatmap(res, m, "int", rule), paste0("heatmap_", m), 8, 5.2)
  if (length(res$trajectories) && !is_gaussian(res)) {
    p3 <- plot_figure3(res, rule)
    sz <- fig3_size(length(res$trajectories), nlevels(res$data$treatment) - 1)
    both(p3, "summary_figure", sz[["width"]], sz[["height"]], dpi = 300)
  }
  for (tv in names(res$trajectories)) {
    tr <- res$trajectories[[tv]]
    d <- res$data
    sub <- if ("trajectory" %in% names(d)) droplevels(d[d$trajectory == tv, , drop = FALSE]) else d
    stem <- safe_filename(tv)
    ylab <- if (is_gaussian(res)) model_scale_label(res$data)
            else if (identical(analysis_structure(res), "subject")) SUBJECT_FREQ_YLAB else FREQ_YLAB
    # Log scale, as the Explore tab shows by default.
    fits <- patchwork::wrap_plots(
      plot_fit(sub, tr$continuous, "Continuous-time fit", ylab = ylab, log_y = TRUE),
      plot_fit(sub, tr$did, "Difference-in-differences fit", ylab = ylab, log_y = TRUE), ncol = 2)
    both(fits, paste0(stem, "_fits"), 14, 5.5, dpi = 150)
    e <- res$effects[res$effects$trajectory == tv, , drop = FALSE]
    both(plot_forest_vs_ref(e, ref, rule, rw, scale = res_scale(res)), paste0(stem, "_forest"),
         10, 4.5, dpi = 150)
  }
  invisible(list.files(dir))
}

# ---- bundles -------------------------------------------------------------------------
write_export_zip <- function(res, settings, file, rule = "holm", figures = TRUE) {
  tmp <- tempfile("cyclotraj_export_")
  dir.create(file.path(tmp, "tables"), recursive = TRUE)
  dir.create(file.path(tmp, "figures"), recursive = TRUE)
  tabs <- export_tables(res, rule)
  for (n in names(tabs))
    utils::write.csv(tabs[[n]], file.path(tmp, "tables", paste0(n, ".csv")), row.names = FALSE)
  writeLines(latex_tabular(summary_table(res, rule)), file.path(tmp, "tables", "summary_table.tex"))
  if (figures) write_export_figures(res, rule, file.path(tmp, "figures"))
  writeLines(settings_lines(settings, res, rule), file.path(tmp, "settings.txt"))
  writeLines(reproduce_script(settings, rule), file.path(tmp, "reproduce.R"))
  writeLines(methods_text(res, settings, rule), file.path(tmp, "methods_text.txt"))
  writeLines(methods_text(res, settings, rule, latex = TRUE), file.path(tmp, "methods_text.tex"))
  if (file.exists(file)) unlink(file)
  zip::zip(file, files = c("tables", "figures", "settings.txt", "reproduce.R",
                           "methods_text.txt", "methods_text.tex"),
           root = tmp, recurse = TRUE, include_directories = TRUE)
  unlink(tmp, recursive = TRUE)
  invisible(file)
}

write_export_xlsx <- function(res, settings, file, rule = "holm") {
  tabs <- export_tables(res, rule)
  tabs <- lapply(tabs, function(d) if (is.null(d) || !ncol(d)) data.frame(note = "none") else d)
  names(tabs) <- substr(names(tabs), 1, 31)
  tabs$settings <- settings_df(settings, res, rule)
  writexl::write_xlsx(tabs, file)
  invisible(file)
}
