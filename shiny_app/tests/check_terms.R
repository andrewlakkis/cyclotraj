# Terminology checks (review finding 8): one word per level in every UI string
# (unit and subject; clone and patient appear only as the examples in the
# column mapping and About), and the jargon (ratio of odds ratios, joint /
# omnibus Wald, Holm, DiD) explained in place by one-sentence tooltips.
# Uses the SYNTHETIC example fit bundled with the app.
# Run from the repository root:
#   Rscript shiny_app/tests/check_terms.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
html <- function(x) as.character(htmltools::renderTags(x)$html)
# [["header"]], not $header: `$` would partially match headerStyle.
has_tip <- function(h, tip) identical(h$attribs$title, tip) && identical(h$attribs$className, "th-tip")
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
ok(inherits(res, "cyclotraj_analysis"), "example fit loads")
REF <- levels(res$data$treatment)[1]
tr1 <- res$trajectories[["Cluster 1"]]

## ---- 1. no clone / patient in UI string literals (static scan) ---------------
# Every string constant of the app sources. Exact field keys ("clone",
# "patient") are code, not text; the allowed mentions are the column-mapping
# examples, the About sentence that names the motivating application, and a
# code comment in the generated reproduce.R.
ALLOWED <- c("Unit (e.g. clone)", "Subject (e.g. patient)")
allowed_re <- "T-cell clones within patients|patient-derived|clone := patient"
files <- c(sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE)), "shiny_app/app.R")
hits <- character(0)
for (f in files) {
  pd <- utils::getParseData(parse(f, keep.source = TRUE))
  s <- pd[pd$token == "STR_CONST", c("line1", "text")]
  val <- vapply(s$text, function(t) tryCatch(eval(parse(text = t)), error = function(e) ""), "")
  bad <- grepl("\\b(clones?|patients?)\\b", val, ignore.case = TRUE) &
    !val %in% c("clone", "patient", ALLOWED) & !grepl(allowed_re, val)
  hits <- c(hits, sprintf("%s:%d: %s", basename(f), s$line1[bad], val[bad]))
}
if (length(hits)) cat(hits, sep = "\n")
ok(!length(hits), "no UI string says clone or patient outside the mapping examples and About")
ok(any(grepl("T-cell clones within patients", html(about_panel()))) &&
   grepl("mice within patient-derived", html(about_panel())),
   "About names the examples once: clones within patients, mice within PDX models")

## ---- 2. the same words in what the app builds -----------------------------
ok(identical(re_label("nested", FALSE), "Random intercepts: unit and subject") &&
   identical(re_label("nested", TRUE), "Random intercept: unit only (subject random effect dropped)"),
   "random-effects label says unit and subject")
dc <- design_check(res$data)
ok(any(grepl("18 subjects", dc$message)) && !any(grepl("clone|patient", dc$message)),
   "design check counts subjects")
ok(grepl("typical unit", FREQ_YLAB) && grepl("typical unit", html(emm_reactable(emm_table_df(tr1$emmeans, REF)))),
   "y axis and marginal-means table say typical unit")
ok(identical(attr(summary_table(res, "holm"), "unit"), "Units"), "summary table counts units")
ok(!grepl("clone|patient", plot_alt_text("fit_cont", res, "Cluster 1", "holm"), ignore.case = TRUE),
   "fit alt text says unit")
mt <- methods_text(res, list(structure = "nested"), "holm")
ok(!grepl("\\b(clones?|patients?)\\b", mt) && grepl("random intercepts for unit and for subject", mt) &&
   grepl("comprised 111 units", mt), "methods paragraph says unit and subject")
f3 <- plot_figure3(res, "holm")
ok(identical(f3[[1]]$labels$y, "Unit frequency (% of sample, log scale)"), "Summary figure axis says unit")

## subject-level data: one noun ("subjects"), never "series", for the counts
raw_s <- utils::read.csv("shiny_app/data/example_subject_level.csv", stringsAsFactors = FALSE)
ps <- prepare_for_app(raw_s, SUBJECT_DEMO_COLS, structure = "subject",
                      treatment_ref = default_reference_arm(unique(raw_s$treatment)))
rsj <- enrich_analysis(safe_run_analysis(ps, TRUE, structure = "subject"))
ok(identical(attr(summary_table(rsj, "holm"), "unit"), "Subjects"), "subject data: summary table counts subjects")
ok(grepl("24 subjects (6\u00a0reference)", fig3_headers(rsj)$header, fixed = TRUE),
   "subject data: figure header counts subjects, reference count in words")
f3s <- plot_figure3(rsj, "holm")
s_strips <- unlist(lapply(2:4, function(i) as.character(f3s[[i]]$facet$params$labeller(
  data.frame(trajectory = "all"))[[1]])))
ok(all(grepl("6 subjects", s_strips)) && !any(grepl("series", s_strips)),
   "subject data: figure strips say subjects")
ok(grepl("the subjects in that arm", gsub("\n", " ", f3s$patches$annotation$caption)) &&
   !grepl("series|units in that arm", f3s$patches$annotation$caption),
   "subject data: figure caption uses the same noun as the strips")
ok(!grepl("\\(df [0-9]+ \\(", joint_wald_note(res)) && grepl("df: 1 continuous-time, 3 DiD", joint_wald_note(res), fixed = TRUE),
   "joint Wald note: 'df: 1 continuous-time, 3 DiD', no nested parentheses")

## ---- 3. jargon tooltips: one sentence each ---------------------------------
DASHES <- paste0("[", intToUtf8(c(0x2013, 0x2014)), "]")   # en and em dash
ok(grepl(DASHES, paste0("a", intToUtf8(0x2014), "b")) && !grepl(DASHES, "a-b"), "dash pattern works")
for (k in c("holm", "tukey", "or_week", "ror", "joint_wald", "tags")) {
  t <- TIPS[[k]]
  ok(is.character(t) && grepl("\\.$", t) && !grepl("\\. [A-Z]", t) && !grepl(DASHES, t),
     sprintf("TIPS$%s is one sentence, no dashes", k))
}
ok(grepl("[Rr]atio of odds ratios", TIPS$ror) && grepl("omnibus", TIPS$joint_wald) &&
   grepl("Holm", tu_sub(TIPS$holm)) && grepl("DiD = difference-in-differences", TIPS$tags),
   "tooltips define the terms they are attached to")

cols_of <- function(rt) {
  cols <- rt$x$tag$attribs$columns
  stats::setNames(cols, vapply(cols, function(c) c$id, ""))
}
dr <- cols_of(did_ref_reactable(did_ref_table_df(did_vs_ref(tr1, REF))))
ok(has_tip(dr$or[["header"]], tu_sub(TIPS$ror)), "'Ratio of ORs' header carries the ratio-of-odds-ratios tooltip")
ok(has_tip(dr$p_holm[["header"]], tu_sub(TIPS$holm)) && is.null(dr$p_raw[["header"]]), "'P (Holm)' header carries the Holm tooltip; raw P has none")
sr <- cols_of(slopes_ref_reactable(slopes_ref_table_df(res$effects[res$effects$trajectory == "Cluster 1", ], REF)))
ok(has_tip(sr$or[["header"]], tu_sub(TIPS$or_week)), "'Odds ratio per week' header carries its tooltip")
tk <- cols_of(slopes_reactable(slopes_table_df(slopes_vs_ref(tr1, REF), REF)))
ok(has_tip(tk$p[["header"]], TIPS$tukey), "'P (Tukey)' header carries the Tukey tooltip")
wg <- wald_reactable(wald_table_df(res$omnibus, "Cluster 1", REF))$x$tag$attribs$columnGroups
ok(has_tip(wg[[1]][["header"]], TIPS$joint_wald), "joint Wald column group carries the omnibus tooltip")
st_cols <- cols_of(summary_reactable(summary_table(res, "holm")))
ok(has_tip(st_cols[["p__Drug A"]][["header"]], tu_sub(TIPS$holm)) && has_tip(st_cols[["tag__Drug A"]][["header"]], TIPS$tags) &&
   has_tip(st_cols[["effect__Drug A"]][["header"]], tu_sub(TIPS$or_week)) &&
   grepl("omnibus", st_cols[["omni_int__Drug A"]][["header"]]$attribs$title),
   "Summary table: P (Holm), Tag, OR/wk and joint P headers carry tooltips")
st_raw <- cols_of(summary_reactable(summary_table(res, "raw")))
ok(is.null(st_raw[["p__Drug A"]][["header"]]), "Summary table: raw P header has no Holm tooltip")
vc <- html(verdict_chips(agreement_tags(res$effects[res$effects$trajectory == "Cluster 1", ], "holm"), REF, "holm"))
ok(grepl("DiD = difference-in-differences", vc, fixed = TRUE) && grepl("Holm-adjusted P", vc, fixed = TRUE),
   "Explore verdict: tag and Holm tooltips")
ok(!grepl("Holm-adjusted P", html(verdict_chips(agreement_tags(res$effects, "raw"), REF, "raw")), fixed = TRUE),
   "Explore verdict under the unadjusted rule has no Holm tooltip")
## result chips read as plain words, not "arm : tag" labels
ok(!grepl(": slope only|: DiD only|: both", vc) &&
   identical(verdict_info("Drug A", "slope only", "down", ref = "Control")$text,
             "Drug A declines relative to Control (slope model only)") &&
   identical(verdict_phrase("Drug A", "both", "up"), "Drug A rises relative to the reference (both models)") &&
   !grepl("falls faster|rises faster|rises more|falls more",
          paste(verdict_phrase("Drug A", "both", "up"), verdict_phrase("Drug A", "slope only", "down"))),
   "verdict chips: plain-words phrases, relative to the reference (no absolute motion)")
e_did <- data.frame(trajectory = "T", model = "did", arm = "Combination", time = c(3, 6, 9),
                    log_or = c(0.1, 0.5, 0.6), p_raw = c(0.5, 0.001, 0.002),
                    p_holm = c(0.5, 0.003, 0.004), stringsAsFactors = FALSE)
ok(identical(verdict_info("Combination", "DiD only", "up", e_did, ref = "Control")$text,
             "Combination rises relative to Control by week 6 (DiD model only)") &&
   identical(verdict_phrase("Combination", "DiD only", "up"), "Combination rises relative to the reference (DiD model only)") &&
   identical(verdict_info("Combination", "both", "down", e_did, ref = "Control")$text,
             "Combination declines relative to Control (slope model) but rises relative to Control by week 6 (DiD model)"),
   "verdict chips: DiD-only phrase names the first significant week")

## ---- 4. DiD spelled out where a view first uses it ---------------------------
ok(all(grepl("^Difference-in-differences \\(DiD\\)", levels(forest_df(res$effects)$panel)[2])),
   "Explore forest: DiD panel spelled out")
ok(grepl("Difference-in-differences (DiD)", html(about_panel()), fixed = TRUE), "About spells out DiD")
ok(!grepl("DiD", plot_alt_text("emm", res, "Cluster 1", "holm")) &&
   !grepl("DiD", plot_alt_text("forest", res, "Cluster 1", "holm")), "alt text spells out difference-in-differences")
cat("all terminology checks passed\n")
