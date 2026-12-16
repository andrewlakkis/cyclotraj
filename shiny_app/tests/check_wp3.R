# WP3 acceptance checks (UX, onboarding, dark mode, accessibility).
# Uses the SYNTHETIC example data. Run from the repository root:
#   Rscript shiny_app/tests/check_wp3.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
has_dash <- function(x) any(grepl(DASH_CLASS, x))
is_white <- function(x) tolower(x) %in% c("white", "#fff", "#ffffff", "#ffffffff")
tmp <- tempfile("wp3_"); dir.create(tmp)
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis

## ---- dark themes -----------------------------------------------------------------
th <- theme_cyclo(dark = TRUE)
ok(!is_white(th$plot.background$fill), "theme_cyclo(dark=TRUE) plot background is not white")
ok(identical(th$plot.background$fill, DARK_BG) && identical(th$panel.background$fill, DARK_BG),
   "dark plot and panel backgrounds equal bslib dark body #1D1F21")
ok(is_white(theme_cyclo(dark = FALSE)$plot.background$fill), "light theme stays white")
rt <- cyclo_reactable_theme(dark = TRUE)
ok(!is.null(rt$backgroundColor) && !is_white(rt$backgroundColor),
   "cyclo_reactable_theme(dark=TRUE) has a non-white backgroundColor")
ok(contrast_ratio("#4D4D4D", DARK_BG) < 3, "reference grey #4D4D4D is below 3:1 on dark (so it is lightened)")
pd <- arm_palette(c("aCTLA-4", "aPD1", "Combination"), dark = TRUE)
pl <- arm_palette(c("aCTLA-4", "aPD1", "Combination"))
ok(pd[["aCTLA-4"]] == "#9A9A9A" && contrast_ratio(pd[["aCTLA-4"]], DARK_BG) >= 3,
   "dark mode reference arm is #9A9A9A with contrast >= 3:1")
ok(identical(pd[c("aPD1", "Combination")], pl[c("aPD1", "Combination")]) && pl[["aCTLA-4"]] == "#4D4D4D",
   "other arm colours identical in both modes")

## ---- every plot builder works in dark mode -------------------------------------
tr1 <- res$trajectories[["Cluster 1"]]
sub1 <- droplevels(res$data[res$data$trajectory == "Cluster 1", ])
e1 <- res$effects[res$effects$trajectory == "Cluster 1", ]
plots <- list(
  heatmap = plot_omnibus_heatmap(res, "did", "int", "holm", dark = TRUE),
  fit_cont = plot_fit(sub1, tr1$continuous, "c", dark = TRUE, log_y = TRUE),
  fit_did = plot_fit(sub1, tr1$did, "d", dark = TRUE),
  emm = plot_emm(tr1, log_y = TRUE, dark = TRUE),
  forest = plot_forest_vs_ref(e1, "Control", "holm", 0, dark = TRUE),
  did_week = plot_did_by_week(e1, "Control", "holm", 0, dark = TRUE),
  across = plot_arm_across(res, "Combination", "holm", dark = TRUE),
  figure3 = plot_figure3(res, "holm", dark = TRUE))
for (nm in names(plots)) {
  f <- file.path(tmp, paste0(nm, ".png"))
  r <- tryCatch({ save_plot(plots[[nm]], f, 8, 5, "png", dpi = 60); TRUE },
                error = function(e) conditionMessage(e))
  ok(isTRUE(r) && file.size(f) > 1000, sprintf("dark %s renders (%s)", nm, if (isTRUE(r)) "ok" else r))
}
pf <- plots$fit_cont
ok(any(vapply(pf$layers, function(l) "colour" %in% names(l$mapping), logical(1))),
   "fitted curve colour is mapped to arm")
ok(identical(pf$layers[[3]]$aes_params$linetype, "solid") &&
   identical(plots$fit_did$layers[[3]]$aes_params$linetype, "dashed"),
   "model distinguished by line type (solid continuous, dashed DiD)")
sl <- levels(sig_factor(c(TRUE, FALSE), "holm"))
ok(identical(sl, c("Holm P < 0.05", "Not significant")), "forest legend reads 'Holm P < 0.05' / 'Not significant'")
ok(identical(levels(sig_factor(TRUE, "raw")), c("Unadjusted P < 0.05", "Not significant")),
   "raw legend reads 'Unadjusted P < 0.05'")

## ---- alt text --------------------------------------------------------------------
for (ty in ALT_TYPES) {
  a <- plot_alt_text(ty, res, "Cluster 1", "holm", arm = "Combination")
  ok(is.character(a) && length(a) == 1 && nchar(a) > 20 && !has_dash(a) && grepl("[.]$", a),
     sprintf("alt text '%s': %s", ty, a))
}
af <- plot_alt_text("forest", res, "Cluster 1", "holm")
ok(grepl("Control \\(reference\\)", af) && grepl("Combination", af) &&
   grepl("Holm", af), "forest alt names the reference, the significant arms and Holm")

## ---- template CSV ------------------------------------------------------------------
SUBJECT_DEMO_PATH <- file.path("shiny_app", SUBJECT_DEMO_PATH)  # tests run from the repository root
for (st in c("nested", "subject")) {
  tf <- file.path(tmp, paste0("template_", st, ".csv"))
  write_template_csv(tf, st)
  d <- utils::read.csv(tf, stringsAsFactors = FALSE)
  g <- guess_columns(names(d))
  req <- if (st == "nested") c(REQUIRED_FIELDS, "trajectory") else setdiff(REQUIRED_FIELDS, "clone")
  ok(all(!is.na(unlist(g[req]))) && !anyNA(d[unlist(g[req])]),
     sprintf("%s template maps fully via guess_columns, no NA in required fields", st))
  cols <- g; if (st == "subject") cols$clone <- "(none)"
  if (st == "subject") cols["trajectory"] <- list(NULL)
  p <- prepare_for_app(d, cols, st, natural_order(unique(d[[g$treatment]]))[1], character(0))
  ok(nrow(p) == nrow(d) && nlevels(p$treatment) == 4, sprintf("%s template prepares (4 arms)", st))
}
ok(identical(unname(FIELD_LABELS[c("clone", "patient", "treatment", "total", "trajectory")]),
   c("Unit (e.g. clone)", "Subject (e.g. patient)", "Arm (treatment group)",
     "Total (denominator)", "Cluster (optional)")), "generic mapping labels")

## ---- tables: names and Inf columns ---------------------------------------------------
ok(ncol(drop_inf_cols(data.frame(a = 1:2, df = c(Inf, Inf)))) == 1, "df = Inf columns are hidden")
w <- slopes_reactable(slopes_table_df(slopes_vs_ref(tr1, "Control")))
wn <- vapply(w$x$tag$attribs$columns, function(c) c$name, character(1))
ok(all(c("Odds ratio per week", "95% CI", "SE (log odds)", "z", "P (Tukey)") %in% wn), "slope table column names")
dn <- vapply(did_ref_reactable(did_ref_table_df(did_vs_ref(tr1, "Control")))$x$tag$attribs$columns,
             function(c) c$name, character(1))
ok(all(c("Ratio of ORs", "95% CI", "P (raw)", "P (Holm)") %in% dn), "DiD table column names")
ok(!has_dash(about_panel() |> as.character()), "About has no em/en dash")
ab <- as.character(about_panel())
ok(grepl("df 1", ab) && grepl("df 2", ab) && grepl("interaction terms", ab) && grepl("motivating application", ab) &&
   grepl("typical", ab) && grepl("near 0", ab) && grepl("Holm", ab) && grepl("synthetic", ab),
   "About covers joint Wald scope, Holm, typical unit, subject variance, scope, synthetic example")
ok(!grepl("melanoma|Cyclone|Ki-67|paper", ab, ignore.case = TRUE), "About has no study-specific wording")

## ---- testServer -------------------------------------------------------------------------
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  ## upload, no file: empty state with template download
  session$setInputs(`data-source` = "upload")
  ok(identical(output[["fit-refit"]], ""), "Upload with no file: Refit hidden")
  es <- output[["overview-empty_state"]]
  ok(grepl("Download template", es$html), "empty state renders and contains 'Download template'")
  tp <- output[["overview-dl_template"]]
  ok(file.exists(tp) && all(!is.na(unlist(guess_columns(names(utils::read.csv(tp)))[REQUIRED_FIELDS]))),
     "template download maps fully")
  ## upload a file: validation summary
  up <- utils::read.csv(tp, stringsAsFactors = FALSE)
  tf <- tempfile(fileext = ".csv"); utils::write.csv(up, tf, row.names = FALSE)
  session$setInputs(`data-file` = list(datapath = tf, name = "template.csv"))
  es2 <- tryCatch(output[["overview-empty_state"]], error = function(e) NULL)
  ok(is.null(es2) || !grepl("Download template", es2$html %|0|% ""), "empty state leaves once a file is present")
  v <- data$validation()
  ok(!is.null(v) && v$rows == nrow(up) && v$arms == 4 && v$units == length(unique(up$unit)),
     "validation summary counts rows, units and arms")
  vh <- output[["datatab-validation"]]$html
  ok(grepl("Validation summary", vh) && grepl("Rows dropped", vh), "validation card on the Data tab before the fit")
  ok(grepl("Explore results", output[["overview-cta"]]$html),
     "upload with a complete mapping fits automatically: Overview CTA is Explore results")
  ok(identical(output[["fit-refit"]], ""), "upload fitted and up to date: Refit hidden")
  session$setInputs(`data-drop_patient` = TRUE)
  ok(identical(output[["fit-refit"]], "stale") && grepl("Refit", output[["overview-stale_note"]]$html),
     "upload, setting changed: Refit shown (sidebar and Overview banner)")
  session$setInputs(`data-drop_patient` = FALSE)
  ok(identical(output[["fit-refit"]], ""), "setting changed back: Refit hidden")

  ## back to the example, dark mode
  session$setInputs(`data-source` = "example", dark_mode = "dark")
  ok(isTRUE(dark()), "server reads input$dark_mode")
  for (o in c("summary-heatmap", "explore-fit_cont", "explore-fit_did", "explore-emm",
              "explore-forest", "explore-did_week", "across-forest", "figure3-plot",
              "explore-tbl_slopes_ref", "explore-tbl_did", "explore-tbl_effects", "explore-tbl_wald",
              "explore-tbl_design", "explore-fit_warnings", "summary-table", "datatab-design")) {
    r <- tryCatch({ output[[o]]; TRUE }, error = function(e) conditionMessage(e))
    ok(isTRUE(r), sprintf("dark: %s renders (%s)", o, if (isTRUE(r)) "ok" else r))
  }
  hm <- output[["summary-heatmap"]]
  ok(is.character(hm$alt) && nchar(hm$alt) > 20 && !has_dash(hm$alt), paste("heatmap alt:", hm$alt))
  ok(nchar(output[["explore-forest"]]$alt) > 20, "Explore forest has alt text")
  session$setInputs(`explore-log_y` = TRUE)
  ok(isTRUE(tryCatch({ output[["explore-fit_cont"]]; output[["explore-emm"]]; TRUE },
                     error = function(e) FALSE)), "log-scale y renders")

  ## heatmap click on the Cluster 3 tile
  d <- heatmap_df(analysis(), "continuous", "int", "holm")
  yi <- match("Cluster 3", levels(d$trajectory))
  session$setInputs(`summary-hm_click` = list(x = 1, y = yi))
  ok(identical(explore$traj(), "Cluster 3"), "heatmap click on Cluster 3 selects Cluster 3 in Explore")
  ok(identical(summary_tab$jump()$trajectory, "Cluster 3"), "heatmap click sets the jump request")
  session$setInputs(`summary-hm_click` = list(x = 1, y = 99))
  ok(identical(explore$traj(), "Cluster 3"), "click outside the tiles changes nothing")
  session$setInputs(dark_mode = "light")
  ok(isTRUE(tryCatch({ output[["summary-heatmap"]]; TRUE }, error = function(e) FALSE)),
     "light mode renders again")

  ## Overview: example fitted -> one CTA that opens Explore
  cta <- output[["overview-cta"]]$html
  ok(grepl("Explore the example", cta) && !grepl("P = |p = |p < ", cta), "example: Overview CTA reads Explore the example")
  ok(is.null(overview$go()) || identical(as.integer(overview$go()), 0L), "Explore button not pressed yet")
  session$setInputs(`overview-go_explore` = 1)
  ok(!is.null(overview$go()) && as.integer(overview$go()) == 1L, "pressing the CTA sets overview$go()")
})

## ---- Overview page: pipeline schematic only, no results --------------------------------
ok(file.exists("shiny_app/www/pipeline.svg") && file.size("shiny_app/www/pipeline.svg") > 10000,
   "pipeline schematic www/pipeline.svg exists")
ok(file.exists("shiny_app/tools/pipeline_schematic.tex"), "schematic source tools/pipeline_schematic.tex exists")
sch <- readLines("shiny_app/tools/pipeline_schematic.tex", warn = FALSE)
ok(!any(grepl("\\fSb p\\}|fStar \\*", sch)) && any(grepl("binomial GLMM or Gaussian LMM", sch)),
   "web schematic: no P column or stars; panel 2 names both model families")
ov_html <- as.character(mod_overview_ui("overview"))
ok(grepl('src="pipeline.svg"', ov_html, fixed = TRUE) && grepl('alt="Pipeline in four steps', ov_html, fixed = TRUE),
   "Overview UI shows the schematic with alt text")
ok(!grepl("Reading this|Omnibus test", ov_html), "Overview UI has no 'Reading this' panel or omnibus toggle")
ok(!grepl("ov-step", ov_html), "Overview UI has no numbered step row (the schematic is numbered)")
ok(any(grepl("run separately for each cluster", sch, fixed = TRUE)) &&
   !any(grepl("each group (or trajectory)", sch, fixed = TRUE)) &&
   !any(grepl("trajector", sch, ignore.case = TRUE)),
   "schematic bracket says cluster, not group or trajectory")
ok(!any(grepl("group", grep("^[^%]", sch, value = TRUE), fixed = TRUE)) &&
   any(grepl("Test arm differences", sch, fixed = TRUE)) && any(grepl("\\fSb arm}", sch, fixed = TRUE)),
   "schematic says arm, not group (column, panel 3 title, caption)")
ok(!grepl("P = |p = |p < ", ov_html), "Overview UI shows no P values")
ok(!has_dash(c(ov_html, PIPELINE_ALT, OVERVIEW_LEAD, OVERVIEW_TRAJ)), "Overview text has no em/en dashes")
ok(grepl("A cluster is a group of units", ov_html, fixed = TRUE), "Overview says what a cluster is")
ok(grepl("A cluster is a group of units that change in a similar way over time, for example the trajectories found by", ov_html, fixed = TRUE) &&
   grepl('href="https://doi.org/10.1016/j.ccell.2024.08.007"', ov_html, fixed = TRUE) &&
   grepl("Cyclone</a>. Each cluster is analyzed separately", ov_html, fixed = TRUE), "Overview explains Cyclone with a link to its paper")
ok(grepl("observed subjects", fits_help_text("subject")) && grepl("typical subject,", fits_help_text("subject")) &&
   grepl("observed units", fits_help_text("nested")), "Fits help names subjects or units by the data")
sb_html <- as.character(mod_data_ui("data"))
ok(grepl("No unit level (one series per subject)", sb_html, fixed = TRUE) && !grepl("(forced)", sb_html, fixed = TRUE),
   "locked unit-level switch reads plainly")
ok(identical(names(template_df("nested"))[3], "arm") && identical(names(template_df("subject"))[2], "arm") &&
   grepl("subject, arm, timepoint", upload_columns_line("subject"), fixed = TRUE),
   "template and upload prompts call the column arm")
ok(file.exists("shiny_app/www/pipeline_dark.svg") && grepl('src="pipeline_dark.svg"', ov_html, fixed = TRUE) &&
   any(grepl("pipeline-dark", readLines("shiny_app/www/app.css", warn = FALSE), fixed = TRUE)),
   "Overview has a dark-mode schematic swapped in by the theme")
svg_txt <- paste(readLines("shiny_app/www/pipeline.svg", warn = FALSE), collapse = "")
ok(any(grepl("Drug A", sch, fixed = TRUE)) && any(grepl("Control", sch, fixed = TRUE)) &&
   !any(grepl("anti-PD-1|anti-CTLA-4", sch)),
   "schematic uses the example's arm names (Control, Drug A, Drug B, Combination)")
ok(grepl('<path', svg_txt, fixed = TRUE), "pipeline.svg is a rendered vector file")

## ---- Refit: shown only when it does something -------------------------------------------
ok(identical(refit_reason("fitted", TRUE), "stale"), "refit_reason: fitted + settings changed -> stale")
ok(identical(refit_reason("failed", FALSE), "failed") && identical(refit_reason("failed", TRUE), "failed"),
   "refit_reason: failed fit -> failed")
for (s in c("no_file", "invalid", "fitting"))
  for (sl in c(FALSE, TRUE))
    ok(identical(refit_reason(s, sl), ""), sprintf("refit_reason: %s (stale %s) -> hidden", s, sl))
ok(identical(refit_reason("fitted", FALSE), ""), "refit_reason: up-to-date fit -> hidden")
sb_html <- as.character(mod_data_ui("data"))
blk <- regmatches(sb_html, regexpr('<div[^>]*data-display-if[^>]*>\\s*<div class="sidebar-fit-sticky"', sb_html))
ok(length(blk) == 1 && grepl("fit-refit", blk, fixed = TRUE),
   "sidebar Refit block (sticky) is conditional on output fit-refit")
ok(grepl('id="data-fit"', sb_html, fixed = TRUE) && grepl("alert-warning", sb_html, fixed = TRUE) &&
   grepl("Settings changed since the last fit.", sb_html, fixed = TRUE) &&
   grepl("The last fit failed.", sb_html, fixed = TRUE),
   "sidebar Refit block: task button data-fit beside the warning message")

## ---- house style ----------------------------------------------------------------------
files <- list.files("shiny_app", recursive = TRUE, full.names = TRUE,
                    pattern = "[.](R|md|css|sh|txt)$")
ok(!any(vapply(files, function(f) has_dash(readLines(f, warn = FALSE)), logical(1))),
   "no em/en dashes in shiny_app sources")
ok(!file.exists("shiny_app/app_v1_basic.R.bak"), "app_v1_basic.R.bak deleted")
uses_plotly <- any(vapply(list.files("shiny_app/R", full.names = TRUE), function(f)
  any(grepl("plotly", readLines(f, warn = FALSE))), logical(1)))
ok(uses_plotly || !any(grepl("plotly", readLines("shiny_app/README.md"))), "README does not mention plotly")
ok(!any(grepl("alert\\(|confirm\\(", unlist(lapply(files, readLines, warn = FALSE)))),
   "no browser alert/confirm dialogs")
cat("ALL WP3 CHECKS PASSED\n")
