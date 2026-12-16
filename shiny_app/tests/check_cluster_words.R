# Terminology checks (locked decisions 1 to 4): the app says "cluster", never
# "trajectory" or "Traj"; the bundled example's groups are Cluster 1 to
# Cluster 6 at source; without a cluster column the single group reads "All
# units"; result labels give the direction relative to the reference ("rises
# relative to", "declines relative to"), never "gains on" or "falls behind".
# Uses only SYNTHETIC data. Run from the repository root:
#   Rscript shiny_app/tests/check_cluster_words.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
html <- function(x) paste(as.character(x), collapse = "\n")
strip_tags <- function(x) gsub("<[^>]+>", " ", x)
# User-visible words that must be gone. "trajectories found by" (the Cyclone
# sentence on the Overview) is the one allowed use of the word.
bad_words <- function(txt) {
  txt <- gsub("trajectories found by", "", txt, fixed = TRUE)
  any(grepl("trajector|\\bTraj\\b|falls behind|gains on|fall behind|gain on", txt, ignore.case = TRUE))
}
tmp <- tempfile("words_"); dir.create(tmp)

## ---- 1. bundled example labels changed at source ---------------------------------
raw <- cyclotraj::read_example_data()
ok(identical(sort(unique(raw$k)), paste("Cluster", 1:6)), "example CSV labels are Cluster 1 to Cluster 6")
ok(identical(unname(read.dcf("cyclotraj/DESCRIPTION", "Version")[1, 1]), "0.3.0.9002"), "cyclotraj version bumped to 0.3.0.9002")
gen <- readLines("data-raw/make_example_data.R", warn = FALSE)
ok(any(grepl('"Cluster 1" = 111L', gen, fixed = TRUE)) && !any(grepl('"Traj ', gen, fixed = TRUE)),
   "the generating script names the clusters Cluster 1 to Cluster 6")
ex <- load_example_fit("shiny_app/data/example_fit.rds")
res <- ex$analysis
ok(identical(names(res$trajectories), paste("Cluster", 1:6)) &&
     identical(sort(unique(res$effects$trajectory)), paste("Cluster", 1:6)),
   "precomputed example fit uses the Cluster labels")
prep_default <- prepare_for_app(raw, DEFAULT_COLS, "nested", "Control", "Other", "0", NULL)
ok(identical(make_data_key(prep_default, FALSE), ex$key), "precomputed fit key matches the relabelled data")

## ---- 2. static UI text ------------------------------------------------------------
ui_txt <- strip_tags(html(shiny::tagList(
  mod_overview_ui("overview"), mod_summary_ui("summary"), mod_figure3_ui("figure3"),
  mod_explore_ui("explore"), mod_across_ui("across"), mod_datatab_ui("datatab"),
  mod_export_ui("export"), mod_data_ui("data"), mod_fit_ui("fit"), mod_export_button("export"),
  about_panel())))
ok(!bad_words(ui_txt), "no 'trajectory', 'Traj', 'falls behind' or 'gains on' in the static UI")
ok(!bad_words(c(unlist(TIPS), PIPELINE_ALT, unname(FIELD_LABELS), HOLM_RULE_TEXT)),
   "tooltips, mapping labels, schematic alt text and rule text say cluster")
ok(grepl("Explore a cluster", html(mod_explore_ui("explore")), fixed = TRUE) &&
     grepl("Across clusters", html(mod_across_ui("across")), fixed = TRUE),
   "tab titles: 'Explore a cluster' and 'Across clusters'")
ok(identical(unname(FIELD_LABELS["trajectory"]), "Cluster (optional)"), "column mapping label: Cluster (optional)")
ov <- html(mod_overview_ui("overview"))
ok(grepl(paste("A cluster is a group of units that change in a similar way over time, for example the",
               "trajectories found by"), ov, fixed = TRUE) &&
     grepl("Cyclone</a>. Each cluster is analyzed separately; without a cluster column, all units are",
           ov, fixed = TRUE) && grepl("analyzed together.", ov, fixed = TRUE),
   "Overview sentence is exactly the locked wording")
ab <- gsub("\\s+", " ", strip_tags(html(about_panel())))
ok(grepl(paste("A cluster is a group of units that change in a similar way over time, for example from a",
               "clustering step. Each cluster is analyzed separately; without a cluster column, all",
               "units are analyzed together."), ab, fixed = TRUE),
   "About sentence: 'for example from a clustering step'")
ok(!grepl("Cyclone|melanoma|Ki-67|paper", ab, ignore.case = TRUE), "About names no study")
## unit words (tu_span(), which drops the whitespace around it) keep their spaces
ex_txt <- gsub("\\s+", " ", strip_tags(html(shiny::tagList(about_panel(), mod_explore_ui("explore")))))
ok(!grepl("[A-Za-z]weeks?|weeks?[A-Za-z]", gsub("\\b(weeks?)\\b", "", ex_txt)) &&
     all(vapply(c("reference week are", "per week relative", "reference week to week t",
                  "single week shows", "reference week (df", "per week of", "two weeks in",
                  "each week pair"), grepl, logical(1), x = ex_txt, fixed = TRUE)),
   "About and Explore help: the unit word is spaced from its neighbors")
svg <- c(readLines("shiny_app/www/pipeline.svg", warn = FALSE), readLines("shiny_app/www/pipeline_dark.svg", warn = FALSE))
ok(!any(grepl("trajector", svg, ignore.case = TRUE)), "schematic SVGs no longer say trajectory")
ok(grepl("each cluster", PIPELINE_ALT, fixed = TRUE), "schematic alt text: run separately for each cluster")

## ---- 3. result labels: direction relative to the reference -------------------------
v_s <- verdict_info("Drug A", "slope only", "down", ref = "Control")
v_b <- verdict_info("Drug B", "both", "up", ref = "Control")
ok(identical(v_s$text, "Drug A declines relative to Control (slope model only)") &&
     identical(v_b$text, "Drug B rises relative to Control (both models)"),
   "chips: '{arm} declines/rises relative to {ref}' with the model qualifier")
e_did <- data.frame(trajectory = "T", model = "did", arm = "Combination", time = c(3, 6, 9),
                    log_or = c(0.1, 0.8, 0.9), p_raw = c(0.5, 0.001, 0.001),
                    p_holm = c(0.5, 0.003, 0.003), sig_holm = c(FALSE, TRUE, TRUE))
v_d <- with_time_unit("days", verdict_info("Combination", "DiD only", "up", e_did, ref = "Control"))
ok(identical(v_d$text, "Combination rises relative to Control by day 6 (DiD model only)"),
   "DiD chip keeps the first significant timepoint in the chosen time unit")
v_x <- verdict_info("Combination", "both", "down", e_did, ref = "Control")
ok(identical(v_x$text, paste("Combination declines relative to Control (slope model) but rises",
                             "relative to Control by week 6 (DiD model)")),
   "opposite directions: both readings, relative to the reference")
ok(!bad_words(c(v_s$tip, v_b$tip, v_d$tip, v_x$tip)), "chip tooltips have no race wording")
chips <- html(verdict_chips(agreement_tags(res$effects, "holm"), "Control", "holm", eff = res$effects))
ok(grepl("relative to Control", chips) && !bad_words(strip_tags(chips)), "example chips use the new wording")
pa <- plot_arm_across(res, "Combination", "holm", width_px = NULL)
ok(grepl("right of 1 = rises relative to Control over time; left = declines relative to it",
         pa$labels$subtitle, fixed = TRUE) && !bad_words(pa$labels$subtitle),
   "Across forest caption: rises relative to / declines relative to")
ok(identical(ggplot2::ggplot_build(pa)$layout$panel_params[[1]]$y$get_labels(),
             rev(paste("Cluster", 1:6))), "Across forest rows are the Cluster labels")

## the cluster row labels are added to the two plots with clusters on the y axis
## only: every plot builds without a replaced-scale message or a warning
msgs <- character(0)
quiet_build <- function(p) withCallingHandlers(invisible(ggplot2::ggplot_build(p)),
  message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
  warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
e1 <- res$effects[res$effects$trajectory == "Cluster 1", ]
for (p in list(plot_did_by_week(e1, "Control", "holm", 0), plot_forest_vs_ref(e1, "Control", "holm", 0),
               plot_arm_across(res, "Drug A"), plot_omnibus_heatmap(res, "did")))
  quiet_build(p)
ok(!length(msgs), "DiD-by-timepoint, forest, Across and heatmap plots build without scale messages")

## ---- 4. example: tables, plots, alt text and exports say cluster ------------------
st <- summary_table(res, "holm"); sd <- summary_display(st)
ok("cluster" %in% names(sd) && !"trajectory" %in% names(sd), "summary table column is 'cluster'")
rt <- summary_reactable(st)
ok(identical(rt$x$tag$attribs$columns[[1]]$name, "Cluster"), "summary table header reads Cluster")
alts <- vapply(ALT_TYPES, function(t) plot_alt_text(t, res, "Cluster 3", "holm", arm = "Drug A"), character(1))
ok(!bad_words(alts) && grepl("6 clusters", alts[["heatmap"]]) && grepl("arm and cluster pairs", alts[["figure3"]]),
   "alt text says cluster")
p3 <- plot_figure3(res, "holm")
ok(grepl("across 6 clusters", p3$patches$annotation$title, fixed = TRUE), "Summary figure title: across 6 clusters")
# reproduce.R: its comments and printed messages are read by people; its code
# keeps the package's argument and column names (trajectory_exclude, ...).
rp <- strsplit(reproduce_script(list(source = "example", cols = DEFAULT_COLS, structure = "nested",
                                     treatment_ref = "Control"), "holm"), "\n")[[1]]
rp_words <- c(sub("^[^#]*#", "", grep("^\\s*#", rp, value = TRUE)),
              unlist(regmatches(grep("cat\\(", rp, value = TRUE),
                                gregexpr('"[^"]*"', grep("cat\\(", rp, value = TRUE)))))
rp_words <- gsub("the package calls it trajectory", "", rp_words, fixed = TRUE)
ok(!bad_words(c(latex_tabular(st), methods_text(res, list(source = "example"), "holm"),
                settings_lines(list(source = "example", cols = DEFAULT_COLS), res, "holm"), rp_words)) &&
     any(grepl("Clusters fitted", rp, fixed = TRUE)),
   "LaTeX table, Methods, settings and reproduce.R comments and messages say cluster")
ok(grepl("^Cluster & Pattern", strsplit(latex_tabular(st), "\n")[[1]][grep("^Cluster &", strsplit(latex_tabular(st), "\n")[[1]])][1]),
   "LaTeX header starts with Cluster")
tabs <- export_tables(res)
has_cl <- vapply(tabs, function(d) !"trajectory" %in% names(d), logical(1))
ok(all(has_cl) && "cluster" %in% names(tabs$effects_vs_ref) && "cluster" %in% names(tabs$omnibus) &&
     "failed_clusters" %in% names(tabs) && !"failed_trajectories" %in% names(tabs),
   "every exported table names the column 'cluster'; failed_clusters sheet")
zf <- file.path(tmp, "x.zip")
write_export_zip(res, list(source = "example", cols = DEFAULT_COLS, structure = "nested",
                           treatment_ref = "Control"), zf, "holm", figures = FALSE)
zip::unzip(zf, exdir = tmp)
eh <- names(utils::read.csv(file.path(tmp, "tables", "effects_vs_ref.csv"), nrows = 1))
ok(eh[1] == "cluster" && file.exists(file.path(tmp, "tables", "failed_clusters.csv")),
   "ZIP CSV header is 'cluster'; failed_clusters.csv")
ok(identical(export_names(res$effects[1:2, ], res)$cluster, c("Cluster 1", "Cluster 1")),
   "Explore CSV downloads name the column 'cluster'")

## ---- 5. no cluster column: the single group reads "All units" ---------------------
ok(identical(cluster_label(c("all", "Cluster 2")), c("All units", "Cluster 2")), "cluster_label")
ok(identical(n_trajectories(1, "all"), "All units") && identical(n_trajectories(1, "G1"), "1 cluster") &&
     identical(n_trajectories(3), "3 clusters"), "cluster counts")
sraw <- utils::read.csv("shiny_app/data/example_subject_level.csv", stringsAsFactors = FALSE)
sp <- prepare_for_app(sraw, SUBJECT_DEMO_COLS, structure = "subject",
                      treatment_ref = default_reference_arm(unique(sraw$treatment)))
rs <- enrich_analysis(safe_run_analysis(sp, TRUE, structure = "subject"))
ok(identical(names(rs$trajectories), "all"), "no cluster column: one internal group 'all'")
ssd <- summary_display(summary_table(rs, "holm"))
ok(identical(ssd$cluster, "All units"), "summary table row reads All units")
hm <- plot_omnibus_heatmap(rs, "continuous", width_px = NULL)
ok(identical(ggplot2::ggplot_build(hm)$layout$panel_params[[1]]$y$get_labels(), "All units"),
   "heatmap row reads All units")
hdr <- fig3_headers(rs)
ok(grepl("^All units: ", fig3_header_text(hdr$trajectory, hdr$direction, hdr$n_units, hdr$n_ref,
                                          "Control", "subject")),
   "Summary figure column header reads All units")
ok(grepl("across all units", plot_figure3(rs, "holm")$patches$annotation$title, fixed = TRUE),
   "Summary figure title: across all units")
ok(grepl("for all units", plot_alt_text("fit_cont", rs, "all", "holm")) &&
     !grepl("all data|1 cluster", plot_alt_text("heatmap", rs, rule = "holm")),
   "alt text: all units")
ok(identical(unique(export_tables(rs)$effects_vs_ref$cluster), "All units"), "exports: All units")
ok(any(grepl("^fitted clusters: All units$", settings_lines(list(source = "subject_demo",
   cols = SUBJECT_DEMO_COLS), rs, "holm"))), "settings: fitted clusters: All units")
mt <- methods_text(rs, list(source = "subject_demo"), "holm")
ok(!grepl("cluster", mt) && grepl("The analyzed data comprised", mt) && !grepl("analysed", mt),
   "Methods: no cluster sentence without a cluster column, US spelling")

## ---- 6. column auto-mapping and package messages -----------------------------------
for (nm in c("k", "traj", "trajectory", "cluster"))
  ok(identical(guess_columns(c("unit", "subject", "treatment", "week", "n", "total", nm))$trajectory, nm),
     sprintf("auto-mapping recognises a '%s' column as the cluster", nm))
g <- guess_columns(c("unit", "subject", "treatment", "week", "n", "total", "group"))
ok(identical(g$treatment, "treatment") && identical(g$trajectory, "group"),
   "'group' is the cluster when another column is the arm")
ok(identical(guess_columns(c("unit", "subject", "group", "week", "n", "total"))$treatment, "group"),
   "'group' alone is still the arm")
ok(identical(app_wording("No rows remain after trajectory filtering; check `trajectory_exclude`."),
             "No rows remain after excluding cluster labels; check the excluded labels.") &&
     identical(app_wording("Trajectory 'x' had a missing trajectory label"), "Cluster 'x' had a missing cluster label"),
   "package messages are shown in the app's words")

## ---- 7. the app as served (testServer) ----------------------------------------------
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  session$setInputs(`explore-traj` = "Cluster 3")
  ok(grepl("Cluster 3", html(output[["explore-traj_ui"]]$html)) &&
       grepl("Cluster</label>|Cluster\\s*</label>", html(output[["explore-traj_ui"]]$html)),
     "Explore selector is labelled Cluster and lists Cluster labels")
  ok(!bad_words(strip_tags(output[["explore-verdict"]]$html %||% "")), "Explore chips: no race wording")
  ok(grepl("6 clusters", output[["fit-status"]]$html), "sidebar status: 6 clusters")
  session$setInputs(`data-source` = "subject_demo")
  session$setInputs(`data-fit` = 1)
  ok(grepl("All units", output[["explore-traj_ui"]]$html) &&
       !grepl("One trajectory|1 cluster", output[["explore-traj_ui"]]$html),
     "Explore without a cluster column: All units")
  ok(grepl("All units", output[["fit-status"]]$html) && !grepl("1 cluster", output[["fit-status"]]$html),
     "sidebar status without a cluster column: All units")
  vh <- output[["datatab-validation"]]$html
  ok(grepl("Clusters", vh) && grepl("All units", vh) && !grepl("Trajector", vh),
     "validation card: Clusters, All units")
})
cat("all cluster-wording checks passed\n")
