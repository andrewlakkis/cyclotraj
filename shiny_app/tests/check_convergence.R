# Convergence and sidebar-wording checks, on SYNTHETIC data only:
# - a model that fails lme4's convergence checks is surfaced (res$convergence,
#   the Explore warning badge, qualified significance chips, the Across note,
#   the sidebar status) and a converged fit shows none of it;
# - the fit button is "Refit" everywhere, upload prompts name every accepted
#   format, the Trajectories filter has its own sidebar section, and the
#   Effects help matches the horizontal forest plot.
# Run from the repository root:
#   Rscript shiny_app/tests/check_convergence.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
html <- function(x) paste(as.character(htmltools::renderTags(x)$html), collapse = "")

## ---- convergence_table / badges on constructed diagnostics ------------------
dg_ok <- data.frame(trajectory = "T1", model = c("continuous", "did"), converged = TRUE,
                    singular = TRUE, patient_sd_zero = TRUE, stringsAsFactors = FALSE)
dg_bad <- dg_ok; dg_bad$converged <- c(FALSE, TRUE); dg_bad$singular <- FALSE
dg_bad$patient_sd_zero <- FALSE
ok(is.null(convergence_badge(dg_ok)), "converged fits: no convergence badge")
b <- html(convergence_badge(dg_bad))
ok(grepl("Not converged", b) && grepl("continuous-time", b) && !grepl("DiD", b),
   "non-converged continuous fit: badge names the continuous-time model only")
ok(is.null(trajectory_badges(dg_bad[0, ])), "no diagnostics: no badges")
tb <- html(trajectory_badges(dg_bad))
ok(grepl("Not converged", tb) && !grepl("Subject variance", tb),
   "trajectory_badges: convergence badge without a singular-fit badge")
ok(grepl("Subject variance", html(trajectory_badges(dg_ok))) &&
   !grepl("Not converged", html(trajectory_badges(dg_ok))),
   "trajectory_badges: singular fit alone shows only the subject-variance badge")
sv <- html(patient_re_badge(dg_ok))
ok(grepl("bg-info-subtle", sv) && !grepl("text-bg-warning|triangle", sv) &&
   grepl("expected with few subjects per arm", sv),
   "subject-variance note is a neutral info note, not a warning")

vtags <- data.frame(trajectory = "T1", arm = "Drug A", s_sig = TRUE, d_sig = FALSE,
                   tag = "slope only", slope_or = 0.9, direction = "down",
                   stringsAsFactors = FALSE)
v_ok <- html(verdict_chips(vtags, "Control", "holm"))
v_bad <- html(verdict_chips(vtags, "Control", "holm", converged = FALSE))
ok(!grepl("not converged", v_ok) && !grepl("chip-unconverged", v_ok), "converged: plain chips")
ok(grepl("fit not converged", v_bad) && grepl("chip-unconverged", v_bad) &&
   grepl("interpret with caution", v_bad), "not converged: chips qualified (outline + tooltip)")
ok(grepl("fit not converged", html(verdict_chips(vtags[0, ], "Control", "holm", converged = FALSE))),
   "not converged, nothing significant: the no-difference line is qualified too")

## ---- convergence_table on real (synthetic) analyses -----------------------------
ex <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
cv <- convergence_table(ex)
ok(nrow(cv) == 6 && all(cv$converged) && !any(cv$failed) &&
   !length(nonconverged_trajectories(ex)),
   "example: every trajectory converged (singular fits count as converged)")
fake <- ex; fake$diagnostics$converged[fake$diagnostics$trajectory == "Cluster 4" &
                                       fake$diagnostics$model == "did"] <- FALSE
fake$failed <- data.frame(trajectory = "Cluster 9", reason = "x", stringsAsFactors = FALSE)
cvf <- convergence_table(fake)
# the precomputed fit stores its convergence table; rebuild it for the edited copy
fake$convergence <- cvf
ok(identical(nonconverged_trajectories(fake), "Cluster 4") &&
   identical(cvf$models[cvf$trajectory == "Cluster 4"], "did") &&
   isTRUE(cvf$failed[cvf$trajectory == "Cluster 9"]) && !cvf$converged[cvf$trajectory == "Cluster 9"],
   "convergence_table: non-converged model named, failed trajectory flagged")
ok(identical(nonconverged_trajectories(fake[setdiff(names(fake), "convergence")]), "Cluster 4"),
   "nonconverged_trajectories works without a stored convergence table")

raw <- utils::read.csv("shiny_app/data/example_subject_level.csv", stringsAsFactors = FALSE)
p <- prepare_for_app(raw, SUBJECT_DEMO_COLS, structure = "subject",
                     treatment_ref = default_reference_arm(unique(raw$treatment)))
rs <- enrich_analysis(safe_run_analysis(p, TRUE, structure = "subject"))
ok(is.data.frame(rs$convergence) && nrow(rs$convergence) == 1,
   "enrich_analysis attaches res$convergence")
ok(identical(rs$convergence$converged, all(rs$diagnostics$converged %in% TRUE)),
   "subject demo: convergence flag agrees with the Diagnostics table")
SUBJ_CONV <- rs$convergence$converged
ok(isTRUE(SUBJ_CONV) && !length(unlist(rs$warnings)),
   "subject demo (regenerated) converges cleanly: no lme4 warnings in either model")

## ---- non-convergence surfaced wherever significance is shown --------------------
## (regression: the Summary table, heatmap and Summary figure showed results
## of a non-converged fit with no mark; chips were dashed whatever model failed)
ok(identical(tag_unconverged(c("both", "slope only", "DiD only", NA), "continuous"),
             c(TRUE, TRUE, FALSE, FALSE)) &&
   identical(tag_unconverged(c("both", "slope only", "DiD only"), "did"), c(TRUE, FALSE, TRUE)) &&
   !any(tag_unconverged(c("both", "DiD only"), character(0))),
   "tag_unconverged: a tag is flagged only when its deciding model failed")
vt2 <- rbind(vtags, transform(vtags, arm = "Drug B", tag = "DiD only", s_sig = FALSE, d_sig = TRUE))
v_did <- html(verdict_chips(vt2, "Control", "holm", bad_models = "did"))
ok(lengths(regmatches(v_did, gregexpr("chip-unconverged", v_did))) == 1 &&
   grepl("DiD fit not converged", v_did),
   "DiD fit not converged: only the DiD-only chip is dashed")
v_cont <- html(verdict_chips(vt2, "Control", "holm", bad_models = "continuous"))
ok(lengths(regmatches(v_cont, gregexpr("chip-unconverged", v_cont))) == 1 &&
   grepl("continuous-time fit not converged", v_cont),
   "continuous-time fit not converged: only the slope chip is dashed")
ok(identical(n_trajectories(1), "1 cluster") && identical(n_trajectories(6), "6 clusters") &&
   identical(n_trajectories(1, "all"), "All units"),
   "cluster count is singular for one; no cluster column reads All units")
DAG <- "\u2020"
ok(identical(nonconverged_note(ex), "") && is.null(convergence_note_ui(ex)),
   "example: no convergence note")
fk <- ex; fk$diagnostics <- fake$diagnostics; fk$convergence <- convergence_table(fk)
ok(identical(nonconverged_note(fk), "Not converged: Cluster 4 (difference-in-differences fit)"),
   "note names the trajectory and the model")
st_f <- summary_table(fk, "holm")
ok(identical(st_f$not_converged[st_f$trajectory == "Cluster 4"], "difference-in-differences") &&
   all(st_f$not_converged[st_f$trajectory != "Cluster 4"] == ""),
   "summary table: not_converged column names the failed model")
ok("not_converged" %in% names(summary_display(st_f)), "downloads keep the not_converged column")
ok(!grepl("dagger", latex_tabular(summary_table(ex, "holm")), fixed = TRUE), "converged: no dagger in the LaTeX table")
rt_html <- function(st) as.character(htmltools::renderTags(summary_reactable(st))$html)
ok(grepl(DAG, rt_html(st_f), fixed = TRUE) && !grepl(DAG, rt_html(summary_table(ex, "holm")), fixed = TRUE),
   "summary table: dagger iff a fit did not converge")
hd <- heatmap_df(fk, "did"); hc <- heatmap_df(fk, "continuous")
ok(all(hd$unconv == (as.character(hd$trajectory) == "Cluster 4")) && !any(hc$unconv),
   "heatmap: only the non-converged model's tiles are flagged")
ok(all(grepl(DAG, hd$lab[hd$unconv], fixed = TRUE)) && !any(grepl(DAG, hd$lab[!hd$unconv], fixed = TRUE)),
   "heatmap: flagged tiles carry the dagger")
ok(grepl("Not converged: Cluster 4", plot_omnibus_heatmap(fk, "did")$labels$caption) &&
   !grepl("Not converged", plot_omnibus_heatmap(fk, "continuous")$labels$caption),
   "heatmap caption names the non-converged trajectory for that model only")
cap_of <- function(p) p$patches$annotation$caption
ok(grepl("Not converged: Cluster 4", cap_of(plot_figure3(fk, "holm"))) &&
   !grepl("Not converged", cap_of(plot_figure3(ex, "holm"))),
   "Summary figure caption names non-converged fits")
## the subject demo (its continuous-time fit is the one lme4 flags)
if (!SUBJ_CONV) {
  st_s <- summary_table(rs, "holm")
  ok(identical(st_s$not_converged, "continuous-time"), "subject demo: summary table flags the continuous-time fit")
  ok(grepl(paste0("0.022", DAG), rt_html(st_s), fixed = TRUE),
     "subject demo: the slope P from the non-converged fit carries the dagger")
  ok(all(heatmap_df(rs, "continuous")$unconv) && !any(heatmap_df(rs, "did")$unconv),
     "subject demo: continuous-time heatmap tiles flagged, DiD tiles not")
  f3 <- plot_figure3(rs, "holm")
  strips <- unlist(lapply(2:4, function(i) as.character(f3[[i]]$facet$params$labeller(
    data.frame(trajectory = "all"))[[1]])))
  ok(grepl(paste0("both", DAG), strips[1], fixed = TRUE) && !grepl(DAG, strips[2], fixed = TRUE),
     "subject demo figure: 'both' (rests on the failed fit) marked, 'DiD only' not")
  ok(grepl("Not converged: continuous-time fit", cap_of(f3)), "subject demo figure caption notes it")
  tx <- latex_tabular(st_s)
  ok(grepl("all$^\\dagger$", tx, fixed = TRUE) && grepl("$\\dagger$ not converged: all (continuous-time fit)", tx, fixed = TRUE),
     "subject demo: LaTeX table marks the non-converged row")
}

## ---- testServer: what the user sees ---------------------------------------------
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  a <- analysis()
  ok(is.data.frame(a$convergence) && all(a$convergence$converged),
     "precomputed example gets a convergence table from the fit module")
  session$setInputs(`explore-traj` = "Cluster 1")
  ok(!grepl("Not converged", output[["explore-badge"]]$html %||% "") &&
     !grepl("not converged", output[["explore-verdict"]]$html %||% "") &&
     !grepl("Not converged", output[["across-caption"]]$html %||% "") &&
     !grepl("not converged", output[["fit-status"]]$html %||% ""),
     "example: no convergence warning anywhere")
  session$setInputs(`data-source` = "subject_demo")
  a2 <- analysis()
  conv <- all(a2$diagnostics$converged %in% TRUE)
  ok(identical(conv, SUBJ_CONV), "subject demo in the app: same convergence as the direct fit")
  # a converged fit may render no badge at all (NULL html)
  badge <- output[["explore-badge"]]$html %||% ""
  verdict <- output[["explore-verdict"]]$html %||% ""
  across <- output[["across-caption"]]$html %||% ""
  status <- output[["fit-status"]]$html %||% ""
  ok(identical(grepl("Not converged", badge), !conv), "Explore badge shown iff a model did not converge")
  ok(identical(grepl("not converged", verdict), !conv), "verdict qualified iff a model did not converge")
  ok(identical(grepl("Not converged", across), !conv), "Across note shown iff a model did not converge")
  ok(identical(grepl("1 not converged", status), !conv), "sidebar status counts non-converged trajectories")
  ok(grepl("All units", status) && !grepl("1 cluster", status),
     "sidebar: no cluster column reads 'All units', not '1 cluster'")
  ok(identical(grepl("Not converged", output[["summary-conv_note"]]$html %||% ""), !conv),
     "Summary table note shown iff a model did not converge")
  ok(identical(grepl("Not converged", output[["figure3-caption"]]$html %||% ""), !conv),
     "Summary figure caption note shown iff a model did not converge")
})

## ---- UI wording -----------------------------------------------------------------
ui_html <- html(mod_data_ui("data"))
ok(grepl(">Refit<|Refit\\s*</", ui_html) && !grepl("Fit models", ui_html), "sidebar button is labelled Refit")
ok(grepl(UPLOAD_FORMATS, ui_html, fixed = TRUE), "sidebar upload help lists every accepted format")
ok(all(UPLOAD_ACCEPT %in% c(".csv", ".tsv", ".txt", ".xlsx", ".xls")) &&
   all(c("csv", "tsv", "txt", "xlsx", "xls") %in% sub(".", "", UPLOAD_ACCEPT, fixed = TRUE)),
   "accepted extensions match read_upload()")
## the Trajectories filter is its own sidebar section, not inside References
ok(grepl('data-value="traj"', ui_html, fixed = TRUE), "Clusters sidebar section exists")
refs <- regmatches(ui_html, regexpr('data-value="refs".*?data-value="re"', ui_html))
ok(length(refs) == 1 && !grepl("traj_ui", refs), "reference section no longer holds the trajectory filter")
## sidebar layout: only Data open; the reference section is named for what it sets;
## Transform shown only for continuous outcomes; empty-upload sections hidden;
## the significance rule sits outside the sections; Download all needs a fit
item_tag <- function(v) regmatches(ui_html, regexpr(sprintf('<div[^>]*data-value="%s"[^>]*>', v), ui_html))
ok(grepl('Reference arm and <span class="tu-word" data-tu="pt">week</span>', ui_html, fixed = TRUE) &&
     !grepl(">References<", ui_html, fixed = TRUE),
   "sidebar section is named 'Reference arm and week' (the unit word follows the time unit)")
ok(!grepl("Not used for count data", ui_html, fixed = TRUE) &&
   grepl("continuous_example", item_tag("transform"), fixed = TRUE),
   "Transform section is hidden (not explained) for count data")
ok(all(vapply(c("traj", "refs"), function(v) grepl("no_file", item_tag(v), fixed = TRUE), logical(1))),
   "Trajectories and reference sections hidden while Upload has no file")
collapse_of <- function(v) sub('.*accordion-collapse', "", regmatches(ui_html,
  regexpr(sprintf('data-value="%s".*?accordion-collapse[^"]*"', v), ui_html)))
ok(grepl("show", collapse_of("data")) &&
   !any(vapply(c("traj", "transform", "refs", "re"), function(v) grepl("show", collapse_of(v)), logical(1))),
   "only one sidebar section (Data) is open by default")
ok(!grepl('data-value="inference"', ui_html, fixed = TRUE) && grepl('class="sidebar-sig"', ui_html, fixed = TRUE),
   "significance rule sits outside the collapsible sections")
zip_html <- html(mod_export_button("export"))
ok(grepl("data-display-if", zip_html, fixed = TRUE) && grepl("fit-exportable", zip_html, fixed = TRUE),
   "Download all (ZIP) is shown only while a fit exists and the mapping is valid")
nf <- html(no_fit_card(shiny::NS("x"), "no_file"))
ok(grepl(UPLOAD_FORMATS, nf, fixed = TRUE), "empty-state card lists every accepted format")
ok(grepl(UPLOAD_FORMATS, html(empty_state_card(shiny::NS("x"))), fixed = TRUE),
   "Overview upload card lists every accepted format")
st <- html(no_fit_card(shiny::NS("x"), "fitted", stale = TRUE))
ok(grepl("Refit", st) && !grepl("Fit models", st), "stale card uses Refit")
ok(!grepl("Fit models", html(no_fit_card(shiny::NS("x"), "failed"))), "failed card uses Refit")
ex_html <- html(mod_explore_ui("explore"))
ok(!grepl("above the null", ex_html) && grepl("right of", ex_html),
   "Effects help matches the horizontal forest plot")
for (f in c("shiny_app/R/mod_export.R", "shiny_app/www/export.js", "shiny_app/R/mod_fit.R",
            "shiny_app/R/mod_overview.R"))
  ok(!any(grepl("Fit models", readLines(f), fixed = TRUE)), paste(basename(f), "never says Fit models"))
cat("ALL CONVERGENCE CHECKS PASSED\n")
