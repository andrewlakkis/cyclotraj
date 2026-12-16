# Time unit checks: the unit of the timepoint column (weeks, days, months or
# generic time units) is chosen next to its mapping, guessed from the column
# name, and every label follows it (axis titles, "OR per day", "OR/d", "Peak
# day 63", reference-timepoint text, tables, alt text, exports, the Methods
# paragraph and reproduce.R). Labels only: nothing is rescaled. The bundled
# examples stay in weeks. Uses the SYNTHETIC example fit bundled with the app
# and synthetic day-coded data derived from it.
# Run from the repository root:
#   Rscript shiny_app/tests/check_time_unit.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}
html <- function(x) as.character(htmltools::renderTags(x)$html)
# Every string inside a nested list (reactable column definitions with tags).
strings_of <- function(x) paste(unlist(rapply(list(x), function(v) as.character(v),
                                              classes = c("character", "factor"), how = "unlist")),
                                collapse = " ")
flat <- function(x) gsub("\n", " ", x, fixed = TRUE)   # undo wrap_px() line breaks
WEEK_RE <- "\\b([Ww]eeks?|[Ww]eekly|wk)\\b"

## ---- guessing the unit from the column name ---------------------------------
guess <- c(day = "days", Day = "days", days_post = "days", d = "days", D21 = "days",
           dpi = "days", week = "weeks", Week = "weeks", wk = "weeks", study_wk = "weeks",
           month = "months", Months = "months", mo = "months", time = "weeks",
           timepoint = "weeks", visit = "weeks", t = "weeks")
got <- vapply(names(guess), guess_time_unit, character(1))
ok(identical(unname(got), unname(guess)),
   sprintf("guess_time_unit: day/d -> days, week/wk -> weeks, month/mo -> months, else weeks (%s)",
           paste(names(guess)[got != guess], collapse = ", ")))
ok(identical(guess_time_unit(NULL), "weeks") && identical(guess_time_unit(NA), "weeks"),
   "guess_time_unit: no column gives the default, weeks")
ok(identical(unname(TIME_UNIT_CHOICES), c("weeks", "days", "months", "units")) &&
     identical(DEFAULT_TIME_UNIT, "weeks"), "choices: weeks, days, months, generic; default weeks")

## ---- word forms and placeholders ------------------------------------------------
ok(identical(tu("days")$Pt, "Day") && identical(tu("days")$abbr, "d") &&
     identical(tu("months")$abbr, "mo") && identical(tu("units")$unit, "time unit") &&
     identical(tu("units")$abbr, "unit") && identical(tu("units")$Pt, "Time") &&
     identical(tu()$Pt, "Week") && identical(tu()$abbr, "wk"),
   "forms: week/wk, day/d, month/mo, time unit/unit; axis Week/Day/Time")
ok(identical(tu_sub("per {unit}, {Pt} {pt} t, {pts}", "days"), "per day, Day day t, days"),
   "tu_sub fills every placeholder")
## text without a placeholder never reads the unit, so a renderUI that holds
## an input (the column mapping, with the Time unit select itself) does not
## re-render, and reset the select, when the unit changes
calls <- 0
ms <- shiny::MockShinySession$new()
set_time_unit_source(ms, function() { calls <<- calls + 1; "days" })
shiny::withReactiveDomain(ms, {
  a <- tu_sub(TIPS$time_unit); b <- html(label_tip("Time unit", TIPS$time_unit))
  ok(calls == 0, "tu_sub / info_tip without a placeholder never read the unit")
  ok(identical(tu_sub("{pt} t"), "day t") && calls == 1 && identical(time_unit_current(), "days"),
     "inside a session, labels read the session's unit")
})
ok(identical(with_time_unit("days", tu()$pt), "day") && identical(tu()$pt, "week"),
   "with_time_unit applies inside and is restored afterwards")
ok(identical(eff_label("odds_ratio"), "Odds ratio per week") &&
     identical(with_time_unit("days", eff_label("odds_ratio")), "Odds ratio per day") &&
     identical(with_time_unit("months", eff_label("ratio")), "Ratio of geometric-mean growth per month") &&
     identical(with_time_unit("units", eff_label("difference")), "Difference in slope per time unit"),
   "eff_label: per week / per day / per month / per time unit")
ok(identical(eff_short("odds_ratio"), "OR/wk") && identical(with_time_unit("days", eff_short("odds_ratio")), "OR/d") &&
     identical(with_time_unit("units", eff_short("ratio")), "Ratio/unit"), "eff_short: OR/wk, OR/d, Ratio/unit")
ok(grepl("per {unit}", TIPS$or_week, fixed = TRUE) &&
     identical(with_time_unit("days", tu_sub(TIPS$or_week)),
               "Odds ratio per day: how much faster the arm's odds change each day than the reference arm's (1 = same rate)."),
   "OR tooltip follows the unit")
ok(grepl('data-tu="pt"', html(tu_span("pt")), fixed = TRUE) && grepl(">week<", html(tu_span("pt")), fixed = TRUE),
   "tu_span: static UI word, week by default, updated in the browser")

## ---- the bundled example stays in weeks ------------------------------------------
res <- load_example_fit("shiny_app/data/example_fit.rds")$analysis
REF <- levels(res$data$treatment)[1]
tv <- "Cluster 3"; tr <- res$trajectories[[tv]]
sub_d <- droplevels(res$data[res$data$trajectory == tv, , drop = FALSE])
eff <- res$effects[res$effects$trajectory == tv, , drop = FALSE]
st_w <- summary_table(res, "holm")
ok(any(grepl("^Peak wk [0-9]+$", st_w$pattern)), "example: Pattern still reads 'Peak wk 9'")
ok(identical(plot_fit(sub_d, tr$did, "f")$labels$x, "Week") && identical(plot_emm(tr)$labels$x, "Week"),
   "example: time axis still 'Week'")
fd_w <- forest_df(eff, "holm", 0)
ok(any(levels(fd_w$panel) == "Continuous-time: OR per week") && any(grepl(", wk 3$", fd_w$row)),
   "example: forest still 'OR per week' and 'Drug A, wk 3'")

## ---- the same fit, labelled in days ------------------------------------------------
# Labels only: a fit is never rescaled, so the numbers are identical.
with_time_unit("days", {
  ok(identical(plot_fit(sub_d, tr$did, "f")$labels$x, "Day") &&
       identical(plot_fit(sub_d, tr$continuous, "f")$labels$x, "Day") &&
       identical(plot_emm(tr)$labels$x, "Day") &&
       identical(plot_did_by_week(eff, REF)$labels$x, "Day"),
     "days: every time axis is titled 'Day'")
  p3 <- plot_figure3(res, "holm")
  ok(identical(p3[[1]]$labels$x, "Day"), "days: Summary figure row A axis 'Day'")
  an <- lapply(p3$patches$annotation[c("title", "subtitle", "caption")], flat)
  ok(grepl("reference Control, day", an$title, fixed = TRUE) &&
       grepl("reference day:", an$caption, fixed = TRUE) &&
       grepl("the slope OR per day", an$caption, fixed = TRUE) &&
       !grepl(WEEK_RE, paste(p3$patches$annotation$title, p3$patches$annotation$subtitle,
                             p3$patches$annotation$caption)),
     "days: Summary figure title and caption say day, never week")
  fd3 <- fig3_data(res, "holm")
  ok(all(grepl("^Expanding, peak day [0-9]+$|^Contracting$", fd3$headers$direction)) &&
       any(grepl("/d, P", fd3$labels$label)) && !any(grepl(WEEK_RE, fd3$labels$label)),
     "days: column headers 'peak day 9', cell labels 'OR 0.95/d'")
  ok(grepl("^Ratio of odds ratios\n\\(day t vs day 0, log scale\\)$", fig3_axis_title("odds_ratio", 0, 600)),
     "days: row B y title '(day t vs day 0, log scale)'")
  st <- summary_table(res, "holm")
  ok(any(grepl("^Peak day [0-9]+$", st$pattern)) && !any(grepl(WEEK_RE, st$pattern)),
     "days: Summary table Pattern 'Peak day 9'")
  sr <- summary_reactable(st)
  ok(grepl("OR/d [95% CI]", strings_of(sr$x$tag$attribs$columns), fixed = TRUE),
     "days: Summary table header 'OR/d [95% CI]'")
  fd <- forest_df(eff, "holm", 0)
  ok(any(levels(fd$panel) == "Continuous-time: OR per day") &&
       any(levels(fd$panel) == "Difference-in-differences (DiD): ratio of ORs, day t vs day 0") &&
       any(grepl(", day 3$", fd$row)), "days: forest 'OR per day', 'day t vs day 0', 'Drug A, day 3'")
  lay <- forest_layout(eff, REF, "holm", 0, width_px = 300)
  ok(any(grepl("\nday 3$", lay$e$row)) && grepl("reference day 0", gsub("\n", " ", lay$subtitle, fixed = TRUE), fixed = TRUE),
     "days: narrow forest rows and subtitle use day")
  pw <- plot_did_by_week(eff, REF)
  ok(grepl("vs day 0", flat(pw$labels$y)) && grepl("Change from day 0", flat(pw$labels$subtitle)) &&
       grepl("reference day", flat(pw$labels$subtitle)), "days: DiD-by-timepoint plot titles use day")
  pf <- plot_fit(sub_d, tr$did, "f")
  ok(grepl(", day 0$", flat(pf$labels$subtitle)), "days: fit subtitle 'reference Control, day 0'")
  pa <- plot_arm_across(res, "Drug A")
  ok(identical(pa$labels$x, "Slope odds ratio per day vs reference (log scale)"), "days: Across axis 'per day'")
  hd <- heatmap_df(res, "did", "int", "holm")
  ok(all(grepl("\nday [0-9]+$", hd$lab)), "days: DiD heatmap tiles name the day")
  ph <- plot_omnibus_heatmap(res, "did", "int", "holm")
  ok(grepl("Arm-by-day terms", flat(ph$labels$subtitle)) && grepl("Holm across arms and days", flat(ph$labels$subtitle)),
     "days: heatmap subtitle 'Arm-by-day terms ... Holm across arms and days'")
  ## tables
  dref <- did_ref_reactable(did_ref_table_df(did_vs_ref(tr, REF), REF))
  cols <- dref$x$tag$attribs$columns
  ok(any(vapply(cols, function(c) identical(c$name, "Day"), logical(1))), "days: DiD table column 'Day'")
  et <- effects_table_df(eff, REF)
  ok(any(grepl("^Ratio of ORs, day 3$", et$Quantity)) && any(et$Quantity == "Odds ratio per day"),
     "days: effects table quantities 'Ratio of ORs, day 3' and 'Odds ratio per day'")
  da <- did_all_table_df(tr$did_contrasts, levels(tr$did@frame$treatment), REF)
  ok(all(grepl("^day [0-9]+ minus day [0-9]+$", da$Weeks)), "days: all-pairs DiD rows 'day 3 minus day 0'")
  em <- emm_table_df(tr$emmeans, REF)
  ok(identical(names(unit_colnames(em))[2], "Day"), "days: marginal-means CSV column 'Day'")
  wr <- wald_reactable(wald_table_df(res$omnibus, tv, REF))
  ok(grepl("reference-day difference", strings_of(wr$x$tag$attribs$columnGroups)),
     "days: joint test column group 'adds the reference-day difference'")
  ok(grepl("post-reference day", omni_df_text(NULL)) && grepl("reference-day difference", joint_wald_note(res)),
     "days: joint test notes")
  ## chips, tooltips, alt text
  v <- verdict_info("Combination", "DiD only", "up", eff, "holm", REF)
  ok(grepl(" by day [0-9]+ \\(DiD model only\\)$", v$text) && grepl("reference day", v$tip),
     "days: verdict chip 'by day 6' and its tooltip")
  ok(grepl("day t versus this day", tu_sub(TIPS$ref_week)) && grepl("(and days)", tu_sub(TIPS$holm), fixed = TRUE) &&
       grepl("reference day", tu_sub(TIPS$ror)), "days: tooltips")
  alts <- vapply(ALT_TYPES, function(t) plot_alt_text(t, res, tv, "holm", arm = "Drug A"), character(1))
  ok(!any(grepl(WEEK_RE, alts)) && grepl("odds ratio per day", alts[["forest"]]) &&
       grepl("over days", alts[["fit_cont"]]) && grepl("by day", alts[["did_week"]]),
     "days: alt text of every plot says day, never week")
  # Static UI (About, sidebar section, Explore help) marks its unit words for
  # the browser to update (www/time_unit.js); no bare "week" is left there.
  ab <- gsub('<span class="tu-word" data-tu="[a-z_A-Z]+">[^<]*</span>', "", html(about_panel()))
  ok(grepl('data-tu="unit"', html(about_panel()), fixed = TRUE) && !grepl(WEEK_RE, ab),
     "About: every unit word is a tu_span")
})

## ---- generic time units --------------------------------------------------------------
with_time_unit("units", {
  ok(identical(plot_emm(tr)$labels$x, "Time") &&
       any(levels(forest_df(eff, "holm", 0)$panel) == "Continuous-time: OR per time unit") &&
       any(grepl("^Peak time [0-9]+$", summary_table(res, "holm")$pattern)),
     "generic: axis 'Time', 'OR per time unit', 'Peak time 9'")
})

## ---- exports: settings, Methods, LaTeX, reproduce.R ------------------------------------
settings <- list(source = "upload", data_file = "my.csv", cols = DEFAULT_COLS, structure = "nested",
                 treatment_ref = REF, ref_week = "0", trajectory_exclude = "Other",
                 trajectories = NULL, drop_patient = FALSE, family = "binomial", time_unit = "days")
sl <- settings_lines(settings, res, "holm")
ok(any(sl == "time unit: days (labels only; time is used as given, not rescaled)") &&
     any(sl == "reference day: 0") && any(sl == sprintf("reference arm: %s", REF)) &&
     !any(grepl(WEEK_RE, sl)), "settings.txt: time unit, 'reference day', no redundant arm label, no week")
mt <- methods_text(res, settings, "holm")
ok(grepl("observed at days 0, 3, 6 and 9", mt, fixed = TRUE) &&
     grepl("the reference day was day 0, with time centered at the reference day", mt, fixed = TRUE) &&
     !grepl(WEEK_RE, mt), "Methods paragraph: days throughout, never week")
mt_w <- methods_text(res, modifyList(settings, list(time_unit = "weeks")), "holm")
ok(grepl("observed at weeks 0, 3, 6 and 9", mt_w, fixed = TRUE) &&
     grepl("the reference week was week 0", mt_w, fixed = TRUE), "Methods paragraph: weeks for the weeks unit")
ok(identical(methods_text(res, settings[setdiff(names(settings), "time_unit")], "holm"), mt_w),
   "Methods paragraph: settings without a unit are in weeks")
lt <- with_time_unit("days", latex_tabular(summary_table(res, "holm")))
ok(grepl("slope odds ratio per day", lt, fixed = TRUE) && grepl("OR/d [95\\% CI]", lt, fixed = TRUE) &&
     !grepl(WEEK_RE, lt), "LaTeX table: per day, OR/d")
rs <- reproduce_script(settings, "holm")
ok(grepl("# Time unit: days. Labels only: time is used as given, so slopes are per day.", rs, fixed = TRUE) &&
     grepl("another reference arm or day", rs, fixed = TRUE) &&
     grepl("reference-day arm difference", rs, fixed = TRUE) &&
     grepl('eff$note <- gsub("{pt}", "day", eff$note, fixed = TRUE)', rs, fixed = TRUE),
   "reproduce.R: unit comment, reference-day comments, notes written in days")
zf <- tempfile(fileext = ".zip")
write_export_zip(res, settings, zf, "holm", figures = FALSE)
zd <- tempfile(); utils::unzip(zf, exdir = zd)
tx <- c(readLines(file.path(zd, "methods_text.txt")), readLines(file.path(zd, "settings.txt")),
        readLines(file.path(zd, "tables", "summary_table.tex")),
        readLines(file.path(zd, "tables", "summary_table.csv")))
ok(!any(grepl(WEEK_RE, tx)) && any(grepl("Peak day 9", tx, fixed = TRUE)),
   "ZIP export with the days unit: Methods, settings, LaTeX and summary CSV never say week")
## notes naming a cell take the unit where they are written out
e_note <- data.frame(note = c("Drug A at {pt} 9: all counts are 0", ""), stringsAsFactors = FALSE)
ok(identical(with_time_unit("days", export_names(e_note, res))$note[1], "Drug A at day 9: all counts are 0"),
   "export_names: note placeholders filled with the unit")

## ---- design checks ---------------------------------------------------------------------
dc <- with_time_unit("days", design_check(res$data, "nested"))
ok(any(grepl("(reference day 0)", dc$message, fixed = TRUE)) && !any(grepl(WEEK_RE, dc$message)),
   "design check: 'reference day 0'")

## ---- the app: unit chosen next to the time column, guessed, labels only ---------------
raw <- read_example_data()
up <- raw[raw$k %in% c("Cluster 1", "Cluster 3"),
          c("clone_id", "patient_alias", "treatment", "timepoint", "n", "n_tcells_tp", "k")]
up$timepoint <- up$timepoint * 7   # synthetic days 0, 21, 42, 63
names(up) <- c("clone", "patient", "arm", "day", "count", "total", "cluster")
tf <- tempfile(fileext = ".csv"); utils::write.csv(up, tf, row.names = FALSE)
app <- shiny::shinyAppDir("shiny_app")
shiny::testServer(app, {
  session$flushReact()
  ok(identical(data$time_unit(), "weeks"), "app: the bundled example is in weeks")
  n0 <- fit_count()
  session$setInputs(`data-source` = "upload", `data-file` = list(datapath = tf, name = "days.csv"))
  r <- analysis()
  ok(identical(data$time_unit(), "days") && identical(data$settings()$time_unit, "days"),
     "app: a 'day' column is guessed as days (and recorded in the settings)")
  ok(identical(time_unit_current(), "days"), "app: renders read the session's unit")
  ui <- output[["data-colmap_ui"]]$html
  ok(grepl('id="data-time_unit"', ui, fixed = TRUE) &&
       grepl('<option value="days" selected>Days</option>', ui, fixed = TRUE) &&
       regexpr('id="data-c_timepoint"', ui) < regexpr('id="data-time_unit"', ui) &&
       regexpr('id="data-time_unit"', ui) < regexpr('id="data-c_count"', ui),
     "app: Time unit select sits right after the timepoint mapping, preselected Days")
  ok(grepl(">day 0</option>", output[["data-ref_week_ui"]]$html, fixed = TRUE) &&
       grepl("day t versus this day", output[["data-ref_week_ui"]]$html, fixed = TRUE),
     "app: reference timepoint choices read 'day 0'")
  ok(grepl("Control, day 0", output[["fit-status"]]$html, fixed = TRUE), "app: sidebar status 'Control, day 0'")
  ok(grepl("odds ratio per day", output[["summary-caption"]]$html, fixed = TRUE) &&
       grepl("OR/d", output[["summary-caption"]]$html, fixed = TRUE), "app: Summary caption 'OR/d ... per day'")
  ok(grepl("Reference: Control, day 0", output[["figure3-caption"]]$html, fixed = TRUE),
     "app: Summary figure caption 'Reference: Control, day 0'")
  ok(grepl("OR/d", paste(output[["summary-table"]]), fixed = TRUE) &&
       grepl("Peak day 63", paste(output[["summary-table"]]), fixed = TRUE),
     "app: Summary table 'OR/d' and 'Peak day 63'")
  k_days <- fit$key(); n1 <- fit_count()
  ## the unit is a label: changing it never refits, never marks results stale
  session$setInputs(`data-time_unit` = "months")
  ok(identical(data$time_unit(), "months") && fit_count() == n1 && !isTRUE(fit$stale()) &&
       identical(fit$refit(), "") && !identical(fit$key(), k_days),
     "app: changing the unit relabels without a refit (cached plots re-keyed)")
  ok(grepl("odds ratio per month", output[["summary-caption"]]$html, fixed = TRUE) &&
       grepl("Peak month 63", paste(output[["summary-table"]]), fixed = TRUE),
     "app: labels follow the new unit ('per month', 'Peak month 63')")
  ## changing the time column re-guesses the unit
  session$setInputs(`data-c_timepoint` = "day")
  session$setInputs(`data-time_unit` = "weeks")
  ok(identical(data$time_unit(), "weeks") && grepl("Peak wk 63", paste(output[["summary-table"]]), fixed = TRUE),
     "app: weeks chosen by hand on day-coded data")
  ## back to the example: weeks
  session$setInputs(`data-source` = "example")
  invisible(analysis())
  ok(identical(data$time_unit(), "weeks") && grepl("per week", output[["summary-caption"]]$html, fixed = TRUE),
     "app: the bundled example is labelled in weeks again")
})
cat("ALL TIME UNIT CHECKS PASSED\n")
