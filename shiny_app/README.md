# cyclotraj explorer (Shiny app)

An interactive dashboard for the `cyclotraj` pipeline. It tests whether treatment arms
differ in the longitudinal dynamics of tracked units, using two mixed models per
cluster (a group of units that change in a similar way over time; without a cluster
column, all units are analyzed together): binomial generalized linear mixed models for counts out of sample
totals, or Gaussian linear mixed models for continuous measurements. T-cell clones
tracked during cancer immunotherapy are the motivating application; any long-format
table of counts out of sample totals, or of continuous measurements, over time fits
the same framework. The bundled example data are
**synthetic** (the package's `example_trajectories.csv`, arms with generic names `Control` (the reference), `Drug A`, `Drug B` and `Combination`, and clusters `Cluster 1` to `Cluster 6`).

## How to run

From the repository root:

```r
install.packages(c("shiny", "bslib", "ggplot2", "reactable", "fontawesome", "patchwork",
                   "cachem", "rlang", "data.table", "readxl", "writexl", "zip", "ragg",
                   "pkgload", "lme4", "emmeans", "car", "lmerTest"))
shiny::runApp("shiny_app")
```

The app uses an installed `cyclotraj` if there is one, and otherwise loads the package
source in `../cyclotraj` with `pkgload::load_all()`, so it runs from a fresh clone
without installing the package first. The app never modifies the package.

## Where the statistics come from

Every model is fitted by the package (`cyclotraj::analyze_trajectory()`, which calls
`fit_continuous()`, `fit_did()`, `joint_wald()`, `slope_contrasts()`,
`did_contrasts()`, `emm_means()` and `glmm_diagnostics()`), and the fitted curves come
from `cyclotraj::predict_with_ci()`. On top of those fits, `R/stats.R` computes a small
amount of inference of its own:

- **Effects versus the reference arm**: the treatment-by-time interaction coefficients
  with Wald z tests and unadjusted 95% intervals, read from the package fits.
- **Holm adjustment** of those effects within each model and cluster (3 slope terms
  and 9 difference-in-differences terms per cluster on the example).
- **A level-and-shape joint Wald test** (`joint_wald(include_baseline = TRUE)`, which
  also includes the reference-week arm difference; df 2 continuous, df 4
  difference-in-differences with 4 timepoints), alongside the package's default
  change-over-time test on the interaction terms (df 1 and 3).
- **Model-agreement tags** (both, slope only, DiD only) and the per-cluster summary
  table.

Those app-side functions are the ones the tests in `tests/` check, and `reproduce.R`
(see Export) inlines them so that an exported analysis can be rerun without the app.

## Tabs

In navigation order:

1. **Overview**: what the pipeline does, and no results (so no P values): one lead
   sentence, the pipeline schematic (`www/pipeline.svg`, built from
   `tools/pipeline_schematic.tex`) and one button chosen by state:
   **Explore the example** or **Explore results** once fitted (opens Explore), a
   "Fitting the example..." status while the example fits, or **Refit** when a fit
   failed. With "Upload file" selected and no file yet, Overview
   shows an empty-state card with the expected columns and a template download; after a
   settings change, a warning with a **Refit** button.
2. **Summary table**: a heatmap of the primary test (cluster by arm; each tile prints
   and marks one P value under the significance rule: the slope term for the
   continuous-time model, the smallest week term for difference-in-differences), with a model toggle (continuous-time or
   difference-in-differences) and PNG download; click a tile to open that cluster in
   Explore. Below it, one row per cluster (pattern, unit counts, and per arm the slope
   odds ratio with its interval, P value, agreement tag and the change-over-time omnibus
   P value); CSV, XLSX or LaTeX tabular, which also carry the level-and-shape omnibus P.
3. **Summary figure**: a two-row, publication-style figure rebuilt from the live fit: the
   observed series with the marginal means per arm and week on top, and each arm versus
   the reference (ratio of odds ratios over time, with significance and agreement tags)
   below. It has an arm subset, a log-scale switch and PNG (300 dpi) or PDF downloads.
4. **Explore a cluster**, with four sub-tabs:
   - *Fits*: both model fits (coloured by arm; solid line for continuous-time, dashed
     line with weekly points for difference-in-differences) and the marginal means,
     with a log-scale switch (on by default).
   - *Effects*: the arm-versus-reference forest (odds ratio per week and ratio of ORs
     per week), the ratio of ORs by week, and the two versus-reference tables.
   - *Tables*: a selector over the omnibus tests, slopes (all pairs), DiD (all pairs),
     marginal means and effects tables, each with a CSV download.
   - *Diagnostics*: convergence and random-effect sizes, warnings raised while fitting,
     and the design check for the cluster.
5. **Across clusters**: one arm's slope odds ratio per week versus the reference in
   every cluster, with agreement tags. Its caption reads the direction relative to the
   reference ("right of 1 = rises relative to Control over time; left = declines relative to it"),
   and the Explore result labels use the same words.
6. **Data**: the validation summary, design checks and the prepared data.
7. **Export**: a ZIP bundle, an XLSX workbook, `reproduce.R` and a methods paragraph.
8. **About**: the models, the inference and the limitations.

Each Explore sub-tab and the Summary figure have a collapsed "How to read this" card,
and info icons explain the main settings. The navigation bar holds the tabs on one row at
1200px and wider and collapses to a menu button below that. Every tab opens at its top (`www/nav_scroll.js`), also after a heatmap click or the Overview button. A dark-mode switch sits in the navigation bar:
plots and tables follow it, downloads are always light. Arms with recognised
checkpoint-blockade codes (`aCTLA-4`, `aPD1`, `aPD-1 (naive)`, `Combination`) get
readable labels and fixed Okabe-Ito colours, and so do the synthetic examples' generic arms
(`Control` grey, `Drug A` green, `Drug B` blue, `Combination` orange, as in the Overview
pipeline diagram); any other arm keeps its name and takes a colour from
`hcl.colors(n, "Dark 3")`, the same in every plot and table. In dark mode only, the reference grey #4D4D4D becomes #9A9A9A,
because #4D4D4D has a contrast of about 1.9:1 on the dark background.

## Data and settings

The sidebar is grouped into collapsible sections: **Data** (source, data structure and
outcome type for uploads, column mapping), **Clusters** (exclude labels, fit a subset),
**Transform** (shown for Gaussian outcomes only), **Reference arm and week** and
**Random effects**; only Data is open at first. The **Significance rule** sits below the
sections, then the status block and **Download all (ZIP)** (shown once a fit exists).
Clusters, Reference arm and week, and the column mapping are hidden until a file is
loaded. The **Refit** button is pinned at the top, under the sidebar title: every dataset fits automatically once it is ready (the example from the precomputed
cache when the settings match, otherwise live), and Refit applies later setting changes. A Refit press on "Upload file" with no file loaded
only shows a notice.

The input is one long-format table: one row per unit, subject and timepoint (for example
clone x patient x week). Fields, mapped in the sidebar after upload:

| Field | Meaning |
|---|---|
| Unit (e.g. clone) | the tracked unit; not needed for one series per subject |
| Subject (e.g. patient) | the individual |
| Group (e.g. treatment arm) | the groups compared |
| Timepoint | numeric time, for example weeks |
| Time unit | weeks, days, months or generic time units; guessed from the timepoint column's name (day or d gives days, week or wk weeks, month or mo months, anything else weeks). Labels only: time is never rescaled, so day-coded data give effects per day, and every axis, table, tooltip, alt text, export, Methods paragraph and reproduce.R comment uses the chosen unit. The bundled examples are in weeks |
| Count | cells of this unit in the sample (whole numbers) |
| Total (denominator) | all cells measured in that sample |
| Outcome (Gaussian only) | a continuous measurement, mapped in place of Count and Total |
| Cluster (optional) | a cluster label (column names recognized: k, trajectory, traj, cluster, and group when another column is the arm); models are fitted within each label. Without one, all units are analyzed together and the single group reads "All data" |

CSV, TSV/TXT and Excel files are accepted (up to 100 MB). Column names are
guessed (case insensitive, with synonyms) and the column-mapping panel opens after each
upload. The empty-state card has a **Download template CSV** button: rows from the
bundled synthetic example (nested data), or from the synthetic subject-level demo when
"One series per subject" is selected. A validation summary (rows, units, subjects,
timepoints, arms, clusters, rows dropped as excluded labels, and any warnings or
errors) appears on the Data tab.

**Reference arm and baseline.** The sidebar's Reference arm and week section sets the reference arm (every effect is
relative to it) and the reference week (the difference-in-differences model measures
change from that week; the slopes do not depend on it). The default reference arm is a
control arm when one is recognised by name (control, ctrl, placebo, vehicle, untreated;
`Control` on the example), else an anti-CTLA-4 arm when one is recognised by name,
otherwise the first arm in natural order. The default reference week is the first timepoint. A cluster
subset and excluded labels can also be chosen there.

## Two data structures

- **Units nested in subjects** (the default example: units within subjects): random
  intercepts for unit and subject. The sidebar sensitivity switch refits without the
  subject term.
- **One series per subject, without units** (for example a flow cytometry proportion by
  patient): there is no unit level, so a single subject random intercept is fitted. A
  synthetic demo is bundled (`data/example_subject_level.csv`, 24 subjects in 4 arms over
  weeks 0 to 12 with attrition, made by `tools/make_subject_example.R`). The app detects
  units nested one to one in subjects and offers to switch, and it warns when the counts
  look like percentages.

## Continuous outcomes (Gaussian)

For an uploaded file, the **Outcome type** switch chooses between counts out of a total
(binomial, the default) and a **continuous measurement (Gaussian)**. The Gaussian path
maps an outcome column in place of count and total, optionally an exact-time column
(used by the continuous-time model, while the DiD model keeps the binned timepoints),
and offers a transform (none, or log(y + offset) with a chosen offset) and three
uncorrelated random-effect options: a subject random slope, a unit random slope, and a
subject-level random treatment-by-time term. A synthetic continuous example is bundled
with the package (`read_example_data("continuous")`) and is offered as a data source.

Both models are then Gaussian linear mixed models fitted by REML; omnibus tests are joint
F tests and coefficient tests are t tests, all with Satterthwaite degrees of freedom.
Under the log transform, effects read as ratios of geometric means, and every label,
forest-plot reference line and axis follows the active scale (`cyclotraj::effect_label()`
and `cyclotraj::null_value()`; a log axis only for the ratio scales). The Summary figure
tab, the percentage guard and the frequency (%) previews apply to counts only and are
hidden for Gaussian fits.

## Significance rule

By default, effects versus the reference arm are flagged with Holm adjustment within each
model and cluster. The sidebar's Significance rule can switch to unadjusted (raw) P values; every plot,
tag, table and export follows the choice. Tables of all pairwise contrasts (slopes and
difference-in-differences) keep the Tukey adjustment from emmeans, and their headers say
so. Confidence intervals are unadjusted 95% Wald intervals.

## Joint Wald test

`cyclotraj::joint_wald()` tests each arm's treatment-by-time interaction terms by
default, so it asks whether an arm changes differently over time, with df 1
(continuous-time) and 3 (difference-in-differences) on the example. The app shows that
test as **Change over time only** (the Summary table's joint P column and Explore > Tables). **Level and
shape** (`joint_wald(include_baseline = TRUE)`, which also includes the reference-week
treatment difference; df 2 and 4) appears as a second column group in Explore > Tables
and in the downloaded tables. Captions and table headers use the same two labels.

## Session timeout

A session idle for **1 hour** (no mouse, keyboard, scroll or touch activity) is closed by
the browser (`www/idle.js`), which then shows a reload message, so a forgotten tab does
not keep a hosted instance busy. As a server-side backstop, the browser reports activity
at most every 2 minutes and the server closes any session that has reported nothing for
65 minutes (for example a frozen background tab whose timer never fires).

## Precomputed example cache

`data/example_fit.rds` holds the fit of the synthetic example so that the first load
runs no model fits. It is used only when its content key matches the live data key
(reference `Control`, reference week 0, subject random effect kept); any other setting fits
live. Regenerate it after changing `cyclotraj` or the statistics code:

```sh
Rscript shiny_app/tools/precompute_example.R
```

## Export and reproduce.R

The ZIP holds every table as CSV (stacked across clusters, in a `cluster` column), every figure as PNG and
PDF, `settings.txt`, `methods_text.txt` and `.tex`, and a self-contained `reproduce.R`.
`reproduce.R` records the settings used in the app (column mapping, structure, reference
arm and week, cluster subset, random effects, significance rule) and refits the
analysis from the data file:

```sh
CYCLOTRAJ_DATA=path/to/data.csv CYCLOTRAJ_PKG_PATH=cyclotraj Rscript reproduce.R
```

Downloads are disabled while a setting has changed and the models have not been refitted,
so an export always matches its settings.

## Tests

Run from the repository root:

```sh
Rscript shiny_app/tests/check_wp1.R   # statistics, robustness, cache, server outputs
Rscript shiny_app/tests/check_wp2.R   # Summary figure, summary, subject-level data, export, reproduce.R
Rscript shiny_app/tests/check_wp3.R   # dark mode, alt text, template, onboarding, heatmap click, Overview page
Rscript shiny_app/tests/check_wp4.R   # arm order, legends, chip contrast, wording, stale exports
Rscript shiny_app/tests/check_wp5.R   # Gaussian path: upload, fit, tables, plots, export
bash shiny_app/tests/boot_check.sh    # boots the app, checks HTTP 200, lang="en", tab order
```

The checks assert structure and internal consistency on the synthetic example (for
example, that the app's Holm values equal `p.adjust()` within each family, that the
interaction-only continuous test equals the slope coefficient's P value, and that the
group simulated with no treatment effect has no significant effect).

## Layout

- `app.R`: package loading, theme, navigation, session timeout and module wiring only.
- `R/constants.R` (labels, palette, dark-mode colours), `R/io.R` (upload, column
  guessing), `R/fitting.R` (design checks, safe fitting, preparation), `R/stats.R`
  (app-side inference: effects, Holm, level-and-shape Wald, agreement tags, summary),
  `R/plots.R` and `R/plots_fig3.R` (ggplot builders), `R/tables.R` (reactable builders),
  `R/export_utils.R` (ZIP, XLSX, LaTeX, methods text, `reproduce.R`), `R/alt_text.R`
  (plot descriptions for screen readers), `R/ui_helpers.R` (tooltips, notices, About),
  `R/mod_onboarding.R` (empty state, template, validation summary) and one `R/mod_*.R`
  per sidebar block or tab.
- `www/`: `app.css` (layout and accessibility rules), `idle.js` (session timeout),
  `export.js`, `loading.js` and `plot_size.js` (download, loading and plot-size helpers),
  `overview.js` (the Overview Fit/Refit buttons and focus after a fit),
  `pipeline.svg` (the Overview schematic), icons.
- `data/`: the precomputed example fit and the synthetic subject-level demo.
- `tools/`: scripts that regenerate those two files, and `pipeline_schematic.tex`, the
  source of `www/pipeline.svg` (build commands in its header).
- `tests/`: the checks above.

## Limitations

- Treatment is assigned per subject and there are few subjects per arm; the subject
  variance is often estimated at or near 0 (it is on every fit of the example), so Wald
  P values may be optimistic. No robust variance for within-subject correlation and no small-sample correction is applied.
- The level-and-shape comparison test includes the baseline difference (see above), so a
  baseline imbalance alone can make it significant.
- Clusters are formed by clustering the same data that are then tested, which can
  overstate arm differences.
- Fitted curves describe a typical unit (random effects at 0), not the average over units.
- Live fits of large uploads can take minutes; the Refit button reruns them after setting changes.
