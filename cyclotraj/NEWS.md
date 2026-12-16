# cyclotraj (development version)

## Example data

* The synthetic example's arms are renamed from `arm_A` to `arm_D` to generic
  story names: `Control` (the reference), `Drug A`, `Drug B` and
  `Combination`. Only the labels change; every count is identical. Code that
  passed `treatment_ref = "arm_A"` should pass `treatment_ref = "Control"`.
* The continuous example's arms are renamed from `ctrl`, `drug_A` and
  `drug_B` to `Control` (the reference), `Drug A` and `Drug B`, matching the
  count example. Only the labels change; every value is identical. Code that
  passed `treatment_ref = "ctrl"` should pass `treatment_ref = "Control"`.
* The count example's group labels are renamed from `Traj 1` to `Traj 6` to
  `Cluster 1` to `Cluster 6`. Only the labels change; every count is
  identical. Code that selected `res$trajectories[["Traj 3"]]` should select
  `res$trajectories[["Cluster 3"]]`. Function names and arguments are
  unchanged.

## Shiny app

* The app calls a group of units that change in a similar way a "cluster"
  instead of a "trajectory" (tabs "Explore a cluster" and "Across clusters");
  without a cluster column the single group reads "All units". Result labels
  describe direction relative to the reference ("rises relative to Control",
  "declines relative to Control") instead of "gains on" and "falls behind".
* The sidebar is grouped into collapsible Data, Transform, References, Random
  effects and Inference sections, with the Fit models button pinned at the
  top (hidden for the default example source, which fits automatically).
* Overview: a one-line data summary replaces the four value boxes; before a
  fit, a "Models not fitted yet" card offers its own Fit button, and a
  warning with a Refit button appears when settings change after a fit. The
  heatmap sits beside the reading note only at 1400px and wider.
* The omnibus tests are labelled "Change over time only" (the default, the
  `joint_wald()` interaction test) and "Level and shape" (adds the
  reference-week difference); degrees of freedom in notes and captions are
  read from the fitted tests.
* The navbar stays on one row at 1200px and wider and collapses to a menu
  below that; the Penn Medicine logo sits beside the app name.
* Pressing Fit models on "Upload file" with no file no longer starts a fit
  later when another source is chosen.
* Decorative icons are hidden from screen readers.

# cyclotraj 0.3.0

## New features

* Continuous outcomes (for example tumor volumes) are now supported through a
  Gaussian linear mixed model path. `prepare_clone_data(family = "gaussian")`
  takes an `outcome` column, an optional `log(y + offset)` transform
  (`transform`, `offset`), an optional exact-time column (`time_exact`) and
  extra columns to carry through (`keep`). The family is set once at data
  preparation and read by every downstream function.
* `fit_continuous()` and `fit_did()` gain random-effects options:
  `re_unit` and `re_subject` (`"intercept"` or `"slope"`), `random_trt_time`
  (a subject-level random treatment-by-time effect) and `random` (a custom
  random-effects override). `analyze_trajectory()` and `run_clone_analysis()`
  pass these through, and `re_did` overrides them for the
  difference-in-differences model only. Gaussian models are fitted by REML
  with 'lmerTest'.
* For Gaussian models the joint tests are F tests with Satterthwaite
  denominator degrees of freedom. The binomial Wald chi-square tests are
  unchanged.
* Effects are reported as odds ratios (binomial), ratios of geometric means
  (Gaussian, log transform) or differences (Gaussian, no transform). New
  exported helpers: `coef_table()`, `effect_scale()`, `effect_label()` and
  `null_value()`.
* Subsetting a prepared data set with `[` now keeps its family, transform and
  outcome attributes.
* New synthetic continuous example, `inst/extdata/example_continuous.csv`,
  with a seeded generator in `data-raw/make_example_continuous.R`;
  `read_example_data(type = "continuous")` loads it.
* 'lmerTest' and 'pbkrtest' added to Suggests.

## Shiny app

* The explorer app offers a choice of outcome type, and its labels, exports
  and alt text follow the outcome family.

## Testing

* New Gaussian test file; binomial outputs are unchanged. The CI workflow also
  checks the continuous example data.

# cyclotraj 0.2.0

## Breaking changes

* `joint_wald()` now tests the treatment-by-time interaction terms only by
  default. Each arm's reference-week main effect is excluded, so a baseline
  imbalance alone can no longer make the omnibus test significant (1 degree of
  freedom for the continuous-time model, 3 for the difference-in-differences
  model with four timepoints). The new argument `include_baseline = TRUE`
  restores the previous level-and-shape test (2 and 4 degrees of freedom).

## Shiny app

* The explorer app shows the package test by default and offers the
  `include_baseline = TRUE` version as its comparison toggle, replacing its
  own interaction-only helper. Labels, About text, exports and the generated
  `reproduce.R` script were updated to match.
* The app was replaced by a modular explorer with bundled synthetic example
  data, a precomputed example fit and app checks on the synthetic example.
* The "Figure 3" tab was renamed "Summary figure".
* The app no longer accepts `.rds` uploads.

## Documentation

* README and vignette updated for the new `joint_wald()` default.

# cyclotraj 0.1.0

* First public version: binomial generalized linear mixed models (logit link)
  for longitudinal count trajectories, in a continuous-time (linear-slope)
  parameterization and a difference-in-differences (categorical-time)
  parameterization, with random intercepts for unit and subject.
* Exported functions: `prepare_clone_data()`, `fit_continuous()`,
  `fit_did()`, `joint_wald()`, `slope_contrasts()`, `did_contrasts()`,
  `emm_means()`, `predict_with_ci()`, `plot_trajectory()`,
  `analyze_trajectory()`, `run_clone_analysis()`, `results_table()`,
  `glmm_diagnostics()` and `read_example_data()`.
* Synthetic example data (`inst/extdata/example_trajectories.csv`) with its
  generator, a vignette, testthat tests, a Shiny dashboard and an
  R CMD check workflow.
* The synthetic example now allocates units per arm (at least six per arm),
  which removes separation warnings from the difference-in-differences model
  on the README example.
* `glmm_diagnostics()` no longer reports a singular (boundary) fit as
  non-converged; singularity is reported in its own column.
