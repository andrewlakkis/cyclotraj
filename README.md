# cyclotraj

[![R-CMD-check](https://github.com/andrewlakkis/cyclotraj/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/andrewlakkis/cyclotraj/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Mixed models for treatment effects on nested longitudinal data.**

`cyclotraj` is an R package for a specific, recurring inference problem: you have
many *units* tracked repeatedly over time, nested inside *subjects*, where each
subject is assigned to one *treatment group*, and each observation is a **count
out of a sample-specific total** or a **continuous measurement** (see
[Continuous outcomes](#continuous-outcomes-gaussian-path) below). You want to test whether the treatment groups
differ in how the units change over time.

The motivating application is immune monitoring during cancer therapy, where
the units are T-cell clones tracked in a patient's blood. Nothing in the method
is specific to that domain: the same structure arises in flow-cytometry subset
frequencies, microbiome abundances, and any repeated "successes out of trials"
measurement compared across arms, and, for continuous outcomes, in tumor volumes
or cytokine levels tracked over time. The API keeps the vocabulary of the
motivating application, so throughout it a `clone` is the unit and a `patient`
is the subject it sits in.

---

## The statistical problem

For count outcomes, suppose unit *i*, in subject *m*, at timepoint *j*, yields a count
$Y_{ijm}$ out of a total $N_{jm}$. Three features of this data break the
obvious analyses:

1. **The denominator varies.** Sample totals in the bundled example span a
   23-fold range (145 to 3,387). Comparing raw proportions treats a 1/145
   observation and a 24/3387 observation as equally precise. They are not.
2. **Observations are not independent.** Repeated measurements on the same unit
   are correlated, and units within a subject are correlated. Treatment is
   assigned at the *subject* level, so the effective sample size for a treatment
   effect is the number of subjects, not the number of rows.
3. **The outcome is a bounded, sparse count.** 23% of observations in the
   example are exactly zero. Log-ratio or fold-change transforms require ad hoc
   offsets; a *t*-test assumes a scale the data do not live on.

The conventional workaround is a marginal rank test (Wilcoxon) on per-unit
frequencies, one timepoint at a time. That discards the count structure, the
nesting, and the information shared across timepoints, and it gives you a
*P*-value without an effect size.

## The modeling approach

For count outcomes, `cyclotraj` fits a binomial generalized linear mixed model
with a logit link (continuous outcomes use the Gaussian path described below):

$$Y_{ijm}\sim\mathrm{Binomial}(N_{jm},\,p_{ijm}),\qquad
\mathrm{logit}(p_{ijm}) = x_{ijm}^{\top}\beta + u_i + v_m,$$

with random intercepts $u_i\sim N(0,\sigma_u^2)$ for unit and
$v_m\sim N(0,\sigma_v^2)$ for subject. The binomial likelihood weights each
observation by its own denominator, the logit keeps fitted values in $(0,1)$ and
handles zeros without transformation, and the random intercepts absorb the
nesting (the unit intercept also soaks up extra-binomial dispersion, so no
separate quasi-binomial scale parameter is needed).

The design matrix $x_{ijm}$ is built two ways, and **both are fit and read
together**:

| | Time encoding | Treatment effect parameter | Answers |
|---|---|---|---|
| **Continuous** | numeric | $\beta_{3k}$, a `treatment:time` interaction | Does arm *k* change at a different *rate* than the reference? |
| **Difference-in-differences** | factor, baseline = reference | $\beta_{3kt}$, one per post-baseline timepoint | Does arm *k*'s change *from baseline to time t* exceed the reference's? |

The continuous model spends a single degree of freedom on the treatment-by-time
interaction, which gives it power against sustained monotone trends but averages
non-monotone shapes away. The DiD model makes no linearity assumption and
localizes effects in time, at the cost of more parameters. Agreement between
the two corroborates a monotone trend; disagreement is itself the finding, and
localizes a non-linear one.

Inference, per group:

- **`joint_wald()`**: a multi-degree-of-freedom omnibus Wald test of all of an
  arm's treatment-by-time interaction terms at once (via
  `car::linearHypothesis`), as a screen before looking at individual
  coefficients. That is 1 df under the continuous encoding and 3 df under the
  difference-in-differences encoding here. The baseline offset is excluded by
  default; `include_baseline = TRUE` adds it (2 and 4 df), which tests level and
  shape together.
- **`slope_contrasts()`**: pairwise comparisons of arms' slopes
  (`emmeans::emtrends`), Tukey-adjusted.
- **`did_contrasts()`**: a contrast of contrasts: the difference between two
  arms in their baseline-to-*t* change, Tukey-adjusted.
- Every contrast carries an **effect size**, not just a *P*-value. Estimates are
  on the log-odds scale, so `exp(estimate)` is an odds ratio for the slope
  contrasts and a ratio of odds ratios for the DiD contrasts.
  `emm_means()` returns marginal proportions with 95% confidence limits and
  `predict_with_ci()` returns fitted curves with 95% bands.
- **`glmm_diagnostics()`**: per-fit convergence, singularity, and variance
  components, because with few subjects per arm the subject-level variance is
  often estimated at or near zero and you need to know that.

## Install

```r
# install.packages("remotes")
remotes::install_github("andrewlakkis/cyclotraj", subdir = "cyclotraj")
```

Requires R >= 4.1. Imports `lme4`, `emmeans`, `car`, `ggplot2`. The Gaussian
(continuous-outcome) path also needs `lmerTest` (Suggests).

## Runnable example

```r
library(cyclotraj)

raw <- read_example_data()        # bundled synthetic example, 500 units x 4 timepoints
res <- run_clone_analysis(raw, treatment_ref = "Control")

results_table(res)                # one row per group x arm x model: df, chisq, P
tr <- res$trajectories[["Cluster 3"]]
tr$joint_wald                     # omnibus test, both parameterizations
tr$slopes                         # Tukey-adjusted pairwise slope contrasts
```

The example is simulated so the two time encodings disagree somewhere, because
that disagreement is the point. In group `Cluster 3`, `Combination` is given a transient
one-timepoint spike at week 3. The difference-in-differences model, which
estimates each timepoint separately, localizes it decisively. The continuous-time
model has to express the same effect as a slope, which averages a one-timepoint
spike over the whole follow-up, so it registers the effect far more weakly on the
same data:

```
Cluster 3   continuous   Combination   chisq = 12.0    P = 0.0025
Cluster 3   did          Combination   chisq = 62.9    P = 7.3e-13
```

Group `Cluster 2` is simulated with no treatment effect at all, and nothing in it
reaches significance in either model, which is the behaviour you want to be able
to confirm on data where you know the truth.

Lower-level control, one group at a time:

```r
d  <- prepare_clone_data(raw, treatment_ref = "Control")   # validate + standardize
d1 <- d[d$trajectory == "Cluster 1", ]

m_cont <- fit_continuous(d1)
m_did  <- fit_did(d1)

joint_wald(m_cont)                                       # all non-reference arms
slope_contrasts(m_cont)
did_contrasts(m_did, alpha = 0.05)                       # only the ones that survive
glmm_diagnostics(m_cont)
```

`prepare_clone_data()` is the generic entry point. It takes one column-name
argument per field (`clone=`, `patient=`, `treatment=`, `timepoint=`, `count=`,
`total=`, `trajectory=`), so a dataset with entirely different column names maps
in without renaming anything upstream. It validates the schema and fails loudly
on the mistakes that otherwise surface as a confusing `glmer` error or, worse,
as rows silently dropped from the analysis set: non-numeric time, a missing
identifier or treatment label, missing or non-numeric counts, negative counts,
`count > total`, and a `total` of zero.

## Continuous outcomes (Gaussian path)

The same two-model design works for a continuous measurement such as a tumor
volume or a cytokine level. Set `family = "gaussian"` once, in
`prepare_clone_data()`; every downstream function reads it from the data or the
model. Both time encodings are then fitted as linear mixed models (REML, via
`lmerTest`, which is in Suggests), the joint test becomes an F test with
Satterthwaite denominator degrees of freedom, and the contrasts use Satterthwaite
t tests. With `transform = "log"` the outcome is modeled as `log(y + offset)`, so
effects exponentiate to ratios of geometric means (see `effect_scale()` and
`effect_label()`).

```r
raw <- read_example_data("continuous")   # synthetic: 144 units in 16 subjects, weeks 0-4
res <- run_clone_analysis(
  raw, clone = "unit_id", patient = "subject_id", timepoint = "week",
  trajectory = "cluster", treatment_ref = "Control",
  family = "gaussian", outcome = "volume", transform = "log",
  re_unit = "slope", re_subject = "slope", random_trt_time = TRUE)

results_table(res)        # trajectory, model, treatment, df, den_df, F, p_value
tr <- res$trajectories[["G1"]]
tr$slopes                 # slope contrasts, plus ratio / ratio.LCL / ratio.UCL
coef_table(tr$did)        # each arm-by-week effect vs the reference, as ratios
```

Richer random-effects structures are available, always as uncorrelated terms:
`re_unit = "slope"` and `re_subject = "slope"` add random slopes on time, and
`random_trt_time = TRUE` adds a subject-level random treatment-by-time effect
(one term per non-reference arm, or per arm and week in the DiD model), which
matters when every subject carries every arm. A custom string can be passed
with `random = "..."`; extra columns it needs are carried through with
`prepare_clone_data(keep = ...)`. If exact observation times differ from the
nominal weeks, `time_exact = "day_over_7"` feeds them to the continuous model
while the DiD model keeps the binned weeks. Unbalanced panels and dropout are
fine; rows with a missing outcome must be dropped first. The binomial defaults
are unchanged: the default random-effects string is still
`(1 | clone_id) + (1 | patient_id)`.

In the synthetic example, `Drug A` lowers the weekly log-scale growth by 0.30 in
cluster `G1` and `Drug B` has no effect; the continuous-model joint F test gives
P = 1.0e-4 for `Drug A` and P = 0.54 for `Drug B` in `G1`.

## Shiny app

`shiny_app/` is a `bslib` dashboard for running and reading the pipeline without
writing R, on the bundled synthetic example or on an uploaded table:

```r
install.packages(c("shiny", "bslib", "ggplot2", "reactable", "fontawesome", "patchwork",
                   "cachem", "rlang", "data.table", "readxl", "writexl", "zip", "ragg",
                   "pkgload", "lme4", "emmeans", "car", "lmerTest"))
shiny::runApp("shiny_app")      # from the repository root
```

If `cyclotraj` is not installed, the app loads the package source in `../cyclotraj`
with `pkgload::load_all()`, so it runs from a fresh clone. The synthetic example's fit is
precomputed (`shiny_app/data/example_fit.rds`), so the first load runs no model fits.

![Overview tab: the pipeline schematic with three steps and an Explore button, beside the sectioned settings sidebar](docs/img/app-overview.png)

The Overview shows what the pipeline does, not its results: one sentence, the pipeline
schematic (input, two models, tests against the reference, report), three steps and a
single button that opens the results (or fits the models first).

![Summary figure: marginal means per arm over time above each arm's ratio of odds ratios versus the reference](docs/img/app-summary-figure.png)

The Summary figure is a two-row, publication-style summary of the whole fit: observed
series and marginal means per arm on top, and below them each arm versus the reference
over time (continuous-time line and difference-in-differences points), with
significance and model-agreement tags.

![Explore tab: both model fits with confidence bands](docs/img/app-explore.png)

Tabs, in order: **Overview**; **Summary figure** (PNG/PDF download); **Explore a
trajectory** (both model fits with 95% bands, the arm-versus-reference forest, every
results table with CSV download, and diagnostics); **Across trajectories** (one arm's
slope effect in every group); **Summary table** (a heatmap of omnibus Wald tests, one
arm against the reference per cell, with a continuous-time or difference-in-differences
toggle, where clicking a cell opens that group in Explore; then one row per group, as
CSV, XLSX or a LaTeX tabular); **Data** (validation summary, design checks, prepared rows); **Export**
(a ZIP of all tables and figures, an XLSX workbook, a methods paragraph and a
self-contained `reproduce.R` that refits the analysis from the data file with the
app's settings); and **About**.

The sidebar is grouped into collapsible **Data**, **Transform**, **References**,
**Random effects** and **Inference** sections, with the **Fit models** button pinned at
its top (the default example source fits automatically, so the button is hidden for it; the
Overview also offers a Fit button before the first fit and a Refit button when settings
change). It takes a file upload (CSV, TSV or Excel) with interactive column
mapping, and handles two data structures: units nested in subjects (as in the example),
or **one series per subject without units** (for example a flow cytometry proportion
by patient), where a single subject random intercept is fitted; a synthetic
subject-level demo is bundled. The sidebar also sets the **reference arm** and the
**reference week** (the difference-in-differences baseline), an optional trajectory
subset, a sensitivity switch that drops the subject random effect, and the
**significance rule**: Holm adjustment within each model and trajectory (default) or
unadjusted P values. A session idle for **1 hour** is closed by the browser, with a
server-side backstop that closes sessions silent for 65 minutes. A dark-mode switch sits
in the navigation bar.

The sidebar's **Outcome type** switch also accepts a continuous measurement, fitted with
the package's Gaussian path (REML, Satterthwaite F and t tests, optional log transform and
random slopes); a synthetic continuous example is offered as a data source, and labels
switch to the active effect scale.

The models, joint Wald tests, contrasts, marginal means and fitted curves all come from
the package. The app adds a thin inference layer on top of those fits, in
`shiny_app/R/stats.R`: the effects versus the reference arm with **Holm adjustment**
within each model and trajectory, a **level-and-shape joint Wald test**
(`joint_wald(include_baseline = TRUE)`, df 2 and 4) shown beside the package's default
change-over-time test (df 1 and 3), and the **model-agreement tags** (both, slope only, DiD
only). The app's own checks in `shiny_app/tests/` cover that layer, and `reproduce.R`
inlines it. See `shiny_app/README.md` for a tab-by-tab description.

## Tests and checks

```sh
R CMD build cyclotraj && R CMD check cyclotraj_*.tar.gz
Rscript -e 'devtools::test("cyclotraj")'
```

Current status on R 4.5.0: **177 expectations in 36 `test_that` blocks, all
passing** (including 119 for the Gaussian path in `test-gaussian.R`), and
`R CMD check --as-cran` reports **0 errors, 0 warnings, 1 NOTE**. The NOTE is the CRAN incoming-feasibility check flagging a new
submission and a `URL:` field that does not resolve until this repository is
public.

`testthat` (edition 3) covers, for `prepare_clone_data()`, the standardized
output schema, which levels become the treatment and baseline references, and
the errors raised by a missing required column, a count exceeding its total and
an unknown `treatment_ref`, plus a custom column mapping on a data frame with
unrelated column names. The model tests go past "the code runs". Because the
example data are simulated from known parameters, they assert *recovery*: that
`slope_contrasts()` returns the simulated slope gap of 0.145 logits per week in
`Cluster 1` while leaving a planted 0.015 gap non-significant, and that the DiD
coefficients in `Cluster 4` put the step at the weeks it was simulated at (0 at
week 3, then 0.80 and 0.95) rather than spreading it. They also assert
*calibration*: in `Cluster 2`, the group generated with no treatment effect at all,
every omnibus test and every difference-in-differences contrast is
non-significant. The joint Wald degrees of freedom (1 continuous and 3 DiD by default, 2 and 4
with `include_baseline = TRUE`), the Gaussian joint *F*-test degrees of freedom
(1 continuous and 4 DiD, in `test-gaussian.R`), the
variance-component ordering, and the shape and column names of the returned
tables are pinned down too.

## Repository layout

```
cyclotraj/            the R package
  R/                  prep, fit, inference, plots, pipeline
  man/                19 roxygen-generated help pages
  tests/testthat/     schema tests + model-recovery tests
  vignettes/          worked end-to-end example
  inst/extdata/       the synthetic example datasets (counts; continuous)
data-raw/             make_example_data.R and make_example_continuous.R -- the
                      seeded generators for the two synthetic datasets
shiny_app/            bslib dashboard
  app.R               package loading, theme, navigation, module wiring
  R/                  modules (mod_*.R), app-side stats, plots, tables, export
  www/                CSS and small JS helpers (idle timeout, plot sizing)
  data/               precomputed fit of the synthetic example + synthetic subject-level demo
  tools/              scripts that regenerate data/
  tests/              app checks (Rscript) and a boot check
.github/workflows/    R CMD check on push and pull request
```

Eighteen exported functions. `prepare_clone_data()` and `run_clone_analysis()`
are the entry points; everything else is callable on its own so the pieces can
be used without the wrapper.

## Example data

The bundled dataset is **synthetic**, generated by `data-raw/make_example_data.R`
under a fixed seed. It is simulated from the same binomial GLMM the package
fits, with parameters chosen to reproduce the structural features that make the
problem hard rather than to look tidy:

| | |
|---|---|
| 500 units, 4 timepoints | 2,000 rows, balanced panel |
| 18 subjects, 4 arms | `Control` (reference), `Drug A`, `Drug B`, `Combination`; deliberately unbalanced: 4 / 4 / 7 / 3 |
| sample totals 145 to 3,387 | 23-fold spread, unrelated to arm |
| 23% of counts exactly zero | median count 2, median frequency 0.29% |
| unit variance >> subject variance | some fits are singular, by design |

Because treatment is assigned at the subject level and there are 3 to 7 subjects
per arm, the subject-level variance is often estimated at or near zero: it is
numerically zero in 8 of the 12 fits the pipeline produces on this data, and 9
of the 12 are flagged singular. That is a real property of this design, not a simulation
artifact, and it is why `glmm_diagnostics()` exists and why the vignette reads
the two models together instead of trusting one.

A second synthetic dataset, `read_example_data("continuous")`, exercises the
Gaussian path. It is generated by `data-raw/make_example_continuous.R` (seed
20261209): 16 subjects each carrying all three arms (`Control`, `Drug A`,
`Drug B`) with 3 units per arm, weekly measurements at weeks 0-4, exactly 15% of
units dropping out after week 3, and a log-scale model with subject and unit
random intercepts and slopes, a subject-level random `Drug A`-by-time effect,
and a true null arm (`Drug B`).

No real subject data is distributed with this package.

## License

MIT. See `LICENSE`.
