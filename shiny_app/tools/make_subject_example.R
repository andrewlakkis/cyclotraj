# Synthetic subject-level example (one series per subject, no unit level): a
# proportion of marker-positive cells tracked over time by treatment arm, as
# integer counts out of gated totals. SYNTHETIC: simulated from the model below,
# not derived from any real data. Arms carry generic story names (Control is
# the reference), the same as the package's main example.
# Gated totals are about 500 cells per sample: with about 2,000, lme4 flagged
# the continuous-time fit of most seeds ("very large eigenvalue"); at about 500
# every seed tried (15 of 15) fits both models cleanly.
# Run from the repository root:  Rscript shiny_app/tools/make_subject_example.R
set.seed(20261130, kind = "Mersenne-Twister",
         normal.kind = "Inversion", sample.kind = "Rejection")
arms <- c("Control", "Drug A", "Drug B", "Combination")
weeks <- c(0, 3, 6, 9, 12)
# Arm-specific log-odds change from week 0: a transient rise of increasing size
# from Control (the reference) to Combination.
bump <- list(Control       = c(0, 0.35, 0.20, 0.10, 0.05),
             `Drug A`      = c(0, 0.60, 0.30, 0.15, 0.05),
             `Drug B`      = c(0, 0.80, 0.45, 0.20, 0.10),
             Combination   = c(0, 1.20, 1.10, 0.60, 0.30))
rows <- list()
for (i in seq_along(arms)) for (s in 1:6) {
  a <- arms[i]
  id <- sprintf("subj_%02d", (i - 1) * 6 + s)
  u <- rnorm(1, 0, 0.35)                      # subject random intercept
  # attrition: some subjects stop contributing after a random week
  last <- if (runif(1) < 0.3) sample(weeks[3:4], 1) else 12
  for (j in seq_along(weeks)) {
    w <- weeks[j]
    if (w > last) next
    total <- as.integer(round(rnorm(1, 500, 60)))
    eta <- qlogis(0.12) + u + bump[[a]][j] + rnorm(1, 0, 0.05)
    rows[[length(rows) + 1]] <- data.frame(
      patient = id, treatment = a, week = w,
      marker_pos = rbinom(1, total, plogis(eta)), cells_total = total,
      stringsAsFactors = FALSE)
  }
}
d <- do.call(rbind, rows)
dir.create("shiny_app/data", showWarnings = FALSE)
utils::write.csv(d, "shiny_app/data/example_subject_level.csv", row.names = FALSE)
cat(sprintf("Wrote shiny_app/data/example_subject_level.csv: %d rows, %d subjects\n",
            nrow(d), length(unique(d$patient))))
