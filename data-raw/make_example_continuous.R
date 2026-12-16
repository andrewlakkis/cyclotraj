#!/usr/bin/env Rscript
# =============================================================================
# Generate the synthetic continuous-outcome example bundled with cyclotraj.
#
# Everything here is SIMULATED; no real subject, model or sample identifiers are
# used. The data exercise the Gaussian path (family = "gaussian") on a design
# where every subject carries every arm, as in a xenograft study where each
# patient-derived model is implanted into treated and control animals.
#
# Design
#   * 16 subjects (subj_01 ... subj_16), each carrying all three arms
#     Control / Drug A / Drug B, with 3 units per arm: 144 units
#   * weekly measurements at weeks 0-4
#   * each subject belongs to cluster "G1" or "G2" (the trajectory analogue)
#   * 15% of units drop out after week 3 (MCAR): their week-4 row is missing
#
# Model on the log scale, Y = log(volume + 1):
#   Y = 5 + b0_subject + b0_unit
#       + (0.35 + b1_subject + b1_unit + effect_arm + g_subject * [Drug A]) * week
#       + e
#   effect_arm: Drug A -0.30 in G1 and -0.10 in G2; Drug B 0 (a true null)
#   SDs: subject intercept 0.4, subject slope 0.08, subject Drug A x week 0.10,
#        unit intercept 0.25, unit slope 0.05, residual 0.15
# volume = round(exp(Y) - 1, 1)
#
# Usage:  Rscript data-raw/make_example_continuous.R  (run from the repository root)
# Output: cyclotraj/inst/extdata/example_continuous.csv
# =============================================================================

set.seed(20261209, kind = "Mersenne-Twister",
         normal.kind = "Inversion", sample.kind = "Rejection")

N_SUBJ <- 16L
ARMS <- c("Control", "Drug A", "Drug B")
UNITS_PER_ARM <- 3L
WEEKS <- 0:4

INTERCEPT <- 5
SLOPE_CTRL <- 0.35
EFFECT_A <- c(G1 = -0.30, G2 = -0.10)
EFFECT_B <- 0
SD_SUBJ_INT <- 0.40
SD_SUBJ_SLOPE <- 0.08
SD_SUBJ_A_T <- 0.10
SD_UNIT_INT <- 0.25
SD_UNIT_SLOPE <- 0.05
SD_RESID <- 0.15
P_DROPOUT <- 0.15

## ---- subjects -------------------------------------------------------------
subjects <- data.frame(
  subject_id = sprintf("subj_%02d", seq_len(N_SUBJ)),
  cluster = rep(c("G1", "G2"), length.out = N_SUBJ),
  stringsAsFactors = FALSE
)
subjects$b0 <- stats::rnorm(N_SUBJ, 0, SD_SUBJ_INT)
subjects$b1 <- stats::rnorm(N_SUBJ, 0, SD_SUBJ_SLOPE)
subjects$g_a <- stats::rnorm(N_SUBJ, 0, SD_SUBJ_A_T)

## ---- units ----------------------------------------------------------------
units <- expand.grid(rep = seq_len(UNITS_PER_ARM), treatment = ARMS,
                     subject_id = subjects$subject_id,
                     stringsAsFactors = FALSE)
units <- units[, c("subject_id", "treatment", "rep")]
units$unit_id <- sprintf("unit_%03d", seq_len(nrow(units)))
units$u0 <- stats::rnorm(nrow(units), 0, SD_UNIT_INT)
units$u1 <- stats::rnorm(nrow(units), 0, SD_UNIT_SLOPE)
## exactly 15% of units (22 of 144), chosen completely at random
units$dropout <- seq_len(nrow(units)) %in%
  sample.int(nrow(units), round(P_DROPOUT * nrow(units)))
units <- merge(units, subjects, by = "subject_id", sort = FALSE)
units <- units[order(units$unit_id), ]

## ---- observations ---------------------------------------------------------
obs <- merge(units, data.frame(week = WEEKS), by = NULL)
obs <- obs[order(obs$unit_id, obs$week), ]
arm_effect <- ifelse(obs$treatment == "Drug A", EFFECT_A[obs$cluster],
              ifelse(obs$treatment == "Drug B", EFFECT_B, 0))
slope <- SLOPE_CTRL + obs$b1 + obs$u1 + arm_effect +
  ifelse(obs$treatment == "Drug A", obs$g_a, 0)
Y <- INTERCEPT + obs$b0 + obs$u0 + slope * obs$week +
  stats::rnorm(nrow(obs), 0, SD_RESID)
obs$volume <- round(exp(Y) - 1, 1)

## MCAR dropout after week 3
obs <- obs[!(obs$dropout & obs$week > 3), ]

out <- obs[, c("unit_id", "subject_id", "treatment", "week", "volume", "cluster")]
rownames(out) <- NULL

dest <- file.path("cyclotraj", "inst", "extdata", "example_continuous.csv")
utils::write.csv(out, dest, row.names = FALSE)
cat("wrote", dest, ":", nrow(out), "rows,", length(unique(out$unit_id)),
    "units,", sum(units$dropout), "units drop out after week 3\n")
