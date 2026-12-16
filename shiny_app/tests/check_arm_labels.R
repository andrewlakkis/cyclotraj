# Arm label checks: uploaded arm names are never rewritten (locked decision 6).
# The ARM_MAP display-name lookup applies only to the arms of the bundled
# example data; arm colours and the display order are unchanged. Uses only
# SYNTHETIC data. Run from the repository root:
#   Rscript shiny_app/tests/check_arm_labels.R
# Exits non-zero on the first failed assertion.
suppressMessages(pkgload::load_all("cyclotraj", quiet = TRUE))
for (f in sort(list.files("shiny_app/R", pattern = "[.]R$", full.names = TRUE))) source(f)
ok <- function(cond, msg) {
  if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(status = 1) }
  cat("ok:", msg, "\n")
}

## ---- 1. recognised checkpoint codes are shown exactly as uploaded ---------------
icb <- c("aCTLA-4", "aPD1", "aPD-1 (naive)", "aPD-1 naive")
ok(identical(arm_label(icb), icb), "checkpoint codes keep their uploaded names")
ok(identical(arm_label(icb, "aPD1"),
             c("aCTLA-4", "aPD1 (reference)", "aPD-1 (naive)", "aPD-1 naive")),
   "only ' (reference)' is appended to the reference arm")
odd <- c("aPD1+aCTLA4", "anti-PD-1", "Arm 2", "drug a", "Placebo ", "")
ok(identical(arm_label(odd), odd), "arbitrary uploaded names are unchanged")
ok(identical(unname(arm_choices(icb, "aCTLA-4")),
             c("aCTLA-4", "aPD1", "aPD-1 (naive)", "aPD-1 naive")),
   "selector values are raw codes")
ok(identical(names(arm_choices(icb, "aCTLA-4")),
             c("aCTLA-4 (reference)", "aPD1", "aPD-1 (naive)", "aPD-1 naive")),
   "selector labels are the uploaded names")
ok(!any(grepl("anti-|prior ipi", arm_label(c(icb, odd[-2])))),
   "no clinical-history label is attached to any uploaded arm")

## ---- 2. the lookup is limited to the bundled example arms -------------------------
ex_arms <- unique(c(
  as.character(cyclotraj::read_example_data()$treatment),
  as.character(cyclotraj::read_example_data("continuous")$treatment),
  as.character(utils::read.csv("shiny_app/data/example_subject_level.csv")$treatment),
  levels(load_example_fit("shiny_app/data/example_fit.rds")$analysis$data$treatment)))
ok(setequal(ex_arms, EXAMPLE_ARM_CODES), "EXAMPLE_ARM_CODES are the bundled example arms")
ok(identical(ARM_MAP$code[ARM_MAP$example], intersect(ARM_MAP$code, EXAMPLE_ARM_CODES)),
   "ARM_MAP$example flags exactly the example arms")
ok(identical(arm_label(ex_arms), ARM_MAP$label[match(ex_arms, ARM_MAP$code)]),
   "example arms take their ARM_MAP display names")
# An example display name that differs from its code would also rename an
# uploaded arm of the same name; keep them identical (or gate on the data source).
ok(all(ARM_MAP$label[ARM_MAP$example] == ARM_MAP$code[ARM_MAP$example]),
   "example display names equal their codes, so no uploaded name can be renamed")

## ---- 3. colours and display order are unchanged -------------------------------------
pal <- arm_palette(c("aCTLA-4", "Combination", "aPD1", "aPD-1 (naive)"))
ok(identical(unname(pal), c("#4D4D4D", "#D95F02", "#0072B2", "#009E73")),
   "checkpoint codes keep their ARM_MAP colours")
ok(identical(arm_display_order(c("aPD-1 (naive)", "aPD1", "Combination", "aCTLA-4"), "aCTLA-4"),
             c("aCTLA-4", "Combination", "aPD1", "aPD-1 (naive)")),
   "checkpoint codes keep their fixed display order")

## ---- 4. the immunologist's upload: every displayed arm is the raw arm -------------
set.seed(1)
d <- expand.grid(clone = sprintf("C%02d", 1:6), patient = sprintf("P%02d", 1:6),
                 day = c(0, 21, 42), stringsAsFactors = FALSE)
d$clone <- paste(d$clone, d$patient)
d$arm <- ifelse(d$patient %in% sprintf("P%02d", 1:3), "aPD1", "aPD1+aCTLA4")
d$total <- 1000L; d$cells <- stats::rpois(nrow(d), 20)
prep <- cyclotraj::prepare_clone_data(d, clone = "clone", patient = "patient",
  treatment = "arm", timepoint = "day", count = "cells", total = "total",
  treatment_ref = "aPD1")
ref <- levels(prep$treatment)[1]
shown <- arm_label(levels(prep$treatment), ref)
ok(identical(shown, c("aPD1 (reference)", "aPD1+aCTLA4")),
   "uploaded aPD1 arm is displayed as aPD1 (reference)")
