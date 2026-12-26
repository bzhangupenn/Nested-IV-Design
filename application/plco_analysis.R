# Section 6: analysis of the matched PLCO sample.
# Usage (from the repository root): Rscript application/plco_analysis.R [data file]
#
# The matched data are not distributed. The file has one row per participant, with the
# four members of a stratum in consecutive rows, and columns
#   z            assigned IV level: a0, a1 (enrolled before 1997), b0, b1 (after 1997)
#   d            1 if the first scheduled flexible sigmoidoscopy was completed
#   colo_cancer  1 for confirmed colorectal cancer at any time during follow-up
#   colo_exitdays  days from randomization to diagnosis, or to exit if not diagnosed
#
# The primary outcome is colorectal cancer confirmed within 7 years of randomization, which
# everyone could be followed for. Horizons of 5 and 10 years and all follow-up are
# sensitivity analyses; participants who enrolled in 2000-2001 could not be followed for
# much more than 10 years. Participants who left without a diagnosis count as cancer-free.
source("R/inference.R")
args <- commandArgs(trailingOnly = TRUE)
dat <- read.csv(if (length(args)) args[1] else "application/dt_matched_ordered.csv")
stopifnot(nrow(dat) %% 4 == 0)
stratum <- rep(seq_len(nrow(dat) / 4), each = 4)
arms <- c("a0", "a1", "b0", "b1")

show <- function(label, x) cat(sprintf("%-34s %6.2f%% (%.2f%% to %.2f%%)%s\n", label,
  100 * x$estimate, 100 * x$lower, 100 * x$upper,
  if (!is.null(x$type) && x$type != "bounded") paste0(" [", x$type, "]") else ""))

analyse <- function(years) {
  case <- as.integer(dat$colo_cancer == 1 & dat$colo_exitdays <= 365.25 * years)
  w <- stratum_differences(stratum, dat$z, dat$d, case)
  aco <- function(alpha) ratio_inference(w$Ya, w$Da, alpha)
  sw <- function(alpha) ratio_inference(w$Yb - w$Ya, w$Db - w$Da, alpha)

  cat("Confirmed cases (a0, a1, b0, b1):       ", tapply(case, dat$z, sum)[arms], "\n")
  if (is.finite(years)) cat("Left earlier without a diagnosis (%):   ", sprintf("%.1f", 100 *
    tapply(dat$colo_cancer == 0 & dat$colo_exitdays < 365.25 * years, dat$z, mean)[arms]), "\n")
  show("Intention to treat, before 1997", rate_inference(w$Ya))
  show("Intention to treat, after 1997", rate_inference(w$Yb))
  show("ACO-SATE", aco(0.05))
  show("SW-SATE", sw(0.05))
  show("Effect ratio, stronger IV pair", ratio_inference(w$Yb, w$Db))
  h <- homogeneity_test(w$Da, w$Ya, w$Db, w$Yb)
  cat(sprintf("Test of ACO-SATE = SW-SATE: statistic %.2f, p = %.3f\n", h$statistic, h$p.value))

  # Full matched cohort, if the effect among all other participants equals the SW-SATE:
  # iota_a * kappa + (1 - iota_a) * lambda. Conservative 95% interval from simultaneous
  # intervals for iota_a, kappa and lambda, each at level 1 - 0.05/3, with a common iota_a.
  p <- rate_inference(w$Da, 0.05 / 3); k <- aco(0.05 / 3); l <- sw(0.05 / 3)
  weights <- c(p$lower, p$upper)
  cat("Simultaneous intervals:\n")
  show("  Proportion of always-compliers", p); show("  ACO-SATE", k); show("  SW-SATE", l)
  show("  Full matched cohort, extrapolated", list(
    estimate = p$estimate * k$estimate + (1 - p$estimate) * l$estimate,
    lower = min(weights * k$lower + (1 - weights) * l$lower),
    upper = max(weights * k$upper + (1 - weights) * l$upper)))
}

w <- stratum_differences(stratum, dat$z, dat$d, dat$colo_cancer)
cat("Matched strata:", nrow(w), "\n")
show("Proportion of always-compliers", rate_inference(w$Da))
show("Proportion of switchers", rate_inference(w$Db - w$Da))
cat(sprintf("Testable implication iota_b >= iota_a: one-sided p = %.3f\n",
            pnorm(mean(w$Db - w$Da) / sqrt(var(w$Db - w$Da) / nrow(w)))))

cat("\n== Primary: cancer within 7 years\n"); analyse(7)
cat("\n== Sensitivity: cancer within 5 years\n"); analyse(5)
cat("\n== Sensitivity: cancer within 10 years\n"); analyse(10)
cat("\n== Sensitivity: all follow-up\n"); analyse(Inf)
