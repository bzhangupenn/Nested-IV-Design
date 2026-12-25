# Section 6: analysis of the matched PLCO sample.
# Usage (from the repository root): Rscript application/plco_analysis.R [data file]
#
# The matched data are not distributed. The file has one row per participant, with the
# four members of a stratum in consecutive rows, and columns
#   z            assigned IV level: a0, a1 (enrolled before 1997), b0, b1 (after 1997)
#   d            1 if the first scheduled flexible sigmoidoscopy was completed
#   colo_cancer  1 for confirmed colorectal cancer
source("R/inference.R")
args <- commandArgs(trailingOnly = TRUE)
dat <- read.csv(if (length(args)) args[1] else "application/dt_matched_ordered.csv")
stopifnot(nrow(dat) %% 4 == 0)
w <- stratum_differences(rep(seq_len(nrow(dat) / 4), each = 4), dat$z, dat$d, dat$colo_cancer)

show <- function(label, x) cat(sprintf("%-44s %6.2f%% (%.2f%% to %.2f%%)%s\n", label,
  100 * x$estimate, 100 * x$lower, 100 * x$upper,
  if (!is.null(x$type) && x$type != "bounded") paste0(" [", x$type, "]") else ""))
aco <- function(alpha) ratio_inference(w$Ya, w$Da, alpha)
sw <- function(alpha) ratio_inference(w$Yb - w$Ya, w$Db - w$Da, alpha)

cat("Matched strata:", nrow(w), "\n\n95% confidence intervals\n")
show("Proportion of always-compliers", rate_inference(w$Da))
show("Proportion of switchers", rate_inference(w$Db - w$Da))
show("ACO-SATE", aco(0.05))
show("SW-SATE", sw(0.05))
show("Effect ratio, stronger IV pair", ratio_inference(w$Yb, w$Db))

h <- homogeneity_test(w$Da, w$Ya, w$Db, w$Yb)
cat(sprintf("\nTest of ACO-SATE = SW-SATE (Theorem 2): statistic %.2f, p = %.3f\n", h$statistic, h$p.value))
cat(sprintf("Testable implication iota_b >= iota_a: one-sided p = %.3f\n",
            pnorm(mean(w$Db - w$Da) / sqrt(var(w$Db - w$Da) / nrow(w)))))

# Full matched cohort, if the effect among all other participants equals the SW-SATE:
# iota_a * kappa + (1 - iota_a) * lambda. Conservative 95% interval from simultaneous
# intervals for iota_a, kappa and lambda, each at level 1 - 0.05/3, with a common iota_a.
p <- rate_inference(w$Da, 0.05 / 3); k <- aco(0.05 / 3); l <- sw(0.05 / 3)
weights <- c(p$lower, p$upper)
show("\nFull matched cohort, extrapolated", list(
  estimate = p$estimate * aco(0.05)$estimate + (1 - p$estimate) * sw(0.05)$estimate,
  lower = min(weights * k$lower + (1 - weights) * l$lower),
  upper = max(weights * k$upper + (1 - weights) * l$upper)))
