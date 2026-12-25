# Runs the trial analysis on synthetic data with the uptake and case counts of Table 5.
# Which members of a stratum are screened or have cancer is random, so point estimates are
# those of the paper and interval limits are close to, not equal to, those of the paper.
# Usage (from the repository root): Rscript tests/plco_synthetic.R
set.seed(1)
I <- 3071
arm <- function(z, screened, cases) data.frame(stratum = 1:I, z = z,
  d = sample(rep(1:0, c(screened, I - screened))), colo_cancer = sample(rep(1:0, c(cases, I - cases))))
dat <- rbind(arm("a1", 1602, 51), arm("a0", 0, 61), arm("b1", 2422, 47), arm("b0", 0, 45))
file <- tempfile(fileext = ".csv")
write.csv(dat[order(dat$stratum), ], file, row.names = FALSE)
status <- system2(file.path(R.home("bin"), "Rscript"), c("application/plco_analysis.R", file))
quit(status = status)
