# Runs the trial analysis on synthetic data with the uptake and seven-year case counts of
# Table 4. Which members of a stratum are screened or have cancer is random, so for the
# primary analysis point estimates are those of the paper and interval limits are close to,
# not equal to, those of the paper. No case occurs after 7 years, so the longer horizons
# repeat the primary analysis; the 5-year results are arbitrary.
# Usage (from the repository root): Rscript tests/plco_synthetic.R
set.seed(1)
I <- 3071
arm <- function(z, screened, cases) {
  x <- data.frame(stratum = 1:I, z = z, d = sample(rep(1:0, c(screened, I - screened))),
                  colo_cancer = sample(rep(1:0, c(cases, I - cases))))
  x$colo_exitdays <- ifelse(x$colo_cancer == 1, runif(I, 1, 7 * 365), 11 * 365)
  x
}
dat <- rbind(arm("a1", 1602, 24), arm("a0", 0, 38), arm("b1", 2422, 38), arm("b0", 0, 36))
file <- tempfile(fileext = ".csv")
write.csv(dat[order(dat$stratum), ], file, row.names = FALSE)
status <- system2(file.path(R.home("bin"), "Rscript"), c("application/plco_analysis.R", file))
quit(status = status)
