# Section 5.1, Section S3.4 and Table S10: level and power of the test of treatment effect homogeneity
# (Theorem 2) under Assumption 1.
# Usage (from the repository root): Rscript simulations/3_homogeneity.R [replicates]
source("R/inference.R"); source("R/dgp.R")
args <- commandArgs(trailingOnly = TRUE)
REPLICATES <- if (length(args)) as.integer(args[1]) else 2000L
SEED <- 20253L

one_setting <- function(I, p, delta) {
  one <- function(reps) {
    n <- reps * I
    strata <- draw_strata(n, p_aco = 0.4, p_sw = p)
    tau <- matrix(rnorm(4 * n, 0.1), n, 4)
    # Centre effects within each replicate: ACO-SATE = 0.5 and SW-SATE = 0.5 + delta.
    centre <- function(tau, group, target) {
      e <- matrix(rnorm(4 * n), n, 4)
      m <- rep_sum(e * group, reps) / rep_sum(group, reps)
      ifelse(group, e - rep(m, times = I) + target, tau)
    }
    tau <- centre(tau, strata == ACO, 0.5)
    tau <- centre(tau, strata == SW[1] | strata == SW[2], 0.5 + delta)
    w <- lapply(observe(potential(strata, matrix(rnorm(4 * n), n, 4), tau)), by_rep, reps)

    m <- lapply(w, rowMeans)
    h <- m$Yb / m$Db - m$Ya / m$Da
    grad <- list(m$Ya / m$Da^2, -1 / m$Da, -m$Yb / m$Db^2, 1 / m$Db)
    # grad' S_W grad is the sample variance of the linearized W_i.
    lin <- Reduce(`+`, lapply(1:4, function(k) grad[[k]] * (w[[k]] - m[[k]])))
    se <- sqrt(rowSums(lin^2) / (I * (I - 1)))
    data.frame(reject = abs(h) >= qnorm(0.975) * se, h = h, se = se)
  }
  x <- in_blocks(REPLICATES, I, one)
  c(reject = 100 * mean(x$reject), ratio = mean(x$se) / sd(x$h))
}

grid <- expand.grid(delta = c(0, 0.25, 0.5, 1), p = c(0.2, 0.4), I = c(100, 500, 1000))
long <- cbind(grid[, c("I", "p", "delta")], t(sapply(seq_len(nrow(grid)), function(s) {
  set.seed(SEED + s)
  one_setting(grid$I[s], grid$p[s], grid$delta[s])
})))
wide <- reshape(long[, c("I", "p", "delta", "reject")], direction = "wide",
                idvar = c("I", "p"), timevar = "delta")
wide$ratio <- long$ratio[long$delta == 0]
write.csv(wide, "results/tableS10.csv", row.names = FALSE)
