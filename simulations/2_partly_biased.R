# Section 5.2 and Tables 3, S9: rejection rates of H0: lambda = lambda_true, for one-sided
# level-0.05 tests of Theorems 1 and 3, under the partly biased randomization scheme.
# Usage (from the repository root): Rscript simulations/2_partly_biased.R [replicates]
source("R/inference.R"); source("R/dgp.R")
args <- commandArgs(trailingOnly = TRUE)
REPLICATES <- if (length(args)) as.integer(args[1]) else 5000L
SEED <- 20252L

one_setting <- function(I, Gamma, panel) {
  one <- function(reps) {
    n <- reps * I
    if (panel == "II_fixed") {
      strata <- draw_fixed_pairs(n)
      pot <- potential(strata, matrix(rnorm(4 * n, sd = 0.1), n, 4), 0.5 * (strata == ACO))
    } else {
      strata <- draw_strata(n, p_aco = 0.1, p_sw = 0.5, p_other = 0.1)
      pot <- draw_outcomes(strata, "SW", mu = 0, dist = "normal")
    }
    lambda <- rep(true_ratio(pot, "SW", reps), times = I)

    # tau-hat_{i,SW}(lambda_true) under both assignments of the IV pairs to the two pairs;
    # the larger value is chosen with probability pi_i.
    first_enc <- matrix(runif(2 * n) < 0.5, n, 2)
    tau_hat <- function(A) {
      w <- observe(pot, rep(A, n), first_enc)
      (w$Yb - w$Ya) - lambda * (w$Db - w$Da)
    }
    v1 <- tau_hat(TRUE); v0 <- tau_hat(FALSE)
    top <- Gamma / (Gamma + 1)
    pi <- if (panel == "I") runif(n, 0.5, top) else top
    A <- runif(n) < ifelse(v1 > v0, pi, 1 - pi)
    v <- by_rep(ifelse(A, v1, v0), reps)

    rejects <- function(x) {
      m <- rowMeans(x)
      m >= qnorm(0.95) * sqrt(rowSums((x - m)^2) / (I * (I - 1)))
    }
    data.frame(thm1 = rejects(v), thm3 = rejects(v - (Gamma - 1) / (Gamma + 1) * abs(v)))
  }
  colMeans(in_blocks(REPLICATES, I, one))
}

grid <- expand.grid(Gamma = seq(1.1, 2, by = 0.1), I = c(100, 500, 1000))
panels <- c("I", "II", "II_fixed")
results <- cbind(grid[, c("I", "Gamma")], do.call(cbind, lapply(seq_along(panels), function(k) {
  out <- t(sapply(seq_len(nrow(grid)), function(s) {
    set.seed(SEED + 1000 * k + s)
    one_setting(grid$I[s], grid$Gamma[s], panels[k])
  }))
  colnames(out) <- paste(panels[k], colnames(out), sep = "_")
  100 * out
})))
write.csv(results, "results/tableS9.csv", row.names = FALSE)
write.csv(results[round(results$Gamma, 1) %in% c(1.1, 1.5, 2), ], "results/table3.csv", row.names = FALSE)
