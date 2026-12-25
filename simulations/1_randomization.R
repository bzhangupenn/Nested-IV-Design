# Section 5.1 and Tables 2, S2-S8: level, power and confidence intervals of the tests of
# Theorem 1 under the randomization scheme of Assumption 1.
# Usage (from the repository root): Rscript simulations/1_randomization.R [replicates]
source("R/inference.R"); source("R/dgp.R")
args <- commandArgs(trailingOnly = TRUE)
REPLICATES <- if (length(args)) as.integer(args[1]) else 1000L
SEED <- 20251L
HALF_WIDTH <- 5            # confidence limits are sought within 5 units of the truth

# Exact randomization variance of T/4 given the potential outcomes, for one row per
# stratum: V_i takes eight equally likely values.
exact_sd <- function(pot, r0, target, reps, I) {
  y <- Map(function(r, d) r - r0 * d, pot$r, pot$d)
  n <- nrow(y[[1]])
  s1 <- s2 <- numeric(n)
  for (A in c(TRUE, FALSE)) for (e1 in c(TRUE, FALSE)) for (e2 in c(TRUE, FALSE)) {
    pa <- rep(if (A) 1L else 2L, n); e <- c(e1, e2)
    v <- -pair_difference(y, 1, pa, rep(e[pa[1]], n))
    v <- if (target == "SW") v + pair_difference(y, 2, 3L - pa, rep(e[3L - pa[1]], n)) else -v
    s1 <- s1 + v / 8; s2 <- s2 + v^2 / 8
  }
  sqrt(rowSums(by_rep(s2 - s1^2, reps))) / (4 * I)
}

one_setting <- function(I, p, mu, dist, target, two_switchers = FALSE) {
  one <- function(reps) {
    n <- reps * I
    q <- (1 - p) / 5
    strata <- if (two_switchers) draw_two_switchers(n)
              else if (target == "SW") draw_strata(n, p_aco = q, p_sw = p, p_other = q)
              else draw_strata(n, p_aco = p, p_sw = q, p_other = q)
    pot <- draw_outcomes(strata, target, mu, dist)
    truth <- true_ratio(pot, target, reps)
    w <- observe(pot)
    Y <- by_rep(if (target == "SW") w$Yb - w$Ya else w$Ya, reps)
    D <- by_rep(if (target == "SW") w$Db - w$Da else w$Da, reps)

    my <- rowMeans(Y); md <- rowMeans(D)
    vy <- rowSums((Y - my)^2) / (I - 1); vd <- rowSums((D - md)^2) / (I - 1)
    cyd <- rowSums((Y - my) * (D - md)) / (I - 1)
    se <- function(r0) sqrt((vy - 2 * r0 * cyd + r0^2 * vd) / I)
    z <- qnorm(0.975)
    ci <- ratio_quadratic(my, md, vy, vd, cyd, z^2 / I)

    # Length within the search window; NA if the set is not a single interval there.
    lo <- truth - HALF_WIDTH; hi <- truth + HALF_WIDTH
    length <- pmin(ci$upper, hi) - pmax(ci$lower, lo)
    ext <- ci$type == "exterior"
    left <- pmax(ci$lower - lo, 0); right <- pmax(hi - ci$upper, 0)
    length[ext] <- ifelse(left > 0 & right > 0, NA, pmin(left + right, 2 * HALF_WIDTH))[ext]

    count <- function(x) rowSums(by_rep(rowSums(x), reps)) / (4 * I)
    rows <- function(r0) rep(r0, times = I)       # replicate value for every stratum
    data.frame(level = abs(my - truth * md) >= z * se(truth), power = abs(my) >= z * se(0),
               iota_a = count(strata == 1), iota_b = count(strata <= 3), truth = truth,
               length = length, unbounded = ci$type != "bounded",
               SD_true = 100 * exact_sd(pot, rows(truth), target, reps, I),
               S_true = 100 * se(truth) / 4,
               SD_zero = 100 * exact_sd(pot, 0, target, reps, I), S_zero = 100 * se(0) / 4)
  }
  x <- in_blocks(REPLICATES, I, one)
  data.frame(target, dist, two_switchers, I, p = if (two_switchers) NA else p, mu,
             level = mean(x$level), power = mean(x$power), iota_a = mean(x$iota_a),
             iota_b = mean(x$iota_b), truth = mean(x$truth), length = mean(x$length, na.rm = TRUE),
             coverage = 100 * (1 - mean(x$level)), unbounded = 100 * mean(x$unbounded),
             SD_true = mean(x$SD_true), S_true = mean(x$S_true),
             SD_zero = mean(x$SD_zero), S_zero = mean(x$S_zero))
}

grid <- expand.grid(mu = c(0, 0.25, 0.5, 1), p = c(0.3, 0.5, 0.7), I = c(100, 500, 1000),
                    dist = c("normal", "uniform", "exp"), target = c("SW", "ACO"),
                    two = FALSE, stringsAsFactors = FALSE)
grid <- rbind(grid, expand.grid(mu = c(0, 0.25, 0.5, 1), p = 0.5, I = c(100, 500, 1000),
                                dist = "constant", target = "SW", two = TRUE,
                                stringsAsFactors = FALSE))
results <- do.call(rbind, lapply(seq_len(nrow(grid)), function(s) {
  set.seed(SEED + s)
  with(grid[s, ], one_setting(I, p, mu, dist, target, two))
}))

save_table <- function(x, name) write.csv(x, file.path("results", name), row.names = FALSE)
id <- c("I", "p", "mu"); sw <- c("level", "power", "iota_a", "iota_b", "truth", "length",
                                 "coverage", "unbounded", "SD_true", "S_true", "SD_zero", "S_zero")
part <- function(target, dist) results[results$target == target & results$dist == dist, ]
normal <- part("SW", "normal")
save_table(reshape(normal[, c(id, "coverage", "power", "length")], direction = "wide",
                   idvar = c("I", "p"), timevar = "mu"), "table2.csv")
save_table(normal[, c(id, sw)], "tableS2.csv")
save_table(part("SW", "uniform")[, c(id, sw)], "tableS3.csv")
save_table(part("SW", "exp")[, c(id, sw)], "tableS4.csv")
save_table(part("SW", "constant")[, c("I", "mu", sw)], "tableS5.csv")
aco <- c(id, "level", "power", "iota_a", "iota_b", "truth", "length", "coverage", "unbounded")
save_table(part("ACO", "normal")[, aco], "tableS6.csv")
save_table(part("ACO", "uniform")[, aco], "tableS7.csv")
save_table(part("ACO", "exp")[, aco], "tableS8.csv")
