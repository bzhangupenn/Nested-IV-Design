# Checks of the building blocks. Usage (from the repository root): Rscript tests/run_tests.R
source("R/inference.R"); source("R/dgp.R")
check <- function(label, ok) { cat(if (isTRUE(ok)) "ok  " else "FAIL", label, "\n"); if (!isTRUE(ok)) quit(status = 1) }
set.seed(1)

# Proposition 1: kappa and lambda equal the average effects among ACO and SW.
strata <- draw_strata(4000, 0.1, 0.5)
pot <- draw_outcomes(strata, "SW", 0.25)
is_sw <- strata == 2 | strata == 3
tau_sw <- (pot$r[[3]] - pot$r[[4]])[is_sw]; tau_aco <- (pot$r[[1]] - pot$r[[2]])[strata == 1]
check("lambda = SW-SATE", all.equal(true_ratio(pot, "SW", 1), mean(tau_sw)))
check("kappa = ACO-SATE", all.equal(true_ratio(pot, "ACO", 1), mean(tau_aco)))

# Averaged over the eight assignments, the stratum contributions give the numerators and
# denominators of kappa and lambda, so T(lambda_true) has mean zero.
one <- function(A, e1, e2) observe(pot, rep(A, 4000), cbind(rep(e1, 4000), rep(e2, 4000)))
g <- expand.grid(A = c(TRUE, FALSE), e1 = c(TRUE, FALSE), e2 = c(TRUE, FALSE))
all8 <- Map(one, g$A, g$e1, g$e2)
avg <- function(f) mean(sapply(all8, function(w) mean(f(w))))
lam <- true_ratio(pot, "SW", 1); kap <- true_ratio(pot, "ACO", 1)
check("E T_SW(lambda) = 0", abs(avg(function(w) w$Yb - w$Ya - lam * (w$Db - w$Da))) < 1e-10)
check("E T_ACO(kappa) = 0", abs(avg(function(w) w$Ya - kap * w$Da)) < 1e-10)

# The closed-form confidence set agrees with the test on a fine grid, for each type of set.
agrees <- function(Y, D) {
  ci <- ratio_inference(Y, D); r0 <- seq(-20, 20, by = 0.01)
  accepted <- sapply(r0, function(r) ratio_test(Y, D, r)) > 0.05
  inside <- switch(ci$type, bounded = r0 > ci$lower & r0 < ci$upper,
                   exterior = r0 < ci$lower | r0 > ci$upper, line = rep(TRUE, length(r0)))
  c(ok = all(accepted == inside), type = ci$type)
}
sets <- replicate(150, {
  w <- observe(draw_outcomes(draw_strata(60, 0.14, 0.3, 0.14), "SW", 1)); agrees(w$Yb - w$Ya, w$Db - w$Da)
})
check("closed-form set equals inverted test", all(sets["ok", ] == "TRUE"))
check("all three types of set occur", length(unique(sets["type", ])) == 3)

# Special designs.
check("two switchers per stratum, one of each type",
      all(rowSums(draw_two_switchers(500) == 2) == 1, rowSums(draw_two_switchers(500) == 3) == 1))
s <- draw_fixed_pairs(500)
check("fixed strata: one pair of switchers, one of always-compliers",
      all((s[, 1] == 1) == (s[, 2] == 1), (s[, 3] == 1) != (s[, 1] == 1), rowSums(s == 2) == 1, rowSums(s == 3) == 1))

# Theorem 3 with Gamma = 1 is the one-sided test of Theorem 1; p-values increase in Gamma.
w <- observe(pot); Y <- w$Yb - w$Ya; D <- w$Db - w$Da
check("Gamma = 1 reproduces Theorem 1", all.equal(2 * biased_test(Y, D, -0.5, 1), ratio_test(Y, D, -0.5)))
check("p-value nondecreasing in Gamma", all(diff(sapply(seq(1, 1.5, 0.05), function(G) biased_test(Y, D, -0.5, G))) >= 0))

# Homogeneity statistic against the matrix-free form used in the simulation.
h <- with(w, homogeneity_test(Da, Ya, Db, Yb))
check("homogeneity: h = rho - kappa estimates", all.equal(h$h, mean(w$Yb) / mean(w$Db) - mean(w$Ya) / mean(w$Da)))
