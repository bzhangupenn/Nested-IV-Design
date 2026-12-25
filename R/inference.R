# Design-based inference for a pair-of-pairs nested IV (PoP-NIV) design.
# Base R only. Rows index matched strata.
#
# Notation of the paper: within stratum i, D_i^g and Y_i^g are the encouraged-minus-
# unencouraged differences in treatment received and in outcome in the pair assigned to
# the IV pair (0_g, 1_g), g = a (weaker), b (stronger).

# D_i^a, Y_i^a, D_i^b, Y_i^b from unit-level data. Units of a stratum share `stratum`;
# z takes the values "a0", "a1", "b0", "b1", each exactly once per stratum.
stratum_differences <- function(stratum, z, d, r) {
  if (!all(table(stratum, factor(z, c("a0", "a1", "b0", "b1"))) == 1))
    stop("each stratum needs exactly one unit with each of z = a0, a1, b0, b1")
  pick <- function(x, level) { k <- z == level; x[k][order(stratum[k])] }
  data.frame(Da = pick(d, "a1") - pick(d, "a0"), Ya = pick(r, "a1") - pick(r, "a0"),
             Db = pick(d, "b1") - pick(d, "b0"), Yb = pick(r, "b1") - pick(r, "b0"))
}

# Theorem 1. Tests H0: ratio = r0 for a ratio with stratum contributions Y (numerator)
# and D (denominator), and inverts the test in closed form.
#   ACO-SATE (kappa):  Y = Y^a,        D = D^a
#   SW-SATE (lambda):  Y = Y^b - Y^a,  D = D^b - D^a
# `type` is "bounded" (an interval), "exterior" (everything outside (lower, upper)),
# or "line" (no value is rejected).
ratio_inference <- function(Y, D, alpha = 0.05) {
  I <- length(Y)
  k <- qnorm(1 - alpha / 2)^2 / I
  q <- ratio_quadratic(mean(Y), mean(D), var(Y), var(D), cov(Y, D), k)
  list(estimate = mean(Y) / mean(D), lower = q$lower, upper = q$upper, type = q$type)
}

# Values r0 accepted by the test satisfy A r0^2 - 2 B r0 + C < 0. Vectorized.
ratio_quadratic <- function(my, md, vy, vd, cyd, k) {
  A <- md^2 - k * vd
  B <- my * md - k * cyd
  C <- my^2 - k * vy
  disc <- B^2 - A * C
  root <- sqrt(pmax(disc, 0))
  type <- ifelse(A > 0, "bounded", ifelse(disc > 0, "exterior", "line"))
  r1 <- (B - root) / A
  r2 <- (B + root) / A
  list(lower = ifelse(type == "line", -Inf, pmin(r1, r2)),
       upper = ifelse(type == "line", Inf, pmax(r1, r2)), type = type)
}

ratio_test <- function(Y, D, r0) {                     # two-sided p-value
  V <- Y - r0 * D
  2 * pnorm(-abs(mean(V)) / sqrt(var(V) / length(V)))
}

# Proposition 2: interval for the mean of V, where
# V = D^a, D^b or D^b - D^a.
rate_inference <- function(V, alpha = 0.05) {
  half <- qnorm(1 - alpha / 2) * sqrt(var(V) / length(V))
  list(estimate = mean(V), lower = mean(V) - half, upper = mean(V) + half)
}

# Theorem 2: test of H0: kappa = lambda.
homogeneity_test <- function(Da, Ya, Db, Yb) {
  W <- cbind(Da, Ya, Db, Yb)
  m <- colMeans(W)
  h <- m[[4]] / m[[3]] - m[[2]] / m[[1]]
  g <- c(m[[2]] / m[[1]]^2, -1 / m[[1]], -m[[4]] / m[[3]]^2, 1 / m[[3]])
  stat <- sqrt(nrow(W)) * h / sqrt(drop(t(g) %*% cov(W) %*% g))
  list(h = h, statistic = stat, p.value = 2 * pnorm(-abs(stat)))
}

# Theorem 3: one-sided test of H0: ratio = r0 against ratio > r0 under M_Gamma.
# For the less-than alternative replace (Y, r0) by (-Y, -r0).
biased_test <- function(Y, D, r0, Gamma) {
  V <- Y - r0 * D
  L <- V - (Gamma - 1) / (Gamma + 1) * abs(V)
  pnorm(mean(L) / sqrt(var(L) / length(L)), lower.tail = FALSE)
}
