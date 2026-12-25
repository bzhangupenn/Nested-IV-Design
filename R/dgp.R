# Data-generating processes of Section 5. Base R only.
# Data are stored as n x 4 matrices: one row per stratum, units (1, 2) form pair 1 and
# units (3, 4) form pair 2. Several replicates are stacked and reduced with by_rep().

# Potential treatments (d_Ta, d_Ca, d_Tb, d_Cb) of the seven patterns allowed by
# Assumptions 2 and 3; switchers are of two types.
PATTERNS <- rbind(ACO   = c(1, 0, 1, 0),
                  SW_NT = c(0, 0, 1, 0),   # never-taker under the weaker IV
                  SW_AT = c(1, 1, 1, 0),   # always-taker under the weaker IV
                  AT_NT = c(1, 1, 0, 0),
                  AAT   = c(1, 1, 1, 1),
                  NT_AT = c(0, 0, 1, 1),
                  ANT   = c(0, 0, 0, 0))
colnames(PATTERNS) <- c("Ta", "Ca", "Tb", "Cb")
ACO <- 1L; SW <- 2:3

# Principal strata, drawn independently for each unit. The six probabilities are for
# ACO, SW, AT-NT, AAT, NT-AT, ANT; switchers are split equally into the two types.
draw_strata <- function(n, p_aco, p_sw, p_other = (1 - p_aco - p_sw) / 4) {
  matrix(sample.int(7L, 4 * n, replace = TRUE,
                    prob = c(p_aco, p_sw / 2, p_sw / 2, rep(p_other, 4))), n, 4)
}

# Exactly two switchers per stratum, one of each type, at random positions; the other two
# units are drawn uniformly from the five other principal strata (Table S5).
draw_two_switchers <- function(n) {
  others <- c(1L, 4:7)
  fill <- cbind(2L, 3L, matrix(sample(others, 2 * n, replace = TRUE), n, 2))
  position <- t(apply(matrix(runif(4 * n), n, 4), 1, order))
  out <- matrix(0L, n, 4)
  for (k in 1:4) out[cbind(seq_len(n), position[, k])] <- as.integer(fill[, k])
  out
}

# One pair of switchers, one of each type, and one pair of always-compliers
# (Section 5.2, fixed strata).
draw_fixed_pairs <- function(n) {
  first <- runif(n) < 0.5
  nt_first <- runif(n) < 0.5
  sw <- cbind(ifelse(nt_first, 2L, 3L), ifelse(nt_first, 3L, 2L))
  aco <- matrix(ACO, n, 2)
  out <- cbind(aco, sw)
  out[first, ] <- cbind(sw, aco)[first, ]
  out
}

# Effects with mean mu in the target group: N(mu, 1), Unif[mu - sqrt(3), mu + sqrt(3)],
# or exponential with mean mu (identically 0 when mu = 0), or the constant mu.
draw_effect <- function(m, mu, dist = c("normal", "uniform", "exp", "constant")) {
  switch(match.arg(dist),
         normal = rnorm(m, mu), uniform = runif(m, mu - sqrt(3), mu + sqrt(3)),
         exp = if (mu == 0) numeric(m) else rexp(m, 1 / mu), constant = rep(mu, m))
}

# Potential treatments and outcomes under (1_a, 0_a, 1_b, 0_b): lists of n x 4 matrices.
potential <- function(strata, r0, tau) {
  d <- lapply(1:4, function(z) matrix(PATTERNS[strata, z], nrow(strata), 4))
  list(d = d, r = lapply(d, function(dz) r0 + tau * dz))
}

# Outcome model of Section 5.1. `target` is the group whose effect has mean mu; the other
# one of ACO and SW has N(0.5, 1) effects, and the remaining strata N(0.1, 1) effects.
draw_outcomes <- function(strata, target = c("SW", "ACO"), mu, dist = "normal") {
  target <- match.arg(target)
  n <- nrow(strata)
  is_aco <- strata == ACO
  is_sw <- strata == SW[1] | strata == SW[2]
  tau <- matrix(rnorm(4 * n, ifelse(is_aco | is_sw, 0.5, 0.1)), n, 4)
  in_target <- if (target == "SW") is_sw else is_aco
  tau[in_target] <- draw_effect(sum(in_target), mu, dist)
  potential(strata, matrix(rnorm(4 * n), n, 4), tau)
}

# Encouraged-minus-unencouraged difference of x in pair `pair` (1 or 2) under IV pair g
# (1 = a, 2 = b) when the first unit of the pair is encouraged iff first_enc.
pair_difference <- function(x, g, pair, first_enc) {
  i <- seq_along(first_enc)
  u1 <- 2L * pair - 1L; u2 <- 2L * pair
  enc <- ifelse(first_enc, u1, u2); unenc <- ifelse(first_enc, u2, u1)
  x[[2 * g - 1]][cbind(i, enc)] - x[[2 * g]][cbind(i, unenc)]
}

# (D^a, Y^a, D^b, Y^b) of every stratum. A: TRUE if pair 1 gets the weaker IV pair;
# first_enc: n x 2, whether the first unit of each pair is encouraged. Under Assumption 1
# all three are fair coins, which gives the eight assignments probability 1/8 each.
observe <- function(pot, A = runif(nrow(pot$d[[1]])) < 0.5,
                    first_enc = matrix(runif(2 * length(A)) < 0.5, ncol = 2)) {
  i <- seq_along(A)
  pa <- ifelse(A, 1L, 2L); pb <- 3L - pa
  ea <- first_enc[cbind(i, pa)]; eb <- first_enc[cbind(i, pb)]
  list(Da = pair_difference(pot$d, 1, pa, ea), Ya = pair_difference(pot$r, 1, pa, ea),
       Db = pair_difference(pot$d, 2, pb, eb), Yb = pair_difference(pot$r, 2, pb, eb))
}

# Replicates are stacked so that strata of replicate b are rows b, b + reps, ...
by_rep <- function(x, reps) matrix(x, nrow = reps)
rep_sum <- function(x, reps) rowSums(by_rep(rowSums(as.matrix(x)), reps))

# True effect ratio kappa or ratio of difference-in-differences lambda, equations (1)-(2).
true_ratio <- function(pot, target, reps) {
  contrast <- function(x) if (target == "ACO") x[[1]] - x[[2]] else
    (x[[3]] - x[[4]]) - (x[[1]] - x[[2]])
  rep_sum(contrast(pot$r), reps) / rep_sum(contrast(pot$d), reps)
}

# Run `one(reps, ...)` in blocks to bound memory and bind the per-replicate rows.
in_blocks <- function(replicates, I, one, strata_per_block = 2e5) {
  size <- max(1, floor(strata_per_block / I))
  blocks <- diff(unique(c(seq(0, replicates, by = size), replicates)))
  do.call(rbind, lapply(blocks, one))
}
