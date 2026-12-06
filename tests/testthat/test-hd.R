sim_hd <- function(n, alpha, Sig, binary = TRUE, beta = NULL, tau = 0.2,
                   seed = 1) {
  set.seed(seed)
  p <- length(alpha)
  A <- if (binary) rbinom(n, 1, 0.5) else rnorm(n)
  W <- matrix(rnorm(n * 2), n, 2)
  M <- outer(A, alpha) + W %*% matrix(0.1, 2, p) +
    matrix(rnorm(n * p), n, p) %*% chol(Sig)
  Y <- if (is.null(beta)) NULL else
    tau * A + drop(M %*% beta) + drop(W %*% c(0.2, -0.1)) + rnorm(n)
  list(A = A, W = W, M = M, Y = Y)
}

test_that("hd_population reproduces the analytic examples", {
  rho <- 0.8
  S <- matrix(c(1, rho, rho, 1), 2)
  # Example 2: exposure-weighted score, m = 0, gamma = omega = |rho|
  e2 <- hd_population(alpha = c(1, 0), Sigma = S, B = c(1, 0))
  expect_equal(e2$m, 0, tolerance = 1e-12)
  expect_equal(e2$gamma, rho, tolerance = 1e-12)
  expect_equal(sqrt(e2$omega2), rho, tolerance = 1e-12)
  # Example 1: symmetric mean is exact
  e1 <- hd_population(alpha = c(0.7, 0.7), Sigma = S, B = c(1, 1))
  expect_equal(e1$omega2, 0, tolerance = 1e-12)
  expect_equal(c(e1$m, e1$gamma), c(0, 0), tolerance = 1e-12)
  # Example 3: leading PC retains none of the exposure direction
  e3 <- hd_population(alpha = c(0, 1), Sigma = diag(c(4, 1)), B = c(1, 0),
                      beta = c(0.3, 0.5))
  expect_equal(c(e3$m, e3$gamma, e3$omega2), c(1, 0, 1), tolerance = 1e-12)
  expect_equal(e3$IE_Z, 0, tolerance = 1e-12)
  # Example 4 / exact score: Sigma^{-1} alpha
  al <- c(0.5, -0.2, 0.3)
  S3 <- 0.5^abs(outer(1:3, 1:3, "-"))
  e4 <- hd_population(alpha = al, Sigma = S3, B = solve(S3, al),
                      beta = c(1, 2, -1))
  expect_equal(c(e4$omega2, e4$m, e4$gamma, e4$D_B), rep(0, 4),
               tolerance = 1e-10)
  # Sign reversal with k = 1
  sr <- hd_population(alpha = c(1, 1), Sigma = diag(2), B = c(1, 0),
                      beta = c(1, -2))
  expect_equal(c(sr$IE_M, sr$IE_Z), c(-1, 1))
})

test_that("hd_population: alpha in col(B) gives m = 0 but not exactness", {
  S <- 0.6^abs(outer(1:4, 1:4, "-"))
  al <- c(1, 0.5, 0, 0)
  r <- hd_population(al, S, B = al)
  expect_equal(r$m, 0, tolerance = 1e-12)
  expect_gt(r$gamma, 0)
})

test_that("hd_population: PCs of Sigma satisfy gamma^2 = m(1 - m)", {
  S <- 0.5^abs(outer(1:6, 1:6, "-"))
  V <- eigen(S)$vectors
  al <- c(0.4, 0.3, 0.2, 0.1, 0, -0.1)
  r <- hd_population(al, S, B = V[, 1:2])
  expect_equal(r$gamma^2, r$m * (1 - r$m), tolerance = 1e-10)
})

test_that("hd_population: projection identity and basis invariance", {
  set.seed(2)
  p <- 7
  S <- crossprod(matrix(rnorm(p * p), p)) + diag(p)
  al <- rnorm(p); be <- rnorm(p)
  B <- matrix(rnorm(p * 3), p, 3)
  R <- matrix(rnorm(9), 3)
  r1 <- hd_population(al, S, B, be)
  r2 <- hd_population(al, S, B %*% R, be)
  expect_equal(r1$IE_Z, r2$IE_Z, tolerance = 1e-10)
  expect_equal(r1$omega2, r2$omega2, tolerance = 1e-10)
  # minimax: |D_B| / sqrt(kappa) <= omega for beta'Sigma beta <= 1
  bn <- be / sqrt(drop(crossprod(be, S %*% be)))
  r3 <- hd_population(al, S, B, bn)
  expect_lte(abs(r3$D_B) / sqrt(r3$kappa), sqrt(r3$omega2) + 1e-12)
  # nested subspaces cannot worsen omega
  r4 <- hd_population(al, S, B[, 1:2])
  expect_gte(r4$omega2, r1$omega2 - 1e-12)
})

test_that("hd_risk matches the Cauchy distribution", {
  r <- hd_risk(m = 0.2, gamma = 0.5, c = 0.5)
  expect_equal(r$prob_exceed,
               1 - pcauchy(0.5, 0.2, 0.5) + pcauchy(-0.5, 0.2, 0.5))
  expect_equal(r$prob_sign_reversal, 1 - pcauchy(1, 0.2, 0.5))
  expect_equal(r$prob_exact + r$prob_overstatement + r$prob_attenuation +
                 r$prob_complete_loss + r$prob_sign_reversal, 1)
  expect_equal(c(r$prob_exact, r$prob_complete_loss), c(0, 0))
})

test_that("hd_risk handles point masses", {
  z <- hd_risk(m = c(0, 1, 0.4, -0.3, 1.5), gamma = 0, c = 0.5)
  expect_equal(z$prob_exact, c(1, 0, 0, 0, 0))
  expect_equal(z$prob_overstatement, c(0, 0, 0, 1, 0))
  expect_equal(z$prob_attenuation, c(0, 0, 1, 0, 0))
  expect_equal(z$prob_complete_loss, c(0, 1, 0, 0, 0))
  expect_equal(z$prob_sign_reversal, c(0, 0, 0, 0, 1))
  expect_equal(z$prob_exceed, c(0, 1, 0, 0, 1))
  tot <- z$prob_exact + z$prob_overstatement + z$prob_attenuation +
    z$prob_complete_loss + z$prob_sign_reversal
  expect_equal(tot, rep(1, 5))
  # mixed vector of degenerate and continuous profiles
  mix <- hd_risk(m = c(0, 0), gamma = c(0, 0.5))
  expect_equal(mix$prob_overstatement, c(0, 0.5))
  expect_error(hd_risk(0, -1), "nonnegative")
  expect_error(hd_risk(c(0, 1), c(1, 2, 3)), "common length")
  expect_error(hd_risk(NA, 1), "finite")
})

test_that("hd_adequacy is close to the population information", {
  skip_on_cran()
  p <- 6
  al <- c(0.6, 0.5, 0.4, 0.2, 0.1, 0)
  S <- 0.5^abs(outer(1:p, 1:p, "-"))
  Bm <- list(mean = rep(1, p), first3 = diag(p)[, 1:3])
  pop <- hd_population(al, S, Bm)
  est <- replicate(60, {
    d <- sim_hd(300, al, S, seed = sample.int(1e6, 1))
    a <- hd_adequacy(d$A, d$M, Bm, W = d$W, splits = 1)
    c(a$table$kappa[1], a$table$kappa_B)
  })
  m <- rowMeans(est)
  se <- apply(est, 1, sd) / sqrt(ncol(est))
  # population kappa is in units of A on M; a binary A with Var 0.25
  expect_lt(abs(m[1] - pop$kappa[1]), 4 * se[1])
  expect_lt(abs(m[2] - pop$kappa_B[1]), 4 * se[2])
  expect_lt(abs(m[3] - pop$kappa_B[2]), 4 * se[3])
})

test_that("hd_adequacy output structure and full-B case", {
  p <- 5
  d <- sim_hd(400, c(0.5, 0.4, 0.3, 0, 0), diag(p), seed = 3)
  a <- hd_adequacy(d$A, d$M, list(all = diag(p), mean = rep(1, p)),
                   W = d$W, splits = 5, seed = 1)
  expect_s3_class(a, "hd_adequacy")
  expect_equal(dim(a$splits), c(5, 3))
  # B = I retains all information up to the (d - k - 1)/d factor, which
  # equals the full-kappa factor when k = p
  expect_equal(a$table$omega2[1], 0, tolerance = 1e-10)
  expect_equal(a$table$random_benchmark, c(0, 1 - 1 / p))
  expect_output(print(a), "omega2")
})

test_that("hd_adequacy returns NA kappa when p is too large", {
  set.seed(4)
  n <- 40; p <- 60
  A <- rbinom(n, 1, 0.5)
  M <- matrix(rnorm(n * p), n)
  a <- hd_adequacy(A, M, list(mean = rep(1, p)), splits = 3, seed = 1)
  expect_true(is.na(a$table$kappa))
  expect_true(is.finite(a$table$kappa_B))
})

test_that("hd_profile recovers the population profile", {
  skip_on_cran()
  p <- 8
  al <- seq(0.6, -0.1, length.out = p)
  S <- 0.6^abs(outer(1:p, 1:p, "-"))
  B <- list(mean = rep(1, p), alpha = al)
  pop <- hd_population(al, S, B)
  est <- replicate(30, {
    d <- sim_hd(1200, al, S, seed = sample.int(1e6, 1))
    pr <- hd_profile(d$A, d$M, B, W = d$W)
    c(pr$m, pr$gamma2)
  })
  m <- rowMeans(est)
  expect_lt(max(abs(m[1:2] - pop$m)), 0.05)
  expect_lt(max(abs(m[3:4] - pop$gamma^2)), 0.05)
})

test_that("hd_gap_test: B = I gives zero gap; paired SE is narrower", {
  p <- 5
  S <- 0.4^abs(outer(1:p, 1:p, "-"))
  d <- sim_hd(500, c(0.5, 0.4, 0.3, 0, 0), S, binary = FALSE,
              beta = c(0.4, -0.3, 0, 0.3, 0), seed = 5)
  g <- hd_gap_test(d$Y, d$A, d$M, list(all = diag(p), mean = rep(1, p)),
                   W = d$W)
  expect_equal(g$D_B[1], 0)
  expect_equal(g$status, c("equivalent", "ok"))
  expect_true(is.na(g$p_value[1]))
  expect_true(is.finite(g$p_value[2]))
  expect_equal(g$IE_M - g$IE_Z, g$D_B, tolerance = 1e-12)
  expect_equal(g$DE_Z - g$DE_M, g$D_B, tolerance = 1e-12)
  expect_lt(g$se[2], g$se_naive[2])
  expect_true(g$lower[2] <= g$D_B[2] && g$D_B[2] <= g$upper[2])
})

test_that("hd_gap_test matches the archived simulation implementation", {
  ols_a_if <- function(y, a, controls) {
    controls <- as.matrix(controls)
    X <- cbind(1, a, controls)
    fy <- lm.fit(X, y)
    v <- lm.fit(cbind(1, controls), a)$residuals
    list(theta = unname(fy$coefficients[2]), IF = v * fy$residuals / mean(v^2))
  }
  p <- 6
  d <- sim_hd(400, c(0.4, 0.3, 0.2, 0.1, 0, 0), diag(p), binary = FALSE,
              beta = c(0.3, 0, 0.2, 0, 0.1, 0), seed = 9)
  b <- rep(1, p) / sqrt(p)
  full <- ols_a_if(d$Y, d$A, cbind(d$W, d$M))
  agg <- ols_a_if(d$Y, d$A, cbind(d$W, d$M %*% b))
  D <- agg$theta - full$theta
  se <- sqrt(var(agg$IF - full$IF) / 400)
  g <- hd_gap_test(d$Y, d$A, d$M, b, W = d$W)
  expect_equal(g$D_B, D, tolerance = 1e-12)
  expect_equal(g$se, se, tolerance = 1e-12)
})

test_that("hd_pool reproduces the TCGA LUAD pooled audit", {
  data(luad_gene_audit, package = "mlmediate")
  a <- luad_gene_audit
  r1 <- hd_pool(a$kappaB_mean, a$kappa, a$p, k = 1, R = 0)
  expect_equal(r1$units, 1314)
  expect_equal(r1$pooled_loss, 0.810589248055891, tolerance = 1e-10)
  expect_equal(r1$random_benchmark, 0.912820364971814, tolerance = 1e-10)
  r2 <- hd_pool(a$kappaB_prom_nonprom, a$kappa, a$p, k = 2, R = 0)
  expect_equal(r2$units, 1211)
  expect_equal(r2$pooled_loss, 0.624866926948848, tolerance = 1e-10)
  expect_equal(r2$random_benchmark, 0.831520620668719, tolerance = 1e-10)
  r3 <- hd_pool(a$kappaB_mean, a$kappa, a$p, R = 200, seed = 1)
  expect_true(r3$lower < r3$pooled_loss && r3$pooled_loss < r3$upper)
})

test_that("input validation", {
  expect_error(hd_population(c(1, 0), diag(3), c(1, 0)), "p x p")
  expect_error(hd_population(c(1, 0), diag(2), c(1, 0, 0)), "rows")
  expect_error(hd_population(c(1, 0), diag(2), cbind(c(1, 0), c(2, 0))),
               "full column rank")
  expect_error(hd_gap_test(1:3, 1:3, matrix(1, 3, 5), rep(1, 5)), "n > p")
})

test_that("hd_gap_test: any nonsingular square transformation is equivalent", {
  p <- 4
  d <- sim_hd(300, c(0.5, 0.3, 0, 0), diag(p), binary = FALSE,
              beta = c(0.3, 0.2, 0.1, 0), seed = 21)
  set.seed(1)
  Bsq <- matrix(rnorm(p * p), p)
  g <- hd_gap_test(d$Y, d$A, d$M, list(sq = Bsq), W = d$W)
  expect_equal(g$status, "equivalent")
  expect_equal(g$D_B, 0)
  expect_equal(g$IE_Z, g$IE_M)
  # the regression itself agrees: DE with the transformed mediators
  # equals DE with the original ones
  de_sq <- coef(lm(d$Y ~ d$A + d$W + I(d$M %*% Bsq)))[2]
  expect_equal(unname(de_sq), g$DE_M, tolerance = 1e-10)
})

test_that("score basis invariance in sample estimates", {
  p <- 6
  d <- sim_hd(400, c(0.5, 0.4, 0.3, 0.1, 0, 0), 0.4^abs(outer(1:p, 1:p, "-")),
              binary = FALSE, beta = c(0.3, 0, 0.2, 0, 0.1, 0), seed = 22)
  B <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
  R <- matrix(c(2, 1, -1, 3), 2)
  g1 <- hd_gap_test(d$Y, d$A, d$M, B, W = d$W)
  g2 <- hd_gap_test(d$Y, d$A, d$M, B %*% R, W = d$W)
  expect_equal(g1$D_B, g2$D_B, tolerance = 1e-10)
  expect_equal(g1$se, g2$se, tolerance = 1e-10)
  a1 <- hd_adequacy(d$A, d$M, B, W = d$W, splits = 5, seed = 1)
  a2 <- hd_adequacy(d$A, d$M, B %*% R, W = d$W, splits = 5, seed = 1)
  expect_equal(a1$table$kappa_B, a2$table$kappa_B, tolerance = 1e-10)
})

test_that("hd_adequacy flags weak and nonpositive information", {
  set.seed(30)
  n <- 120; p <- 5
  A <- rbinom(n, 1, 0.5)
  M <- matrix(rnorm(n * p), n)          # no exposure effect at all
  a <- hd_adequacy(A, M, list(mean = rep(1, p), first = diag(p)[, 1]),
                   splits = 10, seed = 2)
  expect_true(all(a$table$status %in% c("unstable_ratio",
                                        "nonpositive_kappa", "ok")))
  expect_true(all(c("n_splits_valid", "kappa_split_sd",
                    "kappa_B_split_sd") %in% names(a$table)))
  # force a nonpositive kappa by construction of the status rule
  st <- vapply(1:40, function(s) {
    a <- hd_adequacy(A, M, rep(1, p), splits = 1, seed = s)
    a$table$status
  }, "")
  expect_true(any(st == "nonpositive_kappa"))
  bad <- hd_adequacy(A, M, rep(1, p), splits = 1, seed = which(st == "nonpositive_kappa")[1])
  expect_true(is.na(bad$table$omega2))
})

test_that("hd_adequacy reports kappa_not_estimable and no_valid_splits", {
  set.seed(31)
  n <- 40; p <- 60
  A <- rbinom(n, 1, 0.5)
  M <- matrix(rnorm(n * p), n)
  a <- hd_adequacy(A, M, rep(1, p), splits = 3, seed = 1)
  expect_equal(a$table$status, "kappa_not_estimable")
  # a single exposed unit: no split has exposure variation in both halves
  A2 <- c(1, rep(0, 59))
  M2 <- matrix(rnorm(60 * 3), 60)
  a2 <- hd_adequacy(A2, M2, rep(1, 3), splits = 4, seed = 1)
  expect_equal(a2$table$status, "no_valid_splits")
  expect_equal(a2$table$n_splits_valid, 0)
})

test_that("rank-deficient exposure designs are rejected", {
  set.seed(32)
  n <- 100
  A <- rnorm(n)
  M <- matrix(rnorm(n * 3), n)
  W <- cbind(w1 = rnorm(n), w2 = 0)
  W[, 2] <- 2 * W[, 1]
  expect_error(hd_adequacy(A, M, rep(1, 3), W = W, splits = 2), "rank deficient")
  expect_error(hd_adequacy(rep(1, n), M, rep(1, 3), splits = 2), "no variation")
  M[2, 1] <- NA
  expect_error(hd_adequacy(A, M, rep(1, 3), splits = 2), "finite")
})

test_that("malformed aggregation lists are rejected", {
  S <- diag(3)
  expect_error(hd_population(c(1, 0, 0), S, list(a = rep(1, 3), a = c(1, 0, 0))),
               "unique")
  expect_error(hd_population(c(1, 0, 0), S, list(a = c("x", "y", "z"))),
               "numeric")
  expect_error(hd_population(c(1, 0, 0), S, matrix(numeric(0), 3, 0)),
               "at least one column")
  expect_error(hd_population(c(1, 0, 0), S, c(1, NA, 0)), "finite")
})

test_that("Sigma and beta are validated", {
  expect_error(hd_population(c(1, 0), matrix(c(1, 0.5, 0.2, 1), 2), c(1, 0)),
               "symmetric")
  expect_error(hd_population(c(1, 0), matrix(c(1, 2, 2, 1), 2), c(1, 0)),
               "positive definite")
  expect_error(hd_population(c(1, 0), diag(2), c(1, 0), beta = 1:3), "length")
  expect_error(hd_pool(1:3, 1:3, 1:2), "same length")
  expect_error(hd_pool(1:3, 1:3, 4:6, conf = 2), "conf")
})

test_that("hd_population: alpha = 0 has no exposure information", {
  r <- hd_population(alpha = c(0, 0, 0), Sigma = diag(3), B = rep(1, 3),
                     beta = c(1, 2, 3))
  expect_equal(r$status, "no_exposure_information")
  expect_true(all(is.na(c(r$m, r$gamma, r$omega2, r$retained))))
  expect_equal(r$kappa, 0)
  expect_equal(r$IE_M, 0)
})

test_that("a score may be named 'kappa'", {
  p <- 5
  d <- sim_hd(300, c(0.5, 0.4, 0.3, 0, 0), diag(p), seed = 40)
  a <- hd_adequacy(d$A, d$M, list(kappa = rep(1, p), other = c(1, 0, 0, 0, 0)),
                   splits = 4, seed = 1)
  b <- hd_adequacy(d$A, d$M, list(mean = rep(1, p), other = c(1, 0, 0, 0, 0)),
                   splits = 4, seed = 1)
  expect_equal(a$table$kappa_B, b$table$kappa_B)
  expect_equal(a$table$score, c("kappa", "other"))
  expect_equal(colnames(a$splits), c("kappa_full", "kappa", "other"))
})

test_that("hd_profile is exact for full-rank square scores", {
  p <- 3
  d <- sim_hd(160, c(0.5, 0.3, 0.2), diag(p), seed = 41)
  pr <- hd_profile(d$A, d$M, list(I = diag(p), rot = matrix(c(1, 2, 0, 0, 1, 3,
                                                               1, 0, 1), 3)),
                   seed = 1)
  expect_equal(pr$m, c(0, 0))
  expect_equal(pr$gamma, c(0, 0))
  expect_equal(pr$status, c("equivalent", "equivalent"))
})

test_that("negative scale estimates are not reported as a point mass", {
  st <- character(0)
  g <- numeric(0)
  for (s in 1:60) {
    d <- sim_hd(120, c(0.6, 0.6, 0, 0), diag(4), seed = 100 + s)
    pr <- hd_profile(d$A, d$M, list(sum = c(1, 1, 0, 0)), seed = s)
    st <- c(st, pr$status); g <- c(g, pr$gamma2)
  }
  # the population scale is zero for this score, so negative estimates
  # occur; they must not become gamma = 0
  expect_true(any(st == "negative_scale_estimate"))
  idx <- which(st == "negative_scale_estimate")
  expect_true(all(g[idx] <= 0))
  d <- sim_hd(120, c(0.6, 0.6, 0, 0), diag(4), seed = 100 + idx[1])
  pr <- hd_profile(d$A, d$M, list(sum = c(1, 1, 0, 0)), seed = idx[1])
  expect_true(is.na(pr$gamma))
})

test_that("hd_adequacy distinguishes singular score covariance", {
  set.seed(42)
  n <- 80
  A <- rbinom(n, 1, 0.5)
  M <- cbind(rnorm(n), rnorm(n), 0)     # third mediator has no residual variance
  M[, 3] <- 0.5 * A                       # determined exactly by A
  a <- hd_adequacy(A, M, list(third = c(0, 0, 1), mean = c(1, 1, 1)),
                   splits = 3, seed = 1)
  expect_equal(a$table$status[1], "singular_score_covariance")
})

test_that("hd_pool validates dimensions and denominators", {
  expect_error(hd_pool(c(1, 1), c(1, 1), c(3, 2), k = c(1, 3)), "1 <= k <= p")
  expect_error(hd_pool(c(1, 1), c(1, 1), c(3, 2.5)), "integers")
  expect_error(hd_pool(c(1, 1), c(-1, -2), c(3, 3), R = 0), "not positive")
  expect_error(hd_pool(c(NA, 1), c(1, NA), c(3, 3), R = 0), "No unit")
  r <- hd_pool(c(0.5, -0.2, 2), c(1, 0.5, 1), c(3, 3, 3), R = 50, seed = 1)
  expect_equal(r$share_ratio_outside_01, 2 / 3)
  expect_true(is.finite(r$share_boot_nonpositive_denominator))
})

test_that("hd_population reports exact preservation exactly", {
  r <- hd_population(c(0.7, 0.2), matrix(c(1, 0.3, 0.3, 1.7), 2),
                     matrix(c(1, 3, 2, 1), 2), beta = c(0.4, -1))
  expect_equal(r$status, "equivalent")
  expect_identical(c(r$m, r$gamma, r$omega2, r$D_B), c(0, 0, 0, 0))
  rk <- hd_risk(r$m, r$gamma)
  expect_equal(rk$prob_exact, 1)
  expect_equal(rk$prob_overstatement, 0)
  # subspace inclusion: B contains Sigma^{-1} alpha plus another direction
  S <- 0.5^abs(outer(1:4, 1:4, "-"))
  al <- c(0.5, -0.2, 0.3, 0.1)
  B <- cbind(solve(S, al), c(1, 0, 0, 0))
  r2 <- hd_population(al, S, B, beta = c(1, 2, 3, 4))
  expect_equal(r2$status, "exact")
  expect_identical(r2$D_B, 0)
})

test_that("asymmetric Sigma is rejected at any scale", {
  expect_error(hd_population(c(1, 1), 1e-10 * matrix(c(1, 0, 0.9, 1), 2),
                             c(1, 1)), "symmetric")
  # tiny symmetric rounding is accepted and symmetrized
  S <- matrix(c(1, 0.3, 0.3 + 1e-14, 1), 2)
  expect_silent(hd_population(c(1, 0), S, c(1, 0)))
})

test_that("a valid score is not rejected because of an unrelated variance", {
  set.seed(50)
  n <- 300
  A <- rbinom(n, 1, 0.5)
  M <- cbind(1e6 * (rnorm(n) + 0.3 * A), rnorm(n) + 0.4 * A)
  a <- hd_adequacy(A, M, list(second = c(0, 1), first = c(1, 0)),
                   splits = 5, seed = 1)
  # the point is that neither score is declared singular; whether the
  # ratio is stable is a separate matter of sampling noise
  expect_false(any(a$table$status %in% c("singular_score_covariance",
                                         "no_valid_splits")))
  expect_true(all(is.finite(a$table$kappa_B)))
  pr <- hd_profile(A, M, list(second = c(0, 1)), seed = 1)
  expect_false(pr$status == "singular_score_covariance")
})

test_that("hd_adequacy displays the paired means used in the ratio", {
  p <- 4
  d <- sim_hd(200, c(0.5, 0.4, 0.2, 0), diag(p), seed = 51)
  a <- hd_adequacy(d$A, d$M, list(mean = rep(1, p)), splits = 6, seed = 1)
  t <- a$table
  expect_equal(t$retained, t$kappa_B / t$kappa)
  expect_equal(t$omega2, 1 - t$kappa_B / t$kappa)
  expect_equal(t$n_splits_paired, 6)
})

test_that("hd_pool flags benchmark and cancellation instead of clipping", {
  r <- hd_pool(c(1, 0), c(2, -1), c(2, 100), k = c(2, 1), R = 0)
  expect_equal(r$random_benchmark, -0.99)
  expect_true(grepl("benchmark_outside_01", r$status))
  expect_true(grepl("cancelling_denominator", r$status))
  expect_equal(r$denominator, 1)
  expect_equal(r$denominator_relative, 1 / 3)
  # an unstable bootstrap denominator suppresses the interval
  set.seed(3)
  ka <- c(5, rep(-0.2, 20))
  r2 <- hd_pool(ka / 2, ka, rep(5, 21), R = 200, seed = 1)
  expect_true(grepl("interval_suppressed", r2$status))
  expect_true(is.na(r2$lower) && is.na(r2$upper))
  expect_lt(r2$boot_success, 200)
  data(luad_gene_audit, package = "mlmediate")
  r3 <- with(luad_gene_audit, hd_pool(kappaB_mean, kappa, p, R = 0))
  expect_equal(r3$status, "ok")
})

test_that("hd_risk keeps relative accuracy in extreme tails", {
  r <- hd_risk(m = 0, gamma = 1e-20, c = 1)
  expect_equal(r$prob_exceed, 2 * pcauchy(-1e20), tolerance = 1e-12)
  expect_gt(r$prob_exceed, 0)
  r2 <- hd_risk(m = 1e8, gamma = 1, c = 0.5)
  expect_equal(r2$prob_overstatement, pcauchy(-1e8), tolerance = 1e-12)
  expect_equal(r2$prob_attenuation,
               pcauchy(1, 1e8, 1) - pcauchy(0, 1e8, 1), tolerance = 1e-6)
  expect_gt(r2$prob_attenuation, 0)
})

test_that("paired gap interval has near-nominal coverage and size", {
  skip_on_cran()
  p <- 5
  al <- c(0.5, 0.4, 0.3, 0, 0); be <- c(0.4, -0.3, 0, 0.3, 0)
  Sig <- 0.4^abs(outer(1:p, 1:p, "-"))
  gen <- function(n) {
    A <- rnorm(n); W <- matrix(rnorm(2 * n), n)
    M <- outer(A, al) + W %*% matrix(0.1, 2, p) +
      matrix(rnorm(n * p), n) %*% chol(Sig)
    Y <- 0.2 * A + drop(M %*% be) + drop(W %*% c(0.2, -0.1)) + rnorm(n)
    list(A = A, W = W, M = M, Y = Y)
  }
  B <- rep(1, p)
  truth <- hd_population(al, Sig, B, beta = be)$D_B
  B0 <- cbind(solve(Sig, al), c(1, 0, 0, 0, 0))   # exact: true gap is zero
  set.seed(7)
  res <- replicate(400, {
    d <- gen(400)
    g <- hd_gap_test(d$Y, d$A, d$M, list(mean = B, exact = B0), W = d$W)
    c(g$lower[1] <= truth && truth <= g$upper[1], g$p_value[2] < 0.05)
  })
  # 400 replicates: Monte Carlo SE about 0.011 at 95%. The paired interval
  # is mildly conservative here, as in the original study (93-98%).
  expect_gt(mean(res[1, ]), 0.91)
  expect_lt(mean(res[1, ]), 0.995)
  expect_lt(mean(res[2, ]), 0.09)
})

test_that("a score that discards the whole exposure direction is not 'exact'", {
  r <- hd_population(c(0, 0, 1), diag(c(1e14, 1, 1)), diag(3)[, 1:2],
                     beta = c(0, 0, 1))
  expect_equal(r$kappa, 1)
  expect_equal(r$kappa_B, 0)
  expect_equal(r$omega2, 1)
  expect_equal(r$IE_Z, 0)
  expect_equal(r$D_B, 1)
  expect_false(r$status %in% c("exact", "equivalent"))
})

test_that("a tiny Cauchy scale is not rounded to a point mass", {
  r <- hd_population(c(1, 0), diag(2), c(1e-10, 1))
  expect_equal(r$m, 1, tolerance = 1e-12)
  expect_equal(r$gamma, 1e-10, tolerance = 1e-6)
  rk <- hd_risk(r$m, r$gamma)
  expect_equal(rk$prob_complete_loss, 0)
  expect_equal(rk$prob_sign_reversal, 0.5, tolerance = 1e-6)
})

test_that("covariance symmetry is judged on the correlation scale", {
  S <- diag(c(1e12, 1, 1)); S[2, 3] <- 0.9
  expect_error(hd_population(c(0, 1, 0), S, c(0, 1, 0)), "symmetric")
  S2 <- diag(c(1e12, 1, 1)); S2[2, 3] <- S2[3, 2] <- 0.5
  expect_silent(hd_population(c(0, 1, 0), S2, c(0, 1, 0)))
  expect_error(hd_population(c(1, 0), diag(c(1, -1)), c(1, 0)),
               "positive diagonal")
})

test_that("hd_population matches a direct reference on random problems", {
  set.seed(60)
  for (i in 1:30) {
    p <- sample(3:7, 1); k <- sample(1:(p - 1), 1)
    A0 <- matrix(rnorm(p * p), p)
    S <- crossprod(A0) + diag(p)
    al <- rnorm(p); be <- rnorm(p); B <- matrix(rnorm(p * k), p, k)
    r <- hd_population(al, S, B, beta = be)
    Si <- solve(S)
    K <- solve(t(B) %*% S %*% B)
    PB <- B %*% K %*% t(B) %*% S
    u <- drop(t(diag(p) - PB) %*% al)
    expect_equal(r$kappa, drop(t(al) %*% Si %*% al), tolerance = 1e-8)
    expect_equal(r$kappa_B, drop(t(al) %*% B %*% K %*% t(B) %*% al),
                 tolerance = 1e-8)
    expect_equal(r$D_B, sum(u * be), tolerance = 1e-8)
    expect_equal(r$m, sum(al * u) / sum(al^2), tolerance = 1e-8)
    expect_equal(r$gamma, sqrt(sum(u^2) * sum(al^2) - sum(al * u)^2) /
                   sum(al^2), tolerance = 1e-6)
  }
})

test_that("information loss and gap are invariant to mediator units", {
  set.seed(61)
  for (i in 1:20) {
    p <- 5; k <- 2
    A0 <- matrix(rnorm(p * p), p)
    S <- crossprod(A0) + diag(p)
    al <- rnorm(p); be <- rnorm(p); B <- matrix(rnorm(p * k), p, k)
    d <- 10^runif(p, -6, 6)                    # units spanning 12 decades
    r1 <- hd_population(al, S, B, beta = be)
    r2 <- hd_population(d * al, S * outer(d, d), B / d, beta = be / d)
    expect_equal(r2$omega2, r1$omega2, tolerance = 1e-7)
    expect_equal(r2$kappa, r1$kappa, tolerance = 1e-7)
    expect_equal(r2$D_B, r1$D_B, tolerance = 1e-7)
    expect_equal(r2$status, r1$status)
  }
})

test_that("near-exact and ill-conditioned problems are labelled", {
  S <- diag(3)
  al <- c(1, 1e-10, 0)
  r <- hd_population(al, S, c(1, 0, 0))
  expect_equal(r$status, "near_exact")
  expect_gt(r$omega2, 0)
  S2 <- matrix(c(1, 1 - 1e-13, 0, 1 - 1e-13, 1, 0, 0, 0, 1), 3)
  r2 <- hd_population(c(1, 0, 0), S2, c(1, 0, 0))
  expect_equal(r2$status, "ill_conditioned")
})

test_that("hd_adequacy handles p much larger than n without a p x p matrix", {
  set.seed(62)
  n <- 60; p <- 3000
  A <- rbinom(n, 1, 0.5)
  M <- matrix(rnorm(n * p), n)
  M[, 1:10] <- M[, 1:10] + 0.8 * A
  a <- hd_adequacy(A, M, list(first10 = c(rep(1, 10), rep(0, p - 10))),
                   splits = 3, seed = 1)
  expect_equal(a$table$status, "kappa_not_estimable")
  expect_true(is.na(a$table$omega2))
  expect_true(is.finite(a$table$kappa_B))
})

test_that("QR keeps a valid nearly parallel whitened score direction", {
  Sigma <- diag(c(1, 1e-16, 1))
  alpha <- c(0, 1e-8, 0); beta <- c(0, 1e8, 0)
  B1 <- matrix(c(1, 1, 0, 1, -1, 0), nrow = 3)
  B2 <- diag(3)[, 1:2]                    # same span as B1
  r1 <- hd_population(alpha, Sigma, B1, beta)
  r2 <- hd_population(alpha, Sigma, B2, beta)
  for (r in list(r1, r2)) {
    expect_equal(r$kappa, 1, tolerance = 1e-10)
    expect_equal(r$kappa_B, 1, tolerance = 1e-8)
    expect_equal(r$omega2, 0, tolerance = 1e-8)
    expect_equal(r$IE_M, 1, tolerance = 1e-10)
    expect_equal(r$IE_Z, 1, tolerance = 1e-8)
    expect_equal(r$D_B, 0, tolerance = 1e-8)
  }
  expect_true(r1$status %in% c("exact", "near_exact"))
})
