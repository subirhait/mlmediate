test_that("dyn_impulse reproduces the archived smoke-test values", {
  r <- dyn_impulse(h = 1:2, phi_m = 0.55, rho_y = 0.65, b_w = 0.45,
                   a_w = 0.30)
  expect_equal(r$kappa, c(0.45, 0.54), tolerance = 1e-12)
  expect_equal(r$theta_total, c(0.135, 0.162), tolerance = 1e-12)
  expect_equal(r$theta_via_m, r$theta_total)
  expect_equal(r$theta_other, c(0, 0))
})

test_that("dyn_impulse matches the closed form without confounding", {
  h <- 1:6
  r <- dyn_impulse(h, phi_m = 0.55, rho_y = 0.65, b_w = 0.45)
  cf <- 0.45 * (0.65^h - 0.55^h) / (0.65 - 0.55)
  expect_equal(r$kappa, cf, tolerance = 1e-12)
  expect_true(all(is.na(r$theta_total)))
  expect_error(dyn_impulse(0, 0.5, 0.5, 0.5), "positive")
})

test_that("dyn_window reproduces V_n and the Theorem 3 formulas", {
  w <- dyn_window(4, rho = 0.6)
  expect_equal(w$V_n, 0.592, tolerance = 1e-12)
  w2 <- dyn_window(1:3, rho = 0, sigma2_w = 2)
  expect_equal(w2$V_n, 2 / (1:3))
  w3 <- dyn_window(8:4, rho = 0.6, beta_b = 0.55, beta_w = 0.30)
  expect_true(all(diff(w3$p_n) < 0))     # fewer occasions, smaller p(n)
  expect_true(all(diff(w3$beta_b_obs) < 0))
  expect_equal(w3$beta_b_obs,
               (0.55 + 0.30 * w3$V_n) / (1 + w3$V_n), tolerance = 1e-12)
})

test_that("dyn_window formulas agree with Monte Carlo", {
  skip_on_cran()
  set.seed(123)
  N <- 20000; n <- 5; rho <- 0.6
  B <- rnorm(N)
  W <- matrix(0, N, n)
  W[, 1] <- rnorm(N)
  for (t in 1:(n - 1)) W[, t + 1] <- rho * W[, t] + rnorm(N, sd = sqrt(1 - rho^2))
  U <- B + W
  V <- 0.55 * B + 0.30 * W + matrix(rnorm(N * n, sd = 0.7), N)
  ub <- rowMeans(U); vb <- rowMeans(V)
  p_mc <- mean((U - ub)^2) / mean((U - mean(U))^2)
  b_mc <- cov(ub, vb) / var(ub)
  f <- dyn_window(n, rho, beta_b = 0.55, beta_w = 0.30)
  expect_equal(p_mc, f$p_n, tolerance = 0.01)
  expect_equal(b_mc, f$beta_b_obs, tolerance = 0.02)
})

test_that("dyn_decompose satisfies the identities at every horizon", {
  d <- dyn_simulate(N = 300, T = 8, seed = 2)
  r <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:3)
  expect_equal(nrow(r), 3)
  expect_true(all(r$max_identity_error < 1e-10))
  expect_equal(r$a_pooled, r$p * r$a_W + (1 - r$p) * r$a_B, tolerance = 1e-10)
  expect_equal(r$b_pooled, r$q * r$b_W + (1 - r$q) * r$b_B, tolerance = 1e-10)
  expect_equal(r$A_h, r$P - r$T_P)
  # longer horizons have smaller risk sets
  expect_true(all(diff(r$n_rows) < 0))
})

test_that("dyn_decompose handles unbalanced panels and covariates", {
  d <- dyn_simulate(N = 200, T = 7, seed = 3)
  set.seed(1)
  d <- d[-sample(nrow(d), 150), ]
  d$z <- rnorm(nrow(d))
  r <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1,
                     covariates = "z")
  expect_true(r$max_identity_error < 1e-10)
  expect_error(dyn_decompose(rbind(d, d[1, ]), "id", "time", "x", "m", "y"),
               "once")
})

test_that("long-panel latent-state within path approaches kappa", {
  skip_on_cran()
  d <- dyn_simulate(N = 400, T = 120, seed = 4)
  # latent within-person states: no person intercepts
  r <- dyn_decompose(d, "id", "time", "x_w", "m_w", "y_w", horizons = 1)
  k <- dyn_impulse(1, 0.55, 0.65, 0.45)$kappa
  expect_lt(abs(r$b_pooled - k), 0.02)
  # center-first manifest within path is close in long panels
  r2 <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1)
  expect_lt(abs(r2$b_W_center_first - k), 0.02)
})

test_that("dyn_impulse separates paths that bypass the mediator", {
  r <- dyn_impulse(1:4, phi_m = 0.55, rho_y = 0.65, b_w = 0.45, a_w = 0.30,
                   phi_l = 0.4, c_x = 0.5, d_l = 0.2, e_l = 0.3)
  expect_equal(r$theta_total, r$theta_via_m + r$theta_other)
  expect_true(all(r$theta_other[-1] != 0))
  # with no L -> Y path, everything runs through M
  r0 <- dyn_impulse(1:4, 0.55, 0.65, 0.45, a_w = 0.30, phi_l = 0.4,
                    c_x = 0.5, d_l = 0.2, e_l = 0)
  expect_equal(r0$theta_other, rep(0, 4))
  # at h = 1, X_t -> L_{t+1} -> Y_{t+2} = c_x * e_l
  expect_equal(r$theta_other[1], 0.5 * 0.3, tolerance = 1e-12)
})

test_that("dyn_window validates parameters", {
  expect_error(dyn_window(4, rho = 1), "\\(-1, 1\\)")
  expect_error(dyn_window(4, rho = 0.5, sigma2_b = -1), "nonnegative")
  expect_error(dyn_window(4, rho = 0.5, sigma2_b = 0, sigma2_w = 0), "both zero")
  expect_error(dyn_window(0, rho = 0.5), "positive")
  expect_error(dyn_window(4, rho = 0.5, beta_b = 1), "both")
})

test_that("dyn_decompose splits A_h exactly", {
  d <- dyn_simulate(N = 250, T = 7, seed = 5)
  r <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:2)
  expect_equal(r$A_nonlinearity + r$A_weight_mismatch, r$A_h,
               tolerance = 1e-10)
})

test_that("common risk set aligns horizons", {
  d <- dyn_simulate(N = 200, T = 8, seed = 6)
  set.seed(2)
  d$y[sample(nrow(d), 120)] <- NA
  ra <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:3)
  rc <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:3,
                      risk_set = "common")
  expect_equal(length(unique(rc$n_rows)), 1L)
  expect_true(all(rc$n_rows <= ra$n_rows))
  expect_equal(attr(rc, "risk_set"), "common")
  # with a complete balanced panel the common set equals the longest horizon
  d2 <- dyn_simulate(N = 100, T = 8, seed = 7)
  ra2 <- dyn_decompose(d2, "id", "time", "x", "m", "y", horizons = 1:3)
  rc2 <- dyn_decompose(d2, "id", "time", "x", "m", "y", horizons = 1:3,
                       risk_set = "common")
  expect_equal(rc2$n_rows, rep(ra2$n_rows[3], 3))
  expect_equal(rc2$b_W[3], ra2$b_W[3])
})

test_that("dyn_decompose input checks", {
  d <- dyn_simulate(N = 50, T = 6, seed = 8)
  d1 <- d; d1$id[3] <- NA
  expect_error(dyn_decompose(d1, "id", "time", "x", "m", "y"), "missing")
  d2 <- d; d2$time[5] <- NA
  expect_error(dyn_decompose(d2, "id", "time", "x", "m", "y"), "missing")
  d3 <- d; d3$time <- d3$time + 0.5
  expect_error(dyn_decompose(d3, "id", "time", "x", "m", "y"), "integer")
  expect_error(dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 0),
               "positive")
})

test_that("a time-fixed treatment is rejected", {
  d <- dyn_simulate(N = 60, T = 5, seed = 9)
  d$x <- d$x_b           # treatment constant within person (e.g. an arm)
  expect_error(dyn_decompose(d, "id", "time", "x", "m", "y"),
               "does not vary within persons")
})

test_that("degenerate within-person variation gives a warning and NA", {
  d <- dyn_simulate(N = 60, T = 5, seed = 9)
  d$m <- d$m_b           # mediator constant within person
  d$y <- d$y_b
  expect_warning(r <- dyn_decompose(d, "id", "time", "x", "m", "y"),
                 "variation")
  expect_true(anyNA(c(r$b_W, r$b_B)))
})

test_that("anchors can be returned for auditing", {
  d <- dyn_simulate(N = 40, T = 6, seed = 10)
  r <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:2,
                     return_anchors = TRUE)
  an <- attr(r, "anchors")
  expect_equal(names(an), c("h1", "h2"))
  expect_equal(vapply(an, nrow, 1L), r$n_rows, ignore_attr = TRUE)
  expect_true(all(an$h2$time + 3 <= 6))
  expect_error(dyn_decompose(d, "id", "time", "x", "m", "x"), "distinct")
  expect_error(dyn_decompose(d, "id", "time", "x", "m", "y", horizons = Inf),
               "positive")
})

test_that("dyn_simulate validates inputs and returns latent parts", {
  d <- dyn_simulate(N = 5, T = 4, seed = 1)
  expect_equal(d$x, d$x_w + d$x_b)
  expect_equal(d$y, d$y_w + d$y_b)
  expect_error(dyn_simulate(N = 1), "N must")
  expect_error(dyn_simulate(T = 2), "T must")
})

test_that("center-first slopes are invariant to additive shifts", {
  d <- dyn_simulate(N = 150, T = 7, seed = 15)
  r1 <- dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:2)
  d2 <- d
  d2$x <- d2$x + 1e6; d2$m <- d2$m - 5e5; d2$y <- d2$y + 1e7
  r2 <- dyn_decompose(d2, "id", "time", "x", "m", "y", horizons = 1:2)
  expect_equal(r2$b_W_center_first, r1$b_W_center_first, tolerance = 1e-6)
  expect_equal(r2$a_W_center_first, r1$a_W_center_first, tolerance = 1e-6)
  expect_equal(r2$b_W, r1$b_W, tolerance = 1e-6)
})

test_that("nonfinite panel values are rejected", {
  d <- dyn_simulate(N = 30, T = 5, seed = 16)
  d1 <- d; d1$y[4] <- Inf
  expect_error(dyn_decompose(d1, "id", "time", "x", "m", "y"), "infinite")
  d2 <- d; d2$time[2] <- Inf
  expect_error(dyn_decompose(d2, "id", "time", "x", "m", "y"), "finite")
  expect_error(dyn_impulse(1, phi_m = c(0.5, 0.6), rho_y = 0.5, b_w = 0.4),
               "single finite")
})

test_that("impulse and window inputs must be finite scalars", {
  expect_error(dyn_impulse(Inf, 0.5, 0.5, 0.4), "finite")
  expect_error(dyn_window(Inf, rho = 0.5), "finite")
  expect_error(dyn_window(4, rho = 0.5, beta_b = c(1, 2), beta_w = 1),
               "single numbers")
})
