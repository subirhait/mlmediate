test_that("ml_distortion reproduces the supplement worked example", {
  d <- ml_distortion(a_w = 0.30, a_b = 0.50, b_w = 0.40, b_b = 0.70,
                     p = 0.70, q = 0.65)
  expect_equal(d$pooled, 0.18180, tolerance = 1e-10)
  expect_equal(d$reference, 0.18900, tolerance = 1e-10)
  expect_equal(d$distortion, -0.00720, tolerance = 1e-10)
  expect_equal(d$A_nonlinearity, -0.01260, tolerance = 1e-10)
  expect_equal(d$A_weight_mismatch, 0.00540, tolerance = 1e-10)
  expect_equal(d$A_nonlinearity + d$A_weight_mismatch, d$distortion)
  # b-path homogeneity removes both components
  d2 <- ml_distortion(0.30, 0.50, 0.40, 0.40, 0.70, 0.65)
  expect_equal(d2$distortion, 0)
  # a-path homogeneity leaves weight mismatch only
  d3 <- ml_distortion(0.30, 0.30, 0.40, 0.70, 0.70, 0.65)
  expect_equal(d3$A_nonlinearity, 0)
  expect_equal(d3$distortion, 0.00450, tolerance = 1e-10)
})

test_that("ml_distortion validates weights", {
  expect_error(ml_distortion(0.3, 0.5, 0.4, 0.7, 1.2, 0.5), "\\[0, 1\\]")
})

test_that("ml_decompose satisfies the pooled identities", {
  dat <- ml_simulate(J = 60, n = sample(4:20, 60, TRUE), seed = 10)
  fit <- ml_decompose(dat, "x", "m", "y", "cluster")
  e <- fit$estimates
  expect_s3_class(fit, "ml_decomp")
  expect_lt(abs(e[["a_identity_error"]]), 1e-10)
  expect_lt(abs(e[["b_identity_error"]]), 1e-10)
  expect_lt(abs(e[["theorem_error"]]), 1e-10)
  expect_equal(e[["IE_pooled"]], e[["a_pooled"]] * e[["b_pooled"]])
  expect_true(e[["p"]] > 0 && e[["p"]] < 1)
  expect_true(e[["q"]] > 0 && e[["q"]] < 1)
  expect_equal(fit$sample$J, 60)
  expect_output(print(fit), "Aggregation distortion")
  expect_true(is.data.frame(summary(fit)))
})

test_that("ml_decompose handles factor covariates and filtering", {
  dat <- ml_simulate(J = 50, n = 12, seed = 3)
  dat$z <- rnorm(nrow(dat))
  dat$g <- factor(sample(letters[1:3], nrow(dat), TRUE))
  dat$x[1:5] <- NA
  fit <- ml_decompose(dat, "x", "m", "y", "cluster", covariates = c("z", "g"),
                      min_cluster_size = 5)
  expect_equal(fit$sample$n_complete, nrow(dat) - 5)
  expect_lt(abs(fit$estimates[["theorem_error"]]), 1e-10)
  expect_error(ml_decompose(dat, "x", "m", "nope", "cluster"), "not found")
})

test_that("the fitted design reproduces the pooled effect on the surface", {
  fit <- ml_decompose(ml_simulate(J = 80, n = 10, seed = 4),
                      "x", "m", "y", "cluster")
  e <- fit$estimates
  d <- ml_distortion(e[["a_W"]], e[["a_B"]], e[["b_W"]], e[["b_B"]],
                     e[["p"]], e[["q"]])
  expect_equal(d$pooled, e[["IE_pooled"]], tolerance = 1e-10)
  expect_equal(d$distortion, e[["AD"]], tolerance = 1e-10)
})

test_that("ml_bounds equals brute-force extremes over the rectangle", {
  fit <- ml_decompose(ml_simulate(J = 80, n = 10, seed = 5),
                      "x", "m", "y", "cluster")
  b <- ml_bounds(fit, local_half_width = NULL)
  s <- ml_surface(fit, n_grid = 61)
  g <- s[s$p >= 0.3 - 1e-9 & s$p <= 0.9 + 1e-9 &
           s$q >= 0.3 - 1e-9 & s$q <= 0.9 + 1e-9, ]
  expect_equal(b$distortion_min, min(g$distortion), tolerance = 1e-10)
  expect_equal(b$distortion_max, max(g$distortion), tolerance = 1e-10)
  expect_equal(b$pooled_max, max(g$pooled), tolerance = 1e-10)
})

test_that("ml_bounds reproduces the ECLS-K:2011 manuscript bound", {
  # Point estimates from the multilevel paper's supplementary code output
  est <- c(p = 0.7231342357890495, q = 0.8962676959956569,
           a_W = 0.0997833105198343, a_B = 0.07071043442064086,
           b_W = 0.09031362907343297, b_B = 0.1385369699735214,
           IE_W = 0.009011792894007498, IE_B = 0.009796009330146977,
           IE_decomposed = 0.009228915576906043)
  obj <- structure(list(estimates = est), class = "ml_decomp")
  b <- ml_bounds(obj)
  expect_equal(b$abs_distortion_max[1], 0.00293, tolerance = 1e-3)
  expect_equal(b$abs_max_fraction_of_reference[1], 0.317, tolerance = 1e-2)
  d <- ml_distortion(est["a_W"], est["a_B"], est["b_W"], est["b_B"],
                     est["p"], est["q"])
  expect_equal(d$distortion, -0.00048519994223377924, tolerance = 1e-8)
  st <- ml_standardize(obj, r = 0.5)
  expect_equal(st$estimate, 0.009403901112077237, tolerance = 1e-10)
})

test_that("zero-distortion frontier has zero distortion (curve case)", {
  # Worked-example paths give an ordinary frontier curve
  obj <- structure(list(estimates = c(a_W = 0.30, a_B = 0.50, b_W = 0.40,
                                      b_B = 0.70)), class = "ml_decomp")
  fr <- ml_frontier(obj)
  expect_equal(attr(fr, "frontier_type"), "curve")
  expect_gt(nrow(fr), 10)
  d <- ml_distortion(0.30, 0.50, 0.40, 0.70, fr$p, fr$q)
  expect_lt(max(abs(d$distortion)), 1e-10)
})

test_that("ml_frontier handles degenerate geometries", {
  mk <- function(aw, ab, bw, bb) structure(
    list(estimates = c(a_W = aw, a_B = ab, b_W = bw, b_B = bb,
                       p = 0.5, q = 0.5, IE_decomposed = 1)),
    class = "ml_decomp")
  # equal b-paths: zero distortion everywhere
  f1 <- ml_frontier(mk(0.3, 0.5, 0.4, 0.4))
  expect_equal(attr(f1, "frontier_type"), "all")
  expect_equal(nrow(f1), 0)
  d <- ml_distortion(0.3, 0.5, 0.4, 0.4, runif(20), runif(20))
  expect_equal(d$distortion, rep(0, 20))
  # a(p*) = 0 and T(p*) = 0 requires a boundary design: with a_W = 0 the
  # pooled a-path and the reference both vanish at p = 1
  f2 <- ml_frontier(mk(0, 0.5, 0.4, 0.7))
  expect_true(attr(f2, "frontier_type") %in% c("vertical", "curve+vertical"))
  v <- f2[abs(f2$p - 1) < 1e-12, ]
  expect_equal(range(v$q), c(0, 1))
  # opposite-signed a-paths: the frontier reduces to the two corners
  f3 <- ml_frontier(mk(-0.8, 0.7, 0.2, 0.1))
  expect_equal(attr(f3, "frontier_type"), "points")
  expect_equal(as.matrix(f3[, c("p", "q")]),
               matrix(c(0, 1, 0, 1), 2, dimnames = list(NULL, c("p", "q"))))
  expect_equal(length(unique(f3$segment)), 2L)
})

test_that("the corners (0, 0) and (1, 1) are always on the frontier", {
  set.seed(5)
  for (i in 1:50) {
    v <- runif(4, -1, 1)
    d <- ml_distortion(v[1], v[2], v[3], v[4], c(0, 1), c(0, 1))
    expect_equal(d$distortion, c(0, 0), tolerance = 1e-14)
    fr <- ml_frontier(structure(list(estimates = c(a_W = v[1], a_B = v[2],
                                                   b_W = v[3], b_B = v[4])),
                                class = "ml_decomp"))
    expect_true(any(fr$p == 0 & fr$q == 0))
    expect_true(any(fr$p == 1 & fr$q == 1))
    expect_lt(max(abs(ml_distortion(v[1], v[2], v[3], v[4],
                                    fr$p, fr$q)$distortion)), 1e-10)
  }
})

test_that("ml_frontier does not depend on the units of the paths", {
  mk <- function(aw, ab, bw, bb) structure(
    list(estimates = c(a_W = aw, a_B = ab, b_W = bw, b_B = bb)),
    class = "ml_decomp")
  f1 <- ml_frontier(mk(0.1, 0.2, 1, 2))
  f2 <- ml_frontier(mk(1e-13, 2e-13, 1e13, 2e13))
  expect_equal(attr(f2, "frontier_type"), attr(f1, "frontier_type"))
  expect_false(attr(f2, "frontier_type") == "all")
  expect_equal(f2$q, f1$q, tolerance = 1e-10)
  # A(p, q) = (b_W - b_B) {a(p) q - p a_W} = -1e13 * 1e-13 = -1
  expect_equal(ml_distortion(1e-13, 2e-13, 1e13, 2e13, 0.5, 1)$distortion,
               -1, tolerance = 1e-10)
})

test_that("plot handles an identically zero surface", {
  obj <- structure(list(estimates = c(a_W = 0.3, a_B = 0.5, b_W = 0.4,
                                      b_B = 0.4, p = 0.6, q = 0.7,
                                      IE_decomposed = 0.15)),
                   class = "ml_decomp")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(s <- plot(obj, n_grid = 11))
  expect_equal(max(abs(s$distortion)), 0)
})

test_that("SPI is diagonal; SPI_2d measures each zero on its own axis", {
  dat <- ml_simulate(J = 80, n = 10, a_w = 0.3, a_b = -0.4, b_w = 0.4,
                     b_b = 0.3, seed = 11)
  fit <- ml_decompose(dat, "x", "m", "y", "cluster")
  e <- fit$estimates
  in01 <- function(z) is.finite(z) && z >= 0 && z <= 1
  fr <- c(e[["a_zero_weight"]], e[["b_zero_weight"]])
  fr <- fr[vapply(fr, in01, TRUE)]
  expect_true(length(fr) >= 1)
  expect_equal(e[["SPI"]], min(abs(e[["p"]] - fr)))
  d2 <- c(if (in01(e[["a_zero_weight"]])) abs(e[["p"]] - e[["a_zero_weight"]]) else Inf,
          if (in01(e[["b_zero_weight"]])) abs(e[["q"]] - e[["b_zero_weight"]]) else Inf)
  expect_equal(e[["SPI_2d"]], min(d2))
})

test_that("ml_boot runs and its intervals contain the estimates", {
  fit <- ml_decompose(ml_simulate(J = 40, n = 8, seed = 7),
                      "x", "m", "y", "cluster")
  bt <- ml_boot(fit, R = 49, seed = 1)
  expect_s3_class(bt, "ml_boot")
  expect_equal(bt$n_success, 49)
  s <- bt$summary
  expect_true(all(c("IE_pooled", "AD", "p", "q") %in% s$quantity))
  ie <- s[s$quantity == "IE_pooled", ]
  expect_true(ie$lower <= ie$upper)
  reps <- bt$replicates[, "IE_pooled"]
  expect_equal(c(ie$lower, ie$upper),
               unname(quantile(reps, c(0.025, 0.975))))
  expect_equal(bt$n_attempted, 49)
  expect_equal(bt$n_failed, 0)
  expect_equal(bt$failure_rate, 0)
  st <- ml_standardize(fit, r = c(0, 1), boot = bt)
  expect_equal(st$estimate[1], fit$estimates[["IE_B"]])
  expect_true(all(c("lower", "upper") %in% names(st)))
  expect_output(print(bt), "Cluster bootstrap")
  # reproducible with the same seed
  bt2 <- ml_boot(fit, R = 49, seed = 1)
  expect_equal(bt$replicates, bt2$replicates)
})

test_that("plot method returns the surface", {
  fit <- ml_decompose(ml_simulate(J = 40, n = 8, seed = 8),
                      "x", "m", "y", "cluster")
  pdf(NULL)
  s <- plot(fit, n_grid = 21)
  dev.off()
  expect_equal(nrow(s), 21^2)
})

test_that("seed arguments do not change the caller's RNG stream", {
  set.seed(42)
  ref <- runif(3)
  set.seed(42)
  invisible(ml_simulate(J = 10, n = 5, seed = 1))
  invisible(dyn_simulate(N = 10, T = 4, seed = 1))
  expect_equal(runif(3), ref)
})

test_that("ml_boot reports and warns about failed replicates", {
  # Three singleton clusters and one cluster of three: about a third of
  # resamples draw only singletons and have no within-cluster variation.
  set.seed(1)
  dat <- data.frame(cluster = c(1, 2, 3, 4, 4, 4),
                    x = rnorm(6), m = rnorm(6), y = rnorm(6))
  fit <- ml_decompose(dat, "x", "m", "y", "cluster")
  expect_warning(bt <- ml_boot(fit, R = 60, seed = 3), "failed")
  expect_gt(bt$n_failed, 0)
  expect_equal(bt$n_success + bt$n_failed, bt$n_attempted)
  expect_equal(sum(bt$failure_reasons), bt$n_failed)
  expect_equal(nrow(bt$replicates), bt$n_success)
})

test_that("ml argument validation", {
  expect_error(ml_distortion(0.3, 0.5, 0.4, 0.7, NA, 0.5), "p and q")
  expect_error(ml_distortion(0.3, 0.5, 0.4, 0.7, NA_real_, 0.5), "non-missing")
  expect_error(ml_distortion(0.3, 0.5, 0.4, 0.7, numeric(0), 0.5), "non-empty")
  expect_error(ml_distortion(0.3, 0.5, 0.4, 0.7, "a", 0.5), "numeric")
  expect_error(ml_distortion(0.3, 0.5, 0.4, 0.7, c(.1, .2, .3), c(.1, .2)),
               "same length")
  expect_error(ml_distortion(c(0.3, 0.2), 0.5, 0.4, 0.7, 0.5, 0.5),
               "single number")
  fit <- ml_decompose(ml_simulate(J = 30, n = 6, seed = 12),
                      "x", "m", "y", "cluster")
  expect_error(ml_boot(fit, R = 0), "R must")
  expect_error(ml_boot(fit, R = 10, conf = 1), "conf")
  expect_error(ml_standardize(fit, r = NA), "\\[0, 1\\]")
  expect_error(ml_bounds(fit, p_range = c(-0.1, 0.5)), "\\[0, 1\\]")
  expect_error(ml_simulate(J = 2), "J must")
  expect_error(ml_simulate(icc_x = 1), "icc_x")
})

test_that("ml_boot gives existence frequencies, not intervals, for SPI", {
  fit <- ml_decompose(ml_simulate(J = 40, n = 8, a_w = 0.3, a_b = -0.4,
                                  seed = 13), "x", "m", "y", "cluster")
  bt <- ml_boot(fit, R = 39, seed = 2)
  sp <- bt$summary[bt$summary$quantity %in% c("SPI", "SPI_2d"), ]
  expect_true(all(is.na(sp$lower) & is.na(sp$upper) & is.na(sp$boot_se)))
  expect_true(all(sp$finite_share >= 0 & sp$finite_share <= 1))
  expect_error(ml_boot(fit, R = 5, tol = -1), "tol")
  expect_error(ml_boot(fit, R = 5, max_fail_rate = 2), "max_fail_rate")
})

test_that("infinite values are rejected", {
  dat <- ml_simulate(J = 20, n = 5, seed = 14)
  dat$y[3] <- Inf
  expect_error(ml_decompose(dat, "x", "m", "y", "cluster"), "infinite")
})

test_that("a tiny nonzero a-path is not treated as zero", {
  obj <- structure(list(estimates = c(a_W = 1e-13, a_B = 1, b_W = 1e14,
                                      b_B = 0)), class = "ml_decomp")
  fr <- ml_frontier(obj)
  expect_false(grepl("vertical", attr(fr, "frontier_type")))
  expect_equal(ml_distortion(1e-13, 1, 1e14, 0, 1, 0)$distortion, -10,
               tolerance = 1e-10)
  # convex combination keeps the small endpoint exactly
  expect_equal(ml_distortion(1e-13, 1, 1, 1, 1, 1)$a_p, 1e-13)
})

test_that("ml_standardize rejects a bootstrap from another fit", {
  f1 <- ml_decompose(ml_simulate(J = 30, n = 6, seed = 20), "x", "m", "y",
                     "cluster")
  f2 <- ml_decompose(ml_simulate(J = 30, n = 6, seed = 21), "x", "m", "y",
                     "cluster")
  b1 <- ml_boot(f1, R = 19, seed = 1)
  expect_error(ml_standardize(f2, r = 0.5, boot = b1), "not computed from")
  expect_silent(ml_standardize(f1, r = 0.5, boot = b1))
})

test_that("ml_decompose validates roles, settings, and residual variation", {
  dat <- ml_simulate(J = 30, n = 6, seed = 22)
  expect_error(ml_decompose(dat, "x", "x", "y", "cluster"), "distinct")
  expect_error(ml_decompose(dat, "x", "m", "y", "cluster", covariates = "m"),
               "distinct")
  expect_error(ml_decompose(dat, "x", "m", "y", "cluster", standardize = NA),
               "TRUE or FALSE")
  expect_error(ml_decompose(dat, "x", "m", "y", "cluster", tol = 0), "tol")
  expect_error(ml_decompose(dat, "x", "m", "y", "cluster",
                            min_cluster_size = 0), "min_cluster_size")
  dat$z <- dat$x
  expect_error(ml_decompose(dat, "x", "m", "y", "cluster", covariates = "z"),
               "no variation left")
  dat$m2 <- 2 * dat$x
  expect_error(ml_decompose(dat, "x", "m2", "y", "cluster"),
               "no variation left")
})

test_that("opposite-signed a-paths give only the two corners, analytically", {
  for (v in list(c(-1e-13, 1), c(1e-200, -1e-200), c(-0.8, 0.7))) {
    obj <- structure(list(estimates = c(a_W = v[1], a_B = v[2], b_W = 1e14,
                                        b_B = 0)), class = "ml_decomp")
    fr <- ml_frontier(obj)
    expect_equal(attr(fr, "frontier_type"), "points")
    expect_equal(fr$p, c(0, 1)); expect_equal(fr$q, c(0, 1))
    expect_equal(ml_distortion(v[1], v[2], 1e14, 0, fr$p, fr$q)$distortion,
                 c(0, 0))
  }
  # the snapped design of the review is not on the frontier
  expect_equal(ml_distortion(-1e-13, 1, 1e14, 0, 0.5, 0)$distortion, 5,
               tolerance = 1e-10)
})

test_that("bootstrap provenance uses the data, not only the estimates", {
  dat <- ml_simulate(J = 25, n = 6, seed = 30)
  dup <- dat
  dup$cluster <- dup$cluster + 1000          # every cluster duplicated
  both <- rbind(dat, dup)
  f1 <- ml_decompose(dat, "x", "m", "y", "cluster")
  f2 <- ml_decompose(both, "x", "m", "y", "cluster")
  expect_equal(f1$estimates[c("a_W", "a_B", "b_W", "b_B", "p", "q")],
               f2$estimates[c("a_W", "a_B", "b_W", "b_B", "p", "q")],
               tolerance = 1e-10)
  b1 <- ml_boot(f1, R = 19, seed = 1)
  expect_error(ml_standardize(f2, boot = b1), "not computed from this fit")
})

test_that("ml_bounds validates local_half_width; boot keeps error text", {
  fit <- ml_decompose(ml_simulate(J = 20, n = 5, seed = 31), "x", "m", "y",
                      "cluster")
  expect_error(ml_bounds(fit, local_half_width = -0.1), "local_half_width")
  expect_error(ml_bounds(fit, local_half_width = c(0.1, 0.2)),
               "local_half_width")
  expect_error(ml_bounds(fit, local_half_width = Inf), "local_half_width")
  set.seed(1)
  dat <- data.frame(cluster = c(1, 2, 3, 4, 4, 4),
                    x = rnorm(6), m = rnorm(6), y = rnorm(6))
  f <- ml_decompose(dat, "x", "m", "y", "cluster")
  bt <- suppressWarnings(ml_boot(f, R = 40, seed = 3))
  expect_true(length(bt$failure_reasons) >= 1)
})
