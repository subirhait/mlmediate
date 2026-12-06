# Multilevel module: what a pooled product-of-coefficients indirect effect
# estimates in clustered data, and how far it is from a level-respecting
# reference.

#' Aggregation distortion from level-specific paths
#'
#' Path-level calculator for the two-weight geometry. Given within- and
#' between-level paths and the two design weights, returns the pooled
#' indirect effect, the treatment-weighted level-respecting reference, the
#' aggregation distortion, and its exact split into a nonlinearity part and
#' a weight-mismatch part.
#'
#' With \eqn{a(p) = p a_W + (1-p) a_B} and \eqn{b(q) = q b_W + (1-q) b_B},
#' the pooled indirect effect is \eqn{a(p) b(q)} and the reference is
#' \eqn{T(p) = p a_W b_W + (1-p) a_B b_B}. The distortion
#' \eqn{A = a(p) b(q) - T(p)} splits exactly as
#' \deqn{A_{nl} = -p(1-p)(a_W - a_B)(b_W - b_B),}
#' \deqn{A_{wt} = -\bar a (p - q)(b_W - b_B),}
#' with \eqn{\bar a = a(p)}.
#'
#' @param a_w,a_b Within- and between-level treatment-to-mediator paths.
#' @param b_w,b_b Within- and between-level mediator-to-outcome paths.
#' @param p Within-level weight of the (residualized) treatment; numeric
#'   vector with values in \[0, 1\].
#' @param q Within-level weight of the residualized mediator; recycled
#'   against `p`.
#' @return A data frame with one row per `(p, q)` pair and columns `p`,
#'   `q`, `a_p`, `b_q`, `pooled`, `reference`, `distortion`,
#'   `A_nonlinearity`, and `A_weight_mismatch`.
#' @examples
#' # Worked example from the supplement of the multilevel paper:
#' ml_distortion(a_w = 0.30, a_b = 0.50, b_w = 0.40, b_b = 0.70,
#'               p = 0.70, q = 0.65)
#' @export
ml_distortion <- function(a_w, a_b, b_w, b_b, p, q) {
  paths <- c(a_w, a_b, b_w, b_b)
  if (length(paths) != 4L) {
    stop("a_w, a_b, b_w, and b_b must each be a single number.",
         call. = FALSE)
  }
  .check_finite(paths, "The path coefficients")
  a_w <- unname(a_w); a_b <- unname(a_b); b_w <- unname(b_w); b_b <- unname(b_b)
  if (!is.numeric(p) || !is.numeric(q) || !length(p) || !length(q)) {
    stop("p and q must be non-empty numeric vectors.", call. = FALSE)
  }
  if (length(p) != length(q) && min(length(p), length(q)) != 1L) {
    stop("p and q must have the same length, or one must have length 1.",
         call. = FALSE)
  }
  if (anyNA(p) || anyNA(q) || any(p < 0 | p > 1) || any(q < 0 | q > 1)) {
    stop("p and q must be non-missing and lie in [0, 1].", call. = FALSE)
  }
  n <- max(length(p), length(q))
  p <- rep_len(unname(p), n)
  q <- rep_len(unname(q), n)
  # convex combinations keep small endpoint values exact
  a_p <- p * a_w + (1 - p) * a_b
  b_q <- q * b_w + (1 - q) * b_b
  pooled <- a_p * b_q
  reference <- p * a_w * b_w + (1 - p) * a_b * b_b
  A_nl <- -p * (1 - p) * (a_w - a_b) * (b_w - b_b)
  A_wt <- -a_p * (p - q) * (b_w - b_b)
  data.frame(p = p, q = q, a_p = a_p, b_q = b_q, pooled = pooled,
             reference = reference, distortion = pooled - reference,
             A_nonlinearity = A_nl, A_weight_mismatch = A_wt)
}

# ---------------------------------------------------------------------------
# Data preparation
# ---------------------------------------------------------------------------

.ml_prepare <- function(data, treatment, mediator, outcome, cluster,
                        covariates, min_cluster_size) {
  data <- as.data.frame(data)
  roles <- c(treatment, mediator, outcome, cluster)
  if (length(roles) != 4L || !is.character(roles) || anyNA(roles)) {
    stop("treatment, mediator, outcome, and cluster must each be a single ",
         "column name.", call. = FALSE)
  }
  if (anyDuplicated(roles) || any(roles %in% covariates)) {
    stop("treatment, mediator, outcome, cluster, and covariates must be ",
         "distinct columns.", call. = FALSE)
  }
  vars <- c(roles, covariates)
  .check_names(data, vars)
  n_input <- nrow(data)

  keep <- stats::complete.cases(data[, vars, drop = FALSE])
  d <- data[keep, vars, drop = FALSE]
  d[[cluster]] <- as.character(d[[cluster]])

  sizes <- table(d[[cluster]])
  ok <- names(sizes)[sizes >= min_cluster_size]
  d <- d[d[[cluster]] %in% ok, , drop = FALSE]
  if (!nrow(d)) stop("No observations remain after filtering.", call. = FALSE)

  for (v in c(treatment, mediator, outcome)) {
    if (!is.numeric(d[[v]])) {
      stop("Treatment, mediator, and outcome must be numeric.", call. = FALSE)
    }
    if (any(is.infinite(d[[v]]))) {
      stop("Column '", v, "' contains infinite values.", call. = FALSE)
    }
  }
  if (length(covariates)) {
    f <- stats::as.formula(paste("~", paste(sprintf("`%s`", covariates),
                                           collapse = " + ")))
    C <- stats::model.matrix(f, data = d)
    if (any(!is.finite(C))) {
      stop("Covariates must have finite values.", call. = FALSE)
    }
  } else {
    C <- matrix(1, nrow(d), 1, dimnames = list(NULL, "(Intercept)"))
  }

  cl <- d[[cluster]]
  J <- length(unique(cl))
  if (J < 3L) stop("At least three clusters are required.", call. = FALSE)

  list(D = as.numeric(d[[treatment]]), M = as.numeric(d[[mediator]]),
       Y = as.numeric(d[[outcome]]), C = C, cl = cl,
       n_input = n_input, n_complete = sum(keep), N = nrow(d), J = J)
}

# ---------------------------------------------------------------------------
# Identity-consistent core estimator
# ---------------------------------------------------------------------------

# Residualize first on covariates, then decompose. Between-cluster paths in
# the pooled identities are person-weighted; cluster-weighted paths are
# reported separately as a diagnostic.
.ml_core <- function(D, M, Y, C, cl, standardize = TRUE) {
  if (standardize) {
    D <- .z(D); M <- .z(M); Y <- .z(Y)
  }
  Dt <- .resid(D, C)
  Mt <- .resid(M, C)
  Yt <- .resid(Y, C)

  # a-path
  D_B <- .gmean(Dt, cl)
  D_W <- Dt - D_B
  p <- sum(D_W^2) / (sum(D_W^2) + sum(D_B^2))
  a_W <- .slope0(D_W, Mt, ref = sum(Dt^2))
  a_B <- .slope0(D_B, Mt, ref = sum(Dt^2))
  a_pool <- .slope0(Dt, Mt)
  a_B_cl <- .cluster_slope(Dt, Mt, cl)

  # b-path by Frisch-Waugh-Lovell: residualize on the treatment
  XD <- cbind(1, Dt)
  M_perp <- .resid(Mt, XD)
  Y_perp <- .resid(Yt, XD)
  M_B <- .gmean(M_perp, cl)
  M_W <- M_perp - M_B
  q <- sum(M_W^2) / (sum(M_W^2) + sum(M_B^2))
  b_W <- .slope0(M_W, Y_perp, ref = sum(M_perp^2))
  b_B <- .slope0(M_B, Y_perp, ref = sum(M_perp^2))
  b_pool <- .slope0(M_perp, Y_perp)
  b_B_cl <- .cluster_slope(M_perp, Y_perp, cl)

  a_identity_error <- p * a_W + (1 - p) * a_B - a_pool
  b_identity_error <- q * b_W + (1 - q) * b_B - b_pool

  IE_W <- a_W * b_W
  IE_B <- a_B * b_B
  IE_B_cl <- a_B_cl * b_B_cl
  IE_pool <- a_pool * b_pool
  IE_dec <- p * IE_W + (1 - p) * IE_B
  AD <- IE_pool - IE_dec
  PD <- if (abs(IE_dec) < 1e-12) NA_real_ else 100 * abs(AD) / abs(IE_dec)

  da <- a_W - a_B
  db <- b_W - b_B
  A_nl <- -p * (1 - p) * da * db
  A_wt <- -(p * a_W + (1 - p) * a_B) * (p - q) * db
  theorem_error <- AD - (A_nl + A_wt)

  wW <- abs(p * IE_W)
  wB <- abs((1 - p) * IE_B)
  MDI_W <- if (wW + wB > 0) wW / (wW + wB) else NA_real_

  grad_p <- da * (b_B + q * db)
  grad_q <- db * (a_B + p * da)
  scale <- abs(IE_W) + abs(IE_B)
  DSI_2 <- if (scale < 1e-12) NA_real_ else sqrt(grad_p^2 + grad_q^2) / scale

  a_zero <- if (abs(da) < 1e-12) NA_real_ else -a_B / da
  b_zero <- if (abs(db) < 1e-12) NA_real_ else -b_B / db
  in01 <- function(z) is.finite(z) && z >= 0 && z <= 1
  # Diagonal SPI (Definition 8 of the multilevel supplement): restrict the
  # design to p = q = w; the pooled product changes sign where a(w) = 0 or
  # b(w) = 0; distance is measured from the realized treatment weight.
  fr <- c(a_zero, b_zero)
  fr <- fr[vapply(fr, in01, TRUE)]
  SPI <- if (length(fr)) min(abs(p - fr)) else NA_real_
  # Two-dimensional version: the a-path changes sign on the line p = a_zero
  # and the b-path on the line q = b_zero, so each is measured on its own
  # axis.
  d2 <- c(if (in01(a_zero)) abs(p - a_zero) else Inf,
          if (in01(b_zero)) abs(q - b_zero) else Inf)
  SPI_2d <- if (all(is.infinite(d2))) NA_real_ else min(d2)

  # Pooled direct path (coefficient of the treatment given the mediator)
  direct_pool <- unname(stats::lm.fit(cbind(1, Dt, Mt), Yt)$coefficients[2])

  c(p = p, q = q, Delta = p - q,
    a_W = a_W, a_B = a_B, a_B_cluster = a_B_cl, a_pooled = a_pool,
    b_W = b_W, b_B = b_B, b_B_cluster = b_B_cl, b_pooled = b_pool,
    IE_W = IE_W, IE_B = IE_B, IE_B_cluster = IE_B_cl,
    IE_B_person_minus_cluster = IE_B - IE_B_cl,
    IE_pooled = IE_pool, IE_decomposed = IE_dec, AD = AD, PD = PD,
    A_nonlinearity = A_nl, A_weight_mismatch = A_wt,
    MDI_W = MDI_W, MDI_B = if (is.na(MDI_W)) NA_real_ else 1 - MDI_W,
    DSI_2 = DSI_2, hessian_abs_eigenvalue = abs(da * db),
    a_zero_weight = a_zero, b_zero_weight = b_zero, SPI = SPI,
    SPI_2d = SPI_2d,
    cross_level_suppression = as.numeric(sign(IE_W) != sign(IE_B)),
    direct_pooled = direct_pool,
    a_identity_error = a_identity_error,
    b_identity_error = b_identity_error,
    theorem_error = theorem_error)
}

# Cluster-weighted between slope: one row per cluster, ordinary regression.
.cluster_slope <- function(x, y, cl) {
  mx <- tapply(x, cl, mean)
  my <- tapply(y, cl, mean)
  if (length(mx) < 3L || stats::var(mx) <= 0) return(NA_real_)
  unname(stats::coef(stats::lm.fit(cbind(1, mx), my))[2])
}

.icc1 <- function(x, cl) {
  cl <- factor(cl)
  J <- nlevels(cl)
  N <- length(x)
  if (J < 2L || N <= J) return(NA_real_)
  n_j <- as.numeric(table(cl))
  means <- tapply(x, cl, mean)
  ms_b <- sum(n_j * (means - mean(x))^2) / (J - 1)
  ms_w <- sum((x - .gmean(x, cl))^2) / (N - J)
  n0 <- (N - sum(n_j^2) / N) / (J - 1)
  tau2 <- max((ms_b - ms_w) / n0, 0)
  tau2 / (tau2 + ms_w)
}

#' Decompose a pooled indirect effect in clustered data
#'
#' Fits the identity-consistent within-between decomposition of a 1-1-1
#' product-of-coefficients mediation model. Covariates are residualized out
#' first; the treatment and the treatment-residualized mediator are then
#' split into within-cluster deviations and person-weighted cluster means.
#' The pooled a- and b-paths are exactly
#' \eqn{a_{pool} = p a_W + (1-p) a_B} and \eqn{b_{pool} = q b_W + (1-q) b_B},
#' where \eqn{p} and \eqn{q} are the within-level variance shares of the
#' residualized treatment and the residualized mediator. Both identities and
#' the distortion split are verified numerically, and the function stops if
#' any of them fails.
#'
#' @param data A data frame.
#' @param treatment,mediator,outcome,cluster Column names (strings).
#' @param covariates Optional character vector of covariate names. Factors
#'   are expanded with [stats::model.matrix()].
#' @param standardize Standardize treatment, mediator, and outcome before
#'   fitting (default `TRUE`), so effects are on the standardized scale.
#' @param min_cluster_size Drop clusters with fewer complete rows than this.
#' @param tol Tolerance for the identity checks.
#' @return An object of class `ml_decomp` with elements `estimates` (named
#'   numeric vector), `icc_treatment`, `sample`, `settings`, and the prepared
#'   data used by [ml_boot()]. Besides the weights, paths, indirect effects,
#'   and distortion components, `estimates` contains secondary diagnostics:
#'   `MDI_W` (share of the reference carried by the within level), `DSI_2`
#'   (norm of the surface gradient at the fitted design, relative to
#'   \eqn{|IE_W| + |IE_B|}), `a_zero_weight` and `b_zero_weight` (weights
#'   at which the pooled a- or b-path is zero), `SPI` (the diagonal
#'   suppression-proximity index of the multilevel paper: on the diagonal
#'   \eqn{p = q = w}, the distance from \eqn{\hat p} to the nearest
#'   \eqn{w} in \[0, 1\] where the pooled product changes sign), and
#'   `SPI_2d` (the two-dimensional analogue, measuring the a-path zero
#'   along \eqn{p} and the b-path zero along \eqn{q}). The SPIs are `NA`
#'   when no admissible sign-reversal frontier exists; they are nonregular,
#'   so report them with the bootstrap frequency with which a frontier
#'   exists rather than with an ordinary interval.
#' @seealso [ml_boot()], [ml_surface()], [ml_bounds()], [ml_standardize()],
#'   [ml_distortion()].
#' @examples
#' dat <- ml_simulate(J = 80, n = 15, seed = 1)
#' fit <- ml_decompose(dat, "x", "m", "y", "cluster")
#' fit
#' @export
ml_decompose <- function(data, treatment, mediator, outcome, cluster,
                         covariates = NULL, standardize = TRUE,
                         min_cluster_size = 1L, tol = 1e-8) {
  if (!is.logical(standardize) || length(standardize) != 1L ||
      is.na(standardize)) {
    stop("standardize must be TRUE or FALSE.", call. = FALSE)
  }
  min_cluster_size <- .check_count(min_cluster_size, "min_cluster_size")
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tol must be a single positive number.", call. = FALSE)
  }
  prep <- .ml_prepare(data, treatment, mediator, outcome, cluster,
                      covariates, min_cluster_size)
  # The paths are undefined if covariates (or, for the mediator, the
  # treatment) explain essentially all of a regressor's variation.
  ss <- function(x) sum((x - mean(x))^2)
  Dt <- .resid(prep$D, prep$C)
  if (ss(prep$D) == 0 || sum(Dt^2) <= 1e-10 * ss(prep$D)) {
    stop("The treatment has no variation left after adjusting for the ",
         "covariates.", call. = FALSE)
  }
  Mt <- .resid(prep$M, prep$C)
  Mp <- .resid(Mt, cbind(1, Dt))
  if (ss(prep$M) == 0 || sum(Mp^2) <= 1e-10 * ss(prep$M)) {
    stop("The mediator has no variation left after adjusting for the ",
         "covariates and the treatment.", call. = FALSE)
  }
  est <- .ml_core(prep$D, prep$M, prep$Y, prep$C, prep$cl, standardize)
  errs <- abs(est[c("a_identity_error", "b_identity_error", "theorem_error")])
  if (any(!is.finite(errs)) || any(errs > tol)) {
    stop("Identity check failed (max error ", signif(max(errs), 3),
         "). Check for degenerate within- or between-cluster variation.",
         call. = FALSE)
  }
  Dt <- .resid(if (standardize) .z(prep$D) else prep$D, prep$C)
  sizes <- as.numeric(table(prep$cl))
  out <- list(
    estimates = est,
    icc_treatment = .icc1(Dt, prep$cl),
    sample = list(n_input = prep$n_input, n_complete = prep$n_complete,
                  N = prep$N, J = prep$J, min_size = min(sizes),
                  median_size = stats::median(sizes), max_size = max(sizes),
                  harmonic_mean_size = 1 / mean(1 / sizes),
                  cv_size = stats::sd(sizes) / mean(sizes)),
    settings = list(treatment = treatment, mediator = mediator,
                    outcome = outcome, cluster = cluster,
                    covariates = covariates, standardize = standardize,
                    min_cluster_size = min_cluster_size),
    prepared = prep,
    fingerprint = .fingerprint(list(prep[c("D", "M", "Y", "C", "cl")],
                                    standardize)),
    call = match.call()
  )
  class(out) <- "ml_decomp"
  out
}

#' @export
print.ml_decomp <- function(x, digits = 5, ...) {
  e <- x$estimates
  s <- x$sample
  cat("Multilevel aggregation decomposition (mlmediate)\n")
  cat(sprintf("  N = %d, J = %d clusters (median size %g)\n",
              s$N, s$J, s$median_size))
  cat(sprintf("  Design weights: p = %s (treatment), q = %s (mediator), p - q = %s\n",
              .fmt(e["p"], 3), .fmt(e["q"], 3), .fmt(e["Delta"], 3)))
  tab <- data.frame(
    within = c(e["a_W"], e["b_W"], e["IE_W"]),
    between = c(e["a_B"], e["b_B"], e["IE_B"]),
    pooled = c(e["a_pooled"], e["b_pooled"], e["IE_pooled"]),
    row.names = c("a path", "b path", "indirect"))
  print(signif(tab, digits))
  cat(sprintf("  Level-respecting reference p*IE_W + (1-p)*IE_B = %s\n",
              signif(e["IE_decomposed"], digits)))
  cat(sprintf("  Aggregation distortion AD = %s (%s%% of reference)\n",
              signif(e["AD"], digits), .fmt(e["PD"], 2)))
  cat(sprintf("    nonlinearity = %s, weight mismatch = %s\n",
              signif(e["A_nonlinearity"], digits),
              signif(e["A_weight_mismatch"], digits)))
  invisible(x)
}

#' @export
summary.ml_decomp <- function(object, ...) {
  e <- object$estimates
  keep <- setdiff(names(e), c("a_identity_error", "b_identity_error",
                              "theorem_error"))
  data.frame(quantity = keep, estimate = unname(e[keep]),
             stringsAsFactors = FALSE)
}

#' @export
coef.ml_decomp <- function(object, ...) object$estimates

# ---------------------------------------------------------------------------
# Cluster bootstrap
# ---------------------------------------------------------------------------

#' Cluster bootstrap for the multilevel decomposition
#'
#' Resamples whole clusters with replacement and refits the full
#' decomposition in every replicate. A cluster drawn more than once is
#' treated as distinct clusters, so within-cluster deviations are not
#' pooled across copies.
#'
#' A replicate fails if the refit errors (for example, a resample with too
#' few clusters or no within-cluster variation), returns a non-finite
#' indirect effect, or violates the pooled identities by more than `tol`.
#' Failed replicates are dropped and counted; a warning is issued when the
#' failure rate exceeds `max_fail_rate`, because dropping failures can bias
#' the interval toward well-behaved resamples.
#'
#' @param object An `ml_decomp` object.
#' @param R Number of bootstrap replicates.
#' @param conf Confidence level for percentile intervals.
#' @param seed Optional random seed.
#' @param tol Tolerance for the identity checks within each replicate.
#' @param max_fail_rate Failure rate above which a warning is issued.
#' @return An object of class `ml_boot` with `summary` (data frame of
#'   estimate, bootstrap SE, percentile limits, the number of finite
#'   replicates, and `finite_share`, their share of successful replicates).
#'   For the nonregular quantities `SPI`, `SPI_2d`, `a_zero_weight`, and
#'   `b_zero_weight` no SE or interval is given; `finite_share` is then the
#'   bootstrap frequency with which the quantity exists (for the zero
#'   weights, with which they fall inside \[0, 1\]). The object also has
#'   `replicates` (matrix of successful replicates),
#'   `n_attempted`, `n_success`, `n_failed`, `failure_rate`,
#'   `failure_reasons` (table of reasons, including the error messages of
#'   failed refits), and `conf`.
#' @examples
#' dat <- ml_simulate(J = 60, n = 10, seed = 2)
#' fit <- ml_decompose(dat, "x", "m", "y", "cluster")
#' bt <- ml_boot(fit, R = 99, seed = 1)
#' bt
#' @export
ml_boot <- function(object, R = 1000L, conf = 0.95, seed = NULL,
                    tol = 1e-8, max_fail_rate = 0.05) {
  if (!inherits(object, "ml_decomp")) {
    stop("object must be an ml_decomp fit.", call. = FALSE)
  }
  R <- .check_count(R, "R")
  .check_conf(conf)
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tol must be a single positive number.", call. = FALSE)
  }
  if (length(max_fail_rate) != 1L || !is.finite(max_fail_rate) ||
      max_fail_rate < 0 || max_fail_rate > 1) {
    stop("max_fail_rate must be a single number in [0, 1].", call. = FALSE)
  }
  if (!is.null(seed)) {
    old_seed <- .get_seed()
    on.exit(.set_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  pr <- object$prepared
  std <- object$settings$standardize
  idx <- split(seq_along(pr$cl), pr$cl)
  ids <- names(idx)
  est <- object$estimates
  out <- matrix(NA_real_, R, length(est), dimnames = list(NULL, names(est)))
  reason <- rep("ok", R)
  key <- c("IE_W", "IE_B", "IE_pooled", "IE_decomposed", "AD")
  ids_err <- c("a_identity_error", "b_identity_error", "theorem_error")
  for (b in seq_len(R)) {
    draw <- sample(ids, length(ids), replace = TRUE)
    rows <- idx[draw]
    ii <- unlist(rows, use.names = FALSE)
    cl_b <- rep(seq_along(rows), lengths(rows))
    fit_b <- tryCatch(
      .ml_core(pr$D[ii], pr$M[ii], pr$Y[ii], pr$C[ii, , drop = FALSE],
               cl_b, std),
      error = function(e) conditionMessage(e))
    if (is.character(fit_b)) {
      reason[b] <- paste("error:", fit_b)
    } else if (any(!is.finite(fit_b[key]))) {
      reason[b] <- "non-finite estimate"
    } else if (any(abs(fit_b[ids_err]) > tol)) {
      reason[b] <- "identity check failed"
    } else {
      out[b, ] <- fit_b
    }
  }
  ok <- reason == "ok"
  reps <- out[ok, , drop = FALSE]
  n_failed <- sum(!ok)
  fail_rate <- n_failed / R
  if (fail_rate > max_fail_rate) {
    warning(sprintf(paste0("%d of %d bootstrap replicates failed (%.1f%%); ",
                           "intervals use successful replicates only and ",
                           "may be optimistic."), n_failed, R,
                    100 * fail_rate), call. = FALSE)
  }
  q <- setdiff(names(est), c("a_identity_error", "b_identity_error",
                             "theorem_error"))
  # Quantities that exist only when a sign-reversal frontier exists in the
  # replicate are nonregular: report how often they exist, not intervals.
  nonregular <- c("SPI", "SPI_2d", "a_zero_weight", "b_zero_weight")
  ns <- nrow(reps)
  summ <- do.call(rbind, lapply(q, function(v) {
    x <- reps[, v]
    x <- if (v %in% c("a_zero_weight", "b_zero_weight")) {
      x[is.finite(x) & x >= 0 & x <= 1]
    } else {
      x[is.finite(x)]
    }
    nr <- v %in% nonregular
    ci <- if (nr) c(NA_real_, NA_real_) else .percentile_ci(x, conf)
    data.frame(quantity = v, estimate = unname(est[v]),
               boot_se = if (!nr && length(x) > 1) stats::sd(x) else NA_real_,
               lower = ci[1], upper = ci[2], finite = length(x),
               finite_share = if (ns) length(x) / ns else NA_real_,
               stringsAsFactors = FALSE)
  }))
  res <- list(summary = summ, replicates = reps, fit_estimates = est,
              fit_fingerprint = object$fingerprint,
              n_attempted = R,
              n_success = sum(ok), n_failed = n_failed,
              failure_rate = fail_rate,
              failure_reasons = table(reason[!ok]), R = R, conf = conf)
  class(res) <- "ml_boot"
  res
}

#' @export
print.ml_boot <- function(x, digits = 4, ...) {
  cat(sprintf("Cluster bootstrap: %d of %d replicates succeeded; %g%% percentile intervals\n",
              x$n_success, x$R, 100 * x$conf))
  show <- c("p", "q", "IE_W", "IE_B", "IE_pooled", "IE_decomposed", "AD",
            "A_nonlinearity", "A_weight_mismatch")
  s <- x$summary[x$summary$quantity %in% show, ]
  s[, 2:5] <- signif(s[, 2:5], digits)
  print(s[, 1:5], row.names = FALSE)
  invisible(x)
}

# ---------------------------------------------------------------------------
# Geometry: surface, frontier, bounds, design standardization
# ---------------------------------------------------------------------------

.ml_paths <- function(object) {
  e <- if (inherits(object, "ml_decomp")) object$estimates else object
  list(a_w = unname(e["a_W"]), a_b = unname(e["a_B"]),
       b_w = unname(e["b_W"]), b_b = unname(e["b_B"]))
}

#' Two-weight distortion surface
#'
#' Evaluates the pooled indirect effect, the level-respecting reference, and
#' the aggregation distortion over a grid of design weights \eqn{(p, q)},
#' holding the fitted level-specific paths fixed. The distortion surface is
#' bilinear in \eqn{(p, q)}.
#'
#' @param object An `ml_decomp` object.
#' @param n_grid Number of grid points per axis.
#' @return A data frame from [ml_distortion()] over the grid, with the
#'   zero-distortion frontier attached as attribute `"frontier"`.
#' @examples
#' fit <- ml_decompose(ml_simulate(seed = 3), "x", "m", "y", "cluster")
#' s <- ml_surface(fit, n_grid = 21)
#' head(s)
#' @export
ml_surface <- function(object, n_grid = 101L) {
  n_grid <- .check_count(n_grid, "n_grid", min = 2L)
  pa <- .ml_paths(object)
  g <- seq(0, 1, length.out = n_grid)
  grid <- expand.grid(p = g, q = g)
  out <- ml_distortion(pa$a_w, pa$a_b, pa$b_w, pa$b_b, grid$p, grid$q)
  attr(out, "frontier") <- ml_frontier(object, n_grid = max(n_grid, 201L))
  out
}

#' Zero-distortion frontier
#'
#' Returns the designs \eqn{(p, q)} at which the pooled indirect effect
#' equals the level-respecting reference. Because the distortion factors
#' exactly as
#' \deqn{A(p, q) = (b_W - b_B)\,\{a(p)\,q - p\,a_W\},}
#' the frontier is \eqn{q_0(p) = p\,a_W / a(p)} whenever
#' \eqn{b_W \ne b_B} and \eqn{a(p) \ne 0}. The corners \eqn{(0, 0)} and
#' \eqn{(1, 1)} always lie on it (the pooled product equals the reference
#' at pure between-level and pure within-level designs). When \eqn{a(p)}
#' changes sign inside \[0, 1\], \eqn{q_0} has a pole there and the
#' admissible part of the frontier can split into separate pieces or
#' reduce to the two corners.
#'
#' @inheritParams ml_surface
#' @return A data frame with columns `p`, `q`, and `segment` (pieces that
#'   should not be joined when drawn), with attribute `"frontier_type"`:
#'   `"all"` (zero distortion on the whole design square, which happens
#'   when \eqn{b_W = b_B} or both a-paths are zero; no rows are returned),
#'   or a combination of `"curve"` (a continuous piece), `"points"`
#'   (isolated designs, typically the two corners), and `"vertical"` (a
#'   boundary line \eqn{p = 0} or \eqn{p = 1} on which every \eqn{q} gives
#'   zero distortion, which happens when \eqn{a_B = 0} or \eqn{a_W = 0}).
#'   These structural cases are decided by exact zeros, so a path that is
#'   small but nonzero is never treated as zero; the result therefore does
#'   not depend on the units of the variables.
#' @examples
#' obj <- ml_decompose(ml_simulate(seed = 3), "x", "m", "y", "cluster")
#' fr <- ml_frontier(obj)
#' attr(fr, "frontier_type")
#' @export
ml_frontier <- function(object, n_grid = 501L) {
  n_grid <- .check_count(n_grid, "n_grid", min = 2L)
  pa <- .ml_paths(object)
  .check_finite(unlist(pa), "The level-specific paths")
  db <- pa$b_w - pa$b_b
  done <- function(df, type) {
    attr(df, "frontier_type") <- type
    df
  }
  empty <- data.frame(p = numeric(0), q = numeric(0), segment = integer(0))
  # Structural degeneracies are decided by exact zeros: a tiny but nonzero
  # path difference still gives a nonzero distortion somewhere.
  if (db == 0 || (pa$a_w == 0 && pa$a_b == 0)) return(done(empty, "all"))

  aw <- pa$a_w; ab <- pa$a_b
  p <- seq(0, 1, length.out = n_grid)
  segs <- list()
  add <- function(pp, qq) segs[[length(segs) + 1L]] <<- data.frame(p = pp, q = qq)
  types <- character(0)
  # signs, not the product, which can underflow to zero for tiny paths
  if (sign(aw) * sign(ab) < 0) {
    # Opposite signs: for 0 < p < 1, q0 = p a_W / a(p) lies outside [0, 1]
    # (above 1 when a(p) has the sign of a_W, below 0 otherwise), so only
    # the two pure corners remain. Decided analytically, without a grid.
    add(0, 0); add(1, 1)
    types <- "points"
  } else if (sign(aw) * sign(ab) > 0) {
    # Same signs: q0 = p a_W / (p a_W + (1 - p) a_B) is a convex weight and
    # lies in [0, 1] exactly; clamping removes only rounding error.
    a_p <- p * aw + (1 - p) * ab
    q <- pmin(pmax(p * aw / a_p, 0), 1)
    q[1] <- 0; q[n_grid] <- 1
    add(p, q)
    types <- "curve"
  } else if (ab == 0) {
    # a_B = 0: q0 = 1 for every p > 0, and at p = 0 the pooled a-path and
    # the reference both vanish, so the whole line p = 0 is on the frontier
    add(p[-1], rep(1, n_grid - 1))
    add(rep(0, n_grid), p)
    types <- c("curve", "vertical")
  } else {
    # a_W = 0: q0 = 0 for every p < 1, and the whole line p = 1
    add(p[-n_grid], rep(0, n_grid - 1))
    add(rep(1, n_grid), p)
    types <- c("curve", "vertical")
  }
  out <- do.call(rbind, lapply(seq_along(segs), function(i)
    cbind(segs[[i]], segment = i)))
  out$segment <- as.integer(out$segment)
  rownames(out) <- NULL
  done(out, paste(types, collapse = "+"))
}

#' Sharp design bounds for the pooled indirect effect
#'
#' Because the pooled indirect effect and the distortion are bilinear in
#' \eqn{(p, q)}, their extremes over a design rectangle occur at its
#' corners. The function reports the range over a user-chosen rectangle,
#' over a local rectangle around the fitted design, and the full-square
#' algebraic limit \eqn{|b_W - b_B| \max(|a_W|, |a_B|)}. The full-square
#' value can be attained only at boundary designs that may not identify
#' both level-specific paths; report it as an algebraic limit, not as an
#' admissible-design bound. These are plug-in bounds given the fitted paths,
#' not confidence bounds.
#'
#' @param object An `ml_decomp` object.
#' @param p_range,q_range Design rectangle (length-2 vectors in \[0, 1\]).
#' @param local_half_width Half-width of the local rectangle around
#'   \eqn{(\hat p, \hat q)}; set to `NULL` to skip.
#' @return A data frame with one row per region.
#' @examples
#' fit <- ml_decompose(ml_simulate(seed = 4), "x", "m", "y", "cluster")
#' ml_bounds(fit)
#' @export
ml_bounds <- function(object, p_range = c(0.30, 0.90),
                      q_range = c(0.30, 0.90), local_half_width = 0.10) {
  .check_unit(p_range, "p_range")
  .check_unit(q_range, "q_range")
  if (!is.null(local_half_width) &&
      (!is.numeric(local_half_width) || length(local_half_width) != 1L ||
       !is.finite(local_half_width) || local_half_width < 0)) {
    stop("local_half_width must be NULL or a single nonnegative number.",
         call. = FALSE)
  }
  if (length(p_range) != 2L || length(q_range) != 2L) {
    stop("p_range and q_range must have length 2.", call. = FALSE)
  }
  pa <- .ml_paths(object)
  e <- object$estimates
  ref <- unname(e["IE_decomposed"])
  one <- function(label, pr, qr) {
    pr <- pmin(pmax(pr, 0), 1)
    qr <- pmin(pmax(qr, 0), 1)
    cn <- expand.grid(p = pr, q = qr)
    d <- ml_distortion(pa$a_w, pa$a_b, pa$b_w, pa$b_b, cn$p, cn$q)
    data.frame(region = label, p_low = pr[1], p_high = pr[2],
               q_low = qr[1], q_high = qr[2],
               pooled_min = min(d$pooled), pooled_max = max(d$pooled),
               distortion_min = min(d$distortion),
               distortion_max = max(d$distortion),
               abs_distortion_max = max(abs(d$distortion)),
               abs_max_fraction_of_reference =
                 if (abs(ref) > 0) max(abs(d$distortion)) / abs(ref) else NA_real_,
               pooled_sign_robust = min(d$pooled) > 0 || max(d$pooled) < 0,
               stringsAsFactors = FALSE)
  }
  out <- one("interior", sort(p_range), sort(q_range))
  if (!is.null(local_half_width)) {
    ph <- unname(e["p"]); qh <- unname(e["q"])
    out <- rbind(out, one("local",
                          c(ph - local_half_width, ph + local_half_width),
                          c(qh - local_half_width, qh + local_half_width)))
  }
  lim <- abs(pa$b_w - pa$b_b) * max(abs(pa$a_w), abs(pa$a_b))
  attr(out, "full_square_limit") <- lim
  attr(out, "full_square_limit_fraction") <- if (abs(ref) > 0) lim / abs(ref) else NA_real_
  out
}

#' Design-standardized indirect effect
#'
#' Computes \eqn{IE_{std}(r) = r\,IE_W + (1-r)\,IE_B} for a prespecified
#' within-level weight \eqn{r}. Unlike the pooled product, this target does
#' not depend on the sample's own treatment or mediator variance
#' composition. If a bootstrap object is supplied, percentile intervals are
#' computed from the same replicates.
#'
#' @param object An `ml_decomp` object.
#' @param r Reference within-level weight(s) in \[0, 1\].
#' @param boot Optional `ml_boot` object from the same fit.
#' @return A data frame with `r`, `estimate`, and, if `boot` is given,
#'   `boot_se`, `lower`, and `upper`.
#' @examples
#' fit <- ml_decompose(ml_simulate(seed = 5), "x", "m", "y", "cluster")
#' ml_standardize(fit, r = c(0, 0.5, 1))
#' @export
ml_standardize <- function(object, r = 0.5, boot = NULL) {
  .check_unit(r, "r")
  e <- object$estimates
  out <- data.frame(r = r, estimate = r * e["IE_W"] + (1 - r) * e["IE_B"],
                    row.names = NULL)
  if (!is.null(boot)) {
    if (!inherits(boot, "ml_boot")) stop("boot must be an ml_boot object.",
                                         call. = FALSE)
    # Identical estimates do not imply identical sampling distributions
    # (e.g. duplicated clusters), so the prepared data and settings are
    # compared through a fingerprint, not only the point estimates.
    if (is.null(boot$fit_fingerprint) || is.null(object$fingerprint) ||
        !identical(boot$fit_fingerprint, object$fingerprint) ||
        !isTRUE(all.equal(unname(boot$fit_estimates), unname(e),
                          tolerance = 1e-12))) {
      stop("boot was not computed from this fit (same prepared data and ",
           "settings).", call. = FALSE)
    }
    W <- boot$replicates[, "IE_W"]
    B <- boot$replicates[, "IE_B"]
    vals <- lapply(r, function(rr) rr * W + (1 - rr) * B)
    out$boot_se <- vapply(vals, function(v) stats::sd(v[is.finite(v)]), 0)
    ci <- t(vapply(vals, .percentile_ci, c(0, 0), conf = boot$conf))
    out$lower <- ci[, 1]
    out$upper <- ci[, 2]
  }
  out
}

#' Plot the two-weight distortion surface
#'
#' Draws the distortion surface over \eqn{(p, q)}, the zero-distortion
#' contour, the equal-weight diagonal, and the fitted design point.
#'
#' @param x An `ml_decomp` object.
#' @param n_grid Grid points per axis.
#' @param ... Passed to [graphics::image()].
#' @return The surface data frame, invisibly.
#' @export
plot.ml_decomp <- function(x, n_grid = 101L, ...) {
  s <- ml_surface(x, n_grid = n_grid)
  g <- sort(unique(s$p))
  z <- matrix(s$distortion, length(g), length(g))
  lim <- max(abs(z))
  pa <- .ml_paths(x)
  scale <- max(abs(pa$a_w), abs(pa$a_b)) * max(abs(pa$b_w), abs(pa$b_b))
  all_zero <- !is.finite(lim) || lim == 0 || lim <= 1e-12 * scale
  if (all_zero) lim <- 1
  pal <- grDevices::hcl.colors(51, "Blue-Red 3")
  main <- if (all_zero) "Aggregation distortion is zero everywhere" else
    "Aggregation distortion surface"
  graphics::image(g, g, z, col = pal, zlim = c(-lim, lim),
                  xlab = "p: within weight of treatment",
                  ylab = "q: within weight of residualized mediator",
                  main = main, ...)
  if (!all_zero) {
    graphics::contour(g, g, z, levels = 0, add = TRUE, lwd = 2,
                      drawlabels = FALSE)
  }
  graphics::abline(0, 1, lty = 3)
  graphics::points(x$estimates["p"], x$estimates["q"], pch = 19)
  invisible(s)
}

# ---------------------------------------------------------------------------
# Simulation helper
# ---------------------------------------------------------------------------

#' Simulate two-level mediation data
#'
#' Generates a 1-1-1 design in which the treatment, mediator, and outcome
#' each have a cluster component and a within-cluster component, with
#' separate within- and between-level paths.
#'
#' @param J Number of clusters.
#' @param n Cluster size (scalar) or vector of length `J`.
#' @param a_w,a_b,b_w,b_b Within- and between-level paths.
#' @param icc_x Intraclass correlation of the treatment.
#' @param c_direct Direct effect of treatment on outcome (both levels).
#' @param seed Optional random seed.
#' @return A data frame with columns `cluster`, `x`, `m`, `y`.
#' @export
ml_simulate <- function(J = 100L, n = 20L, a_w = 0.3, a_b = 0.6,
                        b_w = 0.4, b_b = 0.1, icc_x = 0.3, c_direct = 0.1,
                        seed = NULL) {
  J <- .check_count(J, "J", min = 3L)
  if (!is.numeric(n) || anyNA(n) || any(n < 1) || any(n != round(n)) ||
      !(length(n) %in% c(1L, J))) {
    stop("n must be a positive integer or a vector of length J.",
         call. = FALSE)
  }
  if (length(icc_x) != 1L || !is.finite(icc_x) || icc_x < 0 || icc_x >= 1) {
    stop("icc_x must be in [0, 1).", call. = FALSE)
  }
  if (!is.null(seed)) {
    old_seed <- .get_seed()
    on.exit(.set_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  n <- rep_len(n, J)
  cl <- rep(seq_len(J), n)
  xb <- stats::rnorm(J, sd = sqrt(icc_x))[cl]
  xw <- stats::rnorm(sum(n), sd = sqrt(1 - icc_x))
  mb <- a_b * xb + stats::rnorm(J, sd = 0.4)[cl]
  mw <- a_w * xw + stats::rnorm(sum(n), sd = 0.8)
  m <- mb + mw
  yb <- b_b * mb + stats::rnorm(J, sd = 0.4)[cl]
  yw <- b_w * mw + stats::rnorm(sum(n), sd = 0.8)
  y <- yb + yw + c_direct * (xb + xw)
  data.frame(cluster = cl, x = xb + xw, m = m, y = y)
}
