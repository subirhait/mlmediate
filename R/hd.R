# High-dimensional module: when does a mediator score Z = B'M preserve the
# mediated effect through the full mediator vector M?

#' Population aggregation geometry for a mediator score
#'
#' Exact population quantities for the linear model
#' \eqn{M = \alpha A + \Gamma^\top W + \varepsilon},
#' \eqn{Var(\varepsilon) = \Sigma}, and an aggregation \eqn{Z = B^\top M}.
#' With the oblique projection \eqn{P_B = B(B^\top\Sigma B)^{-1}B^\top\Sigma},
#' the score-level indirect effect is \eqn{IE_Z = \alpha^\top P_B \beta}
#' and the gap is \eqn{D_B = \alpha^\top (I - P_B)\beta}. The function also
#' returns the full exposure information \eqn{\kappa = \alpha^\top\Sigma^{-1}\alpha},
#' the retained information \eqn{\kappa_B}, the minimax adequacy loss
#' \eqn{\omega_B^2 = 1 - \kappa_B/\kappa}, and the spherical Cauchy profile
#' \eqn{(m_B, \gamma_B)} of the relative gap \eqn{D_B/IE_M}.
#'
#' **Computation.** With the Cholesky factor \eqn{\Sigma = LL^\top}, the
#' whitened exposure direction is \eqn{v = L^{-1}\alpha} and the whitened
#' score space is spanned by \eqn{G = L^\top B}. A Householder QR of
#' \eqn{G} gives the residual \eqn{r = (I - QQ^\top)v} directly, and
#' \deqn{\kappa = \|v\|^2,\quad \kappa_B = \|Q^\top v\|^2,\quad
#' \omega_B^2 = \|r\|^2/\|v\|^2,\quad (I - P_B)^\top\alpha = L r.}
#' The loss is thus computed from the discarded component itself, never by
#' subtracting two nearly equal information values. The Cauchy scale is
#' \eqn{\gamma_B = \|u_\perp\|/\|\alpha\|}, where \eqn{u_\perp} is the
#' part of \eqn{u = Lr} orthogonal to \eqn{\alpha}, and the gap is
#' \eqn{D_B = u^\top\beta}.
#'
#' **Invariance.** \eqn{\kappa}, \eqn{\kappa_B}, \eqn{\omega_B^2}, and the
#' realized gap do not change under an invertible linear transformation of
#' the mediators (with `B`, `alpha`, `Sigma`, and `beta` transformed
#' accordingly), so they do not depend on measurement units. The profile
#' \eqn{(m_B, \gamma_B)} is defined relative to a spherical benchmark for
#' the outcome effects \eqn{\beta}, and therefore depends on the
#' coordinates in which that benchmark is stated.
#'
#' @param alpha Exposure-to-mediator effects (length p).
#' @param Sigma Residual mediator covariance (p x p, symmetric, positive
#'   definite). Symmetry is checked on the correlation scale, so mediators
#'   on very different scales are handled correctly; rounding-level
#'   asymmetry is then removed.
#' @param B A p x k aggregation matrix, or a named list of them.
#' @param beta Optional mediator-to-outcome effects (length p). If given,
#'   the realized `IE_M`, `IE_Z`, and `D_B` are returned too.
#' @return A data frame with one row per aggregation, including
#'   `residual_norm` (\eqn{\|r\|/\|v\|}, the relative size of the discarded
#'   whitened exposure direction) and `status`:
#'   \describe{
#'     \item{`"equivalent"`}{`B` is a full-rank p x p matrix, so it keeps
#'       every mediator direction; loss, profile, and gap are exactly 0.}
#'     \item{`"exact"`}{\eqn{\Sigma^{-1}\alpha} lies in the span of `B` up to
#'       rounding error (`residual_norm` at most a small multiple of
#'       machine precision); loss, profile, and gap are set to 0.}
#'     \item{`"near_exact"`}{`residual_norm` is below \eqn{10^{-8}} but above
#'       rounding error: the loss is tiny but may be real; values are
#'       reported as computed.}
#'     \item{`"ill_conditioned"`}{\eqn{\Sigma} (on the correlation scale)
#'       or the whitened score basis has condition number above
#'       \eqn{10^{12}}, so double precision may not resolve adequacy; values
#'       are reported as computed but should not be trusted.}
#'     \item{`"no_exposure_information"`}{\eqn{\alpha = 0}: there is no
#'       mediated effect to preserve; relative quantities are `NA`.}
#'     \item{`"ok"`}{An ordinary result.}
#'   }
#' @examples
#' # Exposure-weighted score with zero systematic bias but nonzero fragility
#' rho <- 0.8
#' S <- matrix(c(1, rho, rho, 1), 2)
#' hd_population(alpha = c(1, 0), Sigma = S, B = c(1, 0))
#' # Sign reversal with a single retained mediator
#' hd_population(alpha = c(1, 1), Sigma = diag(2), B = c(1, 0),
#'               beta = c(1, -2))
#' @export
hd_population <- function(alpha, Sigma, B, beta = NULL) {
  .check_finite(alpha, "alpha")
  alpha <- as.numeric(alpha)
  p <- length(alpha)
  if (!p) stop("alpha must have length >= 1.", call. = FALSE)
  Sigma <- .check_covariance(Sigma, p)
  if (!is.null(beta)) {
    .check_finite(beta, "beta")
    if (length(beta) != p) stop("beta must have the same length as alpha.",
                                call. = FALSE)
    beta <- as.numeric(beta)
  }
  Bl <- .as_B_list(B, p)

  R <- chol(Sigma)                       # Sigma = t(R) %*% R, L = t(R)
  v <- backsolve(R, alpha, transpose = TRUE)   # L^{-1} alpha
  kappa <- sum(v^2)
  aa <- sum(alpha^2)
  noinfo <- aa == 0
  d <- sqrt(diag(Sigma))
  cond_sigma <- base::kappa(Sigma / outer(d, d), exact = TRUE)
  rounding <- 8 * p * .Machine$double.eps

  rows <- lapply(names(Bl), function(nm) {
    b <- Bl[[nm]]
    k <- ncol(b)
    G <- R %*% b                         # L^T B
    # Normalized columns span the same space; the rank tolerance (1e-14)
    # is far below the 1e12 condition limit, so QR keeps every direction
    # that the conditioning check accepts. R's default qr() tolerance
    # (1e-7) would silently drop a valid but nearly parallel direction.
    Gn <- sweep(G, 2, sqrt(colSums(G^2)), "/")
    cond_G <- base::kappa(Gn, exact = TRUE)
    qrG <- qr(Gn, tol = 1e-14)
    r <- qr.resid(qrG, v)
    kappa_B <- sum(qr.fitted(qrG, v)^2)
    rel <- if (kappa > 0) sqrt(sum(r^2) / kappa) else NA_real_
    status <- if (noinfo) "no_exposure_information" else
      if (k == p) "equivalent" else
      if (cond_sigma > 1e12 || cond_G > 1e12 || qrG$rank < k)
        "ill_conditioned" else
      if (rel <= rounding) "exact" else
      if (rel <= 1e-8) "near_exact" else "ok"
    if (status %in% c("equivalent", "exact")) {
      r <- rep(0, p)
      kappa_B <- kappa
    }
    u <- drop(crossprod(R, r))           # (I - P_B)' alpha = L r
    if (noinfo) {
      m <- gamma <- omega2 <- retained <- NA_real_
    } else {
      m <- sum(alpha * u) / aa
      u_perp <- u - m * alpha
      gamma <- sqrt(sum(u_perp^2)) / sqrt(aa)
      omega2 <- sum(r^2) / kappa
      retained <- kappa_B / kappa
    }
    out <- data.frame(score = nm, k = k, kappa = kappa, kappa_B = kappa_B,
                      retained = retained, omega2 = omega2,
                      random_benchmark = 1 - k / p, m = m, gamma = gamma,
                      residual_norm = rel, status = status,
                      stringsAsFactors = FALSE)
    if (!is.null(beta)) {
      IE_M <- sum(alpha * beta)
      D_B <- sum(u * beta)
      out$IE_M <- IE_M
      out$IE_Z <- IE_M - D_B
      out$D_B <- D_B
    }
    out
  })
  do.call(rbind, rows)
}

#' Benchmark error probabilities from an adequacy profile
#'
#' Under a spherically symmetric outcome-effect benchmark, the relative gap
#' \eqn{R_B = D_B/IE_M} is Cauchy with location \eqn{m_B} and scale
#' \eqn{\gamma_B}. This function converts a profile into probabilities of
#' practically meaningful errors. They are pre-outcome stress tests, not
#' posterior probabilities about a particular outcome.
#'
#' When \eqn{\gamma_B = 0} the profile is a point mass at \eqn{m_B}: the
#' relative gap is the same for every benchmark outcome. The probabilities
#' are then 0 or 1, and two point events become possible: exact
#' preservation (\eqn{R_B = 0}) and complete loss of the mediated effect
#' (\eqn{R_B = 1}, so \eqn{IE_Z = 0}). Both have probability zero when
#' \eqn{\gamma_B > 0}.
#'
#' Pass `gamma = 0` only for a profile known to be degenerate, such as a
#' population calculation from [hd_population()] or a score that keeps
#' every mediator direction. An estimated \eqn{\hat\gamma_B^2 \le 0}
#' from [hd_profile()] is not evidence that the scale is zero; that
#' function returns `gamma = NA` in that case so that it cannot be passed
#' here by accident.
#'
#' @param m,gamma Location and scale of the profile. Vectors of length 1 are
#'   recycled to the common length; other lengths must match.
#' @param c Tolerance for the relative error (positive).
#' @return A data frame with `prob_exceed` (\eqn{Pr(|R_B| > c)}),
#'   `prob_exact` (\eqn{R_B = 0}), `prob_overstatement` (\eqn{R_B < 0}),
#'   `prob_attenuation` (\eqn{0 < R_B < 1}), `prob_complete_loss`
#'   (\eqn{R_B = 1}), and `prob_sign_reversal` (\eqn{R_B > 1}). The last
#'   five sum to one.
#' @examples
#' hd_risk(m = 0, gamma = 0.8, c = 0.5)
#' # An exact score: no error of any kind
#' hd_risk(m = 0, gamma = 0)
#' @export
hd_risk <- function(m, gamma, c = 0.5) {
  .check_finite(m, "m"); .check_finite(gamma, "gamma"); .check_finite(c, "c")
  if (any(gamma < 0)) stop("gamma must be nonnegative.", call. = FALSE)
  if (any(c <= 0)) stop("c must be positive.", call. = FALSE)
  lens <- c(length(m), length(gamma), length(c))
  n <- max(lens)
  if (any(!(lens %in% c(1L, n)))) {
    stop("m, gamma, and c must have length 1 or a common length.",
         call. = FALSE)
  }
  m <- rep_len(m, n); gamma <- rep_len(gamma, n); c <- rep_len(c, n)
  cont <- gamma > 0
  g <- ifelse(cont, gamma, 1)
  # Tail probabilities are taken directly from the lower or upper tail
  # (stats::pcauchy), never as 1 minus a CDF value near 1, so extreme
  # tails keep their relative accuracy.
  lo <- function(r) stats::pcauchy(r, m, g)
  up <- function(r) stats::pcauchy(r, m, g, lower.tail = FALSE)
  # P(a < R < b) from whichever tail representation avoids cancellation
  between <- function(a, b) {
    za <- (a - m) / g; zb <- (b - m) / g
    ifelse(za >= 0, up(a) - up(b),
           ifelse(zb <= 0, lo(b) - lo(a), 1 - lo(a) - up(b)))
  }
  out <- data.frame(m = m, gamma = gamma, c = c,
                    prob_exceed = up(c) + lo(-c),
                    prob_exact = 0,
                    prob_overstatement = lo(0),
                    prob_attenuation = between(0, 1),
                    prob_complete_loss = 0,
                    prob_sign_reversal = up(1))
  d <- !cont
  if (any(d)) {
    md <- m[d]
    out$prob_exceed[d] <- as.numeric(abs(md) > c[d])
    out$prob_exact[d] <- as.numeric(md == 0)
    out$prob_overstatement[d] <- as.numeric(md < 0)
    out$prob_attenuation[d] <- as.numeric(md > 0 & md < 1)
    out$prob_complete_loss[d] <- as.numeric(md == 1)
    out$prob_sign_reversal[d] <- as.numeric(md > 1)
  }
  out
}

# ---------------------------------------------------------------------------
# Sample-split estimators
# ---------------------------------------------------------------------------

.hd_design <- function(A, W, M) {
  n <- nrow(M)
  if (!is.numeric(M) || any(!is.finite(M))) {
    stop("M must be numeric with finite values.", call. = FALSE)
  }
  A <- as.numeric(A)
  if (length(A) != n) stop("A must have one value per row of M.", call. = FALSE)
  X <- cbind(1, A = A)
  if (!is.null(W)) {
    W <- as.matrix(W)
    if (!is.numeric(W)) stop("W must be numeric.", call. = FALSE)
    if (nrow(W) != n) stop("W must have one row per row of M.", call. = FALSE)
    X <- cbind(X, W)
  }
  if (any(!is.finite(X))) {
    stop("A and W must have finite values (no NA, NaN, or Inf).",
         call. = FALSE)
  }
  if (stats::var(A) <= 0) stop("A has no variation.", call. = FALSE)
  Q <- qr(X)
  if (Q$rank < ncol(X)) {
    stop("The exposure model (1, A, W) is rank deficient; the exposure ",
         "effect is not identifiable.", call. = FALSE)
  }
  X
}

# Assign rows to K folds, stratified by A when A takes few values.
.hd_folds <- function(A, K) {
  f <- integer(length(A))
  if (length(unique(A)) <= 10L) {
    for (lev in unique(A)) {
      w <- which(A == lev)
      w <- w[sample.int(length(w))]
      f[w] <- rep_len(seq_len(K), length(w))
    }
  } else {
    f[sample.int(length(A))] <- rep_len(seq_len(K), length(A))
  }
  f
}

# Exposure coefficients and residuals in one fold. Returns NULL when the
# fold's exposure model is rank deficient (for example, a rare binary
# exposure absent from the fold) or leaves no residual degrees of freedom.
.hd_fold_fit <- function(X, M, idx) {
  Xi <- X[idx, , drop = FALSE]
  Q <- qr(Xi)
  df <- length(idx) - Q$rank
  if (Q$rank < ncol(Xi) || df <= 0) return(NULL)
  list(a = qr.coef(Q, M[idx, , drop = FALSE])[2, ],
       R = qr.resid(Q, M[idx, , drop = FALSE]),
       df = df)
}

# Split-sample information estimate. Returns NA with a reason code:
# 1 = insufficient residual degrees of freedom, 2 = singular score
# covariance in this split.
# G is the pooled residual covariance of the score (k x k) and Gtot its
# total covariance; neither needs the p x p mediator covariance.
.kappa_cf <- function(a1, a2, G, Gtot, df, B) {
  k <- ncol(B)
  if (df <= k + 1L) return(structure(NA_real_, reason = 1L))
  if (.near_singular(G, Gtot)) return(structure(NA_real_, reason = 2L))
  (df - k - 1) / df *
    drop(crossprod(crossprod(B, a1), solve(G, crossprod(B, a2))))
}

#' Retained exposure information and minimax adequacy loss
#'
#' Estimates, for each proposed aggregation, the exposure information it
#' retains (\eqn{\kappa_B}), the full information in the mediator vector
#' (\eqn{\kappa}), and the minimax adequacy loss
#' \eqn{\omega_B^2 = 1 - \kappa_B/\kappa}. The sample is split in two
#' (stratified by exposure when it takes few values); exposure coefficients
#' from the two halves are crossed through the pooled residual covariance
#' with an inverse-Wishart correction, which makes \eqn{\hat\kappa_B} and
#' \eqn{\hat\kappa} unbiased when the mediator errors are Gaussian, the
#' exposure design and the score are fixed and of full rank, and no split
#' is discarded on the basis of its sample covariance. Splits dropped for
#' a singular score covariance (see `status`) condition on the data, so the
#' unbiasedness guarantee does not cover them. Estimates are
#' averaged over repeated splits before the ratio is formed. The ratio is
#' not exactly unbiased and is reported untruncated: values slightly
#' outside \[0, 1\] signal weak exposure information, not an error.
#'
#' The full information \eqn{\kappa} requires residual degrees of freedom
#' above \eqn{p + 1}; otherwise it is `NA` and only \eqn{\kappa_B} is
#' returned. No outcome is used.
#'
#' The unbiasedness result assumes that each aggregation \eqn{B} is fixed
#' before seeing the data (for example a gene mean, a promoter mean, or a
#' published score). Scores learned on the same data (principal components,
#' exposure-weighted or outcome-screened scores) are not covered: estimate
#' them on separate data or treat the result as optimistic.
#'
#' Each row carries a `status`:
#' \describe{
#'   \item{`"ok"`}{Estimates are interpretable as stated.}
#'   \item{`"unstable_ratio"`}{\eqn{\hat\kappa > 0} but
#'     \eqn{\hat\kappa_B < 0} or \eqn{\hat\omega_B^2} falls outside
#'     \[0, 1\]. This signals estimation instability, often because the
#'     exposure information is small relative to its sampling noise; do not
#'     read `omega2` as a proportion.}
#'   \item{`"nonpositive_kappa"`}{\eqn{\hat\kappa \le 0}; the ratio is
#'     undefined in substance and `retained` and `omega2` are set to `NA`.}
#'   \item{`"kappa_not_estimable"`}{Too few degrees of freedom for the full
#'     information; only `kappa_B` is reported.}
#'   \item{`"insufficient_df"`}{Too few degrees of freedom for this score.}
#'   \item{`"singular_score_covariance"`}{The residual covariance of the
#'     score \eqn{B^\top \hat\Sigma B} was numerically singular in every
#'     split.}
#'   \item{`"no_valid_splits"`}{No split had an estimable exposure effect in
#'     both halves (for example a very rare binary exposure).}
#' }
#' `kappa_split_sd` and `kappa_B_split_sd` are standard deviations across
#' splits of the same data. They describe the stability of the split
#' average, not sampling uncertainty. `kappa`, `kappa_B`, `retained`,
#' `omega2`, and the split SDs all use the `n_splits_paired` splits in
#' which both estimates are available, so the displayed values agree with
#' the ratio. `kappa_all_splits` and `kappa_B_all_splits` average every
#' split in which each one is available; they differ from the paired values
#' only under partial availability. When the full information cannot be
#' estimated in any split (status `"kappa_not_estimable"`), `kappa_B` is the
#' all-split average.
#'
#' @param A Exposure (numeric vector).
#' @param M Mediator matrix (n x p).
#' @param B A p x k aggregation matrix, or a named list of them.
#' @param W Optional pre-exposure covariates (matrix or data frame of
#'   numeric columns).
#' @param splits Number of repeated two-fold splits.
#' @param seed Optional random seed.
#' @return An object of class `hd_adequacy` with `table` (one row per
#'   aggregation: `kappa_B`, `kappa`, `retained`, `omega2`,
#'   `random_benchmark`, `n_splits_requested`, `n_splits_valid`,
#'   `n_splits_valid_kappa`, `n_splits_paired`, `kappa_split_sd`,
#'   `kappa_B_split_sd`, `kappa_B_all_splits`, `kappa_all_splits`, and
#'   `status`) and `splits` (per-split estimates; the first column,
#'   `kappa_full`, is the full information).
#' @examples
#' set.seed(1)
#' n <- 400; p <- 8
#' A <- rbinom(n, 1, 0.5)
#' alpha <- seq(0.6, 0.1, length.out = p)
#' Sig <- 0.5^abs(outer(1:p, 1:p, "-"))
#' M <- outer(A, alpha) + matrix(rnorm(n * p), n) %*% chol(Sig)
#' hd_adequacy(A, M, B = list(mean = rep(1, p), first2 = diag(p)[, 1:2]),
#'             splits = 10, seed = 1)
#' @export
hd_adequacy <- function(A, M, B, W = NULL, splits = 25L, seed = NULL) {
  M <- as.matrix(M)
  n <- nrow(M); p <- ncol(M)
  X <- .hd_design(A, W, M)
  Bl <- .as_B_list(B, p)
  splits <- .check_count(splits, "splits")
  if (!is.null(seed)) {
    old_seed <- .get_seed()
    on.exit(.set_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  # Column 1 holds the full information; score columns are addressed by
  # position, so a score may be named anything (including "kappa").
  nb <- length(Bl)
  # Score covariances are computed from M %*% B (n x k), so a p x p
  # covariance is formed only when the full information is estimable,
  # which requires p < n anyway.
  Gtot <- lapply(Bl, function(b) stats::cov(M %*% b))
  full_possible <- n - ncol(X) > p + 1L
  Stot <- if (full_possible) stats::cov(M) else NULL
  res <- matrix(NA_real_, splits, nb + 1L,
                dimnames = list(NULL, c(".full", names(Bl))))
  why <- matrix(0L, splits, nb + 1L)
  fold_ok <- logical(splits)
  for (s in seq_len(splits)) {
    f <- .hd_folds(X[, 2], 2L)
    f1 <- .hd_fold_fit(X, M, which(f == 1L))
    f2 <- .hd_fold_fit(X, M, which(f == 2L))
    if (is.null(f1) || is.null(f2)) next
    fold_ok[s] <- TRUE
    df <- f1$df + f2$df
    if (df > p + 1L && full_possible) {
      S <- (crossprod(f1$R) + crossprod(f2$R)) / df
      v <- .kappa_cf(f1$a, f2$a, S, Stot, df, diag(p))
      res[s, 1] <- v
      if (is.na(v)) why[s, 1] <- attr(v, "reason")
    } else {
      why[s, 1] <- 1L
    }
    for (j in seq_len(nb)) {
      b <- Bl[[j]]
      G <- (crossprod(f1$R %*% b) + crossprod(f2$R %*% b)) / df
      v <- .kappa_cf(f1$a, f2$a, G, Gtot[[j]], df, b)
      res[s, j + 1L] <- v
      if (is.na(v)) why[s, j + 1L] <- attr(v, "reason")
    }
  }
  avg <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  sdv <- function(x) if (sum(is.finite(x)) > 1L) stats::sd(x[is.finite(x)]) else NA_real_
  kap <- avg(res[, 1])
  n_kap <- sum(is.finite(res[, 1]))
  tab <- do.call(rbind, lapply(seq_len(nb), function(j) {
    nm <- names(Bl)[j]
    col <- res[, j + 1L]
    kb <- avg(col)
    n_valid <- sum(is.finite(col))
    # The ratio uses only splits where both estimates exist, so that the
    # numerator and denominator are averaged over the same splits.
    both <- is.finite(col) & is.finite(res[, 1])
    kap_pair <- if (any(both)) mean(res[both, 1]) else NA_real_
    kb_pair <- if (any(both)) mean(col[both]) else NA_real_
    usable <- is.finite(kap_pair) && kap_pair > 0
    ratio <- if (usable) kb_pair / kap_pair else NA_real_
    status <- if (!any(fold_ok)) "no_valid_splits" else
      if (n_valid == 0L && any(why[, j + 1L] == 2L)) "singular_score_covariance" else
      if (n_valid == 0L) "insufficient_df" else
      if (n_kap == 0L) "kappa_not_estimable" else
      if (!usable) "nonpositive_kappa" else
      if (kb_pair < 0 || ratio > 1) "unstable_ratio" else
      "ok"
    data.frame(score = nm, k = ncol(Bl[[j]]),
               # with no full-information estimate there is no ratio to
               # align with, so kappa_B falls back to all available splits
               kappa_B = if (n_kap == 0L) kb else kb_pair,
               kappa = if (n_kap == 0L) NA_real_ else kap_pair,
               retained = ratio,
               omega2 = if (usable) 1 - ratio else NA_real_,
               random_benchmark = 1 - ncol(Bl[[j]]) / p,
               kappa_B_all_splits = kb, kappa_all_splits = kap,
               n_splits_requested = splits, n_splits_valid = n_valid,
               n_splits_valid_kappa = n_kap, n_splits_paired = sum(both),
               kappa_split_sd = sdv(res[both, 1]),
               kappa_B_split_sd = sdv(col[both]),
               status = status, stringsAsFactors = FALSE)
  }))
  colnames(res)[1] <- "kappa_full"
  out <- list(table = tab, splits = res, n = n, p = p)
  class(out) <- "hd_adequacy"
  out
}

#' @export
print.hd_adequacy <- function(x, digits = 4, ...) {
  cat(sprintf("Retained exposure information (n = %d, p = %d mediators, %d splits)\n",
              x$n, x$p, nrow(x$splits)))
  t <- x$table
  num <- vapply(t, is.numeric, TRUE)
  t[num] <- lapply(t[num], signif, digits = digits)
  show <- c("score", "k", "kappa_B", "kappa", "retained", "omega2",
            "random_benchmark", "n_splits_paired", "status")
  print(t[, show], row.names = FALSE)
  cat("omega2 = 1 - kappa_B/kappa: share of exposure-relevant mediator\n",
      "information the score discards; compare with random_benchmark = 1 - k/p.\n")
  if (any(t$status != "ok")) {
    cat("Rows with status other than 'ok' should not be read as proportions;",
        "see ?hd_adequacy.\n")
  }
  invisible(x)
}

#' Outcome-free adequacy profile
#'
#' Four-fold cross-fitted estimator of the spherical Cauchy profile
#' \eqn{(m_B, \gamma_B)} of a mediator score. It is a four-fold
#' cross-product estimator: exposure-coefficient and residual-covariance
#' estimates from distinct folds are combined over all 24 ordered
#' quadruples of folds, with a shared full-sample plug-in estimate of the
#' inverse score covariance \eqn{(B^\top \Sigma B)^{-1}}. Because that
#' inverse is shared, the products are not built entirely from independent
#' data, and the estimator is consistent rather than exactly unbiased in
#' finite samples. As with [hd_adequacy()], `B` is assumed fixed before
#' seeing the data. \eqn{\hat\gamma_B^2} is returned untruncated (it can be
#' negative when \eqn{\gamma_B} is near zero). The estimator works when p exceeds n because it never
#' inverts the p x p covariance, but it becomes unreliable when k is a
#' substantial fraction of n (about k > n/20 in the original study).
#'
#' @inheritParams hd_adequacy
#' @return A data frame with `score`, `k`, `m`, `gamma2` (untruncated),
#'   `gamma`, and `status`: `"ok"`; `"equivalent"` for a full-rank p x p
#'   score, whose profile is exactly \eqn{(0, 0)}; `"negative_scale_estimate"`
#'   when \eqn{\hat\gamma_B^2 \le 0}, in which case `gamma` is `NA` (the
#'   estimate does not show that the true scale is zero, so it should not
#'   be passed to [hd_risk()] as a point mass); `"weak_direction"` when the
#'   estimates of \eqn{|\alpha|^2} or \eqn{|\alpha|^4} are not positive, so
#'   the exposure direction is not resolved; or
#'   `"singular_score_covariance"`.
#' @examples
#' set.seed(2)
#' n <- 400; p <- 8
#' A <- rbinom(n, 1, 0.5)
#' M <- outer(A, seq(0.6, 0.1, length.out = p)) + matrix(rnorm(n * p), n)
#' hd_profile(A, M, B = list(mean = rep(1, p)), seed = 1)
#' @export
hd_profile <- function(A, M, B, W = NULL, seed = NULL) {
  M <- as.matrix(M)
  n <- nrow(M); p <- ncol(M)
  X <- .hd_design(A, W, M)
  Bl <- .as_B_list(B, p)
  if (!is.null(seed)) {
    old_seed <- .get_seed()
    on.exit(.set_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  f <- .hd_folds(X[, 2], 4L)
  fl <- lapply(1:4, function(k) .hd_fold_fit(X, M, which(f == k)))
  if (any(vapply(fl, is.null, TRUE))) {
    stop("In at least one of the four folds the exposure effect is not ",
         "estimable (too few rows, or no exposure variation).", call. = FALSE)
  }
  full <- .hd_fold_fit(X, M, seq_len(n))
  perms <- as.matrix(expand.grid(1:4, 1:4, 1:4, 1:4))
  perms <- perms[apply(perms, 1, function(z) length(unique(z)) == 4L), ]
  row <- function(nm, k, m, g2, gamma, status) {
    data.frame(score = nm, k = k, m = m, gamma2 = g2, gamma = gamma,
               status = status, stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(names(Bl), function(nm) {
    b <- Bl[[nm]]
    # A full-rank p x p score keeps every mediator direction: the profile is
    # exactly (0, 0). The cross-fitted products do not reproduce this
    # identity in finite samples, so it is imposed.
    if (ncol(b) == p) return(row(nm, p, 0, 0, 0, "equivalent"))
    Rb <- full$R %*% b
    G <- crossprod(Rb) / full$df
    if (.near_singular(G, stats::cov(M %*% b))) {
      return(row(nm, ncol(b), NA_real_, NA_real_, NA_real_,
                 "singular_score_covariance"))
    }
    K <- solve(G)
    SB <- lapply(fl, function(z) crossprod(z$R, z$R %*% b) / z$df)
    BA <- lapply(fl, function(z) crossprod(b, z$a))
    qf <- function(x, y, m) drop(crossprod(BA[[x]], K %*% crossprod(SB[[m]], fl[[y]]$a)))
    acc <- c(aa = 0, va = 0, num = 0, aa4 = 0)
    for (r in seq_len(nrow(perms))) {
      i <- perms[r, 1]; j <- perms[r, 2]; k <- perms[r, 3]; l <- perms[r, 4]
      aij <- sum(fl[[i]]$a * fl[[j]]$a)
      akl <- sum(fl[[k]]$a * fl[[l]]$a)
      va1 <- aij - qf(i, j, k)
      va2 <- akl - qf(k, l, i)
      vv <- akl - 2 * qf(k, l, i) +
        drop(crossprod(BA[[k]], K %*% crossprod(SB[[i]], SB[[j]]) %*% K %*% BA[[l]]))
      acc <- acc + c(aij, va1, vv * aij - va1 * va2, aij * akl)
    }
    # acc["aa"] and acc["aa4"] estimate |alpha|^2 and |alpha|^4; when they
    # are not positive the exposure direction is not resolved by the data.
    if (!(acc[["aa"]] > 0) || !(acc[["aa4"]] > 0)) {
      return(row(nm, ncol(b), NA_real_, NA_real_, NA_real_, "weak_direction"))
    }
    m <- acc[["va"]] / acc[["aa"]]
    g2 <- acc[["num"]] / acc[["aa4"]]
    if (g2 > 0) {
      row(nm, ncol(b), m, g2, sqrt(g2), "ok")
    } else {
      row(nm, ncol(b), m, g2, NA_real_, "negative_scale_estimate")
    }
  }))
}

# ---------------------------------------------------------------------------
# Outcome-specific gap inference
# ---------------------------------------------------------------------------

# Coefficient on A in y ~ 1 + A + controls, with its influence function.
.ols_a_if <- function(y, a, controls) {
  X <- cbind(1, a, controls)
  fy <- stats::lm.fit(X, y)
  if (fy$rank < ncol(X)) stop("Outcome design is rank deficient.", call. = FALSE)
  v <- stats::lm.fit(cbind(1, controls), a)$residuals
  den <- mean(v^2)
  if (!is.finite(den) || den <= 1e-12 * mean((a - mean(a))^2)) {
    stop("Exposure residual variance is numerically zero (no overlap).",
         call. = FALSE)
  }
  list(theta = unname(fy$coefficients[2]), IF = v * fy$residuals / den)
}

#' Paired inference for the realized aggregation gap
#'
#' Because aggregation reallocates mediated effect to the direct effect,
#' \eqn{D_B = IE_M - IE_Z = DE_Z - DE_M}. The gap is estimated as the
#' difference of the exposure coefficients from two regressions on the same
#' observations, one adjusting for the full mediator vector and one for the
#' score, and its standard error comes from the difference of their
#' influence functions. Treating the two coefficients as independent
#' (`se_naive`) ignores their strong positive correlation and is usually
#' far too wide.
#'
#' The standard error assumes independent rows. With repeated measures,
#' clustered units, or several prompts per task, rows are dependent and the
#' influence-function standard error is too small; use cluster-aware
#' resampling instead.
#'
#' A nonsignificant gap does not show that the score is adequate in
#' general: cancellation can make the realized gap small for one outcome
#' while \eqn{\omega_B} or \eqn{\gamma_B} is large. This is a
#' fixed-dimension result; the full mediator regression must be estimable
#' by ordinary least squares.
#'
#' @param Y Outcome (numeric vector).
#' @inheritParams hd_adequacy
#' @param conf Confidence level.
#' @return A data frame with one row per aggregation: total effect `TE`,
#'   direct effects `DE_M` and `DE_Z`, indirect effects `IE_M` and `IE_Z`,
#'   the gap `D_B`, its paired `se`, interval, two-sided `p_value`,
#'   `se_naive`, and `status`: `"ok"`; `"equivalent"` when `B` is a
#'   full-rank p x p transformation, so the score keeps every mediator
#'   direction and the gap is zero by construction (`p_value` is `NA`); or
#'   `"degenerate_se"` when the paired standard error is numerically zero
#'   (`p_value` is `NA`).
#' @examples
#' set.seed(3)
#' n <- 500; p <- 6
#' A <- rnorm(n)
#' Sig <- 0.4^abs(outer(1:p, 1:p, "-"))
#' M <- outer(A, c(0.5, 0.4, 0.3, 0, 0, 0)) + matrix(rnorm(n * p), n) %*% chol(Sig)
#' Y <- 0.2 * A + drop(M %*% c(0.4, -0.3, 0, 0.3, 0, 0)) + rnorm(n)
#' hd_gap_test(Y, A, M, B = list(mean = rep(1, p)))
#' @export
hd_gap_test <- function(Y, A, M, B, W = NULL, conf = 0.95) {
  .check_conf(conf)
  M <- as.matrix(M)
  n <- nrow(M); p <- ncol(M)
  X <- .hd_design(A, W, M)
  A <- X[, 2]
  .check_finite(Y, "Y")
  Y <- as.numeric(Y)
  if (length(Y) != n) stop("Y must have one value per row of M.", call. = FALSE)
  Wm <- if (is.null(W)) matrix(0, n, 0) else as.matrix(W)
  Bl <- .as_B_list(B, p)
  if (n <= p + ncol(Wm) + 3L) {
    stop("The full mediator regression needs n > p + q + 3.", call. = FALSE)
  }
  TE <- unname(stats::lm.fit(cbind(1, A, Wm), Y)$coefficients[2])
  full <- .ols_a_if(Y, A, cbind(Wm, M))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  do.call(rbind, lapply(names(Bl), function(nm) {
    b <- Bl[[nm]]
    Z <- M %*% b
    agg <- .ols_a_if(Y, A, cbind(Wm, Z))
    se_naive <- sqrt(stats::var(agg$IF) / n + stats::var(full$IF) / n)
    if (ncol(b) == p) {
      # A full-rank p x p transformation spans every mediator direction:
      # the two regressions are algebraically identical, so the gap is zero
      # by construction and there is nothing to test.
      D <- 0; se <- 0; pv <- NA_real_; status <- "equivalent"
      DE_Z <- full$theta
    } else {
      D <- agg$theta - full$theta
      se <- sqrt(stats::var(agg$IF - full$IF) / n)
      DE_Z <- agg$theta
      if (!is.finite(se) || se <= 1e-10 * max(se_naive, abs(D), 1e-300)) {
        pv <- NA_real_; status <- "degenerate_se"
      } else {
        pv <- 2 * stats::pnorm(-abs(D / se)); status <- "ok"
      }
    }
    data.frame(score = nm, k = ncol(b), TE = TE,
               DE_M = full$theta, DE_Z = DE_Z,
               IE_M = TE - full$theta, IE_Z = TE - DE_Z,
               D_B = D, se = se, lower = D - z * se, upper = D + z * se,
               p_value = pv, se_naive = se_naive, status = status,
               stringsAsFactors = FALSE)
  }))
}

# ---------------------------------------------------------------------------
# Collection-level audit
# ---------------------------------------------------------------------------

#' Pooled adequacy loss across a collection of units
#'
#' Summarizes adequacy across many units (for example genes, each with its
#' own CpG mediators) by the ratio of sums
#' \eqn{1 - \sum_g \hat\kappa_{B,g} / \sum_g \hat\kappa_g}, which is far more
#' stable than a median of unit-specific ratios when some
#' \eqn{\hat\kappa_g} are near zero. It is compared with the
#' \eqn{\kappa}-weighted random-subspace benchmark
#' \eqn{\sum_g \hat\kappa_g (1 - k_g/p_g) / \sum_g \hat\kappa_g}. The
#' interval resamples units and describes stability of the collection, not
#' participant-level sampling uncertainty.
#'
#' @param kappa_B Retained information per unit.
#' @param kappa Full information per unit.
#' @param p Number of mediators per unit.
#' @param k Score dimension per unit (scalar or vector).
#' @param R Number of unit-level bootstrap resamples (0 to skip).
#' @param conf Confidence level.
#' @param seed Optional random seed.
#' @return A one-row data frame: number of units used, `pooled_loss` and
#'   its unit-bootstrap interval, the \eqn{\kappa}-weighted
#'   `random_benchmark`, `retained_ratio_vs_random`, and two stability
#'   flags: the share of units with \eqn{\hat\kappa \le 0}; among units
#'   with positive \eqn{\hat\kappa}, the share whose unit-level ratio
#'   \eqn{\hat\kappa_B/\hat\kappa} falls outside \[0, 1\]; and the share
#'   of bootstrap resamples with a nonpositive pooled denominator. It also
#'   returns the pooled `denominator` \eqn{\sum_g\hat\kappa_g},
#'   `denominator_relative` (that sum divided by \eqn{\sum_g|\hat\kappa_g|};
#'   1 when no unit is negative, small when positive and negative estimates
#'   cancel), `boot_success`, and `status`: `"ok"`, or one or more of the
#'   following joined by `"+"`:
#'   `"interval_suppressed"` when more than 5% of resamples lack a positive
#'   denominator (the interval is then `NA` rather than conditional on the
#'   rest); `"cancelling_denominator"` when `denominator_relative < 0.5`
#'   (a heuristic warning that the pooled ratio rests on cancellation);
#'   `"benchmark_outside_01"` when signed estimates push the random
#'   benchmark outside \[0, 1\]. Nothing is clipped.
#' @examples
#' data(luad_gene_audit)
#' with(luad_gene_audit, hd_pool(kappaB_mean, kappa, p, k = 1, R = 200,
#'                               seed = 1))
#' @export
hd_pool <- function(kappa_B, kappa, p, k = 1, R = 2000L, conf = 0.95,
                    seed = NULL) {
  .check_conf(conf)
  R <- .check_count(R, "R", min = 0L)
  n0 <- length(kappa)
  if (length(kappa_B) != n0 || length(p) != n0 ||
      !(length(k) %in% c(1L, n0))) {
    stop("kappa_B, kappa, and p must have the same length; k must have ",
         "length 1 or the same length.", call. = FALSE)
  }
  k <- rep_len(k, n0)
  if (!is.numeric(p) || !is.numeric(k)) {
    stop("p and k must be numeric.", call. = FALSE)
  }
  bad_dim <- is.finite(p) & is.finite(k) &
    (p < 1 | p != round(p) | k < 1 | k != round(k) | k > p)
  if (any(bad_dim)) {
    stop("p and k must be integers with 1 <= k <= p (", sum(bad_dim),
         " unit(s) violate this).", call. = FALSE)
  }
  ok <- is.finite(kappa_B) & is.finite(kappa) & is.finite(p) & is.finite(k)
  if (!any(ok)) stop("No unit has finite kappa_B, kappa, p, and k.",
                     call. = FALSE)
  kb <- kappa_B[ok]; ka <- kappa[ok]; pp <- p[ok]; kk <- k[ok]
  den <- sum(ka)
  if (!(den > 0)) {
    stop("The pooled full information sum(kappa) is not positive; the ",
         "pooled loss is undefined.", call. = FALSE)
  }
  pooled <- 1 - sum(kb) / den
  bench <- sum(ka * (1 - kk / pp)) / den
  ci <- c(NA_real_, NA_real_)
  boot_bad <- NA_real_
  boot_ok <- NA_integer_
  if (R > 0) {
    if (!is.null(seed)) {
      old_seed <- .get_seed()
      on.exit(.set_seed(old_seed), add = TRUE)
      set.seed(seed)
    }
    m <- length(ka)
    bt <- replicate(R, {
      ii <- sample.int(m, m, replace = TRUE)
      dd <- sum(ka[ii])
      if (!(dd > 0)) NA_real_ else 1 - sum(kb[ii]) / dd
    })
    boot_bad <- mean(!is.finite(bt))
    boot_ok <- sum(is.finite(bt))
    # With many resamples lacking a positive denominator, an interval over
    # the rest would be conditional on a favourable subset; suppress it.
    ci <- if (boot_bad > 0.05) c(NA_real_, NA_real_) else
      .percentile_ci(bt, conf)
  }
  den_rel <- den / sum(abs(ka))
  flags <- c(interval_suppressed = R > 0 && is.finite(boot_bad) &&
               boot_bad > 0.05,
             cancelling_denominator = den_rel < 0.5,
             benchmark_outside_01 = bench < 0 || bench > 1)
  status <- if (any(flags)) paste(names(flags)[flags], collapse = "+") else "ok"
  data.frame(units = sum(ok), pooled_loss = pooled, lower = ci[1],
             upper = ci[2], random_benchmark = bench,
             retained_ratio_vs_random = (1 - pooled) / (1 - bench),
             denominator = den, denominator_relative = den_rel,
             boot_success = if (R > 0) boot_ok else NA_integer_,
             share_nonpositive_kappa = mean(ka <= 0),
             share_ratio_outside_01 = if (any(ka > 0)) {
               r <- kb[ka > 0] / ka[ka > 0]
               mean(r < 0 | r > 1)
             } else NA_real_,
             share_boot_nonpositive_denominator = boot_bad,
             status = status, stringsAsFactors = FALSE)
}

#' TCGA lung adenocarcinoma gene-level adequacy audit
#'
#' Derived, outcome-free gene-level estimates from the genome-wide audit in
#' the high-dimensional mediation paper: smoking as exposure, CpG
#' methylation (M-values) annotated to each gene as mediators, adjusted for
#' age, sex, stage, and tumor purity, 25 stratified two-fold splits. Only
#' aggregate information estimates are included; no participant-level data.
#'
#' @format A data frame with 1,314 rows (genes) and 7 columns:
#' \describe{
#'   \item{gene}{Gene symbol (UCSC RefGene annotation).}
#'   \item{p}{Number of annotated CpGs.}
#'   \item{n_prom}{Number of promoter CpGs.}
#'   \item{kappa}{Full exposure information (split-sample estimate).}
#'   \item{kappaB_mean}{Information retained by the gene mean.}
#'   \item{kappaB_prom}{Information retained by the promoter mean.}
#'   \item{kappaB_prom_nonprom}{Information retained by the two-column
#'     promoter plus non-promoter summary.}
#' }
#' @source TCGA LUAD Illumina 450K methylation (open-access tier, no
#'   controlled-access fields) via UCSC Xena; derived in the reproducibility
#'   archive of the high-dimensional mediation paper (Zenodo,
#'   doi:10.5281/zenodo.23106680). The script that builds this object from
#'   the archive's `genome_wide_audit.csv` is in the package's GitHub
#'   repository under `data-raw/`.
"luad_gene_audit"
