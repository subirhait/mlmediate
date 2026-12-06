# Internal helpers shared by the three modules.

.z <- function(x) {
  s <- stats::sd(x)
  if (!is.finite(s) || s <= 0) {
    stop("Cannot standardize a variable with zero or undefined variance.",
         call. = FALSE)
  }
  (x - mean(x)) / s
}

# Residuals of y (vector or matrix) on the columns of X. Uses a pivoted QR,
# so rank-deficient X (for example an empty factor level in a bootstrap
# sample) is handled without error.
.resid <- function(y, X) {
  qr.resid(qr(X), y)
}

# Least-squares slope through the origin. `ref` is the sum of squares of
# the variable before it was split; the slope is treated as undefined only
# when `x` carries a negligible share of that variation (scale-aware).
.slope0 <- function(x, y, ref = NULL) {
  den <- sum(x^2)
  if (is.null(ref)) ref <- den
  if (!is.finite(den) || den <= 0 || den <= 1e-12 * ref) return(NA_real_)
  sum(x * y) / den
}

# Group mean, repeated once per row.
.gmean <- function(x, g) {
  stats::ave(x, g, FUN = mean)
}

.check_names <- function(data, vars) {
  miss <- setdiff(vars, names(data))
  if (length(miss)) {
    stop("Variable(s) not found in data: ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
  invisible(TRUE)
}

.as_B_list <- function(B, p) {
  if (is.matrix(B) || (is.numeric(B) && is.null(dim(B)))) B <- list(score = B)
  if (!is.list(B) || !length(B)) {
    stop("B must be a p x k matrix or a named list of such matrices.",
         call. = FALSE)
  }
  if (is.null(names(B)) || any(is.na(names(B)) | names(B) == "")) {
    names(B) <- paste0("B", seq_along(B))
  }
  if (anyDuplicated(names(B))) {
    stop("Aggregation names must be unique.", call. = FALSE)
  }
  lapply(B, function(b) {
    if (!is.numeric(b)) {
      stop("Each aggregation matrix must be numeric.", call. = FALSE)
    }
    b <- as.matrix(b)
    if (!ncol(b) || !nrow(b)) {
      stop("Each aggregation matrix must have at least one column.",
           call. = FALSE)
    }
    if (any(!is.finite(b))) {
      stop("Aggregation matrices must have finite entries.", call. = FALSE)
    }
    if (nrow(b) != p) {
      stop("Each aggregation matrix must have ", p,
           " rows (one per mediator).", call. = FALSE)
    }
    # rank on unit-length columns with the same tolerance as the projection
    # code, so a valid but nearly parallel score is not rejected here
    bn <- sweep(b, 2, sqrt(colSums(b^2)), "/")
    if (any(colSums(b^2) == 0) || qr(bn, tol = 1e-14)$rank < ncol(b)) {
      stop("Each aggregation matrix must have full column rank.",
           call. = FALSE)
    }
    b
  })
}

.percentile_ci <- function(x, conf) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(c(NA_real_, NA_real_))
  a <- (1 - conf) / 2
  unname(stats::quantile(x, c(a, 1 - a), names = FALSE))
}

.fmt <- function(x, digits = 4) {
  formatC(x, format = "f", digits = digits)
}

# Save and restore the global RNG state so that a user-supplied seed does
# not leave the caller's random number stream changed.
.get_seed <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
}

.set_seed <- function(old) {
  if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", old, envir = globalenv())
  }
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Argument checks
# ---------------------------------------------------------------------------

.check_conf <- function(conf) {
  if (length(conf) != 1L || !is.numeric(conf) || !is.finite(conf) ||
      conf <= 0 || conf >= 1) {
    stop("conf must be a single number strictly between 0 and 1.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.check_count <- function(x, name, min = 1L) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x != round(x) || x < min) {
    stop(name, " must be a single integer >= ", min, ".", call. = FALSE)
  }
  as.integer(x)
}

.check_finite <- function(x, name) {
  if (!is.numeric(x) || any(!is.finite(x))) {
    stop(name, " must be numeric with finite values (no NA, NaN, or Inf).",
         call. = FALSE)
  }
  invisible(TRUE)
}

.check_unit <- function(x, name) {
  if (!is.numeric(x) || anyNA(x) || any(x < 0 | x > 1)) {
    stop(name, " must contain non-missing values in [0, 1].", call. = FALSE)
  }
  invisible(TRUE)
}

# Is the residual covariance G of a score numerically singular? Each score
# column is first compared with its own total (unresidualized) variance in
# `Gtot`: a column whose residual variance is a negligible share of its
# total variation is (almost) a deterministic function of the exposure and
# covariates. The remaining check is on the correlation scale, so it does
# not depend on the units of the mediators or on unrelated variances.
.near_singular <- function(G, Gtot) {
  G <- as.matrix(G); Gtot <- as.matrix(Gtot)
  dg <- diag(G); dt <- diag(Gtot)
  if (any(!is.finite(dg)) || any(!is.finite(dt))) return(TRUE)
  if (any(dt <= 0) || any(dg <= 1e-10 * dt)) return(TRUE)
  C <- G / sqrt(outer(dg, dg))
  ev <- tryCatch(eigen(C, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  anyNA(ev) || min(ev) <= 1e-12
}

# Validate a covariance matrix: finite, positive diagonal, symmetric on the
# correlation scale (so that mediators on very different scales are judged
# fairly), and positive definite. Rounding-level asymmetry is removed.
.check_covariance <- function(Sigma, p) {
  Sigma <- as.matrix(Sigma)
  if (!is.numeric(Sigma) || !all(dim(Sigma) == p)) {
    stop("Sigma must be a numeric p x p matrix.", call. = FALSE)
  }
  .check_finite(Sigma, "Sigma")
  dv <- diag(Sigma)
  if (any(dv <= 0)) stop("Sigma must have a positive diagonal.", call. = FALSE)
  s <- sqrt(dv)
  C <- Sigma / outer(s, s)
  if (max(abs(C - t(C))) > 1e-10) {
    stop("Sigma must be symmetric.", call. = FALSE)
  }
  Sigma <- (Sigma + t(Sigma)) / 2
  if (inherits(tryCatch(chol(Sigma), error = function(e) e), "error")) {
    stop("Sigma must be positive definite.", call. = FALSE)
  }
  Sigma
}

# Deterministic fingerprint of an R object (MD5 of its serialization).
.fingerprint <- function(x) {
  tf <- tempfile()
  on.exit(unlink(tf), add = TRUE)
  writeBin(serialize(x, NULL, version = 2), tf)
  unname(tools::md5sum(tf))
}
