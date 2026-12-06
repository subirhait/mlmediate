# Longitudinal module: horizon-specific projections, structural impulse
# responses, and risk-window drift.

#' Structural impulse responses of a triangular dynamic system
#'
#' Propagates a unit shock through the within-person transition system
#' \deqn{M_{t+1} = \phi_M M_t + a_W X_t + d_L L_t,}
#' \deqn{Y_{t+1} = \rho_Y Y_t + b_W M_t + e_L L_t,}
#' \deqn{L_{t+1} = \phi_L L_t + c_X X_t, \quad X_{t+1} = \phi_X X_t.}
#' `kappa` is the response of \eqn{Y_{t+1+h}} to a unit shock in
#' \eqn{M_{t+1}}, the structural mediator-to-outcome target at horizon
#' \eqn{h}; with no confounder block it equals
#' \eqn{b_W \sum_{r=0}^{h-1}\phi_M^r\rho_Y^{h-1-r}}.
#'
#' `theta_total` is the response of \eqn{Y_{t+1+h}} to a unit shock in
#' \eqn{X_t}. It equals the indirect effect through \eqn{M} only when the
#' confounder block is switched off. With \eqn{e_L \ne 0} the shock also
#' reaches \eqn{Y} along \eqn{X \to L \to Y} without passing through
#' \eqn{M}. Because the system is linear, the total splits into
#' `theta_via_m` (every path that passes through \eqn{M}, obtained by
#' removing the direct \eqn{L \to Y} transition) and `theta_other`
#' (paths that bypass \eqn{M}). These are path-specific responses in the
#' stated linear system, not nonparametrically identified effects.
#'
#' @param h Horizon(s), positive integers.
#' @param phi_m,rho_y Mediator and outcome persistence.
#' @param b_w Within-person mediator-to-outcome transition.
#' @param a_w Within-person treatment-to-mediator transition (needed for
#'   the `theta` columns).
#' @param phi_x Treatment persistence.
#' @param phi_l,c_x,d_l,e_l Optional time-varying confounder block.
#' @return A data frame with `h`, `kappa`, `theta_total`, `theta_via_m`,
#'   and `theta_other`.
#' @examples
#' dyn_impulse(h = 1:3, phi_m = 0.55, rho_y = 0.65, b_w = 0.45, a_w = 0.30)
#' # With a treatment-induced confounder that also affects the outcome
#' dyn_impulse(h = 1:3, phi_m = 0.55, rho_y = 0.65, b_w = 0.45, a_w = 0.30,
#'             phi_l = 0.4, c_x = 0.5, d_l = 0.2, e_l = 0.3)
#' @export
dyn_impulse <- function(h, phi_m, rho_y, b_w, a_w = NA_real_, phi_x = 0,
                        phi_l = 0, c_x = 0, d_l = 0, e_l = 0) {
  if (!is.numeric(h) || !length(h) || any(!is.finite(h)) ||
      any(h < 1 | h != round(h))) {
    stop("h must be finite positive integers.", call. = FALSE)
  }
  pars <- list(phi_m = phi_m, rho_y = rho_y, b_w = b_w, phi_x = phi_x,
               phi_l = phi_l, c_x = c_x, d_l = d_l, e_l = e_l)
  for (nm in names(pars)) {
    v <- pars[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) {
      stop(nm, " must be a single finite number.", call. = FALSE)
    }
  }
  if (length(a_w) != 1L || (!is.na(a_w) && !is.finite(a_w))) {
    stop("a_w must be a single finite number or NA.", call. = FALSE)
  }
  propagate <- function(s, k, a, e) {
    for (i in seq_len(k)) {
      s <- c(m = phi_m * s[["m"]] + a * s[["x"]] + d_l * s[["l"]],
             y = rho_y * s[["y"]] + b_w * s[["m"]] + e * s[["l"]],
             l = phi_l * s[["l"]] + c_x * s[["x"]],
             x = phi_x * s[["x"]])
    }
    s[["y"]]
  }
  aw <- if (is.na(a_w)) 0 else a_w
  kap <- vapply(h, function(hh)
    propagate(c(m = 1, y = 0, l = 0, x = 0), hh, aw, e_l), 0)
  if (is.na(a_w)) {
    tot <- via <- rep(NA_real_, length(h))
  } else {
    xs <- c(m = 0, y = 0, l = 0, x = 1)
    tot <- vapply(h, function(hh) propagate(xs, hh + 1, aw, e_l), 0)
    via <- vapply(h, function(hh) propagate(xs, hh + 1, aw, 0), 0)
  }
  data.frame(h = h, kappa = kap, theta_total = tot, theta_via_m = via,
             theta_other = tot - via)
}

#' Risk-window drift of observed person means
#'
#' For a stationary random-intercept plus AR(1) process
#' \eqn{U_{it} = B_i + W_{it}}, the observed person mean over \eqn{n}
#' eligible occasions has variance \eqn{\sigma_B^2 + V_n(\rho)}, with
#' \deqn{V_n(\rho) = \frac{\sigma_W^2}{n^2}\Big[n + 2\sum_{k=1}^{n-1}(n-k)\rho^k\Big].}
#' The manifest within-person variance share and the manifest between-person
#' slope of an outcome \eqn{V_{it} = \beta_B B_i + \beta_W W_{it} + e_{it}}
#' on the observed mean are
#' \deqn{p(n) = \frac{\sigma_W^2 - V_n(\rho)}{\sigma_B^2 + \sigma_W^2}, \qquad
#' \beta_B^{obs}(n) = \frac{\beta_B\sigma_B^2 + \beta_W V_n(\rho)}{\sigma_B^2 + V_n(\rho)}.}
#' Longer outcome horizons leave fewer eligible anchor occasions, so both
#' the aggregation weight and the manifest between slope drift with the
#' horizon even when the latent process is stationary.
#'
#' @param n Number of eligible occasions (vector).
#' @param rho AR(1) autocorrelation of the within-person process, in
#'   \eqn{(-1, 1)}.
#' @param sigma2_b,sigma2_w Between- and within-person variances
#'   (nonnegative, not both zero).
#' @param beta_b,beta_w Optional latent between and within slopes.
#' @return A data frame with `n`, `V_n`, `p_n`, `p_latent`, and, if slopes
#'   are given, `beta_b_obs` and `beta_b`.
#' @examples
#' dyn_window(n = 8:4, rho = 0.6, beta_b = 0.55, beta_w = 0.30)
#' @export
dyn_window <- function(n, rho, sigma2_b = 1, sigma2_w = 1, beta_b = NULL,
                       beta_w = NULL) {
  if (!is.numeric(n) || !length(n) || any(!is.finite(n)) ||
      any(n < 1 | n != round(n))) {
    stop("n must be finite positive integers.", call. = FALSE)
  }
  if (length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1) {
    stop("rho must be a single number in (-1, 1) (stationary AR(1)).",
         call. = FALSE)
  }
  .check_finite(c(sigma2_b, sigma2_w), "The variances")
  if (length(sigma2_b) != 1L || length(sigma2_w) != 1L ||
      sigma2_b < 0 || sigma2_w < 0 || sigma2_b + sigma2_w <= 0) {
    stop("sigma2_b and sigma2_w must be single nonnegative numbers, not ",
         "both zero.", call. = FALSE)
  }
  if (xor(is.null(beta_b), is.null(beta_w))) {
    stop("Give both beta_b and beta_w, or neither.", call. = FALSE)
  }
  V <- vapply(n, function(nn) {
    k <- seq_len(nn - 1)
    sigma2_w / nn^2 * (nn + 2 * sum((nn - k) * rho^k))
  }, 0)
  out <- data.frame(n = n, V_n = V,
                    p_n = (sigma2_w - V) / (sigma2_b + sigma2_w),
                    p_latent = sigma2_w / (sigma2_b + sigma2_w))
  if (!is.null(beta_b)) {
    if (length(beta_b) != 1L || length(beta_w) != 1L) {
      stop("beta_b and beta_w must be single numbers.", call. = FALSE)
    }
    .check_finite(c(beta_b, beta_w), "beta_b and beta_w")
    out$beta_b_obs <- (beta_b * sigma2_b + beta_w * V) / (sigma2_b + V)
    out$beta_b <- beta_b
  }
  out
}

# Exact within-between split of a pooled slope through the origin, using
# person means over the person's eligible rows.
# `ref` is the variation of the regressor before residualization: a
# residual that keeps a negligible share of it is treated as no variation.
.wb_split <- function(x, y, id, ref = sum(x^2)) {
  xb <- .gmean(x, id)
  xw <- x - xb
  w <- sum(xw^2) / (sum(xw^2) + sum(xb^2))
  s_w <- .slope0(xw, y, ref = ref)
  s_b <- .slope0(xb, y, ref = ref)
  s_p <- .slope0(x, y, ref = ref)
  c(weight = w, within = s_w, between = s_b, pooled = s_p,
    identity_error = w * s_w + (1 - w) * s_b - s_p)
}

#' Horizon-specific within-between decomposition of a longitudinal
#' indirect effect
#'
#' For each horizon \eqn{h}, builds the anchor rows \eqn{(i, t)} at which
#' \eqn{X_t}, \eqn{M_t}, \eqn{Y_t}, \eqn{M_{t+1}}, and \eqn{Y_{t+1+h}} are
#' all observed (the horizon's risk set). Following the residualize-first
#' procedure, the second path is the slope of \eqn{Y_{t+1+h}} on
#' \eqn{M_{t+1}} after both are residualized on \eqn{(1, X_t, M_t, Y_t)}
#' and any covariates; the first path is the slope of \eqn{M_{t+1}} on
#' \eqn{X_t} after both are residualized on \eqn{(1, M_t, Y_t)} and
#' covariates. Each residualized regressor is split into person-mean
#' deviations and person means over that person's anchor rows, giving the
#' exact identities \eqn{a = p\,a_W + (1-p)\,a_B} and
#' \eqn{b = q\,b_W + (1-q)\,b_B} at every horizon.
#'
#' The pooled product \eqn{P_h = a\,b} is compared with the
#' level-respecting projection target \eqn{T_h^P = p\,a_W b_W + (1-p)\,a_B b_B};
#' their difference \eqn{A_h} is the fixed-horizon aggregation component,
#' split exactly into nonlinearity and weight-mismatch parts as in
#' [ml_distortion()].
#'
#' A manifest within-person projection is not, by itself, the structural
#' impulse response: in finite panels person-mean centering and
#' pooled-history adjustment add a projection-structure gap, which cannot
#' be estimated from these projections alone (compare with [dyn_impulse()]
#' in simulations). The `center_first` columns repeat the within-person
#' paths after person-centering every variable, including the lagged
#' history, before residualizing.
#'
#' With `risk_set = "available"` each horizon uses every eligible anchor
#' row, so differences across horizons mix temporal propagation with
#' changes in who is observed. With `risk_set = "common"` all horizons use
#' the intersection of their eligible anchor rows, so horizons are compared
#' on the same person-occasions.
#'
#' The treatment must vary within persons over time. A time-fixed treatment,
#' such as a randomized arm, has no within-person path; the function stops
#' rather than return a meaningless within-person decomposition.
#'
#' Every occasion that has the needed data serves as an anchor, including
#' the first. The longitudinal paper's simulations start anchors at the
#' second occasion; to match them, drop the first wave before calling.
#'
#' @param data Long-format data frame, one row per person-occasion.
#' @param id,time,treatment,mediator,outcome Column names. `time` must be
#'   integer-valued occasions (consecutive waves differ by 1).
#' @param horizons Integer horizon(s) \eqn{h \ge 1}.
#' @param covariates Optional numeric covariates measured at the anchor
#'   occasion \eqn{t}.
#' @param risk_set `"available"` (default) or `"common"`; see Details.
#' @param return_anchors If `TRUE`, the anchor rows (person id and anchor
#'   occasion) used at each horizon are attached as attribute `"anchors"`,
#'   so the risk sets can be audited.
#' @return A data frame with one row per horizon: risk-set size
#'   (`n_rows`, `n_persons`, `mean_rows_per_person`), weights `p` and `q`,
#'   paths, indirect effects, `P`, `T_P`, `A_h`, `A_nonlinearity`,
#'   `A_weight_mismatch`, center-first within paths, and the maximum
#'   identity error. A warning is issued when a horizon has essentially no
#'   within-person or between-person variation in a regressor, in which case
#'   the affected paths are `NA`.
#' @examples
#' d <- dyn_simulate(N = 300, T = 8, seed = 1)
#' dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:2)
#' dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:3,
#'               risk_set = "common")
#' @export
dyn_decompose <- function(data, id, time, treatment, mediator, outcome,
                          horizons = 1L, covariates = NULL,
                          risk_set = c("available", "common"),
                          return_anchors = FALSE) {
  risk_set <- match.arg(risk_set)
  data <- as.data.frame(data)
  roles <- c(id, time, treatment, mediator, outcome)
  if (length(roles) != 5L || !is.character(roles) || anyNA(roles)) {
    stop("id, time, treatment, mediator, and outcome must each be a single ",
         "column name.", call. = FALSE)
  }
  if (anyDuplicated(roles) || any(roles %in% covariates)) {
    stop("id, time, treatment, mediator, outcome, and covariates must be ",
         "distinct columns.", call. = FALSE)
  }
  .check_names(data, c(id, time, treatment, mediator, outcome, covariates))
  if (anyNA(data[[id]]) || anyNA(data[[time]])) {
    stop("id and time must not contain missing values.", call. = FALSE)
  }
  if (!is.numeric(data[[time]]) || any(!is.finite(data[[time]])) ||
      any(data[[time]] != round(data[[time]]))) {
    stop("time must be finite and integer-valued.", call. = FALSE)
  }
  for (v in c(treatment, mediator, outcome, covariates)) {
    if (!is.numeric(data[[v]])) stop("Column '", v, "' must be numeric.",
                                     call. = FALSE)
    if (any(is.infinite(data[[v]]))) {
      stop("Column '", v, "' contains infinite values.", call. = FALSE)
    }
  }
  if (!is.numeric(horizons) || !length(horizons) ||
      any(!is.finite(horizons)) ||
      any(horizons < 1 | horizons != round(horizons))) {
    stop("horizons must be positive integers.", call. = FALSE)
  }
  # The within-person a-path needs a treatment that changes over time. A
  # time-fixed treatment (for example a randomized arm) has no within-person
  # variation, and this decomposition does not apply to it.
  xv <- data[[treatment]]
  okx <- !is.na(xv)
  if (any(okx)) {
    dev <- xv[okx] - stats::ave(xv[okx], data[[id]][okx])
    if (sum(dev^2) <= 1e-12 * sum((xv[okx] - mean(xv[okx]))^2)) {
      stop("The treatment does not vary within persons. dyn_decompose() ",
           "needs a time-varying exposure; a time-fixed treatment such as ",
           "a randomized arm has no within-person path.", call. = FALSE)
    }
  }
  key <- paste(data[[id]], data[[time]], sep = "\r")
  if (anyDuplicated(key)) stop("Each id-time pair must appear once.",
                               call. = FALSE)
  look <- function(var, shift) {
    k <- paste(data[[id]], data[[time]] + shift, sep = "\r")
    data[[var]][match(k, key)]
  }
  Cv_all <- if (length(covariates)) as.matrix(data[, covariates, drop = FALSE]) else
    matrix(0, nrow(data), 0)
  base_ok <- stats::complete.cases(cbind(data[[treatment]], data[[mediator]],
                                         data[[outcome]],
                                         look(mediator, 1), Cv_all))
  elig <- lapply(horizons, function(h) base_ok & !is.na(look(outcome, 1 + h)))
  if (risk_set == "common") {
    common <- Reduce(`&`, elig)
    elig <- rep(list(common), length(horizons))
  }
  rows <- lapply(seq_along(horizons), function(j) {
    h <- horizons[j]
    ok <- elig[[j]]
    if (sum(ok) < 10L) stop("Fewer than 10 anchor rows at horizon ", h, ".",
                            call. = FALSE)
    X0 <- data[[treatment]][ok]; M0 <- data[[mediator]][ok]
    Y0 <- data[[outcome]][ok]; M1 <- look(mediator, 1)[ok]
    Yh <- look(outcome, 1 + h)[ok]
    Cv <- Cv_all[ok, , drop = FALSE]
    pid <- as.character(data[[id]][ok])

    # residualize first, then decompose
    Hb <- cbind(1, X0, M0, Y0, Cv)
    Ha <- cbind(1, M0, Y0, Cv)
    ss <- function(v) sum((v - mean(v))^2)
    bs <- .wb_split(.resid(M1, Hb), .resid(Yh, Hb), pid, ref = ss(M1))
    as <- .wb_split(.resid(X0, Ha), .resid(M1, Ha), pid, ref = ss(X0))
    if (anyNA(c(as[c("within", "between", "pooled")],
                bs[c("within", "between", "pooled")]))) {
      warning("Horizon ", h, ": a residualized regressor has essentially no ",
              "within-person or between-person variation; affected paths ",
              "are NA.", call. = FALSE)
    }

    # center first, then residualize on the centered history
    cen <- function(v) v - .gmean(v, pid)
    Xc <- cen(X0); M1c <- cen(M1); Yhc <- cen(Yh); M0c <- cen(M0); Y0c <- cen(Y0)
    Cc <- if (ncol(Cv)) apply(Cv, 2, cen) else Cv
    Hbc <- cbind(Xc, M0c, Y0c, Cc)
    Hac <- cbind(M0c, Y0c, Cc)
    rb <- .resid(M1c, Hbc)
    ra <- .resid(Xc, Hac)
    # cutoffs relative to the person-centered variation, so that adding a
    # constant to a variable cannot suppress a valid slope
    b_cf <- .slope0(rb, .resid(Yhc, Hbc), ref = sum(M1c^2))
    a_cf <- .slope0(ra, .resid(M1c, Hac), ref = sum(Xc^2))

    p <- as[["weight"]]; q <- bs[["weight"]]
    IE_W <- as[["within"]] * bs[["within"]]
    IE_B <- as[["between"]] * bs[["between"]]
    P <- as[["pooled"]] * bs[["pooled"]]
    T_P <- p * IE_W + (1 - p) * IE_B
    da <- as[["within"]] - as[["between"]]
    db <- bs[["within"]] - bs[["between"]]
    np <- length(unique(pid))
    data.frame(h = h, n_rows = sum(ok), n_persons = np,
               mean_rows_per_person = sum(ok) / np,
               p = p, q = q,
               a_W = as[["within"]], a_B = as[["between"]],
               a_pooled = as[["pooled"]],
               b_W = bs[["within"]], b_B = bs[["between"]],
               b_pooled = bs[["pooled"]],
               IE_W = IE_W, IE_B = IE_B, P = P, T_P = T_P, A_h = P - T_P,
               A_nonlinearity = -p * (1 - p) * da * db,
               A_weight_mismatch = -as[["pooled"]] * (p - q) * db,
               a_W_center_first = a_cf, b_W_center_first = b_cf,
               IE_W_center_first = a_cf * b_cf,
               max_identity_error = {
                 ie <- abs(c(as[["identity_error"]], bs[["identity_error"]]))
                 if (all(is.na(ie))) NA_real_ else max(ie, na.rm = TRUE)
               })
  })
  out <- do.call(rbind, rows)
  attr(out, "risk_set") <- risk_set
  if (isTRUE(return_anchors)) {
    attr(out, "anchors") <- stats::setNames(lapply(elig, function(ok)
      data.frame(id = data[[id]][ok], time = data[[time]][ok])),
      paste0("h", horizons))
  }
  out
}

#' Simulate a two-level dynamic mediation panel
#'
#' Random-intercept triangular dynamic system used in the longitudinal
#' paper's simulations: stable person components with between-person paths
#' `a_b` and `b_b`, plus within-person states following the transition
#' system in [dyn_impulse()]. Observed series are the sum of the two.
#'
#' @param N Number of persons.
#' @param T Number of occasions.
#' @param phi_x,phi_m,rho_y,a_w,b_w Within-person transition parameters.
#' @param a_b,b_b Between-person paths.
#' @param phi_l,c_x,d_l,e_l Optional time-varying confounder block.
#' @param seed Optional random seed.
#' @return A long data frame with `id`, `time`, observed `x`, `m`, `y`,
#'   latent within-person states `x_w`, `m_w`, `y_w`, and stable person
#'   components `x_b`, `m_b`, `y_b` (observed = within + between).
#' @export
dyn_simulate <- function(N = 600L, T = 10L, phi_x = 0, phi_m = 0.55,
                         rho_y = 0.65, a_w = 0.30, b_w = 0.45, a_b = 0.55,
                         b_b = 0.45, phi_l = 0, c_x = 0, d_l = 0, e_l = 0,
                         seed = NULL) {
  N <- .check_count(N, "N", min = 2L)
  T <- .check_count(T, "T", min = 3L)
  .check_finite(c(phi_x, phi_m, rho_y, a_w, b_w, a_b, b_b, phi_l, c_x, d_l,
                  e_l), "The simulation parameters")
  if (!is.null(seed)) {
    old_seed <- .get_seed()
    on.exit(.set_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  Bx <- stats::rnorm(N)
  Bm <- a_b * Bx + stats::rnorm(N, sd = 0.7)
  By <- b_b * Bm + stats::rnorm(N, sd = 0.7)
  x <- m <- y <- l <- matrix(0, N, T)
  x[, 1] <- stats::rnorm(N); m[, 1] <- stats::rnorm(N); y[, 1] <- stats::rnorm(N)
  if (c_x != 0 || phi_l != 0) l[, 1] <- stats::rnorm(N)
  for (t in seq_len(T - 1)) {
    x[, t + 1] <- phi_x * x[, t] + stats::rnorm(N)
    l[, t + 1] <- phi_l * l[, t] + c_x * x[, t] + stats::rnorm(N)
    m[, t + 1] <- phi_m * m[, t] + a_w * x[, t] + d_l * l[, t] + stats::rnorm(N)
    y[, t + 1] <- rho_y * y[, t] + b_w * m[, t] + e_l * l[, t] + stats::rnorm(N)
  }
  data.frame(id = rep(seq_len(N), each = T), time = rep(seq_len(T), N),
             x = as.vector(t(Bx + x)), m = as.vector(t(Bm + m)),
             y = as.vector(t(By + y)), x_w = as.vector(t(x)),
             m_w = as.vector(t(m)), y_w = as.vector(t(y)),
             x_b = rep(Bx, each = T), m_b = rep(Bm, each = T),
             y_b = rep(By, each = T))
}
