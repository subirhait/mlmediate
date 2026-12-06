#' mlmediate: Aggregation Diagnostics for Mediation
#'
#' Pooled or aggregated indirect effects can answer a different question
#' from the one their conclusions are phrased in. `mlmediate` makes that
#' change of estimand visible in three settings:
#'
#' * **Multilevel** (`ml_*`): [ml_decompose()], [ml_boot()],
#'   [ml_distortion()], [ml_surface()], [ml_frontier()], [ml_bounds()],
#'   [ml_standardize()].
#' * **Longitudinal** (`dyn_*`): [dyn_decompose()], [dyn_impulse()],
#'   [dyn_window()], [dyn_simulate()].
#' * **High-dimensional** (`hd_*`): [hd_population()], [hd_adequacy()],
#'   [hd_profile()], [hd_risk()], [hd_gap_test()], [hd_pool()].
#'
#' The package audits product-of-coefficients summaries and mediator
#' scores; it does not establish the causal assumptions (no unmeasured
#' confounding, positivity, temporal order, no exposure-induced
#' mediator-outcome confounding) that a mediation interpretation requires.
#'
#' @keywords internal
#' @importFrom stats coef
#' @importFrom graphics plot
"_PACKAGE"
