# mlmediate 0.1.0

* First release. Three modules:
  - Multilevel: `ml_decompose()`, `ml_boot()`, `ml_distortion()`,
    `ml_surface()`, `ml_frontier()`, `ml_bounds()`, `ml_standardize()`,
    `ml_simulate()`, and a `plot()` method.
  - Longitudinal: `dyn_decompose()`, `dyn_impulse()`, `dyn_window()`,
    `dyn_simulate()`.
  - High-dimensional: `hd_population()`, `hd_adequacy()`, `hd_profile()`,
    `hd_risk()`, `hd_gap_test()`, `hd_pool()`, and the `luad_gene_audit`
    data set.

## Changes made after the pre-release technical review

* `hd_risk()` now treats a zero-scale profile as a point mass. An exact
  score (`m = 0`, `gamma = 0`) no longer reports a probability of 1 of
  overstatement. New columns `prob_exact` and `prob_complete_loss`.
* `hd_gap_test()` returns `status = "equivalent"` with a zero gap and an
  `NA` p-value when `B` is a full-rank p x p transformation, and
  `"degenerate_se"` when the paired standard error is numerically zero.
* `ml_decompose()` keeps `SPI` as the diagonal suppression-proximity index
  of the multilevel paper and adds `SPI_2d`, which measures the a-path zero
  along p and the b-path zero along q.
* `ml_frontier()` uses the exact factorization
  A(p, q) = (b_W - b_B){a(p) q - p a_W}, always includes the corners (0, 0)
  and (1, 1), returns a `segment` column so pieces separated by a pole are
  not joined, and labels the result `"all"`, `"curve"`, `"points"`,
  `"vertical"`, or a combination. Tolerances are relative to the a-path and
  b-path scales separately. `plot()` handles a surface that is zero
  everywhere.
* `ml_boot()` reports attempted, successful, and failed replicates with
  reasons, drops replicates that fail the identity checks, and warns when
  more than 5% fail. For the nonregular quantities (`SPI`, `SPI_2d`, the
  zero weights) it reports the bootstrap frequency with which they exist
  instead of percentile intervals.
* `hd_adequacy()` reports a `status` per score (`"ok"`, `"unstable_ratio"`,
  `"nonpositive_kappa"`, `"kappa_not_estimable"`, `"insufficient_df"`,
  `"singular_score_covariance"`, `"no_valid_splits"`), valid-split counts,
  and split-to-split standard deviations; the ratio is formed from splits
  in which both estimates exist. Score columns are addressed by position,
  so a score may be named `"kappa"`. Folds with a non-estimable exposure
  effect are skipped.
* `hd_profile()` documentation now states that the inverse score
  covariance is a shared full-sample plug-in, so the estimator is
  consistent rather than exactly unbiased. A full-rank p x p score returns
  the exact profile (0, 0) with status `"equivalent"`; a nonpositive
  scale estimate returns `gamma = NA` with status
  `"negative_scale_estimate"` so it cannot be mistaken for a point mass in
  `hd_risk()`.
* `hd_population()` returns `NA` relative quantities and status
  `"no_exposure_information"` when alpha = 0.
* `dyn_impulse()` splits the exposure response into `theta_total`,
  `theta_via_m`, and `theta_other` (paths that bypass the mediator).
* `dyn_decompose()` gains `risk_set = "common"` to compare horizons on the
  same person-occasions, returns `A_nonlinearity` and `A_weight_mismatch`
  per horizon, and warns when a horizon lacks within- or between-person
  variation.
* `dyn_simulate()` also returns the stable person components.
* Systematic input validation across all modules, including infinite
  values; scale-aware tolerances for slopes, with center-first cutoffs
  relative to person-centered variation. `hd_pool()` validates
  1 <= k <= p, rejects a nonpositive pooled denominator, and reports the
  share of units with nonpositive or out-of-range information estimates
  and the share of bootstrap resamples with a nonpositive denominator.

## Changes made after the third technical review

* `hd_population()` returns an exact zero profile, `omega2 = 0`, and
  `D_B = 0` with status `"exact"` for a full-rank p x p score or when
  Sigma^{-1} alpha lies in the span of `B` (backward-error criterion), so
  rounding can no longer produce false fragility downstream in
  `hd_risk()`.
* `hd_population()` rejects asymmetric `Sigma` with a tolerance relative to
  the scale of `Sigma`, then symmetrizes it.
* The score-covariance singularity check compares each score's residual
  variance with its own total variance and then works on the correlation
  scale, so a valid score is no longer rejected because another mediator
  has a much larger variance.
* `ml_frontier()` decides structural degeneracies by exact zeros and uses
  convex combinations, so a small nonzero path is never treated as zero.
* `hd_adequacy()` displays the paired-split means that form the ratio
  (all-split means are also returned) and states the conditions for
  unbiasedness, including that covariance-based split rejection is not
  covered.
* `hd_pool()` reports the pooled denominator, a cancellation indicator,
  the number of successful bootstrap resamples, and a status; it flags a
  random benchmark outside [0, 1] instead of clipping, and suppresses the
  interval when more than 5% of resamples lack a positive denominator.
* `hd_risk()` uses lower and upper Cauchy tails directly for accuracy in
  extreme tails.
* `ml_standardize()` refuses a bootstrap computed from a different fit.
* `ml_decompose()` validates `tol`, `min_cluster_size`, `standardize`,
  distinct column roles, finite covariates, and stops when covariates (or
  the treatment, for the mediator) leave no variation.
* `dyn_decompose()` rejects non-finite horizons, overlapping column roles,
  and a treatment that does not vary within persons (a time-fixed arm),
  measures residual variation against the unresidualized variable, and can
  return the anchor rows of each horizon (`return_anchors = TRUE`).
* New simulation test: the paired gap interval's coverage and the test's
  size are checked against known population values.

## Changes made after the fourth technical review

* `hd_population()` has a new numerical core: whitened Householder QR
  projection (Sigma = L L', v = L^{-1} alpha, score space L' B). The loss
  is computed from the discarded component itself, the Cauchy scale from
  the component of u orthogonal to alpha, and the gap as u' beta, so no
  result rests on subtracting nearly equal quantities. The previous
  condition-number-scaled exactness tolerance, which could label a score
  that keeps none of the exposure direction as exact, is removed. Statuses
  are now `"equivalent"`, `"exact"` (rounding-level residual only),
  `"near_exact"`, `"ill_conditioned"`, `"no_exposure_information"`, and
  `"ok"`, and a `residual_norm` column is returned.
* Covariance symmetry is checked on the correlation scale.
* `ml_frontier()` classifies the cases analytically (equal b-paths;
  opposite-signed a-paths give only the two corners; same-signed a-paths
  give a curve inside the square; a zero a-path adds a boundary line) and
  no longer snaps out-of-square values to the boundary. Sign tests do not
  underflow for tiny paths.
* Bootstrap provenance uses a fingerprint of the prepared data and
  settings, so a bootstrap from a different data set with the same point
  estimates (for example, duplicated clusters) is rejected.
* `hd_adequacy()` and `hd_profile()` compute score covariances from
  `M %*% B` and form a p x p covariance only when the full information is
  estimable, so scores of very high-dimensional mediators (embeddings,
  methylation arrays) do not require a p x p matrix.
* `print.hd_adequacy()` shows the number of paired splits.
* Documentation states that the gap test assumes independent rows and that
  the Cauchy profile, unlike the information loss, depends on the
  coordinates of the spherical benchmark.
* Further validation (empty or nonnumeric weights, `local_half_width`,
  finite scalar horizons, windows, and slopes); bootstrap failure reasons
  keep the error text.
* New tests: comparison of `hd_population()` with a direct reference
  calculation on random problems, invariance of the loss and gap to
  mediator units spanning twelve orders of magnitude, and a regression test
  for each counterexample in the review.

## Change made after the fifth technical review

* `hd_population()` computes its QR factorization on unit-length columns
  with rank tolerance 1e-14, consistent with the 1e12 conditioning limit.
  R's default tolerance (1e-7) could drop a valid, nearly parallel
  whitened score direction and report 100% loss for a score that loses
  nothing. A numerical rank below `ncol(B)` is now reported as
  `"ill_conditioned"`. The full-rank check on `B` uses the same tolerance.
