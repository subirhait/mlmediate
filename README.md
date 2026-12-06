# mlmediate

<!-- badges: start -->
[![R-CMD-check](https://github.com/subirhait/mlmediate/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/subirhait/mlmediate/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Aggregation distortion diagnostics for multilevel, longitudinal, and
high-dimensional mediation analysis.

A pooled or aggregated indirect effect can estimate a different quantity
from the one its conclusions describe. Pooling clustered data mixes
within- and between-cluster paths with two different weights; pooling a
panel does the same at every horizon, with weights that drift as the risk
set shrinks; and collapsing many mediators into one score can move part of
the mediated effect into the "direct" effect. `mlmediate` measures these
changes of estimand.

## What it adds to existing R tools

Existing packages **estimate** indirect effects. `mlmediate` **audits** what
a pooled or aggregated estimate targets, so it is meant to be used beside
them, not instead of them.

| Setting | Existing tools estimate | `mlmediate` adds |
|---|---|---|
| Multilevel | Indirect effects from multilevel models: `mediation` (Imai et al.), `multilevelmediation` (1-1-1 models with bootstrap), `bmlm` (Bayesian within-subject), `mlma` | The pooled within/between weight identities `a = p a_W + (1-p) a_B`, `b = q b_W + (1-q) b_B`; the exact split of aggregation distortion into nonlinearity and weight mismatch; the two-weight design surface, zero-distortion frontier, and sharp design bounds; design-standardized indirect effects |
| Longitudinal | Time-varying mediation curves (`tvmediation`), g-formula/TMLE effects (`causalMed`, `medltmle`), dynamic SEM elsewhere | Horizon-specific within/between projection identities on the actual risk set; the aggregation component `A_h = P_h - T_h^P`; center-first versus residualize-first history adjustment; structural impulse-response targets; closed-form risk-window drift of variance shares and manifest between-person slopes |
| High-dimensional | Indirect effects through many mediators (`HIMA`, `hdmed`, including principal directions of mediation) | An outcome-free audit of a *given* score: retained exposure information `kappa_B`, minimax loss `omega_B^2 = 1 - kappa_B/kappa`, the Cauchy adequacy profile `(m_B, gamma_B)` and its error probabilities, paired influence-function inference for the realized gap `D_B = IE_M - IE_Z`, and collection-level pooling across genes or pathways |

## Installation

```r
# Development version from GitHub
# install.packages("remotes")
remotes::install_github("subirhait/mlmediate")
```

Once released on CRAN: `install.packages("mlmediate")`.

## Example

```r
library(mlmediate)

# Multilevel
dat <- ml_simulate(J = 100, n = 15, seed = 1)
fit <- ml_decompose(dat, "x", "m", "y", "cluster")
fit
ml_bounds(fit)
plot(fit)

# Longitudinal
d <- dyn_simulate(N = 400, T = 8, seed = 2)
dyn_decompose(d, "id", "time", "x", "m", "y", horizons = 1:3)
dyn_window(n = 8:4, rho = 0.6, beta_b = 0.55, beta_w = 0.30)

# High-dimensional: outcome-free audit of the gene mean across 1,314 genes
with(luad_gene_audit, hd_pool(kappaB_mean, kappa, p, k = 1))
```

## Scope

The diagnostics are conditional on linear projection models. They show
which estimand a summary targets; they do not establish the causal
assumptions a mediation interpretation needs.

## References

Hait, S. (2026). Aggregation distortion in multilevel mediation: Estimand
geometry, design dependence, and diagnostics. arXiv:2609.29685.
<https://doi.org/10.48550/arXiv.2609.29685>

Hait, S. (2026). When does a pathway score preserve a mediated effect?
Aggregation geometry, minimax adequacy, and gap inference for
high-dimensional mediation. bioRxiv preprint.

Hait, S. (2026). Dynamic aggregation distortion in longitudinal mediation.
Manuscript under review.

## Citation

```r
citation("mlmediate")
```

## License

MIT
