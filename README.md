# mgwcr

Multiscale geographically weighted Cox regression: Cox proportional hazards
models whose coefficients vary over space.

| Function | What it does |
|---|---|
| `gwcr()` | one bandwidth for all covariates |
| `mgwcr()` | one bandwidth per covariate (backfitting) |
| `summary()`, `coef()`, `local_estimates()`, `plot()` | report a fit |
| `compare_models()` | global Cox, GWCR and MGWCR side by side |
| `adjusted_alpha()` | significance level adjusted for multiple testing |
| `mc_test()` | Monte Carlo test of whether coefficients vary over space |
| `simulate_mgwcr()` | data from the two simulation designs of the paper |
| `gw_distance()` | Euclidean or great-circle distance matrix |

Bandwidths minimise the corrected AIC of the partial likelihood,
`-2 logPL + 2n(K + 1) / (n - K - 2)`, where `K` is the effective number of
parameters and `n` the number of events (see `aicc_type` and `aicc_n` for
the alternatives). Tied event times are handled with the Breslow
approximation.

## Installation

```r
# install.packages("remotes")
remotes::install_github("joolee0918/mgwcr")
```

The package needs a C++ compiler and the packages Rcpp, RcppArmadillo and
survival.

## Quick start

```r
library(mgwcr)

# Simulated data: x1 has a constant effect, x2 a smooth trend, x3 a local effect
sim <- simulate_mgwcr(scenario = 2, grid_size = 15, seed = 1)

fit <- mgwcr(Surv(time, status) ~ x1 + x2 + x3, data = sim, coords = c("u", "v"))
summary(fit)                 # bandwidths, coefficient summaries, model fit
head(local_estimates(fit))   # estimate, se, z and p for every location
plot(fit)                    # maps of the local coefficients
```

## Your own data

One row per subject, with the follow-up time, the event indicator, the
covariates and the location.

```r
# Coordinates in two columns; longitude / latitude give distances in km
fit <- mgwcr(Surv(time, status) ~ age + income + pm25,
             data = cohort, coords = c("longitude", "latitude"), longlat = TRUE)

# Areal data with your own distance matrix between areas
# (row and column names of `distance_matrix` are the area codes)
fit <- mgwcr(Surv(time, status) ~ age + income + pm25,
             data = cohort, location = "county", dmat = distance_matrix)

# An sf object: the centroids of the geometries are used
fit <- mgwcr(Surv(time, status) ~ age + income + pm25, data = cohort_sf)
```

Subjects with the same coordinates (or the same `location` value) form one
location and share one set of local coefficients.

Useful options:

* `kernel = "gaussian"`, `"exponential"` or `"bisquare"`
* `adaptive = TRUE`: the bandwidth is a number of nearest observations
  instead of a distance
* `bw = `: fix the bandwidth(s) instead of estimating them
* `gwcr(..., estimator = "local.likelihood")`: the estimator of Xue, Schifano
  and Hu (2020)

## Reading the output

* A bandwidth close to the largest distance between locations means the
  coefficient is essentially constant over space.
* `compare_models()` reports the AICc; a geographically weighted model is
  supported only if its AICc is clearly below that of the global Cox model.
* `mc_test()` checks whether the improvement exceeds what the fitting
  procedure produces by chance when locations are shuffled.
* Every location is tested separately, so `local_estimates()`, `summary()`
  and `plot(significant_only = TRUE)` compare the p-values with the level of
  `adjusted_alpha()`: 0.05 divided by the effective number of parameters of
  the coefficient surface (da Silva and Fotheringham, 2016).

## Notes

* Covariates are centred by default. The model has no intercept, so with
  spatially varying coefficients the centring affects the fitted hazard.
* Standard errors use the diagonal of the information matrix of the linear
  predictor, as in the paper. For `mgwcr()` they come from projection
  matrices that are updated at every backfitting step (Section 2.4 of the
  paper). This is the slowest part for many locations; with thousands of
  locations use `se = FALSE` first. `mgwcr_control(hat = "fixed.point")`
  solves for the matrices at convergence instead, which is about twice as
  fast and gives nearly the same values.
