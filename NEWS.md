# mgwcr 0.2.0

* The corrected AIC now defaults to the form used for geographically
  weighted regression, `-2 logPL + 2n(K + 1) / (n - K - 2)`, with `n` the
  number of events. The earlier form and `n` = number of observations remain
  available through `aicc_type = "standard"` and `aicc_n = "observations"`.
* New `adjusted_alpha()`: significance level adjusted for multiple testing,
  0.05 divided by the effective number of parameters of a coefficient
  surface. `local_estimates()` gains the columns `<covariate>.p.adjusted` and
  `<covariate>.significant`, `summary()` reports the number of locations
  significant at the adjusted level, and `plot(significant_only = TRUE)`
  uses it.
* `mgwcr()` now obtains standard errors and effective numbers of parameters
  from projection matrices updated at every backfitting step, as in
  Section 2.4 and the simulation study of the paper. The earlier direct
  solution at convergence is available with
  `mgwcr_control(hat = "fixed.point")`.
* `mgwcr_control()` allows 100 outer iterations and 100 backfitting cycles by
  default, as in the simulation study.

# mgwcr 0.1.0

* First version.
