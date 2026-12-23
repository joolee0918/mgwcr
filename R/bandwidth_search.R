# Corrected Akaike information criterion of the partial likelihood.
#
# Returns a function (loglik, enp) -> AICc for the chosen penalty and sample
# size, where enp (K) is the effective number of parameters:
#
#   type "gwr"       -2 logPL + 2n(K + 1) / (n - K - 2)           (default)
#   type "standard"  -2 logPL + 2K + 2K(K + 1) / (n - K - 1)
#
# The "gwr" form is the one used for geographically weighted regression
# (Hurvich, Simonoff and Tsai 1998); it equals the standard form with one more
# parameter.  `n` is the number of events (default) or of observations.
# Models with too many parameters for the sample size get Inf.
aicc_function <- function(type, n) {
  force(type)
  force(n)
  function(loglik, enp) {
    if (!is.finite(enp) || enp >= n - 2) {
      return(Inf)
    }
    if (type == "standard") {
      penalty <- 2 * enp + 2 * enp * (enp + 1) / (n - enp - 1)
    } else {
      penalty <- 2 * n * (enp + 1) / (n - enp - 2)
    }
    -2 * loglik + penalty
  }
}

# The sample size entering the AICc: all observations, or the events only.
aicc_sample_size <- function(aicc_n, status) {
  if (aicc_n == "events") sum(status) else length(status)
}

# Golden-section search for the bandwidth that minimises `objective`.
#
# Same stopping rule as GWmodel: stop when the bracket, or the difference
# between the two trial values of the objective, falls below a tolerance.
# `objective` may return Inf where the model cannot be fitted, which happens
# for bandwidths that are too small; the lower end is then moved up.
# With `whole_number = TRUE` the bandwidth is a number of nearest neighbours.
golden_section_search <- function(objective, lower, upper, whole_number = FALSE) {
  bracket_tol <- if (whole_number) 1 else 1e-4
  value_tol <- 1e-4
  if (whole_number) {
    real_objective <- objective
    objective <- function(bandwidth) real_objective(round(bandwidth))
  }
  golden_ratio <- (sqrt(5) - 1) / 2

  step <- golden_ratio * (upper - lower)
  high_trial <- lower + step
  low_trial <- upper - step
  value_high <- objective(high_trial)
  value_low <- objective(low_trial)
  evaluations <- 2L

  repeat {
    if (!is.finite(value_high) && !is.finite(value_low)) {
      lower <- low_trial
      step <- golden_ratio * (upper - lower)
      high_trial <- lower + step
      low_trial <- upper - step
      value_high <- objective(high_trial)
      value_low <- objective(low_trial)
      evaluations <- evaluations + 2L
      if (abs(step) <= bracket_tol) break
      next
    }
    if (abs(step) <= bracket_tol || abs(value_low - value_high) <= value_tol) {
      break
    }
    step <- golden_ratio * step
    if (value_high < value_low) {
      lower <- low_trial
      low_trial <- high_trial
      value_low <- value_high
      high_trial <- lower + step
      value_high <- objective(high_trial)
    } else {
      upper <- high_trial
      high_trial <- low_trial
      value_high <- value_low
      low_trial <- upper - step
      value_low <- objective(low_trial)
    }
    evaluations <- evaluations + 1L
  }

  best <- if (value_high < value_low) high_trial else low_trial
  list(
    bandwidth = if (whole_number) round(best) else best,
    value = min(value_high, value_low),
    evaluations = evaluations
  )
}
