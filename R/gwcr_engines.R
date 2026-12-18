# The two single-bandwidth estimators behind gwcr().
#
# Both return a list with the same elements:
#   coefficients, se       locations x covariates
#   bandwidth, eta, loglik, enp, aicc, converged, iterations

# ---------------------------------------------------------------------------
# Local scoring: geographically weighted regression of the adjusted dependent
# variable Z = eta + u / d on the covariates, repeated until the fitted terms
# stop changing.  The bandwidth is re-selected at every iteration.
#
# Stopping rule, the same as the outer loop of MGWCR (Eq. 10):
#   sqrt( sum_j mean_i (f_ij - f_ij_old)^2 / sum_i sum_j f_ij^2 ) < tol
# ---------------------------------------------------------------------------
fit_gwcr_local_scoring <- function(x, time, status, locations, start,
                                   bandwidth = NULL, search_range,
                                   information_criterion,
                                   max_iter = 100, tol = 1e-5) {
  p <- ncol(x)
  coefficients <- matrix(start, locations$n_locations, p, byrow = TRUE)
  terms <- x * coefficients[locations$index, , drop = FALSE]

  # Per-location sums needed by the weighted regression at the current eta.
  regression_sums <- function(eta) {
    working <- working_quantities(eta, time, status)
    weighted_response <- working$weight * eta + working$score      # d * Z
    sum_dxx <- matrix(0, p * p, locations$n_locations)
    sum_xdz <- matrix(0, p, locations$n_locations)
    for (j in seq_len(p)) {
      sum_xdz[j, ] <- sum_by_location(x[, j] * weighted_response, locations)
      for (l in seq_len(p)) {
        sum_dxx[(l - 1) * p + j, ] <-
          sum_by_location(working$weight * x[, j] * x[, l], locations)
      }
    }
    list(sum_dxx = sum_dxx, sum_xdz = sum_xdz)
  }

  regress <- function(sums, candidate, want_se = FALSE) {
    local_regression_multi_cpp(sums$sum_dxx, sums$sum_xdz, locations$distance,
                               location_bandwidths(locations, candidate),
                               kernel_codes[[locations$kernel]], want_se)
  }

  criterion_at <- function(sums, candidate) {
    fit <- regress(sums, candidate)
    if (!fit$ok) {
      return(Inf)
    }
    eta <- linear_predictor(x, fit$coefficient, locations)
    information_criterion(partial_loglik(eta, time, status), fit$trace)
  }

  iteration <- 0
  change <- Inf
  selected <- bandwidth
  while (iteration < max_iter && change > tol) {
    sums <- regression_sums(rowSums(terms))
    if (is.null(bandwidth)) {
      search <- golden_section_search(
        function(candidate) criterion_at(sums, candidate),
        search_range[["lower"]], search_range[["upper"]],
        whole_number = locations$adaptive
      )
      selected <- search$bandwidth
    }
    coefficients <- regress(sums, selected)$coefficient

    previous_terms <- terms
    terms <- x * coefficients[locations$index, , drop = FALSE]
    change <- relative_change(terms, previous_terms)
    iteration <- iteration + 1
  }

  # Effective number of parameters and standard errors at the final fit.
  eta <- rowSums(terms)
  final <- regress(regression_sums(eta), selected, want_se = TRUE)
  loglik <- partial_loglik(eta, time, status)
  list(
    coefficients = coefficients,
    se = final$se,
    bandwidth = selected,
    eta = eta,
    loglik = loglik,
    enp = final$trace,
    aicc = information_criterion(loglik, final$trace),
    converged = change <= tol,
    iterations = iteration
  )
}

# Change of the additive terms f_ij between two iterations (Eq. 10).
relative_change <- function(terms, previous_terms) {
  sqrt(sum(colMeans((terms - previous_terms)^2)) / sum(terms^2))
}

# ---------------------------------------------------------------------------
# Local partial likelihood (Xue, Schifano and Hu 2020): at every location the
# kernel-weighted partial likelihood is maximised.
# ---------------------------------------------------------------------------
fit_gwcr_local_likelihood <- function(x, time, status, locations, start,
                                      bandwidth = NULL, search_range,
                                      information_criterion) {
  zero_based_location <- locations$index - 1L

  fit_at <- function(candidate) {
    fit <- local_partial_likelihood_cpp(x, time, status, zero_based_location,
                                        locations$distance,
                                        location_bandwidths(locations, candidate),
                                        kernel_codes[[locations$kernel]], start)
    fit$all_converged <- all(fit$converged == 1) && all(is.finite(fit$linear_predictor))
    if (fit$all_converged) {
      fit$loglik <- partial_loglik(fit$linear_predictor, time, status)
      fit$enp <- sum(fit$leverage)
      fit$aicc <- information_criterion(fit$loglik, fit$enp)
    } else {
      fit$loglik <- NA_real_
      fit$enp <- NA_real_
      fit$aicc <- Inf
    }
    fit
  }

  if (is.null(bandwidth)) {
    search <- golden_section_search(
      function(candidate) fit_at(candidate)$aicc,
      search_range[["lower"]], search_range[["upper"]],
      whole_number = locations$adaptive
    )
    bandwidth <- search$bandwidth
  }

  fit <- fit_at(bandwidth)
  list(
    coefficients = fit$coefficient,
    se = fit$se,
    bandwidth = bandwidth,
    eta = as.numeric(fit$linear_predictor),
    loglik = fit$loglik,
    enp = fit$enp,
    aicc = if (is.finite(fit$aicc)) fit$aicc else NA_real_,
    converged = fit$all_converged,
    iterations = max(fit$iterations)
  )
}
