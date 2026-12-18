# Backfitting algorithm of MGWCR (Section 2.3 and Figure 1 of the paper).
#
# Outer loop: recompute the score u and working weights d at the current
#             linear predictor; they define the adjusted dependent variable
#             Z = eta + u / d, which is held fixed during the inner loop.
# Inner loop: cycle over the covariates.  For covariate j the partial residual
#             Z - (sum of the other terms) is regressed on x_j by weighted
#             GWR, with the bandwidth of covariate j chosen by the AICc of
#             the partial likelihood.
#
# Stopping rules:
#   inner  |1 - logPL_old / logPL_new| < tol_inner, at least two cycles  (Eq. 9)
#   outer  sqrt( sum_j mean_i (f_ij - f_ij_old)^2 / sum_i sum_j f_ij^2 )
#          < tol_outer                                                   (Eq. 10)
# A covariate's bandwidth is frozen for the rest of an outer iteration once it
# has changed by less than `bw_tol` in `bw_stable` consecutive cycles.
fit_mgwcr_backfitting <- function(x, time, status, locations,
                                  start_coefficients, start_bandwidth, start_enp,
                                  fixed_bandwidth = NULL, search_range, control,
                                  information_criterion, compute_se = TRUE) {
  p <- ncol(x)
  index <- locations$index
  kernel_code <- kernel_codes[[locations$kernel]]
  search_bandwidths <- is.null(fixed_bandwidth)
  initial_bandwidth <- if (search_bandwidths) rep(start_bandwidth, p) else fixed_bandwidth

  coefficients <- start_coefficients
  enp_by_term <- rep(start_enp / p, p)       # current trace of every smoother
  terms <- x * coefficients[index, , drop = FALSE]
  eta <- rowSums(terms)
  working <- working_quantities(eta, time, status)

  outer_iteration <- 0
  outer_change <- Inf
  inner_cycles_total <- 0
  history <- list()

  while (outer_iteration < control$max_outer && outer_change > control$tol_outer) {
    # Quantities fixed during the inner loop.
    score <- working$score
    weight <- working$weight
    eta_at_start <- eta
    previous_terms <- terms

    # Every outer iteration restarts from the initial terms and bandwidths.
    terms <- x * start_coefficients[index, , drop = FALSE]
    eta_current <- rowSums(terms)
    bandwidth <- initial_bandwidth
    frozen <- rep(!search_bandwidths, p)
    stable_cycles <- integer(p)

    inner_cycle <- 0
    inner_change <- Inf
    loglik_previous <- 1e7       # guarantees at least two cycles
    while (inner_cycle < control$max_inner && inner_change > control$tol_inner) {
      for (j in seq_len(p)) {
        x_j <- x[, j]
        # weight * partial residual of covariate j
        weighted_residual <- score + weight * (eta_at_start - eta_current + terms[, j])
        sum_xq <- sum_by_location(x_j * weighted_residual, locations)
        sum_dxx <- sum_by_location(weight * x_j^2, locations)
        eta_without_j <- eta_current - terms[, j]

        regress <- function(candidate) {
          local_regression_single_cpp(sum_xq, sum_dxx, locations$distance,
                                      location_bandwidths(locations, candidate),
                                      kernel_code)
        }
        criterion_at <- function(candidate) {
          fit <- regress(candidate)
          enp <- fit$trace + sum(enp_by_term[-j])
          eta_candidate <- eta_without_j + x_j * fit$coefficient[index]
          information_criterion(partial_loglik(eta_candidate, time, status), enp)
        }

        if (!frozen[j]) {
          search <- golden_section_search(criterion_at, search_range[["lower"]],
                                          search_range[["upper"]],
                                          whole_number = locations$adaptive)
          if (abs(search$bandwidth - bandwidth[j]) > control$bw_tol) {
            stable_cycles[j] <- 0L
          } else {
            stable_cycles[j] <- stable_cycles[j] + 1L
            frozen[j] <- stable_cycles[j] >= control$bw_stable
          }
          bandwidth[j] <- search$bandwidth
        }

        fit <- regress(bandwidth[j])
        coefficients[, j] <- fit$coefficient
        enp_by_term[j] <- fit$trace
        terms[, j] <- x_j * coefficients[index, j]
        eta_current <- eta_without_j + terms[, j]
      }

      loglik_new <- partial_loglik(eta_current, time, status)
      inner_change <- abs(1 - loglik_previous / loglik_new)
      loglik_previous <- loglik_new
      inner_cycle <- inner_cycle + 1
    }

    inner_cycles_total <- inner_cycles_total + inner_cycle
    eta <- eta_current
    working <- working_quantities(eta, time, status)
    outer_change <- relative_change(terms, previous_terms)
    outer_iteration <- outer_iteration + 1
    history[[outer_iteration]] <- c(outer = outer_iteration, inner = inner_cycle,
                                    change = outer_change, loglik = loglik_previous,
                                    bandwidth)
  }

  loglik <- partial_loglik(eta, time, status)
  result <- list(
    coefficients = coefficients,
    bandwidth = bandwidth,
    eta = eta,
    loglik = loglik,
    converged = outer_change <= control$tol_outer,
    iterations = c(outer = outer_iteration, inner = inner_cycles_total),
    history = do.call(rbind, history)
  )

  if (compute_se) {
    kernel_weights <- array(0, c(locations$n_locations, locations$n_locations, p))
    for (j in seq_len(p)) {
      kernel_weights[, , j] <- location_weights(locations, bandwidth[j])
    }
    adjusted_response <- eta + working$score / working$weight
    hat <- mgwcr_hat_matrix_cpp(x, working$weight, index - 1L, kernel_weights,
                                adjusted_response)
    result$se <- hat$se
    result$enp_by_covariate <- as.numeric(hat$enp)
    result$enp <- sum(hat$enp)
    result$aicc <- information_criterion(loglik, result$enp)
  }
  result
}
