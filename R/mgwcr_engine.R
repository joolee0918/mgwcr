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
#
# Standard errors and effective numbers of parameters come from the
# projection matrices of the last outer iteration (Section 2.4), see
# `projection_matrices()` at the end of this file.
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
    cycle_bandwidths <- list()   # bandwidths used in every cycle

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
      cycle_bandwidths[[inner_cycle]] <- bandwidth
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
    last_outer_iteration <- list(score = score, weight = weight, eta = eta_at_start,
                                 cycle_bandwidths = cycle_bandwidths)
    # Settings stored by an earlier version of the package have no `hat`.
    hat_method <- if (is.null(control$hat)) "backfitting" else control$hat
    hat <- projection_matrices(x, locations, hat_method, start_bandwidth,
                               bandwidth, working, eta, last_outer_iteration)
    result$se <- hat$se
    result$enp_by_covariate <- as.numeric(hat$enp)
    result$enp <- sum(hat$enp)
    result$aicc <- information_criterion(loglik, result$enp)
  }
  result
}

# Projection (hat) matrices of the fitted model; they give the standard
# errors and the effective number of parameters of every covariate.
#
#   method = "backfitting": the matrices are updated at every backfitting step
#     of the last outer iteration (Eqs. 12-14), starting from the regression
#     of the adjusted dependent variable on all covariates with the common
#     starting bandwidth.  They use the score and working weights that were
#     held fixed during that outer iteration.
#   method = "fixed.point": the equations that the matrices satisfy at
#     convergence (Eq. 13) are solved directly, for the final bandwidths and
#     the working weights of the final fit.
#
# The two agree once the backfitting has converged.
projection_matrices <- function(x, locations, method, start_bandwidth,
                                final_bandwidth, final_working, final_eta,
                                last_outer_iteration) {
  p <- ncol(x)
  n_locations <- locations$n_locations
  location_index <- locations$index - 1L

  if (method == "fixed.point") {
    kernel_weights <- array(0, c(n_locations, n_locations, p))
    for (j in seq_len(p)) {
      kernel_weights[, , j] <- location_weights(locations, final_bandwidth[j])
    }
    adjusted_response <- final_eta + final_working$score / final_working$weight
    return(mgwcr_hat_matrix_cpp(x, final_working$weight, location_index,
                                kernel_weights, adjusted_response))
  }

  # One bandwidth per location, covariate and backfitting cycle.
  cycles <- last_outer_iteration$cycle_bandwidths
  bandwidth_by_cycle <- array(0, c(n_locations, p, length(cycles)))
  for (cycle in seq_along(cycles)) {
    for (j in seq_len(p)) {
      bandwidth_by_cycle[, j, cycle] <- location_bandwidths(locations, cycles[[cycle]][j])
    }
  }
  weight <- last_outer_iteration$weight
  adjusted_response <- last_outer_iteration$eta + last_outer_iteration$score / weight
  mgwcr_hat_matrix_backfitting_cpp(x, weight, location_index, locations$distance,
                                   location_bandwidths(locations, start_bandwidth),
                                   bandwidth_by_cycle, kernel_codes[[locations$kernel]],
                                   adjusted_response)
}
