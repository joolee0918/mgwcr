#' Simulate survival data with spatially varying coefficients
#'
#' Generates data from the two designs of the simulation study in the paper,
#' on a square grid of locations with coordinates `u, v = 1, ..., grid_size`.
#'
#' * Scenario 1 (same spatial scale): `beta1 = (u + v) / 24`,
#'   `beta2 = (u - v) / 24`.
#' * Scenario 2 (different scales): `beta1 = 1` (constant),
#'   `beta2 = (u + v) / 24` (smooth trend) and
#'   `beta3 = (36 - (6 - u/2)^2) (36 - (6 - v/2)^2) / 360` (local).
#'
#' Event times are exponential with rate `exp(sum of x * beta)` and are
#' censored at `censor_time`.
#'
#' @param scenario 1 or 2.
#' @param grid_size Number of grid points per side (25 in the paper).
#' @param n_per_location Number of subjects at every grid point (2 in the paper).
#' @param correlated If `TRUE` (default) the covariates are correlated normal
#'   variables as in the paper; if `FALSE` they are independent.
#' @param censor_time Administrative censoring time.
#' @param seed Optional random seed.
#'
#' @return A data frame with the columns `time`, `status`, the covariates
#'   `x1`, `x2` (and `x3`), the coordinates `u`, `v`, and the true coefficients
#'   `beta1`, `beta2` (and `beta3`) of every subject's location.
#'
#' @examples
#' sim <- simulate_mgwcr(scenario = 2, grid_size = 10, seed = 1)
#' head(sim)
#' @export
simulate_mgwcr <- function(scenario = 2, grid_size = 25, n_per_location = 2,
                           correlated = TRUE, censor_time = 10, seed = NULL) {
  if (!scenario %in% c(1, 2)) {
    stop("`scenario` must be 1 or 2.")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  grid <- expand.grid(u = seq_len(grid_size), v = seq_len(grid_size))
  grid <- grid[rep(seq_len(nrow(grid)), each = n_per_location), ]
  n <- nrow(grid)
  u <- grid$u
  v <- grid$v

  if (scenario == 1) {
    beta <- cbind(beta1 = (u + v) / 24, beta2 = (u - v) / 24)
    correlation <- matrix(c(1, 0.5, 0.5, 1), 2)
  } else {
    beta <- cbind(beta1 = 1, beta2 = (u + v) / 24,
                  beta3 = (36 - (6 - u / 2)^2) * (36 - (6 - v / 2)^2) / 360)
    correlation <- matrix(c(1, 0.8, 0.4, 0.8, 1, 0.6, 0.4, 0.6, 1), 3)
  }
  p <- ncol(beta)
  if (!correlated) {
    correlation <- diag(p)
  }

  x <- matrix(stats::rnorm(n * p), n, p) %*% chol(correlation)
  colnames(x) <- paste0("x", seq_len(p))
  event_time <- stats::rexp(n, rate = exp(rowSums(x * beta)))

  data.frame(time = pmin(event_time, censor_time),
             status = as.integer(event_time < censor_time),
             x, u = u, v = v, beta, row.names = NULL)
}
