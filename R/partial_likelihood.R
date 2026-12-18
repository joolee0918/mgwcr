# Small wrappers around the C++ partial-likelihood routine.

# Smallest working weight; observations with a non-positive second derivative
# (those leaving before the first event) get this instead of zero.
weight_floor <- 1e-10

# Log partial likelihood (Breslow) of a linear predictor.
partial_loglik <- function(eta, time, status) {
  cox_working_cpp(eta, time, status)$loglik
}

# Score and working weights for the adjusted dependent variable
# Z = eta + score / weight  (Eq. 6, with A replaced by its diagonal).
working_quantities <- function(eta, time, status) {
  working <- cox_working_cpp(eta, time, status)
  weight <- as.numeric(working$weight)
  weight[weight <= 0] <- weight_floor
  list(loglik = working$loglik, score = as.numeric(working$score), weight = weight)
}

# Sum of `values` over the observations at each location (in location order).
sum_by_location <- function(values, locations) {
  as.numeric(rowsum(values, locations$index, reorder = TRUE))
}

# Linear predictor of every observation from a locations x covariates matrix.
linear_predictor <- function(x, coefficients, locations) {
  rowSums(x * coefficients[locations$index, , drop = FALSE])
}

# Harrell's C for a linear predictor (higher predictor = shorter survival).
concordance_index <- function(eta, time, status) {
  fit <- survival::concordance(survival::Surv(time, status) ~ eta, reverse = TRUE)
  unname(fit$concordance)
}

# Ordinary Cox model with constant coefficients, for reference.
fit_global_cox <- function(x, time, status, information_criterion) {
  fit <- survival::coxph(survival::Surv(time, status) ~ x, ties = "breslow")
  coefficients <- stats::setNames(unname(stats::coef(fit)), colnames(x))
  eta <- drop(x %*% coefficients)
  loglik <- partial_loglik(eta, time, status)
  list(
    coefficients = coefficients,
    se = stats::setNames(sqrt(diag(stats::vcov(fit))), colnames(x)),
    loglik = loglik,
    enp = ncol(x),
    aicc = information_criterion(loglik, ncol(x)),
    cindex = concordance_index(eta, time, status)
  )
}
