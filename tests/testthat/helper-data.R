# Survival data with heavily tied (rounded) follow-up times.
tied_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  event_time <- rexp(n, rate = exp(0.5 * x1 - 0.3 * x2))
  censor_time <- runif(n, 0, 4)
  data.frame(
    time = ceiling(4 * pmin(event_time, censor_time)),   # many ties
    status = as.integer(event_time <= censor_time),
    x1 = x1, x2 = x2,
    lon = rep(1:10, length.out = n),
    lat = rep(1:6, each = n / 6)
  )
}
