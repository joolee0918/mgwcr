test_that("MGWCR separates the spatial scales of scenario 2", {
  sim <- simulate_mgwcr(scenario = 2, grid_size = 14, correlated = FALSE, seed = 3)
  fit <- mgwcr(Surv(time, status) ~ x1 + x2 + x3, data = sim, coords = c("u", "v"))

  expect_s3_class(fit, "mgwcr")
  expect_true(fit$converged)
  expect_equal(dim(coef(fit)), c(14^2, 3))
  # constant effect: widest bandwidth; local effect: narrowest
  expect_gt(fit$bandwidth[["x1"]], fit$bandwidth[["x3"]])
  expect_gt(fit$bandwidth[["x2"]], fit$bandwidth[["x3"]])
  # better than the ordinary Cox model
  expect_lt(fit$aicc, fit$global$aicc)

  truth <- unique(sim[, c("u", "v", "beta3")])
  estimates <- local_estimates(fit)
  merged <- merge(estimates, truth, by.x = c("x", "y"), by.y = c("u", "v"))
  expect_gt(cor(merged$x3, merged$beta3), 0.8)
})

test_that("with one covariate GWCR and MGWCR give the same standard errors", {
  sim <- simulate_mgwcr(scenario = 1, grid_size = 8, seed = 5)
  single <- gwcr(Surv(time, status) ~ x1, data = sim, coords = c("u", "v"), bw = 3)
  multi <- mgwcr(Surv(time, status) ~ x1, data = sim, coords = c("u", "v"), bw = 3,
                 control = mgwcr_control(tol_outer = 1e-8))
  expect_equal(coef(multi), coef(single), tolerance = 1e-3)
  expect_equal(multi$se, single$se, tolerance = 1e-3)
  expect_equal(multi$enp, single$enp, tolerance = 1e-3)
})

test_that("reporting functions run and have the documented shape", {
  sim <- simulate_mgwcr(scenario = 1, grid_size = 7, seed = 2)
  fit <- mgwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"))

  estimates <- local_estimates(fit)
  expect_equal(nrow(estimates), 49)
  expect_true(all(c("location", "x", "y", "n", "events", "x1", "x1.se", "x1.z", "x1.p")
                  %in% names(estimates)))
  comparison <- compare_models(fit$gwcr, fit)
  expect_equal(comparison$Model, c("Global Cox", "GWCR (local scoring)", "MGWCR"))
  expect_output(print(fit), "Multiscale geographically weighted Cox regression")
  expect_output(print(summary(fit)), "Local coefficients")

  single <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"))
  test <- mc_test(single, nsim = 5, seed = 1)
  expect_equal(nrow(test), 3)
  expect_true(all(test$`p-value` > 0 & test$`p-value` <= 1))
})

test_that("missing values are dropped and reported", {
  sim <- simulate_mgwcr(scenario = 1, grid_size = 6, seed = 4)
  sim$x1[c(3, 10)] <- NA
  fit <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"), bw = 4)
  expect_equal(fit$n, nrow(sim) - 2)
  expect_equal(fit$n_dropped, 2)
})

test_that("the AICc options change the criterion as documented", {
  standard <- mgwcr:::aicc_function("standard", 100)
  gwr <- mgwcr:::aicc_function("gwr", 100)
  expect_equal(standard(-50, 4), 100 + 2 * 4 + 2 * 4 * 5 / 95)
  expect_equal(gwr(-50, 4), 100 + 2 * 100 * 5 / 94)
  # the GWR form is the standard form with one more parameter
  expect_equal(gwr(-50, 4), standard(-50, 5))
  expect_equal(standard(-50, 99), Inf)

  sim <- simulate_mgwcr(scenario = 1, grid_size = 7, censor_time = 0.5, seed = 8)
  by_observations <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"))
  by_events <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"),
                    aicc_type = "gwr", aicc_n = "events")
  n_events <- sum(sim$status)
  expect_lt(n_events, nrow(sim))
  expect_equal(by_events$aicc,
               -2 * by_events$loglik +
                 2 * n_events * (by_events$enp + 1) / (n_events - by_events$enp - 2))
  # fewer effective observations: complexity is penalised more
  expect_gte(by_events$bandwidth, by_observations$bandwidth)
  expect_output(print(by_events), "gwr penalty, n = number of events")
})
