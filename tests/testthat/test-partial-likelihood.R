test_that("working quantities match survival::coxph with tied times", {
  d <- tied_data()
  x <- as.matrix(d[, c("x1", "x2")])
  beta <- c(0.4, -0.2)
  eta <- drop(x %*% beta)

  working <- mgwcr:::cox_working_cpp(eta, d$time, d$status)
  reference <- survival::coxph(survival::Surv(time, status) ~ x1 + x2, data = d,
                               ties = "breslow", init = beta,
                               control = survival::coxph.control(iter.max = 0))

  expect_equal(working$loglik, reference$loglik[2])
  expect_equal(as.numeric(working$score),
               unname(residuals(reference, type = "martingale")))
  expect_equal(sum(working$score), 0, tolerance = 1e-8)
})

test_that("working weights equal the formula written out directly", {
  d <- tied_data(n = 120)
  eta <- 0.3 * d$x1
  risk <- exp(eta)
  risk_set_sum <- sapply(d$time, function(t) sum(risk[d$time >= t]))
  hazard <- sapply(d$time, function(t) sum((d$status / risk_set_sum)[d$time <= t]))
  hazard_sq <- sapply(d$time, function(t) sum((d$status / risk_set_sum^2)[d$time <= t]))

  working <- mgwcr:::cox_working_cpp(eta, d$time, d$status)
  expect_equal(as.numeric(working$weight), risk * hazard - risk^2 * hazard_sq)
})
