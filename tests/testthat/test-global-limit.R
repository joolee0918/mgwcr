# With a bandwidth so large that all kernel weights equal 1, every estimator
# must return the ordinary Cox fit at every location.
test_that("both GWCR estimators reduce to coxph for a huge bandwidth", {
  d <- tied_data()
  reference <- survival::coxph(Surv(time, status) ~ x1 + x2, data = d, ties = "breslow")

  for (estimator in c("local.scoring", "local.likelihood")) {
    fit <- gwcr(Surv(time, status) ~ x1 + x2, data = d, coords = c("lon", "lat"),
                bw = 1e6, estimator = estimator, tol = 1e-10)
    expect_true(fit$converged)
    expect_equal(unname(coef(fit)[1, ]), unname(coef(reference)), tolerance = 1e-5)
    expect_equal(unname(coef(fit)[1, ]), unname(coef(fit)[nrow(coef(fit)), ]),
                 tolerance = 1e-6)
  }
})

test_that("local-likelihood standard errors reduce to those of coxph", {
  d <- tied_data()
  reference <- survival::coxph(Surv(time, status) ~ x1 + x2, data = d, ties = "breslow")
  fit <- gwcr(Surv(time, status) ~ x1 + x2, data = d, coords = c("lon", "lat"),
              bw = 1e6, estimator = "local.likelihood")
  expect_equal(unname(fit$se[1, ]), unname(sqrt(diag(vcov(reference)))), tolerance = 1e-5)
  expect_equal(fit$enp, 2, tolerance = 1e-4)
})

test_that("MGWCR with huge fixed bandwidths reduces to coxph", {
  d <- tied_data()
  reference <- survival::coxph(Surv(time, status) ~ x1 + x2, data = d, ties = "breslow")
  fit <- mgwcr(Surv(time, status) ~ x1 + x2, data = d, coords = c("lon", "lat"),
               bw = c(1e6, 1e6), control = mgwcr_control(tol_outer = 1e-9))
  expect_equal(unname(coef(fit)[1, ]), unname(coef(reference)), tolerance = 1e-4)
  expect_equal(fit$enp, 2, tolerance = 1e-4)
})
