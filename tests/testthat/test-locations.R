test_that("Euclidean and great-circle distances are correct", {
  expect_equal(gw_distance(cbind(c(0, 3), c(0, 4)))[1, 2], 5)

  # one degree of longitude on the equator: 111.32 km on WGS-84
  equator <- gw_distance(cbind(c(0, 1), c(0, 0)), longlat = TRUE)
  expect_equal(equator[1, 2], 111.32, tolerance = 1e-3)
  expect_equal(diag(equator), c(0, 0))

  skip_if_not_installed("sp")
  points <- cbind(c(-73.76, -78.88, -74.01), c(42.65, 42.89, 40.71))
  expect_equal(gw_distance(points, longlat = TRUE),
               unname(sp::spDists(points, longlat = TRUE)), tolerance = 1e-8)
})

test_that("a distance matrix with location labels gives the same fit as coordinates", {
  sim <- simulate_mgwcr(scenario = 1, grid_size = 6, seed = 6)
  sim$county <- paste0("c", sim$u, "_", sim$v)
  places <- unique(sim[, c("county", "u", "v")])
  dmat <- as.matrix(dist(places[, c("u", "v")]))
  dimnames(dmat) <- list(places$county, places$county)
  shuffled <- sample(nrow(dmat))

  by_coords <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"), bw = 3)
  by_matrix <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, location = "county",
                    dmat = dmat[shuffled, shuffled], bw = 3)
  expect_equal(unname(coef(by_matrix)), unname(coef(by_coords)))
})

test_that("adaptive bandwidths count nearest observations", {
  sim <- simulate_mgwcr(scenario = 1, grid_size = 6, n_per_location = 2, seed = 7)
  input <- mgwcr:::prepare_model_input(Surv(time, status) ~ x1 + x2, sim,
                                       coords = c("u", "v"), location = NULL,
                                       dmat = NULL, longlat = FALSE,
                                       kernel = "bisquare", adaptive = TRUE,
                                       center = TRUE)
  locations <- input$locations

  # all observations: the bandwidth is the distance to the farthest location
  farthest <- mgwcr:::adaptive_bandwidths(locations, nrow(sim))
  expect_equal(farthest, apply(locations$distance, 1, max))
  # the two observations at the location itself: nearest other location (distance 1)
  expect_equal(mgwcr:::adaptive_bandwidths(locations, 2), rep(1, 36))
  # ten observations = five grid points: own point and its four neighbours for
  # an interior point (distance 1); a corner needs distance 2
  ten <- mgwcr:::adaptive_bandwidths(locations, 10)
  interior <- which(locations$coords[, "x"] == 3 & locations$coords[, "y"] == 3)
  corner <- which(locations$coords[, "x"] == 1 & locations$coords[, "y"] == 1)
  expect_equal(ten[interior], 1)
  expect_equal(ten[corner], 2)

  fit <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"),
              kernel = "bisquare", adaptive = TRUE)
  expect_true(fit$bandwidth >= 20 && fit$bandwidth <= nrow(sim))
  expect_equal(fit$bandwidth, round(fit$bandwidth))
})
