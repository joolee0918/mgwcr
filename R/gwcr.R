#' Geographically weighted Cox regression
#'
#' Fits a Cox proportional hazards model whose coefficients vary over space,
#' with one bandwidth shared by all covariates.
#'
#' @param formula A formula with a [survival::Surv()] response, for example
#'   `Surv(time, status) ~ age + income`. Only right-censored data are
#'   supported. No intercept is fitted.
#' @param data A data frame, or an `sf` object (the centroids of its
#'   geometries are then used as coordinates unless `coords` is given).
#' @param coords Where each observation is: the names of two columns of
#'   `data`, a one-sided formula such as `~ lon + lat`, or a two-column matrix
#'   with one row per observation. Observations with identical coordinates
#'   form one location.
#' @param location Optional name of a column of `data` (or a vector) that
#'   identifies the location of each observation, for example a county code.
#'   Needed with `dmat`; otherwise locations are found from `coords`.
#' @param dmat Optional matrix of distances between locations, with row and
#'   column names equal to the values of `location`. Use it for distances that
#'   cannot be computed from coordinates, such as distances between polygons.
#' @param longlat If `TRUE`, `coords` are longitude and latitude in degrees
#'   and distances are great-circle distances in kilometres. If `FALSE`
#'   (default) distances are Euclidean.
#' @param kernel Kernel function: `"gaussian"` (default), `"exponential"` or
#'   `"bisquare"`.
#' @param adaptive If `FALSE` (default) the bandwidth is a distance. If `TRUE`
#'   it is a number of nearest observations, so that the kernel is wider where
#'   observations are sparse.
#' @param bw Bandwidth. If `NULL` (default) it is chosen by minimising the
#'   corrected AIC of the partial likelihood.
#' @param estimator `"local.scoring"` (default) repeatedly regresses the
#'   adjusted dependent variable on the covariates by geographically weighted
#'   least squares; it is the single-bandwidth counterpart of [mgwcr()].
#'   `"local.likelihood"` maximises a kernel-weighted partial likelihood at
#'   every location (Xue, Schifano and Hu 2020).
#' @param center If `TRUE` (default) covariates are centred at their means.
#'   The model has no intercept, so with spatially varying coefficients the
#'   centring changes the fitted hazard; centring is recommended.
#' @param aicc_type Penalty of the corrected AIC, with `K` the effective number
#'   of parameters: `"standard"` (default) is
#'   `-2 logPL + 2K + 2K(K + 1) / (n - K - 1)`; `"gwr"` is the form used for
#'   geographically weighted regression, `-2 logPL + 2n(K + 1) / (n - K - 2)`.
#' @param aicc_n Sample size `n` in the corrected AIC: the number of
#'   `"observations"` (default) or the number of `"events"`. In a Cox model
#'   the information comes from the events, so `"events"` penalises model
#'   complexity more strongly when many observations are censored.
#' @param bw_range Optional interval `c(lower, upper)` in which the bandwidth
#'   is searched.
#' @param max_iter,tol Maximum number of local-scoring iterations and the
#'   convergence tolerance for the relative change of the fitted terms.
#'
#' @return An object of class `"gwcr"`: a list with, among others,
#'   `coefficients` and `se` (one row per location, one column per covariate),
#'   `bandwidth`, `enp` (effective number of parameters), `loglik`, `aicc`,
#'   `cindex`, `converged`, the ordinary Cox fit in `global`, and a data frame
#'   `locations`. See [summary.gwcr()], [local_estimates()] and [plot.gwcr()].
#'
#' @references Xue Y, Schifano ED, Hu G (2020). Geographically weighted Cox
#'   regression for prostate cancer survival data in Louisiana.
#'   *Geographical Analysis*, 52, 570-587.
#'
#' @examples
#' sim <- simulate_mgwcr(scenario = 1, grid_size = 10, seed = 1)
#' fit <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"))
#' fit
#' head(local_estimates(fit))
#' @export
gwcr <- function(formula, data, coords = NULL, location = NULL, dmat = NULL,
                 longlat = FALSE,
                 kernel = c("gaussian", "exponential", "bisquare"),
                 adaptive = FALSE, bw = NULL,
                 estimator = c("local.scoring", "local.likelihood"),
                 center = TRUE, aicc_type = c("standard", "gwr"),
                 aicc_n = c("observations", "events"),
                 bw_range = NULL, max_iter = 100, tol = 1e-5) {
  kernel <- match.arg(kernel)
  estimator <- match.arg(estimator)
  aicc_type <- match.arg(aicc_type)
  aicc_n <- match.arg(aicc_n)
  input <- prepare_model_input(formula, data, coords, location, dmat,
                               longlat, kernel, adaptive, center)
  search_range <- resolve_bandwidth_range(bw_range, input$locations)
  information_criterion <- aicc_function(
    aicc_type, aicc_sample_size(aicc_n, input$status)
  )
  global <- fit_global_cox(input$x, input$time, input$status, information_criterion)

  if (estimator == "local.scoring") {
    fit <- fit_gwcr_local_scoring(input$x, input$time, input$status,
                                  input$locations, start = global$coefficients,
                                  bandwidth = bw, search_range = search_range,
                                  information_criterion = information_criterion,
                                  max_iter = max_iter, tol = tol)
  } else {
    fit <- fit_gwcr_local_likelihood(input$x, input$time, input$status,
                                     input$locations, start = global$coefficients,
                                     bandwidth = bw, search_range = search_range,
                                     information_criterion = information_criterion)
  }

  new_fit_object(
    class_name = "gwcr", call = match.call(), formula = formula, input = input,
    fit = fit, global = global,
    settings = list(estimator = estimator, kernel = kernel, adaptive = adaptive,
                    longlat = longlat, center = center, search_range = search_range,
                    aicc_type = aicc_type, aicc_n = aicc_n,
                    information_criterion = information_criterion,
                    fixed_bandwidth = bw, max_iter = max_iter, tol = tol)
  )
}

resolve_bandwidth_range <- function(bw_range, locations) {
  if (is.null(bw_range)) {
    return(bandwidth_range(locations))
  }
  if (length(bw_range) != 2 || bw_range[1] >= bw_range[2]) {
    stop("`bw_range` must be c(lower, upper) with lower < upper.")
  }
  c(lower = bw_range[[1]], upper = bw_range[[2]])
}

# Assemble the object returned by gwcr() and mgwcr().
new_fit_object <- function(class_name, call, formula, input, fit, global, settings,
                           extra = list()) {
  covariates <- colnames(input$x)
  locations <- input$locations
  dimnames(fit$coefficients) <- list(locations$id, covariates)
  if (!is.null(fit$se)) {
    dimnames(fit$se) <- list(locations$id, covariates)
  }

  location_table <- data.frame(location = locations$id, stringsAsFactors = FALSE)
  if (!is.null(locations$coords)) {
    location_table$x <- locations$coords[, 1]
    location_table$y <- locations$coords[, 2]
  }
  location_table$n <- locations$size
  location_table$events <- sum_by_location(input$status, locations)

  object <- list(
    call = call,
    formula = formula,
    coefficients = fit$coefficients,
    se = fit$se,
    bandwidth = fit$bandwidth,
    enp = fit$enp,
    loglik = fit$loglik,
    aicc = fit$aicc,
    cindex = concordance_index(fit$eta, input$time, input$status),
    converged = fit$converged,
    iterations = fit$iterations,
    linear_predictor = fit$eta,
    global = global,
    locations = location_table,
    n = nrow(input$x),
    n_events = sum(input$status),
    n_dropped = input$n_dropped,
    settings = settings,
    model = input
  )
  object[names(extra)] <- extra
  class(object) <- class_name
  object
}
