#' Multiscale geographically weighted Cox regression
#'
#' Fits a Cox proportional hazards model whose coefficients vary over space,
#' with a separate bandwidth for every covariate. A covariate whose effect is
#' the same everywhere receives a large bandwidth; one whose effect changes
#' over short distances receives a small one.
#'
#' The model is fitted by backfitting. Starting from the single-bandwidth fit
#' of [gwcr()], each covariate in turn is regressed on the partial residual of
#' the adjusted dependent variable by geographically weighted least squares,
#' and its bandwidth is chosen by minimising the corrected AIC of the partial
#' likelihood. Standard errors and effective numbers of parameters come from
#' the projection (hat) matrices, which are updated at every backfitting step
#' as described in Section 2.4 of the paper; see the `hat` argument of
#' [mgwcr_control()].
#'
#' @inheritParams gwcr
#' @param bw Optional vector with one bandwidth per covariate (in the order
#'   of the model matrix). If `NULL` (default) the bandwidths are estimated.
#' @param se If `TRUE` (default) standard errors, the effective number of
#'   parameters and the AICc are computed. This step works with matrices of
#'   size locations x observations for every covariate and is the slowest
#'   part for many locations; set `se = FALSE` to skip it.
#' @param control Convergence settings, see [mgwcr_control()].
#'
#' @return An object of class `"mgwcr"`: a list with, among others,
#'   `coefficients` and `se` (one row per location, one column per covariate),
#'   `bandwidth` (one per covariate), `enp` and `enp_by_covariate`, `loglik`,
#'   `aicc`, `cindex`, `converged`, the single-bandwidth fit used as starting
#'   point in `gwcr`, the ordinary Cox fit in `global`, and a data frame
#'   `locations`.
#'
#' @seealso [summary.mgwcr()], [local_estimates()], [plot.mgwcr()],
#'   [compare_models()], [mc_test()]
#'
#' @examples
#' # Scenario 2 of the paper on a small grid: constant, smooth and local effect
#' sim <- simulate_mgwcr(scenario = 2, grid_size = 12, seed = 1)
#' fit <- mgwcr(Surv(time, status) ~ x1 + x2 + x3, data = sim, coords = c("u", "v"))
#' summary(fit)
#' @export
mgwcr <- function(formula, data, coords = NULL, location = NULL, dmat = NULL,
                  longlat = FALSE,
                  kernel = c("gaussian", "exponential", "bisquare"),
                  adaptive = FALSE, bw = NULL, center = TRUE, se = TRUE,
                  aicc_type = c("gwr", "standard"),
                  aicc_n = c("events", "observations"),
                  bw_range = NULL, control = mgwcr_control()) {
  kernel <- match.arg(kernel)
  aicc_type <- match.arg(aicc_type)
  aicc_n <- match.arg(aicc_n)
  input <- prepare_model_input(formula, data, coords, location, dmat,
                               longlat, kernel, adaptive, center)
  if (!is.null(bw) && length(bw) != ncol(input$x)) {
    stop("`bw` must have one value per covariate: ",
         paste(colnames(input$x), collapse = ", "))
  }
  search_range <- resolve_bandwidth_range(bw_range, input$locations)
  control <- resolve_bw_tol(control, input$locations)
  information_criterion <- aicc_function(
    aicc_type, aicc_sample_size(aicc_n, input$status)
  )
  global <- fit_global_cox(input$x, input$time, input$status, information_criterion)

  # Starting values: the single-bandwidth model.
  start <- fit_gwcr_local_scoring(input$x, input$time, input$status,
                                  input$locations, start = global$coefficients,
                                  search_range = search_range,
                                  information_criterion = information_criterion,
                                  max_iter = control$max_start, tol = control$tol_outer)

  fit <- fit_mgwcr_backfitting(input$x, input$time, input$status, input$locations,
                               start_coefficients = start$coefficients,
                               start_bandwidth = start$bandwidth,
                               start_enp = start$enp, fixed_bandwidth = bw,
                               search_range = search_range, control = control,
                               information_criterion = information_criterion,
                               compute_se = se)
  names(fit$bandwidth) <- colnames(input$x)
  if (!se) {
    fit$enp <- NA_real_
    fit$aicc <- NA_real_
  }

  settings <- list(kernel = kernel, adaptive = adaptive, longlat = longlat,
                   center = center, search_range = search_range,
                   aicc_type = aicc_type, aicc_n = aicc_n,
                   information_criterion = information_criterion,
                   fixed_bandwidth = bw, se = se, control = control)
  start_object <- new_fit_object("gwcr", call = NULL, formula = formula,
                                 input = input, fit = start, global = global,
                                 settings = c(settings, estimator = "local.scoring"))
  start_object$model <- NULL

  new_fit_object(
    class_name = "mgwcr", call = match.call(), formula = formula, input = input,
    fit = fit, global = global, settings = settings,
    extra = list(enp_by_covariate = fit$enp_by_covariate, history = fit$history,
                 gwcr = start_object)
  )
}

#' Convergence settings for mgwcr()
#'
#' @param tol_outer Tolerance of the outer loop: the relative change of the
#'   fitted additive terms between two outer iterations.
#' @param tol_inner Tolerance of the inner (backfitting) loop: the relative
#'   change of the log partial likelihood between two cycles.
#' @param max_outer,max_inner Maximum numbers of outer iterations and of
#'   backfitting cycles per outer iteration (100 each, as in the simulation
#'   study of the paper).
#' @param bw_tol,bw_stable Within an outer iteration, the bandwidth of a
#'   covariate is no longer searched once it has changed by less than `bw_tol`
#'   in `bw_stable` consecutive cycles. The default `bw_tol` is 0.3% of the
#'   largest distance between locations (one neighbour for adaptive kernels).
#' @param max_start Maximum number of iterations of the single-bandwidth fit
#'   that provides the starting values.
#' @param hat How the projection (hat) matrices behind the standard errors
#'   and the effective number of parameters are obtained. `"backfitting"`
#'   (default) updates them at every backfitting step of the last outer
#'   iteration, as in Section 2.4 and the simulation study of the paper.
#'   `"fixed.point"` solves the equations that they satisfy at convergence
#'   directly, for the final bandwidths; it is about twice as fast and agrees
#'   with `"backfitting"` once the backfitting has converged.
#'
#' @return A list of settings to pass as `control` to [mgwcr()].
#' @export
mgwcr_control <- function(tol_outer = 1e-5, tol_inner = 1e-6, max_outer = 100,
                          max_inner = 100, bw_tol = NULL, bw_stable = 5,
                          max_start = 100,
                          hat = c("backfitting", "fixed.point")) {
  hat <- match.arg(hat)
  list(tol_outer = tol_outer, tol_inner = tol_inner, max_outer = max_outer,
       max_inner = max_inner, bw_tol = bw_tol, bw_stable = bw_stable,
       max_start = max_start, hat = hat)
}

# Fill in the default bandwidth-stability tolerance, which depends on the data.
resolve_bw_tol <- function(control, locations) {
  if (is.null(control$bw_tol)) {
    control$bw_tol <- if (locations$adaptive) 1 else 0.003 * locations$max_distance
  }
  control
}
