#' Monte Carlo test of spatial variation
#'
#' Tests whether the coefficients vary over space more than expected by
#' chance. The locations are permuted among the observations (each observation
#' keeps its follow-up time, event indicator and covariates), which removes
#' any relation between location and hazard, and the model is refitted to
#' every permuted data set (Brunsdon, Fotheringham and Charlton 1998).
#'
#' Two kinds of statistic are compared with their permutation distribution:
#' the improvement in AICc over the ordinary Cox model, and for each covariate
#' the standard deviation of its local coefficients over the locations
#' (weighted by the number of observations).
#'
#' @param object A fit from [gwcr()] or [mgwcr()].
#' @param nsim Number of permutations.
#' @param seed Optional random seed, for reproducibility.
#' @param cores Number of processes for the refits (uses forking, so more than
#'   one core has no effect on Windows).
#'
#' @return A data frame with one row per statistic: the observed value, the
#'   median and 95th percentile over the permutations, and the p-value
#'   `(1 + number of permutations >= observed) / (1 + nsim)`. The attribute
#'   `"failed"` is the number of permutations in which the refit failed.
#'
#' @references Brunsdon C, Fotheringham AS, Charlton M (1998). Geographically
#'   weighted regression: modelling spatial non-stationarity. *The
#'   Statistician*, 47, 431-443.
#'
#' @examples
#' \donttest{
#' sim <- simulate_mgwcr(scenario = 1, grid_size = 8, seed = 1)
#' fit <- gwcr(Surv(time, status) ~ x1 + x2, data = sim, coords = c("u", "v"))
#' mc_test(fit, nsim = 19, seed = 1)
#' }
#' @export
mc_test <- function(object, nsim = 99, seed = NULL, cores = 1) {
  stopifnot(inherits(object, c("gwcr", "mgwcr")))
  if (is.null(object$model)) {
    stop("The fit does not contain its data.")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  input <- object$model
  n <- length(input$time)
  permutations <- replicate(nsim, sample.int(n), simplify = FALSE)

  observed <- variation_statistics(object$coefficients, object$aicc, object$global$aicc,
                                   input$locations)
  refit_permuted <- function(permutation) {
    permuted <- input
    permuted$locations$index <- input$locations$index[permutation]
    fit <- tryCatch(refit(object, permuted), error = function(e) NULL)
    if (is.null(fit) || !is.finite(fit$aicc)) {
      return(rep(NA_real_, length(observed)))
    }
    variation_statistics(fit$coefficients, fit$aicc, object$global$aicc,
                         permuted$locations)
  }
  simulated <- do.call(rbind, parallel::mclapply(permutations, refit_permuted,
                                                 mc.cores = cores))

  failed <- !stats::complete.cases(simulated)
  simulated <- simulated[!failed, , drop = FALSE]
  exceed <- colSums(sweep(simulated, 2, observed, ">="))
  result <- data.frame(
    Statistic = names(observed),
    Observed = unname(observed),
    `Permutation median` = apply(simulated, 2, stats::median),
    `Permutation 95%` = apply(simulated, 2, stats::quantile, probs = 0.95),
    `p-value` = (1 + exceed) / (1 + nrow(simulated)),
    check.names = FALSE, row.names = NULL
  )
  attr(result, "failed") <- sum(failed)
  result
}

# AICc gain over the global model and the weighted standard deviation of every
# coefficient surface.
variation_statistics <- function(coefficients, model_aicc, global_aicc, locations) {
  size <- tabulate(locations$index, nbins = locations$n_locations)
  weighted_sd <- apply(coefficients, 2, function(estimate) {
    centre <- sum(size * estimate) / sum(size)
    sqrt(sum(size * (estimate - centre)^2) / sum(size))
  })
  names(weighted_sd) <- paste("SD of", colnames(coefficients))
  c(`AICc gain over global Cox` = global_aicc - model_aicc, weighted_sd)
}

# Refit a model with the same settings to (permuted) data.
refit <- function(object, input) {
  settings <- object$settings
  criterion <- settings$information_criterion
  start <- object$global$coefficients
  if (inherits(object, "mgwcr")) {
    single <- fit_gwcr_local_scoring(input$x, input$time, input$status,
                                     input$locations, start = start,
                                     search_range = settings$search_range,
                                     information_criterion = criterion,
                                     max_iter = settings$control$max_start,
                                     tol = settings$control$tol_outer)
    fit <- fit_mgwcr_backfitting(input$x, input$time, input$status, input$locations,
                                 start_coefficients = single$coefficients,
                                 start_bandwidth = single$bandwidth,
                                 start_enp = single$enp,
                                 fixed_bandwidth = settings$fixed_bandwidth,
                                 search_range = settings$search_range,
                                 control = settings$control,
                                 information_criterion = criterion,
                                 compute_se = TRUE)
  } else if (settings$estimator == "local.scoring") {
    fit <- fit_gwcr_local_scoring(input$x, input$time, input$status, input$locations,
                                  start = start, bandwidth = settings$fixed_bandwidth,
                                  search_range = settings$search_range,
                                  information_criterion = criterion,
                                  max_iter = settings$max_iter, tol = settings$tol)
  } else {
    fit <- fit_gwcr_local_likelihood(input$x, input$time, input$status,
                                     input$locations, start = start,
                                     bandwidth = settings$fixed_bandwidth,
                                     search_range = settings$search_range,
                                     information_criterion = criterion)
  }
  colnames(fit$coefficients) <- colnames(input$x)
  fit
}
