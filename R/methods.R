#' Local coefficient estimates as a data frame
#'
#' Returns one row per location with its coordinates, the number of
#' observations and events, and for every covariate the estimate, standard
#' error, z statistic, two-sided p-value, the p-value adjusted for multiple
#' testing and whether the coefficient differs from zero after that
#' adjustment (see [adjusted_alpha()]). The result is convenient for merging
#' with a map layer.
#'
#' @param object A fit from [gwcr()] or [mgwcr()].
#' @param alpha Significance level before the adjustment for multiple testing.
#'
#' @return A data frame. For a covariate `age` the columns are `age`,
#'   `age.se`, `age.z`, `age.p` (not adjusted), `age.p.adjusted` (`age.p`
#'   multiplied by the number of independent tests of [adjusted_alpha()], at
#'   most 1) and `age.significant` (`age.p.adjusted` below `alpha`).
#' @export
local_estimates <- function(object, alpha = 0.05) {
  stopifnot(inherits(object, c("gwcr", "mgwcr")))
  estimates <- object$locations
  has_se <- !is.null(object$se)
  if (has_se) {
    adjusted_level <- adjusted_alpha(object, alpha)
  }
  for (covariate in colnames(object$coefficients)) {
    estimate <- object$coefficients[, covariate]
    estimates[[covariate]] <- estimate
    if (has_se) {
      se <- object$se[, covariate]
      p_value <- 2 * stats::pnorm(-abs(estimate / se))
      estimates[[paste0(covariate, ".se")]] <- se
      estimates[[paste0(covariate, ".z")]] <- estimate / se
      # Comparing p with alpha / tests is the same as comparing p * tests
      # with alpha.
      independent_tests <- alpha / adjusted_level[[covariate]]
      adjusted_p_value <- pmin(p_value * independent_tests, 1)
      estimates[[paste0(covariate, ".p")]] <- p_value
      estimates[[paste0(covariate, ".p.adjusted")]] <- adjusted_p_value
      estimates[[paste0(covariate, ".significant")]] <- adjusted_p_value < alpha
    }
  }
  rownames(estimates) <- NULL
  estimates
}

#' Significance level adjusted for multiple testing
#'
#' A local coefficient is tested at every location, so some tests are
#' significant by chance. Following da Silva and Fotheringham (2016), the
#' significance level is divided by the number of independent tests that the
#' coefficient surface amounts to, measured by its effective number of
#' parameters (ENP):
#'
#' * [mgwcr()]: `alpha / ENP_j`, with `ENP_j` the effective number of
#'   parameters of covariate `j` (Yu et al. 2020). A constant surface has
#'   `ENP_j` close to 1 and is tested at about `alpha`; a more local surface
#'   is tested at a stricter level.
#' * [gwcr()]: `alpha / (ENP / p)`, with `ENP` the effective number of
#'   parameters of the model and `p` the number of covariates, the same for
#'   every covariate.
#'
#' An ENP below 1 is treated as 1, so that no coefficient is tested more
#' leniently than `alpha`.
#'
#' @param object A fit from [gwcr()] or [mgwcr()] with standard errors.
#' @param alpha Significance level before the adjustment.
#'
#' @return A named vector with one adjusted significance level per covariate.
#'
#' @references
#' da Silva, A. R. and Fotheringham, A. S. (2016). The multiple testing issue
#' in geographically weighted regression. *Geographical Analysis*, 48, 233-247.
#'
#' Yu, H., Fotheringham, A. S., Li, Z., Oshan, T., Kang, W. and Wolf, L. J.
#' (2020). Inference in multiscale geographically weighted regression.
#' *Geographical Analysis*, 52, 87-106.
#'
#' @examples
#' sim <- simulate_mgwcr(scenario = 2, grid_size = 12, seed = 1)
#' fit <- mgwcr(Surv(time, status) ~ x1 + x2 + x3, data = sim, coords = c("u", "v"))
#' adjusted_alpha(fit)
#' @export
adjusted_alpha <- function(object, alpha = 0.05) {
  stopifnot(inherits(object, c("gwcr", "mgwcr")))
  covariates <- colnames(object$coefficients)
  if (inherits(object, "mgwcr")) {
    surface_enp <- object$enp_by_covariate
  } else {
    surface_enp <- rep(object$enp / length(covariates), length(covariates))
  }
  if (is.null(surface_enp) || anyNA(surface_enp)) {
    stop("The fit has no effective number of parameters; refit with se = TRUE.")
  }
  independent_tests <- pmax(surface_enp, 1)
  stats::setNames(alpha / independent_tests, covariates)
}

#' Local coefficients of a fitted model
#'
#' @param object A fit from [gwcr()] or [mgwcr()].
#' @param ... Not used.
#' @return A matrix with one row per location and one column per covariate.
#' @export
coef.gwcr <- function(object, ...) {
  object$coefficients
}

#' @rdname coef.gwcr
#' @export
coef.mgwcr <- function(object, ...) {
  object$coefficients
}

#' Compare fitted models
#'
#' Puts the ordinary Cox model and one or more geographically weighted fits
#' side by side.
#'
#' @param ... Fits from [gwcr()] or [mgwcr()], fitted to the same data.
#'   Named arguments give the row labels.
#'
#' @return A data frame with the log partial likelihood, the effective number
#'   of parameters, the AICc and the concordance index of every model.
#'
#' @examples
#' sim <- simulate_mgwcr(scenario = 2, grid_size = 12, seed = 1)
#' single <- gwcr(Surv(time, status) ~ x1 + x2 + x3, data = sim, coords = c("u", "v"))
#' multi <- mgwcr(Surv(time, status) ~ x1 + x2 + x3, data = sim, coords = c("u", "v"))
#' compare_models(GWCR = single, MGWCR = multi)
#' @export
compare_models <- function(...) {
  fits <- list(...)
  if (length(fits) == 0 || !all(vapply(fits, inherits, logical(1),
                                       what = c("gwcr", "mgwcr")))) {
    stop("Give one or more fits from gwcr() or mgwcr().")
  }
  labels <- names(fits)
  if (is.null(labels)) {
    labels <- rep("", length(fits))
  }
  default_labels <- vapply(fits, model_label, character(1))
  labels[labels == ""] <- default_labels[labels == ""]

  fit_row <- function(fit) {
    c(logPL = fit$loglik, ENP = fit$enp, AICc = fit$aicc, `C-index` = fit$cindex)
  }
  table <- rbind(fit_row(fits[[1]]$global), do.call(rbind, lapply(fits, fit_row)))
  data.frame(Model = c("Global Cox", labels), table, check.names = FALSE,
             row.names = NULL)
}

model_label <- function(fit) {
  if (inherits(fit, "mgwcr")) {
    return("MGWCR")
  }
  if (fit$settings$estimator == "local.likelihood") {
    "GWCR (local likelihood)"
  } else {
    "GWCR (local scoring)"
  }
}

# ---------------------------------------------------------------------------
# print and summary
# ---------------------------------------------------------------------------

#' Print and summarise a fitted model
#'
#' `print()` shows the bandwidths and the fit statistics; `summary()` adds the
#' distribution of every local coefficient over the locations and the number
#' of locations at which it differs from zero at the 5% level, without and
#' with the adjustment for multiple testing of [adjusted_alpha()].
#'
#' @param x,object A fit from [gwcr()] or [mgwcr()].
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#' @return `print()` returns its argument invisibly. `summary()` returns a
#'   list with the tables `bandwidth`, `coefficients` and `fit`.
#' @name summary.mgwcr
NULL

#' @rdname summary.mgwcr
#' @export
print.mgwcr <- function(x, digits = 4, ...) {
  print_header(x)
  cat("\nBandwidths", bandwidth_unit(x), ":\n", sep = "")
  print(signif(x$bandwidth, digits))
  print_model_fit(x, digits)
  invisible(x)
}

#' @rdname summary.mgwcr
#' @export
print.gwcr <- function(x, digits = 4, ...) {
  print_header(x)
  cat("\nBandwidth", bandwidth_unit(x), ": ", signif(x$bandwidth, digits), "\n", sep = "")
  print_model_fit(x, digits)
  invisible(x)
}

#' @rdname summary.mgwcr
#' @export
summary.mgwcr <- function(object, ...) {
  bandwidth <- data.frame(
    Covariate = colnames(object$coefficients),
    Bandwidth = unname(object$bandwidth),
    `Share of largest distance` = unname(object$bandwidth) / max_bandwidth(object),
    ENP = if (is.null(object$enp_by_covariate)) NA_real_ else object$enp_by_covariate,
    check.names = FALSE
  )
  if (object$settings$adaptive) {
    names(bandwidth)[3] <- "Share of observations"
  }
  result <- list(object = object, bandwidth = bandwidth,
                 coefficients = coefficient_table(object),
                 fit = compare_models(`GWCR (starting values)` = object$gwcr,
                                      MGWCR = object))
  class(result) <- "summary.mgwcr"
  result
}

#' @rdname summary.mgwcr
#' @export
summary.gwcr <- function(object, ...) {
  result <- list(object = object, bandwidth = NULL,
                 coefficients = coefficient_table(object),
                 fit = compare_models(object))
  class(result) <- "summary.mgwcr"
  result
}

#' @rdname summary.mgwcr
#' @export
print.summary.mgwcr <- function(x, digits = 4, ...) {
  object <- x$object
  print_header(object)
  if (is.null(x$bandwidth)) {
    cat("\nBandwidth", bandwidth_unit(object), ": ",
        signif(object$bandwidth, digits), "\n", sep = "")
  } else {
    cat("\nBandwidths", bandwidth_unit(object), ":\n", sep = "")
    print(format_numeric_columns(x$bandwidth, digits), row.names = FALSE)
  }
  cat("\nLocal coefficients over the", nrow(object$locations), "locations:\n")
  print(format_numeric_columns(x$coefficients, digits), row.names = FALSE)
  cat("\nModel fit:\n")
  print(format_numeric_columns(x$fit, 6), row.names = FALSE)
  print_convergence(object)
  invisible(x)
}

print_header <- function(object) {
  title <- if (inherits(object, "mgwcr")) {
    "Multiscale geographically weighted Cox regression"
  } else {
    paste0("Geographically weighted Cox regression (",
           sub(".", " ", object$settings$estimator, fixed = TRUE), ")")
  }
  cat(title, "\n")
  cat("Formula:", deparse(object$formula), "\n")
  cat("Observations: ", object$n, "   Events: ", object$n_events,
      "   Locations: ", nrow(object$locations), "\n", sep = "")
  if (object$n_dropped > 0) {
    cat(object$n_dropped, "observations with missing values were dropped.\n")
  }
  cat("Kernel: ", object$settings$kernel,
      if (object$settings$adaptive) " (adaptive)" else " (fixed)", "\n", sep = "")
  cat("AICc: ", object$settings$aicc_type, " penalty, n = number of ",
      object$settings$aicc_n, "\n", sep = "")
}

bandwidth_unit <- function(object) {
  if (object$settings$adaptive) {
    " (number of nearest observations)"
  } else if (object$settings$longlat) {
    " (km)"
  } else {
    " (distance units)"
  }
}

# Largest bandwidth that can be selected: every location gets (almost) equal weight.
max_bandwidth <- function(object) {
  object$settings$search_range[["upper"]]
}

print_model_fit <- function(object, digits) {
  cat("\nModel fit:\n")
  print(format_numeric_columns(compare_models(object), 6), row.names = FALSE)
  print_convergence(object)
}

print_convergence <- function(object) {
  if (isTRUE(object$converged)) {
    cat("\nConverged.\n")
  } else {
    cat("\nWARNING: the algorithm did NOT converge; treat the estimates with care.\n")
  }
}

# Distribution of every local coefficient, the global estimate, and the number
# of locations where it differs from zero at the 5% level: not adjusted, and
# adjusted for multiple testing (see adjusted_alpha()).
coefficient_table <- function(object) {
  coefficients <- object$coefficients
  quantiles <- t(apply(coefficients, 2, stats::quantile,
                       probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE))
  colnames(quantiles) <- c("Min", "1st Qu.", "Median", "3rd Qu.", "Max")
  table <- data.frame(Covariate = colnames(coefficients), quantiles,
                      Global = unname(object$global$coefficients),
                      check.names = FALSE, row.names = NULL)
  if (!is.null(object$se)) {
    p_value <- 2 * stats::pnorm(-abs(coefficients / object$se))
    adjusted_level <- adjusted_alpha(object, alpha = 0.05)
    below_adjusted_level <- sweep(p_value, 2, adjusted_level, FUN = "<")
    table[["Locations with p < 0.05"]] <- colSums(p_value < 0.05, na.rm = TRUE)
    table[["Adjusted for multiple testing"]] <- colSums(below_adjusted_level,
                                                        na.rm = TRUE)
  }
  table
}

format_numeric_columns <- function(table, digits) {
  numeric_column <- vapply(table, is.numeric, logical(1))
  table[numeric_column] <- lapply(table[numeric_column], signif, digits = digits)
  table
}

# ---------------------------------------------------------------------------
# plot
# ---------------------------------------------------------------------------

#' Map the local coefficients
#'
#' Draws one panel per covariate with every location coloured by its local
#' coefficient (blue negative, red positive, on a common symmetric scale per
#' panel). Locations need coordinates; for polygon maps merge
#' [local_estimates()] with your map layer instead.
#'
#' @param x A fit from [gwcr()] or [mgwcr()].
#' @param which Names of the covariates to draw; all by default.
#' @param significant_only If `TRUE`, locations whose coefficient does not
#'   differ from zero at the 5% level, adjusted for multiple testing as in
#'   [adjusted_alpha()], are drawn as small grey points.
#' @param cex Size of the points.
#' @param ... Further arguments passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @name plot.mgwcr
NULL

#' @rdname plot.mgwcr
#' @export
plot.mgwcr <- function(x, which = colnames(x$coefficients),
                       significant_only = FALSE, cex = 1.4, ...) {
  if (!all(c("x", "y") %in% names(x$locations))) {
    stop("The fit has no coordinates; use local_estimates() and your own map.")
  }
  n_panels <- length(which)
  n_columns <- ceiling(sqrt(n_panels))
  old_par <- graphics::par(mfrow = c(ceiling(n_panels / n_columns), n_columns),
                           mar = c(3, 3, 3, 1))
  on.exit(graphics::par(old_par))

  palette <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
  for (covariate in which) {
    estimate <- x$coefficients[, covariate]
    largest <- max(abs(estimate))
    colour_index <- if (largest > 0) round(50 * estimate / largest) + 51 else 51
    colour <- palette[colour_index]
    size <- rep(cex, length(estimate))
    if (significant_only && !is.null(x$se)) {
      p_value <- 2 * stats::pnorm(-abs(estimate / x$se[, covariate]))
      not_significant <- p_value >= adjusted_alpha(x)[[covariate]]
      colour[not_significant] <- "grey80"
      size[not_significant] <- cex / 2
    }
    graphics::plot(x$locations$x, x$locations$y, pch = 19, col = colour, cex = size,
                   asp = if (x$settings$longlat) NA else 1, xlab = "", ylab = "",
                   main = sprintf("%s\n%.3g to %.3g", covariate, min(estimate),
                                  max(estimate)), ...)
  }
  invisible(x)
}

#' @rdname plot.mgwcr
#' @export
plot.gwcr <- plot.mgwcr
