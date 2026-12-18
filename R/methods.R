#' Local coefficient estimates as a data frame
#'
#' Returns one row per location with its coordinates, the number of
#' observations and events, and for every covariate the estimate, standard
#' error, z statistic and two-sided p-value. The result is convenient for
#' merging with a map layer.
#'
#' @param object A fit from [gwcr()] or [mgwcr()].
#'
#' @return A data frame. For a covariate `age` the columns are `age`,
#'   `age.se`, `age.z` and `age.p`.
#' @export
local_estimates <- function(object) {
  stopifnot(inherits(object, c("gwcr", "mgwcr")))
  estimates <- object$locations
  for (covariate in colnames(object$coefficients)) {
    estimate <- object$coefficients[, covariate]
    estimates[[covariate]] <- estimate
    if (!is.null(object$se)) {
      se <- object$se[, covariate]
      estimates[[paste0(covariate, ".se")]] <- se
      estimates[[paste0(covariate, ".z")]] <- estimate / se
      estimates[[paste0(covariate, ".p")]] <- 2 * stats::pnorm(-abs(estimate / se))
    }
  }
  rownames(estimates) <- NULL
  estimates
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
#' of locations at which it differs from zero at the 5% level.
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
# of locations with |z| > 1.96.
coefficient_table <- function(object) {
  coefficients <- object$coefficients
  quantiles <- t(apply(coefficients, 2, stats::quantile,
                       probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE))
  colnames(quantiles) <- c("Min", "1st Qu.", "Median", "3rd Qu.", "Max")
  table <- data.frame(Covariate = colnames(coefficients), quantiles,
                      Global = unname(object$global$coefficients),
                      check.names = FALSE, row.names = NULL)
  if (!is.null(object$se)) {
    z <- coefficients / object$se
    significant <- abs(z) > stats::qnorm(0.975)
    table[["Locations with p < 0.05"]] <- colSums(significant, na.rm = TRUE)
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
#'   differ from zero at the 5% level are drawn as small grey points.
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
      not_significant <- abs(estimate / x$se[, covariate]) <= stats::qnorm(0.975)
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
