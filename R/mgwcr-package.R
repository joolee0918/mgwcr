#' mgwcr: Multiscale Geographically Weighted Cox Regression
#'
#' Cox proportional hazards models whose coefficients vary over space.
#'
#' * [gwcr()] fits a geographically weighted Cox regression with one bandwidth
#'   shared by all covariates.
#' * [mgwcr()] fits the multiscale model with one bandwidth per covariate.
#' * [summary()], [coef()], [local_estimates()] and [plot()] report a fit;
#'   [compare_models()] puts several fits side by side.
#' * [mc_test()] is a Monte Carlo test of whether the coefficients vary over
#'   space at all.
#' * [simulate_mgwcr()] generates data from the designs used in the paper.
#'
#' Tied event times are handled with the Breslow approximation throughout.
#'
#' @keywords internal
#' @useDynLib mgwcr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom survival Surv coxph concordance
"_PACKAGE"

#' Survival response
#'
#' [survival::Surv()] is re-exported so that model formulas such as
#' `Surv(time, status) ~ x` work after `library(mgwcr)` alone.
#'
#' @name Surv
#' @keywords internal
#' @export
survival::Surv
