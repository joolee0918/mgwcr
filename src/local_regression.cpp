// Geographically weighted least squares on the adjusted dependent variable.
//
// Both routines work with sums over the observations at each location, so
// that one call costs O(G^2) for G locations however many observations
// there are.  The local fit at location g gives location h the weight
// w_gh = kernel(distance(g, h) / bandwidth(g)); `bandwidth` has one value per
// location (all equal for a fixed bandwidth).
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "kernel.h"

// One covariate (a backfitting step of MGWCR).
//
// With working weights d and partial residual r, the local estimate is
//
//   beta(g) = sum_h w_gh sum_xq(h) / sum_h w_gh sum_dxx(h)
//
// where sum_xq(h)  = sum over observations at h of x * d * r
//       sum_dxx(h) = sum over observations at h of d * x^2.
// `trace` is the trace of the smoother matrix that maps r to x * beta.
//
// [[Rcpp::export]]
Rcpp::List local_regression_single_cpp(const arma::vec& sum_xq,
                                       const arma::vec& sum_dxx,
                                       const arma::mat& distance,
                                       const arma::vec& bandwidth,
                                       int kernel) {
  const arma::uword n_locations = distance.n_rows;
  arma::vec coefficient(n_locations);
  double trace = 0.0;

  for (arma::uword g = 0; g < n_locations; ++g) {
    double numerator = 0.0;
    double denominator = 0.0;
    for (arma::uword h = 0; h < n_locations; ++h) {
      // distance is symmetric; (h, g) walks down a column, which is faster
      const double weight = kernel_weight(distance(h, g), bandwidth(g), kernel);
      numerator += weight * sum_xq(h);
      denominator += weight * sum_dxx(h);
    }
    coefficient(g) = numerator / denominator;
    const double own_weight = kernel_weight(0.0, bandwidth(g), kernel);
    trace += own_weight * sum_dxx(g) / denominator;
  }

  return Rcpp::List::create(Rcpp::Named("coefficient") = coefficient,
                            Rcpp::Named("trace") = trace);
}

// All covariates with one common bandwidth (local scoring step of GWCR).
//
//   sum_dxx : (p * p) x G; column h is vec(sum over observations at h of d x x')
//   sum_xdz : p x G;       column h is sum over observations at h of x d z
//
// Local estimate:  beta(g) = M^{-1} sum_h w_gh a_h,  M = sum_h w_gh C_h.
// Its variance uses the diagonal working weights (Eq. 15 of the paper with A
// replaced by D):  M^{-1} (sum_h w_gh^2 C_h) M^{-1}.
//
// [[Rcpp::export]]
Rcpp::List local_regression_multi_cpp(const arma::mat& sum_dxx,
                                      const arma::mat& sum_xdz,
                                      const arma::mat& distance,
                                      const arma::vec& bandwidth,
                                      int kernel,
                                      bool want_se) {
  const arma::uword n_locations = distance.n_rows;
  const arma::uword p = sum_xdz.n_rows;
  arma::mat coefficient(n_locations, p, arma::fill::zeros);
  arma::mat se(n_locations, p, arma::fill::zeros);
  double trace = 0.0;
  bool ok = true;

  for (arma::uword g = 0; g < n_locations; ++g) {
    arma::vec lhs_sum(p * p, arma::fill::zeros);
    arma::vec middle_sum(p * p, arma::fill::zeros);
    arma::vec rhs(p, arma::fill::zeros);
    for (arma::uword h = 0; h < n_locations; ++h) {
      const double weight = kernel_weight(distance(h, g), bandwidth(g), kernel);
      if (weight == 0.0) {
        continue;
      }
      lhs_sum += weight * sum_dxx.col(h);
      rhs += weight * sum_xdz.col(h);
      if (want_se) {
        middle_sum += weight * weight * sum_dxx.col(h);
      }
    }

    const arma::mat lhs = arma::reshape(lhs_sum, p, p);
    arma::mat lhs_inverse;
    if (!arma::inv(lhs_inverse, lhs)) {
      ok = false;
      break;
    }
    coefficient.row(g) = (lhs_inverse * rhs).t();

    const arma::mat own_cross_product = arma::reshape(sum_dxx.col(g), p, p);
    const double own_weight = kernel_weight(0.0, bandwidth(g), kernel);
    trace += own_weight * arma::trace(lhs_inverse * own_cross_product);

    if (want_se) {
      const arma::mat middle = arma::reshape(middle_sum, p, p);
      const arma::mat covariance = lhs_inverse * middle * lhs_inverse.t();
      se.row(g) = arma::sqrt(arma::abs(covariance.diag())).t();
    }
  }

  return Rcpp::List::create(Rcpp::Named("coefficient") = coefficient,
                            Rcpp::Named("se") = se,
                            Rcpp::Named("trace") = trace,
                            Rcpp::Named("ok") = ok);
}
