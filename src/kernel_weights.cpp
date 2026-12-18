// Matrix of kernel weights between locations.
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "kernel.h"

// weights(g, h) = weight that the local fit at location g gives to location h.
// `bandwidth` holds one value per location g, so that fixed bandwidths (all
// values equal) and adaptive bandwidths share every routine of the package.
//
// The estimation routines compute these weights on the fly; the full matrix
// is only needed once per covariate, for the hat matrix of MGWCR.
//
// [[Rcpp::export]]
arma::mat kernel_weight_matrix_cpp(const arma::mat& distance,
                                   const arma::vec& bandwidth,
                                   int kernel) {
  const arma::uword n_locations = distance.n_rows;
  arma::mat weights(n_locations, n_locations);
  for (arma::uword h = 0; h < n_locations; ++h) {
    for (arma::uword g = 0; g < n_locations; ++g) {
      weights(g, h) = kernel_weight(distance(g, h), bandwidth(g), kernel);
    }
  }
  return weights;
}
