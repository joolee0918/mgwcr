// Projection (hat) matrices of MGWCR at convergence.
//
// At the backfitting fixed point every additive term satisfies
//
//   f_j = E_j (Z - sum_{l != j} f_l)                                  (Eq. 13)
//
// where E_j is the smoother of the single-covariate weighted regression for
// covariate j.  Writing beta_j = B_j Z, with B_j a (locations x observations)
// matrix, the fixed point is the linear system
//
//   B_j + P_j sum_{l != j} X_l L B_l = P_j
//   P_j[g, k] = K_j[g, g(k)] d_k x_kj / den_j[g]
//   den_j[g]  = sum_h K_j[g, h] sum_{k at h} d_k x_kj^2
//
// (L maps a location to its observations), which is solved directly here
// instead of being iterated.  From B_j:
//
//   effective number of parameters of term j = sum_k x_kj B_j[g(k), k]
//   Var{beta_j(g)}                           = sum_k B_j[g, k]^2 / d_k  (Eq. 15)
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// `location` is the 0-based location index of every observation;
// `weights.slice(j)` is the kernel weight matrix of covariate j.
//
// [[Rcpp::export]]
Rcpp::List mgwcr_hat_matrix_cpp(const arma::mat& x,
                                const arma::vec& working_weight,
                                const arma::uvec& location,
                                const arma::cube& weights,
                                const arma::vec& adjusted_response) {
  const arma::uword n = x.n_rows;
  const arma::uword p = x.n_cols;
  const arma::uword n_locations = weights.n_rows;

  // cross(h, j, l) = sum over observations at location h of d * x_j * x_l
  arma::cube cross(n_locations, p, p, arma::fill::zeros);
  for (arma::uword k = 0; k < n; ++k) {
    for (arma::uword j = 0; j < p; ++j) {
      for (arma::uword l = 0; l < p; ++l) {
        cross(location(k), j, l) += working_weight(k) * x(k, j) * x(k, l);
      }
    }
  }

  arma::mat system(p * n_locations, p * n_locations, arma::fill::eye);
  arma::mat rhs(p * n_locations, n);
  for (arma::uword j = 0; j < p; ++j) {
    const arma::mat& kernel_j = weights.slice(j);
    const arma::vec own = cross.slice(j).col(j);
    const arma::vec denominator = kernel_j * own;
    const arma::uword row_first = j * n_locations;
    const arma::uword row_last = row_first + n_locations - 1;

    for (arma::uword l = 0; l < p; ++l) {
      if (l == j) {
        continue;
      }
      const arma::vec cross_jl = cross.slice(l).col(j);
      arma::mat block = kernel_j;
      block.each_row() %= cross_jl.t();
      block.each_col() /= denominator;
      system.submat(row_first, l * n_locations,
                    row_last, (l + 1) * n_locations - 1) = block;
    }

    arma::mat projection = kernel_j.cols(location);
    projection.each_row() %= (working_weight % x.col(j)).t();
    projection.each_col() /= denominator;
    rhs.rows(row_first, row_last) = projection;
  }

  arma::mat solution;
  const bool ok = arma::solve(solution, system, rhs, arma::solve_opts::no_approx);

  arma::vec enp(p, arma::fill::zeros);
  arma::mat se(n_locations, p, arma::fill::zeros);
  arma::mat coefficient_check(n_locations, p, arma::fill::zeros);
  if (ok) {
    // Observations whose working weight was floored carry no information.
    arma::vec inverse_weight(n, arma::fill::zeros);
    for (arma::uword k = 0; k < n; ++k) {
      if (working_weight(k) > 1e-10) {
        inverse_weight(k) = 1.0 / working_weight(k);
      }
    }
    for (arma::uword j = 0; j < p; ++j) {
      const arma::mat b_j =
        solution.rows(j * n_locations, (j + 1) * n_locations - 1);
      for (arma::uword k = 0; k < n; ++k) {
        enp(j) += x(k, j) * b_j(location(k), k);
      }
      se.col(j) = arma::sqrt((b_j % b_j) * inverse_weight);
      coefficient_check.col(j) = b_j * adjusted_response;
    }
  }

  return Rcpp::List::create(Rcpp::Named("ok") = ok,
                            Rcpp::Named("enp") = enp,
                            Rcpp::Named("se") = se,
                            Rcpp::Named("coefficient_check") = coefficient_check);
}
