// Projection (hat) matrices of MGWCR carried through the backfitting cycles
// (Section 2.4 of the paper, Eqs. 12-14).
//
// The matrices are initialised from the weighted GWR of the adjusted
// dependent variable Z on all covariates with the common starting bandwidth.
// After every backfitting step for covariate j they are updated by
//
//   R_j <- E_j R_j + E_j - E_j S,   S = sum_l R_l                     (Eq. 13)
//
// where E_j is the smoother of the single-covariate regression with the
// bandwidth used in that step.
//
// The recursion is carried for the coefficient operators B_j, a
// (locations x observations) matrix with beta_j = B_j Z and
// R_j = X_j L B_j (L maps a location to its observations):
//
//   B_j <- P_j - sum_{l != j} (P_j X_l L) B_l
//   P_j[g, k] = K_j[g, g(k)] d_k x_kj / den_j[g]
//   den_j[g]  = sum_h K_j[g, h] sum_{k at h} d_k x_kj^2
//
// This is the same arithmetic as Eq. 13 with (locations x locations) factors
// in place of (observations x observations) ones.  From B_j:
//
//   effective number of parameters of term j = sum_k x_kj B_j[g(k), k]
//   Var{beta_j(g)}                           = sum_k B_j[g, k]^2 / d_k  (Eq. 15)
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <vector>
#include "kernel.h"

// Kernel weights between locations; `bandwidth` has one value per location.
static arma::mat kernel_between_locations(const arma::mat& distance,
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

// Coefficient operators of the weighted GWR of Z on all covariates with one
// common bandwidth:  beta(g) = M_g^{-1} sum_k w_g,g(k) d_k x_k z_k, with
// M_g = sum_h w_gh cross_h.
static std::vector<arma::mat> starting_operators(const arma::mat& x,
                                                 const arma::vec& working_weight,
                                                 const arma::uvec& location,
                                                 const arma::cube& cross,
                                                 const arma::mat& kernel_start) {
  const arma::uword n = x.n_rows;
  const arma::uword p = x.n_cols;
  const arma::uword n_locations = kernel_start.n_rows;
  std::vector<arma::mat> operators(p, arma::mat(n_locations, n, arma::fill::zeros));

  for (arma::uword g = 0; g < n_locations; ++g) {
    arma::mat local_information(p, p, arma::fill::zeros);
    for (arma::uword h = 0; h < n_locations; ++h) {
      const double weight = kernel_start(g, h);
      if (weight == 0.0) {
        continue;
      }
      for (arma::uword j = 0; j < p; ++j) {
        for (arma::uword l = 0; l < p; ++l) {
          local_information(j, l) += weight * cross(h, j, l);
        }
      }
    }
    const arma::mat inverse_information = arma::inv(local_information);

    for (arma::uword k = 0; k < n; ++k) {
      const double weight = kernel_start(g, location(k)) * working_weight(k);
      if (weight == 0.0) {
        continue;
      }
      const arma::vec direction = inverse_information * x.row(k).t();
      for (arma::uword j = 0; j < p; ++j) {
        operators[j](g, k) = direction(j) * weight;
      }
    }
  }
  return operators;
}

// `location` is the 0-based location index of every observation.
// `start_bandwidth` has one value per location (the common starting
// bandwidth).  `cycle_bandwidth(g, j, c)` is the bandwidth of covariate j at
// location g in backfitting cycle c of the last outer iteration.
// `working_weight` and `adjusted_response` are those held fixed during that
// outer iteration.
//
// [[Rcpp::export]]
Rcpp::List mgwcr_hat_matrix_backfitting_cpp(const arma::mat& x,
                                            const arma::vec& working_weight,
                                            const arma::uvec& location,
                                            const arma::mat& distance,
                                            const arma::vec& start_bandwidth,
                                            const arma::cube& cycle_bandwidth,
                                            int kernel,
                                            const arma::vec& adjusted_response) {
  const arma::uword n = x.n_rows;
  const arma::uword p = x.n_cols;
  const arma::uword n_locations = distance.n_rows;
  const arma::uword n_cycles = cycle_bandwidth.n_slices;

  // cross(h, j, l) = sum over observations at location h of d * x_j * x_l
  arma::cube cross(n_locations, p, p, arma::fill::zeros);
  for (arma::uword k = 0; k < n; ++k) {
    for (arma::uword j = 0; j < p; ++j) {
      for (arma::uword l = 0; l < p; ++l) {
        cross(location(k), j, l) += working_weight(k) * x(k, j) * x(k, l);
      }
    }
  }

  const arma::mat kernel_start =
    kernel_between_locations(distance, start_bandwidth, kernel);
  std::vector<arma::mat> operators =
    starting_operators(x, working_weight, location, cross, kernel_start);

  for (arma::uword cycle = 0; cycle < n_cycles; ++cycle) {
    for (arma::uword j = 0; j < p; ++j) {
      const arma::vec bandwidth_j = cycle_bandwidth.slice(cycle).col(j);
      const arma::mat kernel_j =
        kernel_between_locations(distance, bandwidth_j, kernel);
      const arma::vec own = cross.slice(j).col(j);
      const arma::vec denominator = kernel_j * own;

      // P_j
      arma::mat updated = kernel_j.cols(location);
      updated.each_row() %= (working_weight % x.col(j)).t();
      updated.each_col() /= denominator;

      // minus the part explained by the other terms
      for (arma::uword l = 0; l < p; ++l) {
        if (l == j) {
          continue;
        }
        const arma::vec cross_jl = cross.slice(l).col(j);
        arma::mat block = kernel_j;
        block.each_row() %= cross_jl.t();
        block.each_col() /= denominator;
        updated -= block * operators[l];
      }
      operators[j] = updated;
    }
  }

  // Observations whose working weight was floored carry no information.
  arma::vec inverse_weight(n, arma::fill::zeros);
  for (arma::uword k = 0; k < n; ++k) {
    if (working_weight(k) > 1e-10) {
      inverse_weight(k) = 1.0 / working_weight(k);
    }
  }

  arma::vec enp(p, arma::fill::zeros);
  arma::mat se(n_locations, p, arma::fill::zeros);
  arma::mat coefficient_check(n_locations, p, arma::fill::zeros);
  for (arma::uword j = 0; j < p; ++j) {
    const arma::mat& b_j = operators[j];
    for (arma::uword k = 0; k < n; ++k) {
      enp(j) += x(k, j) * b_j(location(k), k);
    }
    se.col(j) = arma::sqrt((b_j % b_j) * inverse_weight);
    coefficient_check.col(j) = b_j * adjusted_response;
  }

  return Rcpp::List::create(Rcpp::Named("ok") = true,
                            Rcpp::Named("enp") = enp,
                            Rcpp::Named("se") = se,
                            Rcpp::Named("coefficient_check") = coefficient_check);
}
