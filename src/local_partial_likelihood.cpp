// Geographically weighted Cox regression of Xue, Schifano and Hu (2020).
//
// At every location g the kernel-weighted partial likelihood
//
//   l_g(beta) = sum over events k of
//               w_gk { x_k' beta - log sum_{l at risk at t_k} w_gl exp(x_l' beta) }
//
// is maximised by Newton-Raphson with step halving (Breslow ties).
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <vector>
#include "kernel.h"

namespace {

// The data sorted by decreasing follow-up time.  Tie group t occupies the
// positions group_start[t], ..., group_start[t + 1] - 1.
struct SortedData {
  arma::mat x;
  arma::ivec status;
  arma::uvec location;
  arma::uvec original_row;
  std::vector<arma::uword> group_start;

  arma::uword n_groups() const { return group_start.size() - 1; }
};

SortedData sort_by_decreasing_time(const arma::mat& x,
                                   const arma::vec& time,
                                   const arma::ivec& status,
                                   const arma::uvec& location) {
  SortedData sorted;
  sorted.original_row = arma::stable_sort_index(time, "descend");
  sorted.x = x.rows(sorted.original_row);
  sorted.status = status.elem(sorted.original_row);
  sorted.location = location.elem(sorted.original_row);

  const arma::vec sorted_time = time.elem(sorted.original_row);
  const arma::uword n = sorted_time.n_elem;
  for (arma::uword i = 0; i < n; ++i) {
    if (i == 0 || sorted_time(i) != sorted_time(i - 1)) {
      sorted.group_start.push_back(i);
    }
  }
  sorted.group_start.push_back(n);
  return sorted;
}

// Weighted partial likelihood, score and information at one value of beta.
// The risk-set sums at every tie group are kept for the leverages.
struct Evaluation {
  double loglik;
  arma::vec score;
  arma::mat information;
  arma::vec risk_sum;      // S0(t): sum of w exp(eta) over the risk set
  arma::mat risk_x_sum;    // S1(t): sum of w exp(eta) x over the risk set
  bool finite;
};

Evaluation evaluate(const SortedData& data,
                    const arma::vec& obs_weight,
                    const arma::vec& beta) {
  const arma::uword p = data.x.n_cols;
  Evaluation result;
  result.loglik = 0.0;
  result.score.zeros(p);
  result.information.zeros(p, p);
  result.risk_sum.zeros(data.n_groups());
  result.risk_x_sum.zeros(p, data.n_groups());

  const arma::vec eta = data.x * beta;
  double s0 = 0.0;
  arma::vec s1(p, arma::fill::zeros);
  arma::mat s2(p, p, arma::fill::zeros);

  for (arma::uword group = 0; group < data.n_groups(); ++group) {
    const arma::uword first = data.group_start[group];
    const arma::uword last = data.group_start[group + 1];

    // Everyone observed at this time is still at risk at this time.
    for (arma::uword i = first; i < last; ++i) {
      if (obs_weight(i) <= 0.0) {
        continue;
      }
      const double risk = obs_weight(i) * std::exp(eta(i));
      const arma::vec x_i = data.x.row(i).t();
      s0 += risk;
      s1 += risk * x_i;
      s2 += risk * (x_i * x_i.t());
    }
    result.risk_sum(group) = s0;
    result.risk_x_sum.col(group) = s1;

    // Every event at this time contributes one term.
    for (arma::uword i = first; i < last; ++i) {
      if (data.status(i) != 1 || obs_weight(i) <= 0.0) {
        continue;
      }
      const arma::vec x_i = data.x.row(i).t();
      const arma::vec risk_set_mean = s1 / s0;
      result.loglik += obs_weight(i) * (eta(i) - std::log(s0));
      result.score += obs_weight(i) * (x_i - risk_set_mean);
      result.information +=
        obs_weight(i) * (s2 / s0 - risk_set_mean * risk_set_mean.t());
    }
  }

  result.finite = std::isfinite(result.loglik) && result.score.is_finite() &&
    result.information.is_finite();
  return result;
}

struct LocalFit {
  arma::vec beta;
  Evaluation at_beta;
  bool converged;
  int iterations;
};

LocalFit maximise(const SortedData& data,
                  const arma::vec& obs_weight,
                  const arma::vec& start,
                  int max_iter,
                  double tol) {
  LocalFit fit;
  fit.beta = start;
  fit.at_beta = evaluate(data, obs_weight, start);
  fit.converged = false;
  fit.iterations = 0;
  if (!fit.at_beta.finite) {
    return fit;
  }

  while (fit.iterations < max_iter) {
    arma::vec step;
    const bool solved = arma::solve(step, fit.at_beta.information,
                                    fit.at_beta.score,
                                    arma::solve_opts::no_approx);
    if (!solved) {
      return fit;
    }

    // Halve the step until the likelihood does not decrease.
    const double current = fit.at_beta.loglik;
    const double slack = 1e-10 * (std::fabs(current) + 1.0);
    Evaluation trial = evaluate(data, obs_weight, fit.beta + step);
    int halvings = 0;
    while ((!trial.finite || trial.loglik < current - slack) && halvings < 20) {
      step *= 0.5;
      trial = evaluate(data, obs_weight, fit.beta + step);
      ++halvings;
    }
    if (!trial.finite) {
      return fit;
    }

    const double change = std::fabs(trial.loglik - current);
    fit.beta += step;
    fit.at_beta = trial;
    ++fit.iterations;
    if (change <= tol * (std::fabs(trial.loglik) + 1.0)) {
      fit.converged = true;
      break;
    }
  }

  // A coefficient running off to infinity (separation) is not a valid fit.
  if (arma::max(arma::abs(fit.beta)) > 30.0) {
    fit.converged = false;
  }
  return fit;
}

}  // namespace

// `location` is the 0-based location index of every observation.  The fit at
// location g gives an observation at location h the weight
// kernel(distance(g, h) / bandwidth(g)).
//
// Returns, besides the local coefficients and their model-based standard
// errors, the fitted linear predictor of every observation (using the
// coefficients of its own location) and its leverage d eta_i / d z_i; the sum
// of the leverages is the effective number of parameters.
//
// [[Rcpp::export]]
Rcpp::List local_partial_likelihood_cpp(const arma::mat& x,
                                        const arma::vec& time,
                                        const arma::ivec& status,
                                        const arma::uvec& location,
                                        const arma::mat& distance,
                                        const arma::vec& bandwidth,
                                        int kernel,
                                        const arma::vec& start,
                                        int max_iter = 30,
                                        double tol = 1e-9) {
  const arma::uword n = x.n_rows;
  const arma::uword p = x.n_cols;
  const arma::uword n_locations = distance.n_rows;
  const SortedData data = sort_by_decreasing_time(x, time, status, location);

  arma::mat coefficient(n_locations, p, arma::fill::zeros);
  arma::mat se(n_locations, p, arma::fill::zeros);
  arma::ivec converged(n_locations, arma::fill::zeros);
  arma::ivec iterations(n_locations, arma::fill::zeros);
  arma::vec linear_predictor(n, arma::fill::zeros);
  arma::vec leverage(n, arma::fill::zeros);

  arma::vec location_weight(n_locations);
  arma::vec obs_weight(n);
  for (arma::uword g = 0; g < n_locations; ++g) {
    for (arma::uword h = 0; h < n_locations; ++h) {
      location_weight(h) = kernel_weight(distance(h, g), bandwidth(g), kernel);
    }
    for (arma::uword i = 0; i < n; ++i) {
      obs_weight(i) = location_weight(data.location(i));
    }

    const LocalFit fit = maximise(data, obs_weight, start, max_iter, tol);
    arma::mat covariance;
    const bool invertible = fit.at_beta.finite &&
      arma::inv_sympd(covariance, arma::symmatu(fit.at_beta.information));
    if (!invertible) {
      covariance.zeros(p, p);
    }

    coefficient.row(g) = fit.beta.t();
    se.row(g) = arma::sqrt(arma::abs(covariance.diag())).t();
    converged(g) = (fit.converged && invertible) ? 1 : 0;
    iterations(g) = fit.iterations;

    // Fitted values and leverages of the observations located at g.
    //
    // Column i of the information of l_g with respect to the linear predictor
    // is  w_i exp(eta_i) (H_i x_i - G_i), where, over events k with t_k <= t_i,
    //   H_i = sum of w_k / S0(t_k)   and   G_i = sum of w_k S1(t_k) / S0(t_k)^2.
    const arma::vec eta = data.x * fit.beta;
    double hazard = 0.0;
    arma::vec hazard_x(p, arma::fill::zeros);
    for (arma::uword step = 0; step < data.n_groups(); ++step) {
      const arma::uword group = data.n_groups() - 1 - step;   // earliest time first
      const arma::uword first = data.group_start[group];
      const arma::uword last = data.group_start[group + 1];
      const double s0 = fit.at_beta.risk_sum(group);

      for (arma::uword i = first; i < last; ++i) {
        if (data.status(i) == 1 && obs_weight(i) > 0.0) {
          hazard += obs_weight(i) / s0;
          hazard_x += obs_weight(i) * fit.at_beta.risk_x_sum.col(group) / (s0 * s0);
        }
      }
      for (arma::uword i = first; i < last; ++i) {
        if (data.location(i) != g) {
          continue;
        }
        const arma::uword row = data.original_row(i);
        linear_predictor(row) = eta(i);
        if (invertible) {
          const arma::vec x_i = data.x.row(i).t();
          const arma::vec score_derivative =
            obs_weight(i) * std::exp(eta(i)) * (hazard * x_i - hazard_x);
          leverage(row) = arma::as_scalar(x_i.t() * covariance * score_derivative);
        }
      }
    }
  }

  return Rcpp::List::create(Rcpp::Named("coefficient") = coefficient,
                            Rcpp::Named("se") = se,
                            Rcpp::Named("converged") = converged,
                            Rcpp::Named("iterations") = iterations,
                            Rcpp::Named("linear_predictor") = linear_predictor,
                            Rcpp::Named("leverage") = leverage);
}
