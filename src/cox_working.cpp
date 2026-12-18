// Cox partial likelihood as a function of the linear predictor (Breslow ties).
//
// For subject k with linear predictor eta_k, follow-up time t_k and event
// indicator delta_k, write
//
//   S(t)  = sum of exp(eta_l) over subjects still at risk at t  (t_l >= t)
//   H_k   = sum over events i with t_i <= t_k of 1 / S(t_i)
//   H2_k  = sum over events i with t_i <= t_k of 1 / S(t_i)^2
//
// Then
//
//   log partial likelihood = sum over events i of { eta_i - log S(t_i) }
//   score_k  = d logPL / d eta_k       = delta_k - exp(eta_k) H_k
//   weight_k = - d^2 logPL / d eta_k^2 = exp(eta_k) H_k - exp(2 eta_k) H2_k
//
// Subjects sharing a follow-up time are all in the risk set at that time, and
// each event at that time contributes one term 1 / S(t) (Breslow).
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// [[Rcpp::export]]
Rcpp::List cox_working_cpp(const arma::vec& eta,
                           const arma::vec& time,
                           const arma::ivec& status) {
  const int n = eta.n_elem;
  const arma::uvec latest_first = arma::stable_sort_index(time, "descend");
  const arma::vec relative_risk = arma::exp(eta);

  // Pass 1, latest time first: risk-set sum at every subject's own time.
  arma::vec risk_set_sum(n);
  double running_sum = 0.0;
  int group_begin = 0;
  while (group_begin < n) {
    const double group_time = time(latest_first(group_begin));
    int group_end = group_begin;
    while (group_end < n && time(latest_first(group_end)) == group_time) {
      running_sum += relative_risk(latest_first(group_end));
      ++group_end;
    }
    for (int position = group_begin; position < group_end; ++position) {
      risk_set_sum(latest_first(position)) = running_sum;
    }
    group_begin = group_end;
  }

  // Pass 2, earliest time first: cumulative sums over the events so far.
  arma::vec cumulative_hazard(n);
  arma::vec cumulative_hazard_sq(n);
  double hazard = 0.0;
  double hazard_sq = 0.0;
  double loglik = 0.0;
  int group_last = n - 1;
  while (group_last >= 0) {
    const double group_time = time(latest_first(group_last));
    int group_first = group_last;
    while (group_first > 0 && time(latest_first(group_first - 1)) == group_time) {
      --group_first;
    }
    for (int position = group_first; position <= group_last; ++position) {
      const arma::uword subject = latest_first(position);
      if (status(subject) == 1) {
        const double at_risk = risk_set_sum(subject);
        hazard += 1.0 / at_risk;
        hazard_sq += 1.0 / (at_risk * at_risk);
        loglik += eta(subject) - std::log(at_risk);
      }
    }
    for (int position = group_first; position <= group_last; ++position) {
      const arma::uword subject = latest_first(position);
      cumulative_hazard(subject) = hazard;
      cumulative_hazard_sq(subject) = hazard_sq;
    }
    group_last = group_first - 1;
  }

  const arma::vec event = arma::conv_to<arma::vec>::from(status);
  const arma::vec score = event - relative_risk % cumulative_hazard;
  const arma::vec weight = relative_risk % cumulative_hazard -
    relative_risk % relative_risk % cumulative_hazard_sq;

  return Rcpp::List::create(Rcpp::Named("loglik") = loglik,
                            Rcpp::Named("score") = score,
                            Rcpp::Named("weight") = weight);
}
