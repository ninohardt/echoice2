#ifndef ECHOICE2_SAMPLER_RWMH_HPP
#define ECHOICE2_SAMPLER_RWMH_HPP

#include "echoice2_models.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace ec_fast {

// ---------------------------------------------------------------------------
// Classic Random-Walk Metropolis-Hastings (RWMH) Sampler
// Proposals: theta_cand = theta_cur + tune_n * L' * eta, eta ~ N(0, I_p).
// For volumetric models (HasBudget == true), enforces log(E) > d.log_min_bud.
// ---------------------------------------------------------------------------
template <bool HasBudget, typename LLFunc>
void rwmh_step_fast(arma::vec& ll_olds,
                    arma::vec& lp_olds,
                    arma::mat& theta_temp,
                    RespDataset const& ds,
                    MVNPriorCache const& prior,
                    arma::vec& stay,
                    arma::vec const& tunes,
                    std::vector<FastRNG>& rngs,
                    int p, int N, int cores,
                    LLFunc&& eval_ll) {
  [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel num_threads(nthreads)
  {
    double cand_stack[128];
    double work_stack[128];
    std::vector<double> cand_heap;
    std::vector<double> work_heap;
    double* theta_cand = cand_stack;
    double* work = work_stack;
    if (p > 128) {
      cand_heap.resize(p);
      work_heap.resize(p);
      theta_cand = cand_heap.data();
      work = work_heap.data();
    }

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      FastRNG& rng = rngs[n];
      double* th = theta_temp.colptr(n);
      const double lp_old = prior.log_density(th, work);
      lp_olds(n) = lp_old;

      prior.propose(th, tunes(n), theta_cand, work, rng);

      if constexpr (HasBudget) {
        if (theta_cand[p - 1] <= ds.resp[n].log_min_bud) {
          stay(n) += 1.0;
          continue;
        }
      }

      const double ll_old = ll_olds(n);
      const double ll_cand = eval_ll(n, theta_cand, ds.resp[n]);
      const double lp_cand = prior.log_density(theta_cand, work);
      const double log_alpha = (ll_cand + lp_cand) - (ll_old + lp_old);

      if (std::isfinite(log_alpha) &&
          (log_alpha >= 0.0 || std::log(rng.uniform01()) < log_alpha)) {
        for (int j = 0; j < p; ++j) th[j] = theta_cand[j];
        ll_olds(n) = ll_cand;
        lp_olds(n) = lp_cand;
      } else {
        stay(n) += 1.0;
      }
    }
  }
}

} // namespace ec_fast

#endif // ECHOICE2_SAMPLER_RWMH_HPP
