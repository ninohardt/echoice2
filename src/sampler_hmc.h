#ifndef ECHOICE2_SAMPLER_HMC_HPP
#define ECHOICE2_SAMPLER_HMC_HPP

#include "sampler_barker.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace ec_fast {

// ---------------------------------------------------------------------------
// Preconditioned Short-Trajectory HMC Sampler
// Uses cached (ll_olds, g_ll_olds) so an L-step leapfrog trajectory requires
// exactly L likelihood+gradient evaluations per iteration, with small uniform
// step-size jitter [0.85, 1.15]*h to avoid periodic orbit resonance.
//   - Discrete choice (DD): full p-dimensional HMC (L = 5) preconditioned by L'.
//   - Volumetric demand (VD): Two-Block update:
//       Block 1: unconstrained (p-1)-dim HMC (L = 3) on theta[0..p-2]
//                preconditioned by L_{00}'.
//       Block 2: exact 1D Metropolis on log E_i using cached VDBudStats.
// ---------------------------------------------------------------------------

template <typename EvalCandFn>
inline bool hmc_update_one(int dim,
                           int p,
                           int hmc_steps,
                           double* th_cur,
                           double* g_ll_cur,
                           double& ll_cur,
                           double& lp_cur,
                           MVNPriorCache const& prior,
                           double h,
                           FastRNG& rng,
                           double* th_cand,
                           double* dx_buf,
                           double* z_buf,
                           double* g_tot_old,
                           double* g_tot_cand,
                           double* g_ll_cand,
                           double* g_xi_old,
                           double* g_xi_cand,
                           double* mom,
                           double* dth,
                           EvalCandFn&& eval_cand) noexcept {
  std::fill(g_tot_old, g_tot_old + p, 0.0);
  const double lp_old = prior.log_density_and_add_grad(th_cur, g_tot_old, dx_buf, z_buf);
  lp_cur = lp_old;
  for (int j = 0; j < dim; ++j) g_tot_old[j] += g_ll_cur[j];
  const double lt_old = ll_cur + lp_old;

  prior.apply_L_block(dim, g_tot_old, g_xi_old);

  const double h_jit = h * (0.85 + 0.30 * rng.uniform01());
  const double half_h = 0.5 * h_jit;
  double K0 = 0.0;
  for (int j = 0; j < dim; ++j) {
    const double r0 = rng.normal01();
    K0 += 0.5 * r0 * r0;
    mom[j] = r0 + half_h * g_xi_old[j];
    th_cand[j] = th_cur[j];
  }
  for (int j = dim; j < p; ++j) th_cand[j] = th_cur[j];

  bool ok = true;
  double ll_cand = 0.0, lp_cand = 0.0;
  for (int step = 0; step < hmc_steps; ++step) {
    prior.apply_Lt_block(dim, mom, dth);
    for (int j = 0; j < dim; ++j) th_cand[j] += h_jit * dth[j];

    const bool is_last = (step + 1 == hmc_steps);
    ok = eval_cand(th_cand, is_last, ll_cand, lp_cand);
    if (!ok) break;

    prior.apply_L_block(dim, g_tot_cand, g_xi_cand);
    const double ms = is_last ? half_h : h_jit;
    for (int j = 0; j < dim; ++j) mom[j] += ms * g_xi_cand[j];
  }

  if (!ok) return false;

  double K1 = 0.0;
  for (int j = 0; j < dim; ++j) K1 += 0.5 * mom[j] * mom[j];
  const double la = (ll_cand + lp_cand - K1) - (lt_old - K0);
  if (std::isfinite(la) && (la >= 0.0 || std::log(rng.uniform01()) < la)) {
    for (int j = 0; j < dim; ++j) th_cur[j] = th_cand[j];
    for (int j = 0; j < p; ++j) g_ll_cur[j] = g_ll_cand[j];
    ll_cur = ll_cand;
    lp_cur = lp_cand;
    return true;
  }
  return false;
}

// OpenMP Short-HMC step for Discrete Choice (unconstrained full-theta)
template <typename LLGradFn>
void hmc_step_dd(arma::vec& ll_olds,
                 arma::vec& lp_olds,
                 arma::mat& theta_temp,
                 arma::mat& g_ll_olds,
                 RespDataset const& ds,
                 MVNPriorCache const& prior,
                 arma::vec& stay,
                 arma::vec const& tunes,
                 std::vector<FastRNG>& rngs,
                 int p, int N, int cores,
                 int hmc_steps,
                 LLGradFn&& eval_ll_grad) {
  [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> th_cand(p), dx_buf(p), z_buf(p);
    std::vector<double> g_tot_old(p), g_tot_cand(p), g_ll_cand(p);
    std::vector<double> g_xi_old(p), g_xi_cand(p), mom(p), dth(p);

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      auto eval_cand = [&](double const* cand, bool /*is_last*/,
                           double& ll_out, double& lp_out) noexcept -> bool {
        const double ll = eval_ll_grad(n, cand, ds.resp[n], g_ll_cand.data());
        if (!std::isfinite(ll)) return false;
        std::fill(g_tot_cand.begin(), g_tot_cand.end(), 0.0);
        const double lp = prior.log_density_and_add_grad(cand, g_tot_cand.data(), dx_buf.data(), z_buf.data());
        if (!std::isfinite(lp)) return false;
        for (int j = 0; j < p; ++j) g_tot_cand[j] += g_ll_cand[j];
        ll_out = ll;
        lp_out = lp;
        return true;
      };

      const bool accepted = hmc_update_one(
          p, p, hmc_steps, theta_temp.colptr(n), g_ll_olds.colptr(n), ll_olds(n), lp_olds(n),
          prior, tunes(n), rngs[n],
          th_cand.data(), dx_buf.data(), z_buf.data(),
          g_tot_old.data(), g_tot_cand.data(), g_ll_cand.data(),
          g_xi_old.data(), g_xi_cand.data(), mom.data(), dth.data(),
          eval_cand);
      if (!accepted) stay(n) += 1.0;
    }
  }
}

// OpenMP Two-Block Short-HMC step for Volumetric Demand
template <bool IsEV1, typename VDLLGradFn>
void hmc_step_vd(arma::vec& ll_olds,
                 arma::vec& lp_olds,
                 arma::mat& theta_temp,
                 arma::mat& g_ll_olds,
                 std::vector<VDBudStats>& bud_stats,
                 RespDataset const& ds,
                 MVNPriorCache const& prior,
                 arma::vec& stay,
                 arma::vec const& tunes,
                 arma::vec& stay_bud,
                 arma::vec const& tunes_bud,
                 std::vector<FastRNG>& rngs,
                 int p, int N, int cores,
                 int hmc_steps,
                 int bud_microsteps,
                 VDLLGradFn&& eval_vd_ll_grad) {
  const int pm1 = p - 1;
  [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> th_cand(p), dx_buf(p), z_buf(p);
    std::vector<double> g_tot_old(p), g_tot_cand(p), g_ll_cand(p);
    std::vector<double> g_xi_old(pm1), g_xi_cand(pm1), mom(pm1), dth(pm1);
    VDBudStats st_cand;
    st_cand.resize(ds.max_task, ds.max_obs, IsEV1);

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      RespData const& d = ds.resp[n];
      auto eval_cand = [&](double const* cand, bool is_last,
                           double& ll_out, double& lp_out) noexcept -> bool {
        const double ll = eval_vd_ll_grad(n, cand, d, g_ll_cand.data(), is_last ? &st_cand : nullptr);
        if (!std::isfinite(ll)) return false;
        std::fill(g_tot_cand.begin(), g_tot_cand.end(), 0.0);
        const double lp = prior.log_density_and_add_grad(cand, g_tot_cand.data(), dx_buf.data(), z_buf.data());
        if (!std::isfinite(lp)) return false;
        for (int j = 0; j < pm1; ++j) g_tot_cand[j] += g_ll_cand[j];
        ll_out = ll;
        lp_out = lp;
        return true;
      };

      const bool accepted = hmc_update_one(
          pm1, p, hmc_steps, theta_temp.colptr(n), g_ll_olds.colptr(n), ll_olds(n), lp_olds(n),
          prior, tunes(n), rngs[n],
          th_cand.data(), dx_buf.data(), z_buf.data(),
          g_tot_old.data(), g_tot_cand.data(), g_ll_cand.data(),
          g_xi_old.data(), g_xi_cand.data(), mom.data(), dth.data(),
          eval_cand);
      if (accepted) {
        VDBudStats& st_cur = bud_stats[n];
        for (int tt = 0; tt < d.n_task; ++tt) {
          st_cur.B_t[tt] = st_cand.B_t[tt];
          if constexpr (IsEV1) {
            st_cur.log_A_t[tt] = st_cand.log_A_t[tt];
            st_cur.m_t[tt] = st_cand.m_t[tt];
          }
        }
        if constexpr (!IsEV1) {
          for (int i = 0; i < d.n_obs; ++i) {
            st_cur.u_obs[i] = st_cand.u_obs[i];
            st_cur.active_obs[i] = st_cand.active_obs[i];
          }
        }
      } else {
        stay(n) += 1.0;
      }

      // Block 2: Exact 1D budget step on log E_i
      if (vd_budget_1d_step_one<IsEV1>(theta_temp.colptr(n), d, bud_stats[n], prior,
                                       tunes_bud(n), stay_bud(n), rngs[n], p, bud_microsteps)) {
        ll_olds(n) = eval_vd_ll_grad(n, theta_temp.colptr(n), d, g_ll_olds.colptr(n), nullptr);
        lp_olds(n) = prior.log_density(theta_temp.colptr(n), dx_buf.data());
      }
    }
  }
}

} // namespace ec_fast

#endif // ECHOICE2_SAMPLER_HMC_HPP
