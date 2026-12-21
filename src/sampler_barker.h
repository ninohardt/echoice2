#ifndef ECHOICE2_SAMPLER_BARKER_HPP
#define ECHOICE2_SAMPLER_BARKER_HPP

#include "echoice2_models.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace ec_fast {

// ---------------------------------------------------------------------------
// Preconditioned Skew-Symmetric Barker Sampler (Livingstone & Zanella 2022)
// Uses cached (ll_olds, g_ll_olds) so each iteration needs only 1 LL+grad eval.
//   - Discrete choice (DD): full p-dimensional unconstrained update preconditioned by L'.
//   - Volumetric demand (VD): Two-Block update:
//       Block 1: unconstrained (p-1)-dim Barker on theta[0..p-2] preconditioned by L_{00}'.
//       Block 2: exact 1D Metropolis on log E_i using cached VDBudStats.
// ---------------------------------------------------------------------------

// Single-respondent Barker kernel on coordinates [0..dim-1] (dim = p for DD, p-1 for VD)
template <typename EvalCandFn>
inline bool barker_update_one(int dim,
                              int p,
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
                              double* dxi,
                              double* dth,
                              EvalCandFn&& eval_cand) noexcept {
  std::fill(g_tot_old, g_tot_old + p, 0.0);
  const double lp_old = prior.log_density_and_add_grad(th_cur, g_tot_old, dx_buf, z_buf);
  lp_cur = lp_old;
  for (int j = 0; j < dim; ++j) g_tot_old[j] += g_ll_cur[j];
  const double lt_old = ll_cur + lp_old;

  prior.apply_L_block(dim, g_tot_old, g_xi_old);

  for (int j = 0; j < dim; ++j) {
    const double z = h * rng.normal01();
    const double prob = sigmoid_safe(g_xi_old[j] * z);
    dxi[j] = (rng.uniform01() < prob) ? z : -z;
  }
  prior.apply_Lt_block(dim, dxi, dth);
  for (int j = 0; j < dim; ++j) th_cand[j] = th_cur[j] + dth[j];
  for (int j = dim; j < p; ++j) th_cand[j] = th_cur[j];

  double ll_cand = 0.0, lp_cand = 0.0;
  if (!eval_cand(th_cand, ll_cand, lp_cand)) return false;

  prior.apply_L_block(dim, g_tot_cand, g_xi_cand);
  double lqr = 0.0;
  for (int j = 0; j < dim; ++j) {
    lqr += softplus_safe(-g_xi_old[j] * dxi[j])
         - softplus_safe( g_xi_cand[j] * dxi[j]);
  }
  const double la = (ll_cand + lp_cand - lt_old) + lqr;
  if (std::isfinite(la) && (la >= 0.0 || std::log(rng.uniform01()) < la)) {
    for (int j = 0; j < dim; ++j) th_cur[j] = th_cand[j];
    for (int j = 0; j < p; ++j) g_ll_cur[j] = g_ll_cand[j];
    ll_cur = ll_cand;
    lp_cur = lp_cand;
    return true;
  }
  return false;
}

// OpenMP Barker step for Discrete Choice (unconstrained full-theta)
template <typename LLGradFn>
void barker_step_dd(arma::vec& ll_olds,
                    arma::vec& lp_olds,
                    arma::mat& theta_temp,
                    arma::mat& g_ll_olds,
                    RespDataset const& ds,
                    MVNPriorCache const& prior,
                    arma::vec& stay,
                    arma::vec const& tunes,
                    std::vector<FastRNG>& rngs,
                    int p, int N, int cores,
                    LLGradFn&& eval_ll_grad) {
  [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> th_cand(p), dx_buf(p), z_buf(p);
    std::vector<double> g_tot_old(p), g_tot_cand(p), g_ll_cand(p);
    std::vector<double> g_xi_old(p), g_xi_cand(p), dxi(p), dth(p);

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      auto eval_cand = [&](double const* cand, double& ll_out, double& lp_out) noexcept -> bool {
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

      const bool accepted = barker_update_one(
          p, p, theta_temp.colptr(n), g_ll_olds.colptr(n), ll_olds(n), lp_olds(n),
          prior, tunes(n), rngs[n],
          th_cand.data(), dx_buf.data(), z_buf.data(),
          g_tot_old.data(), g_tot_cand.data(), g_ll_cand.data(),
          g_xi_old.data(), g_xi_cand.data(), dxi.data(), dth.data(),
          eval_cand);
      if (!accepted) stay(n) += 1.0;
    }
  }
}

// OpenMP Two-Block Barker step for Volumetric Demand (Block 1 Barker + Block 2 1D budget)
template <bool IsEV1, typename VDLLGradFn>
void barker_step_vd(arma::vec& ll_olds,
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
                    int bud_microsteps,
                    VDLLGradFn&& eval_vd_ll_grad) {
  const int pm1 = p - 1;
  [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> th_cand(p), dx_buf(p), z_buf(p);
    std::vector<double> g_tot_old(p), g_tot_cand(p), g_ll_cand(p);
    std::vector<double> g_xi_old(pm1), g_xi_cand(pm1), dxi(pm1), dth(pm1);
    VDBudStats st_cand;
    st_cand.resize(ds.max_task, ds.max_obs, IsEV1);

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      RespData const& d = ds.resp[n];
      auto eval_cand = [&](double const* cand, double& ll_out, double& lp_out) noexcept -> bool {
        const double ll = eval_vd_ll_grad(n, cand, d, g_ll_cand.data(), &st_cand);
        if (!std::isfinite(ll)) return false;
        std::fill(g_tot_cand.begin(), g_tot_cand.end(), 0.0);
        const double lp = prior.log_density_and_add_grad(cand, g_tot_cand.data(), dx_buf.data(), z_buf.data());
        if (!std::isfinite(lp)) return false;
        for (int j = 0; j < pm1; ++j) g_tot_cand[j] += g_ll_cand[j];
        ll_out = ll;
        lp_out = lp;
        return true;
      };

      const bool accepted = barker_update_one(
          pm1, p, theta_temp.colptr(n), g_ll_olds.colptr(n), ll_olds(n), lp_olds(n),
          prior, tunes(n), rngs[n],
          th_cand.data(), dx_buf.data(), z_buf.data(),
          g_tot_old.data(), g_tot_cand.data(), g_ll_cand.data(),
          g_xi_old.data(), g_xi_cand.data(), dxi.data(), dth.data(),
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

#endif // ECHOICE2_SAMPLER_BARKER_HPP
