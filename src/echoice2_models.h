#ifndef ECHOICE2_MODELS_HPP
#define ECHOICE2_MODELS_HPP

#include "echoice2_core.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace ec_fast {

// ---------------------------------------------------------------------------
// Fast Value-Only Likelihood Kernels (used by RWMH, standalone *LLs, tau_pr)
// ---------------------------------------------------------------------------

// 1. Discrete Demand (HMNL)
inline double ddl_fast(double const* theta, RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double beta_p = std::exp(theta[p - 1]);
  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    double denom = 1.0;
    double aby = 0.0;
    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
      denom += std::exp(ab);
      if (d.X[xp] > 0.0) aby += ab;
    }
    ll += (aby - std::log(denom));
  }
  return ll;
}

// 2. Discrete Demand + Conjunctive Screening
inline double ddlsr_fast(double const* theta, int const* taui,
                         RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double beta_p = std::exp(theta[p - 1]);
  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    double denom = 1.0;
    double aby = 0.0;
    for (int kk = 0; kk < na; ++kk, ++xp) {
      const bool chosen = (d.X[xp] > 0.0);
      const bool in_set = !d.is_screened(xp, taui);
      if (chosen || in_set) {
        const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
        if (in_set) denom += std::exp(ab);
        if (chosen) aby += ab;
      }
    }
    ll += (aby - std::log(denom));
  }
  return ll;
}

// 3. Discrete Demand + Conjunctive + Price Screening
inline double ddlsrpr_fast(double const* theta, int const* taui, double tau_pr,
                           RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double beta_p = std::exp(theta[p - 1]);
  const double max_p = std::exp(tau_pr);
  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    double denom = 1.0;
    double aby = 0.0;
    for (int kk = 0; kk < na; ++kk, ++xp) {
      const bool chosen = (d.X[xp] > 0.0);
      const bool in_set = (d.P[xp] <= max_p) && (!d.is_screened(xp, taui));
      if (chosen || in_set) {
        const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
        if (in_set) denom += std::exp(ab);
        if (chosen) aby += ab;
      }
    }
    ll += (aby - std::log(denom));
  }
  return ll;
}

// 4. Discrete Demand + Price Screening Only
inline double ddlpr_fast(double const* theta, double tau_pr,
                         RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double beta_p = std::exp(theta[p - 1]);
  const double max_p = std::exp(tau_pr);
  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    double denom = 1.0;
    double aby = 0.0;
    for (int kk = 0; kk < na; ++kk, ++xp) {
      const bool chosen = (d.X[xp] > 0.0);
      const bool in_set = (d.P[xp] <= max_p);
      if (chosen || in_set) {
        const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
        if (in_set) denom += std::exp(ab);
        if (chosen) aby += ab;
      }
    }
    ll += (aby - std::log(denom));
  }
  return ll;
}

// 5. Volumetric Demand - EV1
inline double vdl_e_fast(double const* theta, RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double log_gamma_minus_log_sigma = log_gamma - log_sigma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double log_osg = std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      const double ab = d.dot_A(xp, beta);
      if (x > 0.0) {
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 - log_osg) * inv_sigma;
        ll += -std::exp(-z) - z + log_gamma_minus_log_sigma - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else {
        const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
        ll += -std::exp(-z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 6. Volumetric Demand - Normal
inline double vdl_n_fast(double const* theta, RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double inside_const = -HALF_LOG2PI - log_sigma + log_gamma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double log_osg = std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      const double ab = d.dot_A(xp, beta);
      if (x > 0.0) {
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 - log_osg) * inv_sigma;
        ll += inside_const - 0.5 * z * z - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else {
        const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
        ll += log_normcdf_fast(z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 7. Volumetric Demand + Conjunctive Screening - Normal
inline double vdl_sr_n_fast(double const* theta, int const* taui,
                            RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double inside_const = -HALF_LOG2PI - log_sigma + log_gamma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double log_osg = std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      if (x > 0.0) {
        const double ab = d.dot_A(xp, beta);
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 - log_osg) * inv_sigma;
        ll += inside_const - 0.5 * z * z - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else if (!d.is_screened(xp, taui)) {
        const double ab = d.dot_A(xp, beta);
        const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
        ll += log_normcdf_fast(z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 8. Volumetric Demand + Conjunctive Screening - EV1
inline double vdl_sr_e_fast(double const* theta, int const* taui,
                            RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double log_gamma_minus_log_sigma = log_gamma - log_sigma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double log_osg = std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      if (x > 0.0) {
        const double ab = d.dot_A(xp, beta);
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 - log_osg) * inv_sigma;
        ll += -std::exp(-z) - z + log_gamma_minus_log_sigma - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else if (!d.is_screened(xp, taui)) {
        const double ab = d.dot_A(xp, beta);
        const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
        ll += -std::exp(-z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 9. Volumetric Demand + Conjunctive + Price Screening - Normal
inline double vdl_srpr_n_fast(double const* theta, int const* taui, double tau_pr,
                              RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double max_p = std::exp(tau_pr);
  const double inside_const = -HALF_LOG2PI - log_sigma + log_gamma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double log_osg = std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      if (x > 0.0) {
        const double ab = d.dot_A(xp, beta);
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 - log_osg) * inv_sigma;
        ll += inside_const - 0.5 * z * z - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else if (d.P[xp] <= max_p && !d.is_screened(xp, taui)) {
        const double ab = d.dot_A(xp, beta);
        const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
        ll += log_normcdf_fast(z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 10. Volumetric Demand + Conjunctive + Price Screening - EV1
inline double vdl_srpr_e_fast(double const* theta, int const* taui, double tau_pr,
                              RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double max_p = std::exp(tau_pr);
  const double log_gamma_minus_log_sigma = log_gamma - log_sigma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double log_osg = std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      if (x > 0.0) {
        const double ab = d.dot_A(xp, beta);
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 - log_osg) * inv_sigma;
        ll += -std::exp(-z) - z + log_gamma_minus_log_sigma - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else if (d.P[xp] <= max_p && !d.is_screened(xp, taui)) {
        const double ab = d.dot_A(xp, beta);
        const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
        ll += -std::exp(-z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 11. Volumetric Demand Set-Size Linear (EV1)
inline double vdl_ss_fast(double const* theta, RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double xi = std::exp(theta[p - 4]);
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double log_gamma_minus_log_sigma = log_gamma - log_sigma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double task_shift = std::log(xi * na + 1.0) - std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      const double ab = d.dot_A(xp, beta);
      if (x > 0.0) {
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 + task_shift) * inv_sigma;
        ll += -std::exp(-z) - z + log_gamma_minus_log_sigma - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else {
        const double z = (-ab + d.logP[xp] + task_shift) * inv_sigma;
        ll += -std::exp(-z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// 12. Volumetric Demand Set-Size Quadratic (EV1)
inline double vdl_ssQ_fast(double const* theta, RespData const& d, int p) noexcept {
  const double* beta = theta;
  const double tau = std::exp(theta[p - 5]);
  const double xi = std::exp(theta[p - 4]);
  const double log_sigma = theta[p - 3];
  const double log_gamma = theta[p - 2];
  const double inv_sigma = 1.0 / std::exp(log_sigma);
  const double gamma = std::exp(log_gamma);
  const double bud = std::exp(theta[p - 1]);
  const double log_gamma_minus_log_sigma = log_gamma - log_sigma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg_gamma = 1.0 / (osg * gamma);
    const double na_d = static_cast<double>(na);
    const double task_shift = std::log(xi * na_d + 1.0 + tau * (na_d * na_d)) - std::log(osg);
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      const double ab = d.dot_A(xp, beta);
      if (x > 0.0) {
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double z = (-ab + d.logP[xp] + lngx1 + task_shift) * inv_sigma;
        ll += -std::exp(-z) - z + log_gamma_minus_log_sigma - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else {
        const double z = (-ab + d.logP[xp] + task_shift) * inv_sigma;
        ll += -std::exp(-z);
      }
    }
    ll += std::log(jactemp + 1.0);
  }
  return ll;
}

// ---------------------------------------------------------------------------
// Unified Analytical Value + Gradient Kernels (Single-Pass)
// ---------------------------------------------------------------------------

// A. Discrete Demand (covers all 4 DD variants via InSetPred)
template <typename InSetPred>
inline double dd_ll_grad_core(double const* theta,
                              RespData const& d,
                              int p,
                              double* grad,
                              InSetPred&& in_set_fn) noexcept {
  const int p_beta = p - 1;
  std::fill(grad, grad + p, 0.0);
  if (!std::isfinite(theta[p_beta]) || theta[p_beta] > 500.0) {
    return -std::numeric_limits<double>::infinity();
  }
  const double* beta = theta;
  const double beta_p = std::exp(theta[p_beta]);

  double ab_stack[256];
  unsigned char flags_stack[256];
  std::vector<double> ab_heap;
  std::vector<unsigned char> flags_heap;

  double ll = 0.0;
  double grad_price_sum = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    double* ab_buf = ab_stack;
    unsigned char* fl_buf = flags_stack;
    if (na > 256) {
      if (static_cast<int>(ab_heap.size()) < na) {
        ab_heap.resize(na);
        flags_heap.resize(na);
      }
      ab_buf = ab_heap.data();
      fl_buf = flags_heap.data();
    }

    const int xstart = xp;
    double max_v = 0.0;
    double aby = 0.0;
    for (int kk = 0; kk < na; ++kk, ++xp) {
      const bool chosen = (d.X[xp] > 0.0);
      const bool in_set = in_set_fn(xp);
      const unsigned char fl = (in_set ? 1u : 0u) | (chosen ? 2u : 0u);
      fl_buf[kk] = fl;
      if (fl != 0u) {
        const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
        ab_buf[kk] = ab;
        if (in_set && ab > max_v) max_v = ab;
        if (chosen) aby += ab;
      }
    }

    double denom = std::exp(-max_v);
    for (int kk = 0; kk < na; ++kk) {
      if (fl_buf[kk] & 1u) {
        const double ev = std::exp(ab_buf[kk] - max_v);
        ab_buf[kk] = ev;
        denom += ev;
      }
    }
    const double inv_denom = 1.0 / denom;
    ll += aby - (max_v + std::log(denom));

    for (int kk = 0; kk < na; ++kk) {
      const unsigned char fl = fl_buf[kk];
      if (fl == 0u) continue;
      const double chosen_ind = (fl & 2u) ? 1.0 : 0.0;
      const double prob = (fl & 1u) ? (ab_buf[kk] * inv_denom) : 0.0;
      const double diff = chosen_ind - prob;
      const int idx = xstart + kk;
      const double* row = d.A_row.data() + static_cast<size_t>(idx) * p_beta;
      for (int j = 0; j < p_beta; ++j) grad[j] += diff * row[j];
      grad_price_sum += diff * d.P[idx];
    }
  }
  grad[p_beta] = -beta_p * grad_price_sum;
  if (!std::isfinite(ll)) return -std::numeric_limits<double>::infinity();
  for (int j = 0; j < p; ++j) {
    if (!std::isfinite(grad[j])) return -std::numeric_limits<double>::infinity();
  }
  return ll;
}

// ---------------------------------------------------------------------------
// Per-Respondent Budget Sufficient Statistics (computed for free during VD grad)
//   EV1 models:    O(T_n) via (log_A_t, B_t, m_t)
//   Normal models: O(n_obs) via cached (u_obs, active_obs, B_t) without dot_A
// ---------------------------------------------------------------------------
struct VDBudStats {
  std::vector<double> log_A_t; // [n_task] (EV1 only)
  std::vector<double> B_t;     // [n_task] (EV1 & Normal)
  std::vector<int> m_t;        // [n_task] (EV1 only)
  std::vector<double> u_obs;   // [n_obs]  (Normal only)
  std::vector<unsigned char> active_obs; // [n_obs] (Normal only: 0=screened, 1=corner, 2=inside)

  void resize(int n_task, int n_obs, bool is_ev1) {
    B_t.resize(n_task);
    if (is_ev1) {
      log_A_t.resize(n_task);
      m_t.resize(n_task);
    } else {
      u_obs.resize(n_obs);
      active_obs.resize(n_obs);
    }
  }
};

// B. Volumetric Demand (covers all 8 VD variants + populates optional VDBudStats)
template <bool IsEV1, int SSOrder, typename CornerPred>
inline double vd_ll_grad_core(double const* theta,
                              RespData const& d,
                              int p,
                              double* grad,
                              VDBudStats* stats,
                              CornerPred&& corner_active_fn) noexcept {
  std::fill(grad, grad + p, 0.0);

  const int idx_bud = p - 1;
  const int idx_gam = p - 2;
  const int idx_sig = p - 3;
  const int idx_xi  = (SSOrder >= 1) ? (p - 4) : -1;
  const int idx_tau = (SSOrder >= 2) ? (p - 5) : -1;
  const int p_beta  = p - 3 - SSOrder;

  const double log_sigma = theta[idx_sig];
  const double log_gamma = theta[idx_gam];
  const double log_bud   = theta[idx_bud];
  if (!std::isfinite(log_sigma) || !std::isfinite(log_gamma) || !std::isfinite(log_bud) ||
      log_sigma > 300.0 || log_sigma < -300.0 ||
      log_gamma > 300.0 || log_gamma < -300.0 ||
      log_bud > 600.0 || log_bud <= d.log_maxspent) {
    return -std::numeric_limits<double>::infinity();
  }

  const double bud = std::exp(log_bud);
  if (bud <= d.maxspent) return -std::numeric_limits<double>::infinity();

  double xi = 0.0, tau = 0.0;
  if constexpr (SSOrder >= 1) {
    if (!std::isfinite(theta[idx_xi]) || theta[idx_xi] > 300.0) {
      return -std::numeric_limits<double>::infinity();
    }
    xi = std::exp(theta[idx_xi]);
  }
  if constexpr (SSOrder >= 2) {
    if (!std::isfinite(theta[idx_tau]) || theta[idx_tau] > 300.0) {
      return -std::numeric_limits<double>::infinity();
    }
    tau = std::exp(theta[idx_tau]);
  }

  const double inv_sigma = std::exp(-log_sigma);
  const double gamma = std::exp(log_gamma);
  const double inv_gamma = 1.0 / gamma;
  const double inside_const = IsEV1
      ? (log_gamma - log_sigma)
      : (-HALF_LOG2PI - log_sigma + log_gamma);

  double ll = 0.0;
  double g_sig = 0.0, g_gam = 0.0, g_bud = 0.0, g_xi = 0.0, g_tau = 0.0;

  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    if (!(osg > 0.0) || !std::isfinite(osg)) {
      return -std::numeric_limits<double>::infinity();
    }
    const double inv_osg = 1.0 / osg;
    const double log_osg = std::log(osg);
    const double inv_osg_gamma = inv_osg * inv_gamma;

    double task_shift = -log_osg;
    double d_h_dxi = 0.0, d_h_dtau = 0.0;
    if constexpr (SSOrder == 1) {
      const double na_d = static_cast<double>(na);
      const double D = xi * na_d + 1.0;
      task_shift = std::log(D) - log_osg;
      d_h_dxi = (xi * na_d) / D;
    } else if constexpr (SSOrder == 2) {
      const double na_d = static_cast<double>(na);
      const double na2 = na_d * na_d;
      const double D = xi * na_d + 1.0 + tau * na2;
      task_shift = std::log(D) - log_osg;
      d_h_dxi = (xi * na_d) / D;
      d_h_dtau = (tau * na2) / D;
    }

    double jactemp = 0.0, sum_P_in = 0.0, sum_c_task = 0.0, sum_emz = 0.0;
    int mt = 0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      if (x > 0.0) {
        const double ab = d.dot_A(xp, theta);
        const double gx = gamma * x;
        const double gx1 = gx + 1.0;
        const double inv_gx1 = 1.0 / gx1;
        const double lngx1 = std::log(gx1);
        const double base_r = -ab + d.logP[xp] + lngx1;
        const double z = (base_r + task_shift) * inv_sigma;

        double dphi_dz = 0.0;
        if constexpr (IsEV1) {
          if (-z > 700.0) return -std::numeric_limits<double>::infinity();
          const double emz = std::exp(-z);
          ll += -emz - z + inside_const - lngx1;
          sum_emz += emz;
          dphi_dz = emz - 1.0;
        } else {
          ll += inside_const - 0.5 * z * z - lngx1;
          dphi_dz = -z;
          if (stats != nullptr) {
            stats->u_obs[xp] = base_r * inv_sigma;
            stats->active_obs[xp] = 2u;
          }
        }

        const double c = dphi_dz * inv_sigma;
        const double* row = d.A_row.data() + static_cast<size_t>(xp) * p_beta;
        for (int j = 0; j < p_beta; ++j) grad[j] -= c * row[j];
        g_sig += -dphi_dz * z - 1.0;
        g_gam += inv_gx1 + c * (gx * inv_gx1);
        sum_c_task += c;

        const double pk = d.P[xp];
        jactemp += gx1 * pk * inv_osg_gamma;
        sum_P_in += pk;
        mt++;
      } else if (corner_active_fn(xp)) {
        const double ab = d.dot_A(xp, theta);
        const double base_r = -ab + d.logP[xp];
        const double z = (base_r + task_shift) * inv_sigma;

        double dpsi_dz = 0.0;
        if constexpr (IsEV1) {
          if (-z > 700.0) return -std::numeric_limits<double>::infinity();
          const double emz = std::exp(-z);
          ll += -emz;
          sum_emz += emz;
          dpsi_dz = emz;
        } else {
          double lcdf = 0.0, mills = 0.0;
          log_normcdf_and_mills(z, lcdf, mills);
          ll += lcdf;
          dpsi_dz = mills;
          if (stats != nullptr) {
            stats->u_obs[xp] = base_r * inv_sigma;
            stats->active_obs[xp] = 1u;
          }
        }

        const double c = dpsi_dz * inv_sigma;
        const double* row = d.A_row.data() + static_cast<size_t>(xp) * p_beta;
        for (int j = 0; j < p_beta; ++j) grad[j] -= c * row[j];
        g_sig += -dpsi_dz * z;
        sum_c_task += c;
      } else {
        if constexpr (!IsEV1) {
          if (stats != nullptr) stats->active_obs[xp] = 0u;
        }
      }
    }

    const double jac1 = jactemp + 1.0;
    const double inv_jac1 = 1.0 / jac1;
    ll += std::log(jac1);
    g_gam -= (sum_P_in * inv_osg_gamma) * inv_jac1;
    const double g_log_osg = -sum_c_task - jactemp * inv_jac1;
    g_bud += g_log_osg * (bud * inv_osg);

    if constexpr (SSOrder >= 1) g_xi += sum_c_task * d_h_dxi;
    if constexpr (SSOrder >= 2) g_tau += sum_c_task * d_h_dtau;

    if (stats != nullptr) {
      stats->B_t[tt] = d.sumpxs[tt] + inv_gamma * sum_P_in;
      if constexpr (IsEV1) {
        stats->log_A_t[tt] = (sum_emz > 0.0)
            ? (std::log(sum_emz) - inv_sigma * log_osg)
            : -std::numeric_limits<double>::infinity();
        stats->m_t[tt] = mt;
      }
    }
  }

  grad[idx_sig] = g_sig;
  grad[idx_gam] = g_gam;
  grad[idx_bud] = g_bud;
  if constexpr (SSOrder >= 1) grad[idx_xi] = g_xi;
  if constexpr (SSOrder >= 2) grad[idx_tau] = g_tau;

  if (!std::isfinite(ll)) return -std::numeric_limits<double>::infinity();
  for (int j = 0; j < p; ++j) {
    if (!std::isfinite(grad[j])) return -std::numeric_limits<double>::infinity();
  }
  return ll;
}

// Fast 1D log-likelihood up to an additive constant as a function of logE alone
template <bool IsEV1>
inline double eval_vd_1d_bud(double logE,
                             double inv_sigma,
                             RespData const& d,
                             VDBudStats const& st) noexcept {
  if (!std::isfinite(logE) || logE > 600.0) {
    return -std::numeric_limits<double>::infinity();
  }
  const double E = std::exp(logE);
  double val = 0.0;
  if constexpr (IsEV1) {
    for (int tt = 0; tt < d.n_task; ++tt) {
      const double osg = E - d.sumpxs[tt];
      if (!(osg > 0.0)) return -std::numeric_limits<double>::infinity();
      const double log_osg = std::log(osg);
      const double log_a = st.log_A_t[tt];
      if (log_a > -1e300) {
        const double expo = log_a + inv_sigma * log_osg;
        if (expo > 700.0) return -std::numeric_limits<double>::infinity();
        val -= std::exp(expo);
      }
      val += (static_cast<double>(st.m_t[tt]) * inv_sigma) * log_osg + std::log1p(st.B_t[tt] / osg);
    }
  } else {
    int xp = 0;
    for (int tt = 0; tt < d.n_task; ++tt) {
      const int na = d.nalts[tt];
      const double osg = E - d.sumpxs[tt];
      if (!(osg > 0.0)) return -std::numeric_limits<double>::infinity();
      const double shift = std::log(osg) * inv_sigma;
      for (int kk = 0; kk < na; ++kk, ++xp) {
        const unsigned char fl = st.active_obs[xp];
        if (fl == 2u) {
          const double z = st.u_obs[xp] - shift;
          val -= 0.5 * z * z;
        } else if (fl == 1u) {
          const double z = st.u_obs[xp] - shift;
          val += log_normcdf_fast(z);
        }
      }
      val += std::log1p(st.B_t[tt] / osg);
    }
  }
  return std::isfinite(val) ? val : -std::numeric_limits<double>::infinity();
}

// Block-2 exact 1D Metropolis step on log E_i | theta[0..p-2], MU, SIGMA, y_i.
// Uses cached VDBudStats (no dot_A recomputation) and clean hard rejection at
// log_min_bud = log(maxspent + min_osg). Returns true if log E_i moved.
template <bool IsEV1>
inline bool vd_budget_1d_step_one(double* th_cur,
                                  RespData const& d,
                                  VDBudStats const& st,
                                  MVNPriorCache const& prior,
                                  double tune_bud,
                                  double& stay_bud_n,
                                  FastRNG& rng,
                                  int p,
                                  int microsteps = 1) noexcept {
  const int pm1 = p - 1;
  const double* ucol = prior.Uinv.colptr(pm1);
  const double* mu_p = prior.mu.memptr();
  double c_base = 0.0;
  for (int j = 0; j < pm1; ++j) c_base += ucol[j] * (th_cur[j] - mu_p[j]);
  const double u_diag = ucol[pm1];
  const double mu_last = mu_p[pm1];
  const double sd_cond = prior.L(pm1, pm1);
  const double inv_sigma = std::exp(-th_cur[p - 3]);

  double logE_cur = th_cur[pm1];
  double f_cur = eval_vd_1d_bud<IsEV1>(logE_cur, inv_sigma, d, st);
  const double z_cur = c_base + u_diag * (logE_cur - mu_last);
  double lp_cur = -0.5 * z_cur * z_cur;
  const double step_bud = tune_bud * sd_cond;
  bool moved = false;

  for (int ms = 0; ms < microsteps; ++ms) {
    const double logE_prop = logE_cur + step_bud * rng.normal01();
    if (logE_prop > d.log_min_bud) {
      const double f_prop = eval_vd_1d_bud<IsEV1>(logE_prop, inv_sigma, d, st);
      const double z_prop = c_base + u_diag * (logE_prop - mu_last);
      const double lp_prop = -0.5 * z_prop * z_prop;
      const double la = (f_prop + lp_prop) - (f_cur + lp_cur);
      if (std::isfinite(la) && (la >= 0.0 || std::log(rng.uniform01()) < la)) {
        logE_cur = logE_prop;
        f_cur = f_prop;
        lp_cur = lp_prop;
        moved = true;
      } else {
        stay_bud_n += 1.0;
      }
    } else {
      stay_bud_n += 1.0;
    }
  }

  if (moved) th_cur[pm1] = logE_cur;
  return moved;
}

} // namespace ec_fast

#endif // ECHOICE2_MODELS_HPP
