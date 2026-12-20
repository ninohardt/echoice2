#ifndef ECHOICE2_FAST_H
#define ECHOICE2_FAST_H

#include "RcppArmadillo.h"
#include "myomp.h"
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
#include <algorithm>

namespace ec_fast {

static constexpr double LOG2PI = 1.83787706640934548356;       // log(2*pi)
static constexpr double INV_SQRT2 = 0.70710678118654752440;    // 1/sqrt(2)
static constexpr double HALF_LOG2PI = 0.91893853320467274178;  // 0.5*log(2*pi)

// ---------------------------------------------------------------------------
// Fast, thread-safe PRNG: SplitMix64 seeder + Xoshiro256++
// Seeded once on the main thread from R's RNG so set.seed() is reproducible
// and OpenMP parallel regions never touch R's non-thread-safe global RNG.
// Cache-line aligned (64B) so per-respondent / per-draw streams avoid false
// sharing and yield core-count-independent results.
// ---------------------------------------------------------------------------
struct alignas(64) FastRNG {
  uint64_t s[4];
  bool has_spare = false;
  double spare = 0.0;

  static inline uint64_t splitmix64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }

  explicit FastRNG(uint64_t seed = 0x123456789abcdef0ULL) noexcept {
    seed_from(seed);
  }

  inline void seed_from(uint64_t seed) noexcept {
    for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
    has_spare = false;
    spare = 0.0;
  }

  static inline uint64_t rotl(const uint64_t x, int k) noexcept {
    return (x << k) | (x >> (64 - k));
  }

  inline uint64_t next_u64() noexcept {
    const uint64_t result = rotl(s[0] + s[3], 23) + s[0];
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
  }

  // Strictly in (0, 1) so log(u) and log(-log(u)) are always finite.
  inline double uniform01() noexcept {
    return (static_cast<double>(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }

  inline double normal01() noexcept {
    if (has_spare) {
      has_spare = false;
      return spare;
    }
    const double u1 = uniform01();
    const double u2 = uniform01();
    const double r = std::sqrt(-2.0 * std::log(u1));
    const double theta = 6.28318530717958647692 * u2;
    spare = r * std::sin(theta);
    has_spare = true;
    return r * std::cos(theta);
  }

  inline arma::vec revd0_vec(int n, double scale) {
    arma::vec out(n);
    double* ptr = out.memptr();
    for (int i = 0; i < n; ++i) {
      ptr[i] = -scale * std::log(-std::log(uniform01()));
    }
    return out;
  }

  inline arma::vec randn_vec(int n) {
    arma::vec out(n);
    double* ptr = out.memptr();
    for (int i = 0; i < n; ++i) {
      ptr[i] = normal01();
    }
    return out;
  }

  inline int rmuno2(arma::vec const& probs) noexcept {
    const double u = uniform01();
    const int n = static_cast<int>(probs.n_elem);
    const double* p = probs.memptr();
    double cs = 0.0;
    for (int i = 0; i < n; ++i) {
      cs += p[i];
      if (u <= cs) return i;
    }
    return n;
  }
};

// Must be called on the main thread (outside OpenMP parallel regions).
// Creates one independent RNG stream per logical item (respondent n or draw ir)
// so parallel execution produces bitwise-identical results for any core count.
inline std::vector<FastRNG> make_indexed_rngs(int count) {
  const int nstreams = std::max(1, count);
  // Draw 64-bit master seed from R's RNG (respects set.seed()).
  const uint64_t hi = static_cast<uint64_t>(R::runif(0.0, 4294967296.0));
  const uint64_t lo = static_cast<uint64_t>(R::runif(0.0, 4294967296.0));
  uint64_t master = (hi << 32) ^ lo ^ 0xa0761d6478bd642fULL;
  std::vector<FastRNG> rngs;
  rngs.reserve(nstreams);
  for (int i = 0; i < nstreams; ++i) {
    rngs.emplace_back(FastRNG::splitmix64(master));
  }
  return rngs;
}

// ---------------------------------------------------------------------------
// Numerically stable scalar math helpers
// ---------------------------------------------------------------------------
inline double log_normpdf_std(double z) noexcept {
  return -HALF_LOG2PI - 0.5 * z * z;
}

inline double log_normcdf_fast(double z) noexcept {
  if (z >= -30.0) {
    return std::log(0.5 * std::erfc(-z * INV_SQRT2));
  }
  // Asymptotic Mills ratio expansion for deep left tail (accurate to ~1e-15).
  const double inv_z2 = 1.0 / (z * z);
  const double series = 1.0 - inv_z2 * (1.0 - 3.0 * inv_z2 * (1.0 - 5.0 * inv_z2));
  return -0.5 * z * z - HALF_LOG2PI - std::log(-z) + std::log(series);
}

// Exact P(tau_k = 1 | ll1, ll0, delta_k) without exp(ll) underflow.
inline double logistic_odds_prob(double ll1, double ll0, double delta_k) noexcept {
  if (delta_k <= 0.0) return 0.0;
  if (delta_k >= 1.0) return 1.0;
  const double log_odds = (ll1 - ll0) + std::log(delta_k / (1.0 - delta_k));
  if (log_odds >= 0.0) {
    const double e = std::exp(-log_odds);
    return 1.0 / (1.0 + e);
  } else {
    const double e = std::exp(log_odds);
    return e / (1.0 + e);
  }
}

// ---------------------------------------------------------------------------
// Precomputed Upper-Level MVN Prior Cache
// L is upper triangular with L' * L = SIGMA (as returned by arma::chol(SIGMA)).
// Let R = L^{-1} (upper triangular). Then SIGMA^{-1} = R * R', so for
// z = R' * (x - mu):
//   z' * z = (x - mu)' * R * R' * (x - mu) = (x - mu)' * SIGMA^{-1} * (x - mu)
// and z[i] = sum_{j=0..i} R(j, i) * (x[j] - mu[j]), reading column i of R
// contiguously!
// Proposal: dx = tune * L' * eta => dx[i] = tune * sum_{j=0..i} L(j, i) * eta[j],
// reading column i of L contiguously, with Cov(L' * eta) = L' * L = SIGMA.
// ---------------------------------------------------------------------------
struct MVNPriorCache {
  int p = 0;
  arma::vec mu;
  arma::mat L;     // upper triangular, L' * L = SIGMA
  arma::mat Uinv;  // upper triangular, L^{-1}
  double logdet_const = 0.0;

  void update(arma::vec const& mu_in, arma::mat const& L_in) {
    p = static_cast<int>(mu_in.n_elem);
    mu = mu_in;
    L = L_in;
    Uinv = arma::inv(arma::trimatu(L));
    double ld = 0.0;
    for (int i = 0; i < p; ++i) {
      ld += std::log(Uinv(i, i));
    }
    logdet_const = -0.5 * static_cast<double>(p) * LOG2PI + ld;
  }

  inline double log_density(double const* x, double* dx_buf) const noexcept {
    const double* m = mu.memptr();
    for (int j = 0; j < p; ++j) {
      dx_buf[j] = x[j] - m[j];
    }
    double quad = 0.0;
    for (int i = 0; i < p; ++i) {
      const double* col = Uinv.colptr(i);
      double zi = 0.0;
      for (int j = 0; j <= i; ++j) {
        zi += col[j] * dx_buf[j];
      }
      quad += zi * zi;
    }
    return logdet_const - 0.5 * quad;
  }

  inline void propose(double const* theta_cur, double tune,
                      double* theta_cand, double* eta_buf,
                      FastRNG& rng) const noexcept {
    for (int j = 0; j < p; ++j) {
      eta_buf[j] = rng.normal01();
    }
    for (int i = 0; i < p; ++i) {
      const double* col = L.colptr(i);
      double step = 0.0;
      for (int j = 0; j <= i; ++j) {
        step += col[j] * eta_buf[j];
      }
      theta_cand[i] = theta_cur[i] + tune * step;
    }
  }
};

// ---------------------------------------------------------------------------
// Pre-packed, cache-friendly per-respondent data container
// Eliminates per-iteration Armadillo submatrix heap copies, strided column-major
// row dots, repeated log(P), and dense AAf * taui checks.
// ---------------------------------------------------------------------------
struct RespData {
  int n_obs = 0;
  int n_task = 0;
  int p_beta = 0;
  int K = 0;

  std::vector<double> X;
  std::vector<double> P;
  std::vector<double> logP;
  std::vector<double> A_row;     // row-major [n_obs x p_beta]
  std::vector<int> nalts;        // [n_task]
  std::vector<int> task_start;   // [n_task + 1]
  std::vector<int> obs_task;     // [n_obs]
  std::vector<double> sumpxs;    // [n_task] (VD only)

  double maxspent = 0.0;
  double log_maxspent = -std::numeric_limits<double>::infinity();
  double maxpaid = 0.0;
  double log_maxpaid = -std::numeric_limits<double>::infinity();

  // Sparse CSR of AAf (active attribute levels k for each obs i)
  std::vector<int> obs_attr_off; // [n_obs + 1]
  std::vector<int> obs_attr_idx;

  // Sparse CSC of AAf (observations i carrying attribute level k)
  // For VD screening, only corner observations (X[i] <= 0) are stored here.
  // For DD screening, all observations are stored here.
  std::vector<int> attr_obs_off; // [K + 1]
  std::vector<int> attr_obs_idx;

  inline double dot_A(int obs_i, double const* beta) const noexcept {
    const double* row = A_row.data() + static_cast<size_t>(obs_i) * p_beta;
    double acc = 0.0;
    for (int j = 0; j < p_beta; ++j) {
      acc += row[j] * beta[j];
    }
    return acc;
  }

  inline bool is_screened(int obs_i, int const* taui) const noexcept {
    const int s = obs_attr_off[obs_i];
    const int e = obs_attr_off[obs_i + 1];
    for (int idx = s; idx < e; ++idx) {
      if (taui[obs_attr_idx[idx]] != 0) return true;
    }
    return false;
  }
};

struct RespDataset {
  std::vector<RespData> resp;
  int max_obs = 0;
  int max_task = 0;

  void build(arma::vec const& XX,
             arma::vec const& PP,
             arma::mat const& AA,
             arma::uvec const& nalts,
             arma::ivec const& ntasks,
             arma::ivec const& xfr,
             arma::ivec const& xto,
             arma::ivec const& lfr,
             arma::ivec const& lto,
             int N,
             arma::vec const* sumpxs_ptr = nullptr,
             arma::mat const* AAf_ptr = nullptr,
             bool csc_corners_only = false) {
    const int p_beta = static_cast<int>(AA.n_cols);
    const int K = (AAf_ptr != nullptr) ? static_cast<int>(AAf_ptr->n_cols) : 0;
    resp.assign(N, RespData{});
    max_obs = 0;
    max_task = 0;

    for (int n = 0; n < N; ++n) {
      RespData& d = resp[n];
      const int xf = xfr(n);
      const int xt = xto(n);
      const int lf = lfr(n);
      const int nt = ntasks(n);
      const int no = xt - xf + 1;

      d.n_obs = no;
      d.n_task = nt;
      d.p_beta = p_beta;
      d.K = K;
      if (no > max_obs) max_obs = no;
      if (nt > max_task) max_task = nt;

      d.X.resize(no);
      d.P.resize(no);
      d.logP.resize(no);
      d.A_row.resize(static_cast<size_t>(no) * p_beta);

      double mpaid = 0.0;
      for (int i = 0; i < no; ++i) {
        const double xi = XX(xf + i);
        const double pi = PP(xf + i);
        d.X[i] = xi;
        d.P[i] = pi;
        d.logP[i] = (pi > 0.0) ? std::log(pi) : -std::numeric_limits<double>::infinity();
        if (xi > 0.0 && pi > mpaid) mpaid = pi;
        double* dst = d.A_row.data() + static_cast<size_t>(i) * p_beta;
        for (int j = 0; j < p_beta; ++j) {
          dst[j] = AA(xf + i, j);
        }
      }
      d.maxpaid = mpaid;
      d.log_maxpaid = (mpaid > 0.0) ? std::log(mpaid) : -std::numeric_limits<double>::infinity();

      d.nalts.resize(nt);
      d.task_start.resize(nt + 1);
      d.obs_task.resize(no);
      int pos = 0;
      for (int tt = 0; tt < nt; ++tt) {
        const int na = static_cast<int>(nalts(lf + tt));
        d.nalts[tt] = na;
        d.task_start[tt] = pos;
        for (int kk = 0; kk < na; ++kk) {
          d.obs_task[pos + kk] = tt;
        }
        pos += na;
      }
      d.task_start[nt] = pos;

      if (sumpxs_ptr != nullptr) {
        d.sumpxs.resize(nt);
        double msp = 0.0;
        for (int tt = 0; tt < nt; ++tt) {
          const double sp = (*sumpxs_ptr)(lf + tt);
          d.sumpxs[tt] = sp;
          if (sp > msp) msp = sp;
        }
        d.maxspent = msp;
        d.log_maxspent = (msp > 0.0) ? std::log(msp) : -std::numeric_limits<double>::infinity();
      }

      if (AAf_ptr != nullptr) {
        // Build CSR (obs -> active k)
        d.obs_attr_off.resize(no + 1);
        d.obs_attr_idx.clear();
        std::vector<int> col_counts(K, 0);
        for (int i = 0; i < no; ++i) {
          d.obs_attr_off[i] = static_cast<int>(d.obs_attr_idx.size());
          const bool include_csc = (!csc_corners_only) || (d.X[i] <= 0.0);
          for (int k = 0; k < K; ++k) {
            if ((*AAf_ptr)(xf + i, k) > 0.01) {
              d.obs_attr_idx.push_back(k);
              if (include_csc) col_counts[k]++;
            }
          }
        }
        d.obs_attr_off[no] = static_cast<int>(d.obs_attr_idx.size());

        // Build CSC (k -> obs)
        d.attr_obs_off.resize(K + 1);
        int tot = 0;
        for (int k = 0; k < K; ++k) {
          d.attr_obs_off[k] = tot;
          tot += col_counts[k];
        }
        d.attr_obs_off[K] = tot;
        d.attr_obs_idx.resize(tot);
        std::vector<int> cur = d.attr_obs_off;
        for (int i = 0; i < no; ++i) {
          if (csc_corners_only && d.X[i] > 0.0) continue;
          const int s = d.obs_attr_off[i];
          const int e = d.obs_attr_off[i + 1];
          for (int idx = s; idx < e; ++idx) {
            const int k = d.obs_attr_idx[idx];
            d.attr_obs_idx[cur[k]++] = i;
          }
        }
      }
    }
  }
};

// ---------------------------------------------------------------------------
// Fast Likelihood Kernels (zero heap allocations, hoisted loop invariants)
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
  const double sigma = std::exp(log_sigma);
  const double inv_sigma = 1.0 / sigma;
  const double gamma = std::exp(log_gamma);
  const double inv_gamma = 1.0 / gamma;
  const double bud = std::exp(theta[p - 1]);
  const double log_gamma_minus_log_sigma = log_gamma - log_sigma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg = 1.0 / osg;
    const double log_osg = std::log(osg);
    const double inv_osg_gamma = inv_osg * inv_gamma;
    double jactemp = 0.0;

    for (int kk = 0; kk < na; ++kk, ++xp) {
      const double x = d.X[xp];
      const double ab = d.dot_A(xp, beta);
      if (x > 0.0) {
        const double gx1 = gamma * x + 1.0;
        const double lngx1 = std::log(gx1);
        const double gt = -ab + d.logP[xp] + lngx1 - log_osg;
        const double z = gt * inv_sigma;
        ll += -std::exp(-z) - z + log_gamma_minus_log_sigma - lngx1;
        jactemp += gx1 * d.P[xp] * inv_osg_gamma;
      } else {
        const double gt = -ab + d.logP[xp] - log_osg;
        ll += -std::exp(-gt * inv_sigma);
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
  const double sigma = std::exp(log_sigma);
  const double inv_sigma = 1.0 / sigma;
  const double gamma = std::exp(log_gamma);
  const double inv_gamma = 1.0 / gamma;
  const double bud = std::exp(theta[p - 1]);
  const double inside_const = -HALF_LOG2PI - log_sigma + log_gamma;

  double ll = 0.0;
  int xp = 0;
  for (int tt = 0; tt < d.n_task; ++tt) {
    const int na = d.nalts[tt];
    const double osg = bud - d.sumpxs[tt];
    const double inv_osg = 1.0 / osg;
    const double log_osg = std::log(osg);
    const double inv_osg_gamma = inv_osg * inv_gamma;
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

// 12. Volumetric Demand Set-Size Quadratic (EV1) -- fixes nalt^2 XOR bug -> na*na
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
// Fast zero-copy conjugate Normal-Inverse-Wishart upper-level update for
// intercept-only hierarchy (Z = ones(N, 1)).
// Eliminates per-iteration trans(theta_temp), join_cols, N x p temporary
// matrices, and two redundant Cholesky/inversion steps in ULwishart.
// Exact posterior:
//   SIGMA ~ IW(nu + N, V + S)
//   mu | SIGMA ~ N(mu_tilde, SIGMA / (N + a0))
// ---------------------------------------------------------------------------
struct ULWork {
  arma::vec theta_bar;
  arma::vec mu_bar;
  arma::vec mu_tilde;
  arma::vec diff;
  arma::vec z_draw;
  arma::mat D;
  arma::mat VS;
  arma::mat U_VS;
  arma::mat T;
  arma::mat M;

  void init(int p, int N, arma::mat const& Bbar) {
    theta_bar.set_size(p);
    mu_bar = arma::vectorise(Bbar);
    mu_tilde.set_size(p);
    diff.set_size(p);
    z_draw.set_size(p);
    D.set_size(p, N);
    VS.set_size(p, p);
    U_VS.set_size(p, p);
    T.zeros(p, p);
    M.set_size(p, p);
  }
};

inline void ULreg_intercept_fast(arma::mat const& theta_temp, // p x N
                                 double a0,
                                 double nu,
                                 arma::mat const& V,
                                 arma::mat& MU,    // 1 x p
                                 arma::mat& SIGMA, // p x p
                                 arma::mat& L,     // p x p upper chol(SIGMA)
                                 ULWork& w) {
  const int p = static_cast<int>(theta_temp.n_rows);
  const int N = static_cast<int>(theta_temp.n_cols);
  const double inv_N = 1.0 / static_cast<double>(N);
  const double N_plus_a0 = static_cast<double>(N) + a0;
  const double inv_N_plus_a0 = 1.0 / N_plus_a0;

  // 1. Column mean theta_bar (p)
  double* tb = w.theta_bar.memptr();
  std::fill(tb, tb + p, 0.0);
  for (int n = 0; n < N; ++n) {
    const double* col = theta_temp.colptr(n);
    for (int i = 0; i < p; ++i) tb[i] += col[i];
  }
  for (int i = 0; i < p; ++i) tb[i] *= inv_N;

  // 2. Centered D = theta_temp - theta_bar * 1'
  for (int n = 0; n < N; ++n) {
    const double* src = theta_temp.colptr(n);
    double* dst = w.D.colptr(n);
    for (int i = 0; i < p; ++i) dst[i] = src[i] - tb[i];
  }

  // 3. Posterior mean mu_tilde and scale VS = V + D*D' + (N*a0/(N+a0)) * diff*diff'
  const double* mb = w.mu_bar.memptr();
  double* mt = w.mu_tilde.memptr();
  double* df = w.diff.memptr();
  for (int i = 0; i < p; ++i) {
    mt[i] = (static_cast<double>(N) * tb[i] + a0 * mb[i]) * inv_N_plus_a0;
    df[i] = tb[i] - mb[i];
  }
  const double shrink_w = static_cast<double>(N) * a0 * inv_N_plus_a0;
  w.VS = V + w.D * w.D.t() + shrink_w * (w.diff * w.diff.t());

  // 4. Upper Cholesky of V + S: U_VS' * U_VS = V + S
  if (!arma::chol(w.U_VS, w.VS)) {
    Rcpp::stop("Cholesky decomposition failed for (V + S) in upper-level update");
  }

  // 5. Bartlett lower triangular T: T * T' ~ Wishart(nu + N, I)
  const double df_w = nu + static_cast<double>(N);
  for (int j = 0; j < p; ++j) {
    double* col = w.T.colptr(j);
    for (int i = 0; i < j; ++i) col[i] = 0.0;
    col[j] = std::sqrt(R::rchisq(df_w - static_cast<double>(j)));
    for (int i = j + 1; i < p; ++i) col[i] = R::rnorm(0.0, 1.0);
  }

  // 6. M = T^{-1} * U_VS => SIGMA = M' * M ~ IW(nu + N, V + S)
  if (!arma::solve(w.M, arma::trimatl(w.T), w.U_VS)) {
    Rcpp::stop("Triangular solve failed in upper-level Inverse-Wishart draw");
  }
  SIGMA = w.M.t() * w.M;

  // 7. Upper Cholesky L of SIGMA: L' * L = SIGMA
  if (!arma::chol(L, SIGMA)) {
    Rcpp::stop("Cholesky decomposition failed for SIGMA in upper-level update");
  }

  // 8. Draw MU ~ N(mu_tilde, SIGMA / (N + a0)) via L' * z
  const double scale_mu = std::sqrt(inv_N_plus_a0);
  double* zd = w.z_draw.memptr();
  for (int j = 0; j < p; ++j) zd[j] = R::rnorm(0.0, 1.0);
  for (int i = 0; i < p; ++i) {
    const double* col = L.colptr(i);
    double s = 0.0;
    for (int j = 0; j <= i; ++j) s += col[j] * zd[j];
    MU(0, i) = mt[i] + scale_mu * s;
  }
}

// ---------------------------------------------------------------------------
// Generic zero-allocation OpenMP RWMH step for individual-level theta_i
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
  const int nthreads = std::max(1, cores);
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
        if (theta_cand[p - 1] <= ds.resp[n].log_maxspent) {
          stay(n) += 1.0;
          continue;
        }
      }

      const double ll_new = eval_ll(n, theta_cand, ds.resp[n]);
      const double lp_new = prior.log_density(theta_cand, work);
      const double ldiff = ll_new + lp_new - ll_olds(n) - lp_old;

      if (ldiff >= 0.0 || ldiff > std::log(rng.uniform01())) {
        std::copy(theta_cand, theta_cand + p, th);
        ll_olds(n) = ll_new;
        lp_olds(n) = lp_new;
      } else {
        stay(n) += 1.0;
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Generic OpenMP MH step for price-screening threshold tau_pr_i
// ---------------------------------------------------------------------------
template <typename LLFunc>
void taupr_step_fast(arma::vec& ll_olds,
                     arma::vec& tau_prs,
                     double pr_mean,
                     double pr_sd,
                     arma::vec& stay,
                     arma::vec const& pricetune,
                     RespDataset const& ds,
                     std::vector<FastRNG>& rngs,
                     int N, int cores,
                     LLFunc&& eval_ll) {
  const int nthreads = std::max(1, cores);
  const double inv_sd = 1.0 / pr_sd;
#pragma omp parallel num_threads(nthreads)
  {
#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      FastRNG& rng = rngs[n];
      const double cur = tau_prs(n);
      const double cand = cur + pricetune(n) * rng.normal01();
      if (cand > ds.resp[n].log_maxpaid) {
        const double ll_new = eval_ll(n, cand, ds.resp[n]);
        const double z_cand = (cand - pr_mean) * inv_sd;
        const double z_cur = (cur - pr_mean) * inv_sd;
        const double ldiff = ll_new - ll_olds(n) - 0.5 * (z_cand * z_cand - z_cur * z_cur);
        if (ldiff >= 0.0 || ldiff > std::log(rng.uniform01())) {
          tau_prs(n) = cand;
          ll_olds(n) = ll_new;
        } else {
          stay(n) += 1.0;
        }
      } else {
        stay(n) += 1.0;
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Incremental O(1)-update Gibbs sweep for Volumetric Screening tau_i
// Precomputes corner log-likelihoods once per respondent, then sweeps K
// attributes touching only corner observations carrying attribute k.
// ---------------------------------------------------------------------------
template <bool IsEV1, bool HasPrice>
void draw_vd_tau_fast(arma::vec& ll_olds,
                      arma::imat& tauis,
                      arma::mat const& theta_temp,
                      arma::vec const* tau_prs,
                      arma::imat const& tauconst,
                      arma::vec const& delta,
                      RespDataset const& ds,
                      std::vector<FastRNG>& rngs,
                      int p, int N, int cores) {
  const int K = static_cast<int>(tauconst.n_rows);
  const int nthreads = std::max(1, cores);

#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> corner_ll(ds.max_obs);
    std::vector<int> screen_cnt(ds.max_obs);

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      FastRNG& rng = rngs[n];
      RespData const& d = ds.resp[n];
      double const* th = theta_temp.colptr(n);
      const double* beta = th;
      const double log_sigma = th[p - 3];
      const double log_gamma = th[p - 2];
      const double inv_sigma = 1.0 / std::exp(log_sigma);
      const double gamma = std::exp(log_gamma);
      const double bud = std::exp(th[p - 1]);
      const double max_p = HasPrice ? std::exp((*tau_prs)(n)) : std::numeric_limits<double>::infinity();
      const double inside_const = IsEV1 ? (log_gamma - log_sigma) : (-HALF_LOG2PI - log_sigma + log_gamma);
      int* taui = tauis.colptr(n);
      int const* tconst = tauconst.colptr(n);

      // Step 1: Accumulate inside-good base_ll directly (avoiding subtraction
      // cancellation) and precompute corner_ll / screen_cnt for corner obs.
      double base_ll = 0.0;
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
            if constexpr (IsEV1) {
              base_ll += -std::exp(-z) - z + inside_const - lngx1;
            } else {
              base_ll += inside_const - 0.5 * z * z - lngx1;
            }
            jactemp += gx1 * d.P[xp] * inv_osg_gamma;
          } else {
            if (!HasPrice || d.P[xp] <= max_p) {
              const double ab = d.dot_A(xp, beta);
              const double z = (-ab + d.logP[xp] - log_osg) * inv_sigma;
              corner_ll[xp] = IsEV1 ? -std::exp(-z) : log_normcdf_fast(z);
            } else {
              corner_ll[xp] = 0.0;
            }
            int cnt = 0;
            const int s = d.obs_attr_off[xp];
            const int e = d.obs_attr_off[xp + 1];
            for (int idx = s; idx < e; ++idx) {
              cnt += (taui[d.obs_attr_idx[idx]] != 0);
            }
            screen_cnt[xp] = cnt;
          }
        }
        base_ll += std::log(jactemp + 1.0);
      }

      // Step 2: Sweep k = 0..K-1 using CSC (corner obs carrying attribute k)
      for (int kk = 0; kk < K; ++kk) {
        if (tconst[kk] != 1) continue;
        const int s = d.attr_obs_off[kk];
        const int e = d.attr_obs_off[kk + 1];
        const int old_val = taui[kk];

        double ll1_minus_ll0 = 0.0;
        if (old_val == 1) {
          // Turning 1 -> 0 adds corner_ll[obs] wherever screen_cnt == 1
          double delta_unscreen = 0.0;
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 1) delta_unscreen += corner_ll[obs];
          }
          ll1_minus_ll0 = -delta_unscreen;
        } else {
          // Turning 0 -> 1 removes corner_ll[obs] wherever screen_cnt == 0
          double delta_screen = 0.0;
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 0) delta_screen += corner_ll[obs];
          }
          ll1_minus_ll0 = -delta_screen;
        }

        const double probsc = logistic_odds_prob(ll1_minus_ll0, 0.0, delta(kk));
        const int new_val = (rng.uniform01() < probsc) ? 1 : 0;

        if (new_val != old_val) {
          taui[kk] = new_val;
          if (new_val == 1) {
            for (int idx = s; idx < e; ++idx) {
              screen_cnt[d.attr_obs_idx[idx]] += 1;
            }
          } else {
            for (int idx = s; idx < e; ++idx) {
              screen_cnt[d.attr_obs_idx[idx]] -= 1;
            }
          }
        }
      }

      // Recompute exact corner sum to prevent any floating-point drift
      double exact_corner = 0.0;
      for (int i = 0; i < d.n_obs; ++i) {
        if (d.X[i] <= 0.0 && screen_cnt[i] == 0) exact_corner += corner_ll[i];
      }
      ll_olds(n) = base_ll + exact_corner;
    }
  }
}

// ---------------------------------------------------------------------------
// Incremental O(1)-update Gibbs sweep for Discrete Choice Screening tau_i
// ---------------------------------------------------------------------------
template <bool HasPrice>
void draw_dd_tau_fast(arma::vec& ll_olds,
                      arma::imat& tauis,
                      arma::mat const& theta_temp,
                      arma::vec const* tau_prs,
                      arma::imat const& tauconst,
                      arma::vec const& delta,
                      RespDataset const& ds,
                      std::vector<FastRNG>& rngs,
                      int p, int N, int cores) {
  const int K = static_cast<int>(tauconst.n_rows);
  const int nthreads = std::max(1, cores);

#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> exp_ab(ds.max_obs);
    std::vector<int> screen_cnt(ds.max_obs);
    std::vector<double> task_denom(ds.max_task);
    std::vector<double> delta_denom(ds.max_task, 0.0);
    std::vector<int> touched_tasks;
    touched_tasks.reserve(ds.max_task);
    std::vector<int> task_mark(ds.max_task, 0);
    int mark_epoch = 0;

#pragma omp for schedule(static)
    for (int n = 0; n < N; ++n) {
      FastRNG& rng = rngs[n];
      RespData const& d = ds.resp[n];
      double const* th = theta_temp.colptr(n);
      const double* beta = th;
      const double beta_p = std::exp(th[p - 1]);
      const double max_p = HasPrice ? std::exp((*tau_prs)(n)) : std::numeric_limits<double>::infinity();
      int* taui = tauis.colptr(n);
      int const* tconst = tauconst.colptr(n);

      // Step 1: Precompute exp(ab), screen_cnt, aby_sum, and task_denom
      double aby_sum = 0.0;
      int xp = 0;
      for (int tt = 0; tt < d.n_task; ++tt) {
        const int na = d.nalts[tt];
        double denom = 1.0;
        for (int kk = 0; kk < na; ++kk, ++xp) {
          const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
          if (d.X[xp] > 0.0) aby_sum += ab;
          const double eab = (!HasPrice || d.P[xp] <= max_p) ? std::exp(ab) : 0.0;
          exp_ab[xp] = eab;

          int cnt = 0;
          const int s = d.obs_attr_off[xp];
          const int e = d.obs_attr_off[xp + 1];
          for (int idx = s; idx < e; ++idx) {
            cnt += (taui[d.obs_attr_idx[idx]] != 0);
          }
          screen_cnt[xp] = cnt;
          if (cnt == 0) denom += eab;
        }
        task_denom[tt] = denom;
      }

      // Step 2: Sweep k = 0..K-1 touching only tasks with attribute k
      for (int kk = 0; kk < K; ++kk) {
        if (tconst[kk] != 1) continue;
        const int s = d.attr_obs_off[kk];
        const int e = d.attr_obs_off[kk + 1];
        const int old_val = taui[kk];

        ++mark_epoch;
        if (mark_epoch == 0) {
          std::fill(task_mark.begin(), task_mark.end(), 0);
          mark_epoch = 1;
        }
        touched_tasks.clear();

        if (old_val == 1) {
          // Turning 1 -> 0 adds exp_ab[obs] where screen_cnt == 1
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 1 && exp_ab[obs] > 0.0) {
              const int tt = d.obs_task[obs];
              if (task_mark[tt] != mark_epoch) {
                task_mark[tt] = mark_epoch;
                delta_denom[tt] = 0.0;
                touched_tasks.push_back(tt);
              }
              delta_denom[tt] += exp_ab[obs];
            }
          }
          // ll1 - ll0 = sum_{tt} (log(denom_0) - log(denom_1))
          double ll1_minus_ll0 = 0.0;
          for (int tt : touched_tasks) {
            ll1_minus_ll0 += std::log(task_denom[tt] + delta_denom[tt]) - std::log(task_denom[tt]);
          }
          const double probsc = logistic_odds_prob(ll1_minus_ll0, 0.0, delta(kk));
          const int new_val = (rng.uniform01() < probsc) ? 1 : 0;
          if (new_val == 0) {
            taui[kk] = 0;
            for (int idx = s; idx < e; ++idx) {
              screen_cnt[d.attr_obs_idx[idx]] -= 1;
            }
            for (int tt : touched_tasks) {
              task_denom[tt] += delta_denom[tt];
            }
          }
        } else {
          // Turning 0 -> 1 subtracts exp_ab[obs] where screen_cnt == 0
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 0 && exp_ab[obs] > 0.0) {
              const int tt = d.obs_task[obs];
              if (task_mark[tt] != mark_epoch) {
                task_mark[tt] = mark_epoch;
                delta_denom[tt] = 0.0;
                touched_tasks.push_back(tt);
              }
              delta_denom[tt] += exp_ab[obs];
            }
          }
          // ll1 - ll0 = sum_{tt} (log(denom_0) - log(denom_1))
          double ll1_minus_ll0 = 0.0;
          for (int tt : touched_tasks) {
            const double d1 = std::max(1.0, task_denom[tt] - delta_denom[tt]);
            ll1_minus_ll0 += std::log(task_denom[tt]) - std::log(d1);
          }
          const double probsc = logistic_odds_prob(ll1_minus_ll0, 0.0, delta(kk));
          const int new_val = (rng.uniform01() < probsc) ? 1 : 0;
          if (new_val == 1) {
            taui[kk] = 1;
            for (int idx = s; idx < e; ++idx) {
              screen_cnt[d.attr_obs_idx[idx]] += 1;
            }
            for (int tt : touched_tasks) {
              task_denom[tt] = std::max(1.0, task_denom[tt] - delta_denom[tt]);
            }
          }
        }
      }

      // Recompute exact ll_olds(n) from exact task_denom sums (zero FP drift)
      double ll_exact = aby_sum;
      int ox = 0;
      for (int tt = 0; tt < d.n_task; ++tt) {
        const int na = d.nalts[tt];
        double denom = 1.0;
        for (int kk = 0; kk < na; ++kk, ++ox) {
          if (screen_cnt[ox] == 0) denom += exp_ab[ox];
        }
        ll_exact -= std::log(denom);
      }
      ll_olds(n) = ll_exact;
    }
  }
}

} // namespace ec_fast

#endif // ECHOICE2_FAST_H
