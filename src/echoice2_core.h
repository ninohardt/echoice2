#ifndef ECHOICE2_CORE_HPP
#define ECHOICE2_CORE_HPP

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ec_fast {

constexpr double LOG2PI      = 1.83787706640934548356;
constexpr double HALF_LOG2PI = 0.91893853320467274178;
constexpr double INV_SQRT2   = 0.70710678118654752440;

// ---------------------------------------------------------------------------
// Thread-safe, zero-contention Xoshiro256++ PRNG (one stream per respondent
// or per draw, seeded deterministically from R's RNG so results are bitwise
// identical across OpenMP thread counts).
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

  static inline uint64_t rotl(uint64_t x, int k) noexcept {
    return (x << k) | (x >> (64 - k));
  }

  explicit FastRNG(uint64_t seed = 1ULL) noexcept {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) s[i] = splitmix64(x);
    has_spare = false;
    spare = 0.0;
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

  // Uniform in (0, 1) strictly bounded away from 0 and 1
  inline double uniform01() noexcept {
    return (static_cast<double>(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }

  // Standard Normal via Box-Muller with cached spare
  inline double normal01() noexcept {
    if (has_spare) {
      has_spare = false;
      return spare;
    }
    double u1 = uniform01();
    double u2 = uniform01();
    double r = std::sqrt(-2.0 * std::log(u1));
    double theta = 6.28318530717958647692 * u2;
    spare = r * std::sin(theta);
    has_spare = true;
    return r * std::cos(theta);
  }

  // Standard Gumbel / EV1(0, 1): -log(-log(U))
  inline double ev1() noexcept {
    return -std::log(-std::log(uniform01()));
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

inline std::vector<FastRNG> make_indexed_rngs(int nstreams) {
  nstreams = std::max(1, nstreams);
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
  const double inv_z2 = 1.0 / (z * z);
  const double series = 1.0 - inv_z2 * (1.0 - 3.0 * inv_z2 * (1.0 - 5.0 * inv_z2));
  return -0.5 * z * z - HALF_LOG2PI - std::log(-z) + std::log(series);
}

// Computes log Phi(z) and inverse Mills ratio phi(z) / Phi(z) stably for all z.
inline void log_normcdf_and_mills(double z, double& log_cdf, double& inv_mills) noexcept {
  if (z >= -25.0) {
    const double cdf = 0.5 * std::erfc(-z * INV_SQRT2);
    log_cdf = std::log(cdf);
    const double log_ratio = -0.5 * z * z - HALF_LOG2PI - log_cdf;
    inv_mills = (log_ratio > -745.0) ? std::exp(log_ratio) : 0.0;
  } else {
    const double inv_z2 = 1.0 / (z * z);
    const double series = 1.0 - inv_z2 * (1.0 - 3.0 * inv_z2 * (1.0 - 5.0 * inv_z2 * (1.0 - 7.0 * inv_z2)));
    log_cdf = -0.5 * z * z - HALF_LOG2PI - std::log(-z) + std::log(series);
    inv_mills = (-z) / series;
  }
}

inline double softplus_safe(double x) noexcept {
  return (x > 0.0) ? (x + std::log1p(std::exp(-x))) : std::log1p(std::exp(x));
}

inline double sigmoid_safe(double x) noexcept {
  if (x >= 0.0) {
    const double e = std::exp(-x);
    return 1.0 / (1.0 + e);
  } else {
    const double e = std::exp(x);
    return e / (1.0 + e);
  }
}

// Exact P(tau_k = 1 | ll1, ll0, delta_k) without exp(ll) underflow.
inline double logistic_odds_prob(double ll1, double ll0, double delta_k) noexcept {
  if (delta_k <= 0.0) return 0.0;
  if (delta_k >= 1.0) return 1.0;
  const double log_odds = (ll1 - ll0) + std::log(delta_k / (1.0 - delta_k));
  return sigmoid_safe(log_odds);
}

// ---------------------------------------------------------------------------
// Precomputed Upper-Level MVN Prior Cache
// L is upper triangular with L' * L = SIGMA (as returned by arma::chol(SIGMA)).
// Uinv = L^{-1} (upper triangular) => SIGMA^{-1} = Uinv * Uinv'.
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
    for (int j = 0; j < p; ++j) dx_buf[j] = x[j] - m[j];
    double quad = 0.0;
    for (int i = 0; i < p; ++i) {
      const double* col = Uinv.colptr(i);
      double zi = 0.0;
      for (int j = 0; j <= i; ++j) zi += col[j] * dx_buf[j];
      quad += zi * zi;
    }
    return logdet_const - 0.5 * quad;
  }

  // Evaluates log p(theta | mu, SIGMA) and ADDS grad_theta log p to grad_theta[0..p-1].
  inline double log_density_and_add_grad(double const* theta,
                                         double* grad_theta,
                                         double* dx_buf,
                                         double* z_buf) const noexcept {
    const double* m = mu.memptr();
    for (int j = 0; j < p; ++j) dx_buf[j] = theta[j] - m[j];
    double quad = 0.0;
    for (int i = 0; i < p; ++i) {
      const double* col = Uinv.colptr(i);
      double zi = 0.0;
      for (int j = 0; j <= i; ++j) zi += col[j] * dx_buf[j];
      z_buf[i] = zi;
      quad += zi * zi;
    }
    for (int i = 0; i < p; ++i) {
      const double* col = Uinv.colptr(i);
      const double zi = z_buf[i];
      for (int j = 0; j <= i; ++j) grad_theta[j] -= col[j] * zi;
    }
    return logdet_const - 0.5 * quad;
  }

  // RWMH proposal: theta_cand = theta_cur + tune * L' * eta
  inline void propose(double const* theta_cur, double tune,
                      double* theta_cand, double* eta_buf,
                      FastRNG& rng) const noexcept {
    for (int j = 0; j < p; ++j) eta_buf[j] = rng.normal01();
    for (int i = 0; i < p; ++i) {
      const double* col = L.colptr(i);
      double step = 0.0;
      for (int j = 0; j <= i; ++j) step += col[j] * eta_buf[j];
      theta_cand[i] = theta_cur[i] + tune * step;
    }
  }

  // Preconditioning helpers for top-left dim x dim block (dim = p for DD, dim = p-1 for VD Block 1):
  //   g_xi = L_{00} * g_th     (contiguous column reads)
  //   dth  = L_{00}' * dxi     (contiguous column reads)
  inline void apply_L_block(int dim, double const* g_th, double* g_xi) const noexcept {
    std::fill(g_xi, g_xi + dim, 0.0);
    for (int i = 0; i < dim; ++i) {
      const double* col = L.colptr(i);
      const double gi = g_th[i];
      for (int j = 0; j <= i; ++j) g_xi[j] += col[j] * gi;
    }
  }

  inline void apply_Lt_block(int dim, double const* dxi, double* dth) const noexcept {
    for (int i = 0; i < dim; ++i) {
      const double* col = L.colptr(i);
      double s = 0.0;
      for (int j = 0; j <= i; ++j) s += col[j] * dxi[j];
      dth[i] = s;
    }
  }
};

// ---------------------------------------------------------------------------
// Pre-packed, cache-friendly per-respondent data container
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
  double min_osg = 0.0;          // effective per-respondent outside-good floor
  double log_min_bud = -std::numeric_limits<double>::infinity(); // log(maxspent + min_osg)
  double maxpaid = 0.0;
  double log_maxpaid = -std::numeric_limits<double>::infinity();

  // Sparse CSR of AAf (active attribute levels k for each obs i)
  std::vector<int> obs_attr_off; // [n_obs + 1]
  std::vector<int> obs_attr_idx;

  // Sparse CSC of AAf (observations i carrying attribute level k)
  std::vector<int> attr_obs_off; // [K + 1]
  std::vector<int> attr_obs_idx;

  inline double dot_A(int obs_i, double const* beta) const noexcept {
    const double* row = A_row.data() + static_cast<size_t>(obs_i) * p_beta;
    double acc = 0.0;
    for (int j = 0; j < p_beta; ++j) acc += row[j] * beta[j];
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

  // min_osg_arg < 0.0  => auto scale-invariant floor: 0.001 * maxspent (0 when maxspent == 0)
  // min_osg_arg >= 0.0 => explicit absolute floor in currency units (0 => exact E > maxspent)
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
             bool csc_corners_only = false,
             double min_osg_arg = 0.0) {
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
        for (int j = 0; j < p_beta; ++j) dst[j] = AA(xf + i, j);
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
        for (int kk = 0; kk < na; ++kk) d.obs_task[pos + kk] = tt;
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
        d.min_osg = (min_osg_arg < 0.0) ? ((msp > 0.0) ? (1e-3 * msp) : 0.0) : min_osg_arg;
        const double min_bud = msp + d.min_osg;
        d.log_min_bud = (min_bud > 0.0) ? std::log(min_bud) : -std::numeric_limits<double>::infinity();
      }

      if (AAf_ptr != nullptr) {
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
// Zero-allocation conjugate Normal-Inverse-Wishart upper-level update
// (intercept-only hierarchy Z = ones(N, 1))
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

inline void ULreg_intercept_fast(arma::mat const& theta_temp,
                                 double a0,
                                 double nu,
                                 arma::mat const& V,
                                 arma::mat& MU,
                                 arma::mat& SIGMA,
                                 arma::mat& L,
                                 ULWork& w) {
  const int p = static_cast<int>(theta_temp.n_rows);
  const int N = static_cast<int>(theta_temp.n_cols);
  const double inv_N = 1.0 / static_cast<double>(N);
  const double N_plus_a0 = static_cast<double>(N) + a0;
  const double inv_N_plus_a0 = 1.0 / N_plus_a0;

  double* tb = w.theta_bar.memptr();
  std::fill(tb, tb + p, 0.0);
  for (int n = 0; n < N; ++n) {
    const double* col = theta_temp.colptr(n);
    for (int i = 0; i < p; ++i) tb[i] += col[i];
  }
  for (int i = 0; i < p; ++i) tb[i] *= inv_N;

  for (int n = 0; n < N; ++n) {
    const double* src = theta_temp.colptr(n);
    double* dst = w.D.colptr(n);
    for (int i = 0; i < p; ++i) dst[i] = src[i] - tb[i];
  }

  const double* mb = w.mu_bar.memptr();
  double* mt = w.mu_tilde.memptr();
  double* df = w.diff.memptr();
  for (int i = 0; i < p; ++i) {
    mt[i] = (static_cast<double>(N) * tb[i] + a0 * mb[i]) * inv_N_plus_a0;
    df[i] = tb[i] - mb[i];
  }
  const double shrink_w = static_cast<double>(N) * a0 * inv_N_plus_a0;
  w.VS = V + w.D * w.D.t() + shrink_w * (w.diff * w.diff.t());

  if (!arma::chol(w.U_VS, w.VS)) {
    Rcpp::stop("Cholesky decomposition failed for (V + S) in upper-level update");
  }

  const double df_w = nu + static_cast<double>(N);
  for (int j = 0; j < p; ++j) {
    double* col = w.T.colptr(j);
    for (int i = 0; i < j; ++i) col[i] = 0.0;
    col[j] = std::sqrt(R::rchisq(df_w - static_cast<double>(j)));
    for (int i = j + 1; i < p; ++i) col[i] = R::rnorm(0.0, 1.0);
  }

  if (!arma::solve(w.M, arma::trimatl(w.T), w.U_VS)) {
    Rcpp::stop("Triangular solve failed in upper-level Inverse-Wishart draw");
  }
  SIGMA = w.M.t() * w.M;

  if (!arma::chol(L, SIGMA)) {
    Rcpp::stop("Cholesky decomposition failed for SIGMA in upper-level update");
  }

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

// Conjugate Normal-Inverse-Gamma upper-level update for price-screening thresholds
inline void ULnormnorm_fast(double& prior_mean, double& prior_sd,
                            arma::vec const& xs,
                            double mu_0, double nu, double alph, double bet) noexcept {
  const double n = static_cast<double>(xs.n_elem);
  const double xbar = arma::mean(xs);
  const double ss = arma::accu(arma::square(xs - xbar));
  const double mu_n = (nu * mu_0 + n * xbar) / (nu + n);
  const double alph_n = alph + 0.5 * n;
  const double bet_n = bet + 0.5 * ss + 0.5 * ((n * nu) / (nu + n)) * (xbar - mu_0) * (xbar - mu_0);
  const double tau_draw = R::rgamma(alph_n, 1.0 / bet_n);
  prior_sd = std::sqrt(1.0 / tau_draw);
  prior_mean = mu_n + (prior_sd / std::sqrt(nu + n)) * R::rnorm(0.0, 1.0);
}

// Beta-Binomial upper-level update for conjunctive attribute screening probabilities
inline void drawdelta_fast(arma::vec& delta, arma::imat const& tauis,
                           int K, int N, double a0 = 1.0, double b0 = 1.0) noexcept {
  for (int kk = 0; kk < K; ++kk) {
    double tsum = 0.0;
    for (int n = 0; n < N; ++n) tsum += static_cast<double>(tauis(kk, n));
    delta(kk) = R::rbeta(tsum + a0, static_cast<double>(N) - tsum + b0);
  }
}

// Step-size tuner targeting rejection rate in [rr_low, rr_high]
inline void mh_tuner_band(arma::vec& tunes, arma::vec const& rrs,
                          double rr_low, double rr_high,
                          double h_min = 1e-4, double h_max = 10.0) noexcept {
  const arma::uword N = tunes.n_elem;
  for (arma::uword n = 0; n < N; ++n) {
    if (rrs(n) > rr_high) {
      tunes(n) = std::max(h_min, tunes(n) * 0.9);
    } else if (rrs(n) < rr_low) {
      tunes(n) = std::min(h_max, tunes(n) * 1.1);
    }
  }
}

// ---------------------------------------------------------------------------
// Incremental O(1)-per-attribute Volumetric Conjunctive Screening Gibbs Sweep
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
  [[maybe_unused]] const int nthreads = std::max(1, cores);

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

      for (int kk = 0; kk < K; ++kk) {
        if (tconst[kk] != 1) continue;
        const int s = d.attr_obs_off[kk];
        const int e = d.attr_obs_off[kk + 1];
        const int old_val = taui[kk];

        double ll1_minus_ll0 = 0.0;
        if (old_val == 1) {
          double delta_unscreen = 0.0;
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 1) delta_unscreen += corner_ll[obs];
          }
          ll1_minus_ll0 = -delta_unscreen;
        } else {
          double delta_screen = 0.0;
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 0) delta_screen -= corner_ll[obs];
          }
          ll1_minus_ll0 = delta_screen;
        }

        const double prob = logistic_odds_prob(ll1_minus_ll0, 0.0, delta(kk));
        const int new_val = (rng.uniform01() < prob) ? 1 : 0;
        if (new_val != old_val) {
          taui[kk] = new_val;
          const int inc = (new_val == 1) ? 1 : -1;
          for (int idx = s; idx < e; ++idx) {
            screen_cnt[d.attr_obs_idx[idx]] += inc;
          }
        }
      }

      double active_corner = 0.0;
      for (int i = 0; i < d.n_obs; ++i) {
        if (d.X[i] <= 0.0 && screen_cnt[i] == 0) active_corner += corner_ll[i];
      }
      ll_olds(n) = base_ll + active_corner;
    }
  }
}

// ---------------------------------------------------------------------------
// Incremental Discrete Demand Conjunctive Screening Gibbs Sweep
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
  [[maybe_unused]] const int nthreads = std::max(1, cores);

#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> exp_ab(ds.max_obs);
    std::vector<int> screen_cnt(ds.max_obs);
    std::vector<double> task_denom(ds.max_task);
    std::vector<double> task_delta(ds.max_task, 0.0);
    std::vector<unsigned char> task_flag(ds.max_task, 0u);
    std::vector<int> touched_tasks(ds.max_task);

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

      double sum_aby = 0.0;
      int xp = 0;
      for (int tt = 0; tt < d.n_task; ++tt) {
        const int na = d.nalts[tt];
        double denom = 1.0;
        for (int kk = 0; kk < na; ++kk, ++xp) {
          const double ab = d.dot_A(xp, beta) - beta_p * d.P[xp];
          const double ea = (!HasPrice || d.P[xp] <= max_p) ? std::exp(ab) : 0.0;
          exp_ab[xp] = ea;
          if (d.X[xp] > 0.0) sum_aby += ab;

          int cnt = 0;
          const int s = d.obs_attr_off[xp];
          const int e = d.obs_attr_off[xp + 1];
          for (int idx = s; idx < e; ++idx) {
            cnt += (taui[d.obs_attr_idx[idx]] != 0);
          }
          screen_cnt[xp] = cnt;
          if (cnt == 0) denom += ea;
        }
        task_denom[tt] = denom;
      }

      for (int kk = 0; kk < K; ++kk) {
        if (tconst[kk] != 1) continue;
        const int s = d.attr_obs_off[kk];
        const int e = d.attr_obs_off[kk + 1];
        const int old_val = taui[kk];

        int n_touched = 0;
        if (old_val == 1) {
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 1 && exp_ab[obs] != 0.0) {
              const int tt = d.obs_task[obs];
              if (!task_flag[tt]) {
                task_flag[tt] = 1u;
                touched_tasks[n_touched++] = tt;
              }
              task_delta[tt] += exp_ab[obs];
            }
          }
        } else {
          for (int idx = s; idx < e; ++idx) {
            const int obs = d.attr_obs_idx[idx];
            if (screen_cnt[obs] == 0 && exp_ab[obs] != 0.0) {
              const int tt = d.obs_task[obs];
              if (!task_flag[tt]) {
                task_flag[tt] = 1u;
                touched_tasks[n_touched++] = tt;
              }
              task_delta[tt] -= exp_ab[obs];
            }
          }
        }

        double ll_alt_minus_cur = 0.0;
        for (int j = 0; j < n_touched; ++j) {
          const int tt = touched_tasks[j];
          const double old_d = task_denom[tt];
          const double new_d = std::max(1.0, old_d + task_delta[tt]);
          ll_alt_minus_cur += std::log(old_d) - std::log(new_d);
        }
        const double ll1_minus_ll0 = (old_val == 1) ? -ll_alt_minus_cur : ll_alt_minus_cur;
        const double prob = logistic_odds_prob(ll1_minus_ll0, 0.0, delta(kk));
        const int new_val = (rng.uniform01() < prob) ? 1 : 0;

        if (new_val != old_val) {
          taui[kk] = new_val;
          const int inc = (new_val == 1) ? 1 : -1;
          for (int idx = s; idx < e; ++idx) {
            screen_cnt[d.attr_obs_idx[idx]] += inc;
          }
          for (int j = 0; j < n_touched; ++j) {
            const int tt = touched_tasks[j];
            task_denom[tt] = std::max(1.0, task_denom[tt] + task_delta[tt]);
            task_delta[tt] = 0.0;
            task_flag[tt] = 0u;
          }
        } else {
          for (int j = 0; j < n_touched; ++j) {
            const int tt = touched_tasks[j];
            task_delta[tt] = 0.0;
            task_flag[tt] = 0u;
          }
        }
      }

      double sum_log_denom = 0.0;
      for (int tt = 0; tt < d.n_task; ++tt) sum_log_denom += std::log(task_denom[tt]);
      ll_olds(n) = sum_aby - sum_log_denom;
    }
  }
}

// ---------------------------------------------------------------------------
// Generic OpenMP Price-Screening Threshold MH Step
// ---------------------------------------------------------------------------
template <typename LLPriceFunc>
void taupr_step_fast(arma::vec& ll_olds,
                     arma::vec& tau_prs,
                     double pr_mean,
                     double pr_sd,
                     arma::vec& stay_prscr,
                     arma::vec const& pricetunes,
                     RespDataset const& ds,
                     std::vector<FastRNG>& rngs,
                     int N, int cores,
                     LLPriceFunc&& eval_ll_pr) {
  [[maybe_unused]] const int nthreads = std::max(1, cores);
  const double inv_sd = 1.0 / pr_sd;

#pragma omp parallel for schedule(static) num_threads(nthreads)
  for (int n = 0; n < N; ++n) {
    FastRNG& rng = rngs[n];
    const double cur_pr = tau_prs(n);
    const double cand_pr = cur_pr + pricetunes(n) * rng.normal01();
    if (cand_pr > ds.resp[n].log_maxpaid) {
      const double ll_old = ll_olds(n);
      const double ll_cand = eval_ll_pr(n, cand_pr, ds.resp[n]);
      const double lp_old = log_normpdf_std((cur_pr - pr_mean) * inv_sd);
      const double lp_cand = log_normpdf_std((cand_pr - pr_mean) * inv_sd);
      const double log_alpha = (ll_cand + lp_cand) - (ll_old + lp_old);
      if (std::isfinite(log_alpha) &&
          (log_alpha >= 0.0 || std::log(rng.uniform01()) < log_alpha)) {
        tau_prs(n) = cand_pr;
        ll_olds(n) = ll_cand;
      } else {
        stay_prscr(n) += 1.0;
      }
    } else {
      stay_prscr(n) += 1.0;
    }
  }
}

} // namespace ec_fast

#endif // ECHOICE2_CORE_HPP
