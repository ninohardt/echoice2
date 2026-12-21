#ifndef ECHOICE2_ENGINE_MCMC_HPP
#define ECHOICE2_ENGINE_MCMC_HPP

#include "sampler_rwmh.h"
#include "sampler_barker.h"
#include "sampler_hmc.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <ctime>
#include <string>
#include <vector>

namespace ec_fast {

enum class SamplerKind {
  RWMH   = 0,
  HMC    = 1,
  Barker = 2
};

inline SamplerKind parse_sampler(std::string s) {
  for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  if (s == "rwmh")   return SamplerKind::RWMH;
  if (s == "hmc")    return SamplerKind::HMC;
  if (s == "barker") return SamplerKind::Barker;
  Rcpp::stop("Unknown sampler '%s'. Expected one of 'hmc', 'rwmh', 'barker'.", s.c_str());
}

// Local progress timer (no global mutable state)
struct McmcProgressTimer {
  std::time_t start_t = 0;

  void start() {
    start_t = std::time(nullptr);
    Rcpp::Rcout << " MCMC in progress \n";
  }

  void report(int rep, int R, double rejection_rate, double log_ll) const {
    const std::time_t now_t = std::time(nullptr);
    const double eta_min = std::difftime(now_t, start_t) / 60.0 *
                           static_cast<double>(R - rep - 1) / static_cast<double>(rep + 1);
    const int perc = static_cast<int>(std::floor(static_cast<double>(rep) / static_cast<double>(R) * 100.0 + 0.5));
    const int rr   = static_cast<int>(std::floor(rejection_rate * 100.0 + 0.5));
    REprintf("\rIteration: %i of %i (%i percent), ETA: %.2f min., RR: %i, LogLL: %.1f",
             rep, R, perc, eta_min, rr, log_ll);
  }

  void finish() const {
    const std::time_t now_t = std::time(nullptr);
    Rprintf("\nMCMC complete\n");
    Rprintf(" Total Time Elapsed: %.2f minutes\n", std::difftime(now_t, start_t) / 60.0);
  }
};

// ---------------------------------------------------------------------------
// 1. Generic Discrete Demand MCMC Engine
// Covers all 4 DD models:
//   <false, false>: Standard HMNL (ddl)
//   <true,  false>: HMNL + conjunctive attribute screening (ddlsr)
//   <true,  true>:  HMNL + conjunctive + price screening (ddlsrpr)
//   <false, true>:  HMNL + price screening only (ddlpr)
// Across all 3 samplers: RWMH, HMC (L=5), Barker.
// ---------------------------------------------------------------------------
template <bool HasAttrScreen, bool HasPriceScreen>
Rcpp::List run_dd_mcmc(arma::vec const& XX,
                       arma::vec const& PP,
                       arma::mat const& AA,
                       arma::mat const* AAf_ptr,
                       arma::imat const* tauconst_ptr,
                       arma::uvec const& nalts,
                       arma::ivec const& ntasks,
                       arma::ivec const& xfr,
                       arma::ivec const& xto,
                       arma::ivec const& lfr,
                       arma::ivec const& lto,
                       int p, int N,
                       int R, int keep,
                       arma::mat const& Bbar, arma::mat const& A, double nu, arma::mat const& V,
                       int tuneinterval, double steptunestart, int tunelength, int tunestart,
                       int progressinterval, int cores,
                       SamplerKind sampler) {
  RespDataset ds;
  ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N,
           nullptr, HasAttrScreen ? AAf_ptr : nullptr, false, 0.0);
  auto rngs = make_indexed_rngs(N);

  const int K = HasAttrScreen ? static_cast<int>(tauconst_ptr->n_rows) : 0;
  const int Rk = R / keep;

  arma::mat theta_temp(p, N, arma::fill::zeros);
  arma::mat g_ll_olds;
  if (sampler != SamplerKind::RWMH) g_ll_olds.zeros(p, N);

  arma::imat tauis;
  arma::vec delta;
  if constexpr (HasAttrScreen) {
    tauis.zeros(K, N);
    delta.set_size(K);
    delta.fill(0.5);
  }

  arma::vec tau_prs;
  double pr_mean = 2.0;
  double pr_sd = 2.0;
  arma::vec pricetunes;
  arma::vec stay_prscr;
  if constexpr (HasPriceScreen) {
    tau_prs.set_size(N);
    for (int n = 0; n < N; ++n) {
      tau_prs(n) = (ds.resp[n].maxpaid > 0.0) ? (ds.resp[n].log_maxpaid + 0.1) : 2.0;
    }
    pricetunes.set_size(N);
    pricetunes.fill(0.1);
    stay_prscr.zeros(N);
  }

  arma::mat MU = Bbar;
  arma::mat SIGMA = arma::eye<arma::mat>(p, p);
  arma::mat L = arma::chol(SIGMA);
  MVNPriorCache prior;
  prior.update(MU.row(0).t(), L);

  ULWork ul_work;
  ul_work.init(p, N, Bbar);
  const double a0_prior = A(0, 0);

  // Output containers
  arma::cube thetaDraw(p, N, Rk, arma::fill::zeros);
  arma::mat MUDraw(Rk, p, arma::fill::zeros);
  arma::cube SIGMADraw(p, p, Rk, arma::fill::zeros);
  arma::vec loglike(Rk, arma::fill::zeros);
  arma::vec logpost(Rk, arma::fill::zeros);
  arma::vec rrate(Rk, arma::fill::zeros);

  arma::icube tauDraw;
  arma::mat deltaDraw;
  if constexpr (HasAttrScreen) {
    tauDraw.zeros(K, N, Rk);
    deltaDraw.zeros(Rk, K);
  }
  arma::mat tau_pr_draw;
  arma::mat pricescreenPriorDraw;
  if constexpr (HasPriceScreen) {
    tau_pr_draw.zeros(N, Rk);
    pricescreenPriorDraw.zeros(Rk, 2);
  }

  // Likelihood & gradient evaluators for this DD variant
  auto eval_ll = [&](int n, double const* th, RespData const& d) noexcept -> double {
    if constexpr (!HasAttrScreen && !HasPriceScreen) {
      return ddl_fast(th, d, p);
    } else if constexpr (HasAttrScreen && !HasPriceScreen) {
      return ddlsr_fast(th, tauis.colptr(n), d, p);
    } else if constexpr (HasAttrScreen && HasPriceScreen) {
      return ddlsrpr_fast(th, tauis.colptr(n), tau_prs(n), d, p);
    } else {
      return ddlpr_fast(th, tau_prs(n), d, p);
    }
  };

  auto eval_ll_grad = [&](int n, double const* th, RespData const& d, double* g) noexcept -> double {
    if constexpr (!HasAttrScreen && !HasPriceScreen) {
      return dd_ll_grad_core(th, d, p, g, [](int) noexcept { return true; });
    } else if constexpr (HasAttrScreen && !HasPriceScreen) {
      int const* taui = tauis.colptr(n);
      return dd_ll_grad_core(th, d, p, g, [taui, &d](int xp) noexcept { return !d.is_screened(xp, taui); });
    } else if constexpr (HasAttrScreen && HasPriceScreen) {
      int const* taui = tauis.colptr(n);
      const double max_p = std::exp(tau_prs(n));
      return dd_ll_grad_core(th, d, p, g, [taui, max_p, &d](int xp) noexcept {
        return (d.P[xp] <= max_p) && !d.is_screened(xp, taui);
      });
    } else {
      const double max_p = std::exp(tau_prs(n));
      return dd_ll_grad_core(th, d, p, g, [max_p, &d](int xp) noexcept { return d.P[xp] <= max_p; });
    }
  };

  // Initialize ll_olds, lp_olds, and cached gradients
  arma::vec ll_olds(N, arma::fill::zeros);
  arma::vec lp_olds(N, arma::fill::zeros);
  {
    std::vector<double> work(p);
    for (int n = 0; n < N; ++n) {
      if (sampler == SamplerKind::RWMH) {
        ll_olds(n) = eval_ll(n, theta_temp.colptr(n), ds.resp[n]);
      } else {
        ll_olds(n) = eval_ll_grad(n, theta_temp.colptr(n), ds.resp[n], g_ll_olds.colptr(n));
      }
      lp_olds(n) = prior.log_density(theta_temp.colptr(n), work.data());
    }
  }

  // Step sizes & tuning settings
  const int hmc_steps = 5;
  const int warmup_barker = (sampler == SamplerKind::HMC)
      ? ((R >= 1000) ? std::min(250, std::max(50, tunestart - 50)) : std::min(50, R / 5))
      : 0;
  const double h_init = (sampler == SamplerKind::RWMH) ? steptunestart
                       : ((sampler == SamplerKind::HMC) ? 0.25 : 0.35);
  const double rr_low  = (sampler == SamplerKind::RWMH) ? 0.60
                       : ((sampler == SamplerKind::HMC) ? 0.25 : 0.38);
  const double rr_high = (sampler == SamplerKind::RWMH) ? 0.80
                       : ((sampler == SamplerKind::HMC) ? 0.40 : 0.55);

  arma::vec tunes(N);
  tunes.fill((sampler == SamplerKind::HMC && warmup_barker > 0) ? 0.35 : h_init);
  arma::vec stay(N, arma::fill::zeros);
  arma::vec stay_total(N, arma::fill::zeros);
  int tunecounter = 0;
  double currentRR = 0.0;

  McmcProgressTimer timer;
  timer.start();

  for (int ir = 0; ir < R; ++ir) {
    if ((ir & 63) == 0) Rcpp::checkUserInterrupt();

    // 1. Individual-level theta_i update
    if (sampler == SamplerKind::RWMH) {
      rwmh_step_fast<false>(ll_olds, lp_olds, theta_temp, ds, prior, stay, tunes, rngs, p, N, cores, eval_ll);
    } else if (sampler == SamplerKind::Barker || (sampler == SamplerKind::HMC && ir < warmup_barker)) {
      barker_step_dd(ll_olds, lp_olds, theta_temp, g_ll_olds, ds, prior, stay, tunes, rngs, p, N, cores, eval_ll_grad);
    } else {
      hmc_step_dd(ll_olds, lp_olds, theta_temp, g_ll_olds, ds, prior, stay, tunes, rngs, p, N, cores, hmc_steps, eval_ll_grad);
    }

    // 2. Upper-level hierarchical MVN update
    ULreg_intercept_fast(theta_temp, a0_prior, nu, V, MU, SIGMA, L, ul_work);
    prior.update(MU.row(0).t(), L);

    // 3. Screening updates (begin at ir > 1000)
    if constexpr (HasAttrScreen || HasPriceScreen) {
      if (ir > 1000) {
        if constexpr (HasAttrScreen) {
          draw_dd_tau_fast<HasPriceScreen>(
              ll_olds, tauis, theta_temp,
              HasPriceScreen ? &tau_prs : nullptr,
              *tauconst_ptr, delta, ds, rngs, p, N, cores);
          drawdelta_fast(delta, tauis, K, N);
        }
        if constexpr (HasPriceScreen) {
          taupr_step_fast(
              ll_olds, tau_prs, pr_mean, pr_sd, stay_prscr, pricetunes, ds, rngs, N, cores,
              [&](int n, double cand_pr, RespData const& d) noexcept -> double {
                if constexpr (HasAttrScreen) {
                  return ddlsrpr_fast(theta_temp.colptr(n), tauis.colptr(n), cand_pr, d, p);
                } else {
                  return ddlpr_fast(theta_temp.colptr(n), cand_pr, d, p);
                }
              });
          ULnormnorm_fast(pr_mean, pr_sd, tau_prs, 0.0, 0.01, 3.0, 3.0);
        }
        // Refresh cached gradients after screening updates for gradient samplers
        if (sampler != SamplerKind::RWMH) {
          [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel for schedule(static) num_threads(nthreads)
          for (int n = 0; n < N; ++n) {
            ll_olds(n) = eval_ll_grad(n, theta_temp.colptr(n), ds.resp[n], g_ll_olds.colptr(n));
          }
        }
      }
    }

    // 4. Transition from Barker warmup to HMC / step-size tuning
    if (sampler == SamplerKind::HMC && warmup_barker > 0 && ir + 1 == warmup_barker) {
      tunes.fill(h_init);
      stay_total += stay;
      stay.fill(0.0);
      tunecounter = 0;
    } else {
      tunecounter += 1;
      if (tunecounter >= tuneinterval) {
        currentRR = arma::mean(stay) / static_cast<double>(tunecounter);
        if (ir >= tunestart && ir < (tunestart + tunelength)) {
          arma::vec rrs = stay / static_cast<double>(tunecounter);
          mh_tuner_band(tunes, rrs, rr_low, rr_high);
          if constexpr (HasPriceScreen) {
            if (ir > 1000 + tuneinterval) {
              arma::vec rrs_pr = stay_prscr / static_cast<double>(tunecounter);
              mh_tuner_band(pricetunes, rrs_pr, 0.60, 0.80);
            }
          }
        }
        stay_total += stay;
        stay.fill(0.0);
        if constexpr (HasPriceScreen) stay_prscr.fill(0.0);
        tunecounter = 0;
      }
    }

    // 5. Progress reporting
    if (ir > 0 && ((ir + 1) % progressinterval == 0)) {
      timer.report(ir, R, currentRR, arma::sum(ll_olds));
    }

    // 6. Store kept draw
    if ((ir + 1) % keep == 0) {
      const int mkeep = (ir + 1) / keep - 1;
      thetaDraw.slice(mkeep) = theta_temp;
      MUDraw.row(mkeep) = MU.row(0);
      SIGMADraw.slice(mkeep) = SIGMA;
      const double sum_ll = arma::sum(ll_olds);
      loglike(mkeep) = sum_ll;
      logpost(mkeep) = sum_ll + arma::sum(lp_olds);
      rrate(mkeep) = currentRR;
      if constexpr (HasAttrScreen) {
        tauDraw.slice(mkeep) = tauis;
        deltaDraw.row(mkeep) = delta.t();
      }
      if constexpr (HasPriceScreen) {
        tau_pr_draw.col(mkeep) = tau_prs;
        pricescreenPriorDraw(mkeep, 0) = pr_mean;
        pricescreenPriorDraw(mkeep, 1) = pr_sd;
      }
    }
  }

  timer.finish();

  if constexpr (!HasAttrScreen && !HasPriceScreen) {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw") = thetaDraw,
      Rcpp::Named("MUDraw")    = MUDraw,
      Rcpp::Named("SIGMADraw") = SIGMADraw,
      Rcpp::Named("loglike")   = loglike,
      Rcpp::Named("logpost")   = logpost,
      Rcpp::Named("reject")    = rrate,
      Rcpp::Named("RRs")       = stay_total / static_cast<double>(R));
  } else if constexpr (HasAttrScreen && !HasPriceScreen) {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw") = thetaDraw,
      Rcpp::Named("MUDraw")    = MUDraw,
      Rcpp::Named("SIGMADraw") = SIGMADraw,
      Rcpp::Named("tauDraw")   = tauDraw,
      Rcpp::Named("deltaDraw") = deltaDraw,
      Rcpp::Named("loglike")   = loglike,
      Rcpp::Named("logpost")   = logpost,
      Rcpp::Named("reject")    = rrate,
      Rcpp::Named("RRs")       = stay_total / static_cast<double>(R));
  } else if constexpr (HasAttrScreen && HasPriceScreen) {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw")         = thetaDraw,
      Rcpp::Named("MUDraw")            = MUDraw,
      Rcpp::Named("SIGMADraw")         = SIGMADraw,
      Rcpp::Named("tauDraw")           = tauDraw,
      Rcpp::Named("deltaDraw")         = deltaDraw,
      Rcpp::Named("tau_pr_draw")       = tau_pr_draw,
      Rcpp::Named("prscreenMuSigDraw") = pricescreenPriorDraw,
      Rcpp::Named("loglike")           = loglike,
      Rcpp::Named("logpost")           = logpost,
      Rcpp::Named("reject")            = rrate,
      Rcpp::Named("RRs")               = stay_total / static_cast<double>(R));
  } else {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw")         = thetaDraw,
      Rcpp::Named("MUDraw")            = MUDraw,
      Rcpp::Named("SIGMADraw")         = SIGMADraw,
      Rcpp::Named("tau_pr_draw")       = tau_pr_draw,
      Rcpp::Named("prscreenMuSigDraw") = pricescreenPriorDraw,
      Rcpp::Named("loglike")           = loglike,
      Rcpp::Named("logpost")           = logpost,
      Rcpp::Named("reject")            = rrate,
      Rcpp::Named("RRs")               = stay_total / static_cast<double>(R));
  }
}

// ---------------------------------------------------------------------------
// 2. Generic Volumetric Demand MCMC Engine
// Covers all 8 VD models:
//   <true,  0, false, false>: Standard EV1 (vdl_e)
//   <false, 0, false, false>: Standard Normal (vdl_n)
//   <true,  0, true,  false>: Conjunctive screening EV1 (vdl_sr_e)
//   <false, 0, true,  false>: Conjunctive screening Normal (vdl_sr_n)
//   <true,  0, true,  true>:  Conjunctive + price screening EV1 (vdl_srpr_e)
//   <false, 0, true,  true>:  Conjunctive + price screening Normal (vdl_srpr_n)
//   <true,  1, false, false>: Linear set-size EV1 (vdl_ss)
//   <true,  2, false, false>: Quadratic set-size EV1 (vdl_ssQ)
// Across all 3 samplers: RWMH, Two-Block HMC (L=3), Two-Block Barker.
// ---------------------------------------------------------------------------
template <bool IsEV1, int SSOrder, bool HasAttrScreen, bool HasPriceScreen>
Rcpp::List run_vd_mcmc(arma::vec const& XX,
                       arma::vec const& PP,
                       arma::mat const& AA,
                       arma::mat const* AAf_ptr,
                       arma::imat const* tauconst_ptr,
                       arma::uvec const& nalts,
                       arma::vec const& sumpxs,
                       arma::ivec const& ntasks,
                       arma::ivec const& xfr,
                       arma::ivec const& xto,
                       arma::ivec const& lfr,
                       arma::ivec const& lto,
                       int p, int N,
                       int R, int keep,
                       arma::mat const& Bbar, arma::mat const& A, double nu, arma::mat const& V,
                       int tuneinterval, double steptunestart, int tunelength, int tunestart,
                       int progressinterval, int cores,
                       SamplerKind sampler,
                       double min_osg_arg) {
  RespDataset ds;
  ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N,
           &sumpxs, HasAttrScreen ? AAf_ptr : nullptr, true, min_osg_arg);
  auto rngs = make_indexed_rngs(N);

  const int K = HasAttrScreen ? static_cast<int>(tauconst_ptr->n_rows) : 0;
  const int Rk = R / keep;

  arma::mat theta_temp(p, N, arma::fill::zeros);
  for (int n = 0; n < N; ++n) {
    RespData const& d = ds.resp[n];
    if (sampler == SamplerKind::RWMH) {
      // Exact 0.3.0 initialization when min_osg == 0; strictly feasible otherwise
      const double init_pad = (d.min_osg > 0.0) ? std::max(0.01, d.min_osg) : 0.01;
      theta_temp(p - 1, n) = std::log(d.maxspent + d.min_osg + init_pad);
    } else {
      // Interior start for gradient samplers (gentle initial gradients at any price scale)
      const double init_pad = std::max(std::max(1.0, 0.25 * d.maxspent), d.min_osg * 2.0 + 0.01);
      theta_temp(p - 1, n) = std::log(d.maxspent + d.min_osg + init_pad);
    }
  }

  arma::mat g_ll_olds;
  std::vector<VDBudStats> bud_stats;
  if (sampler != SamplerKind::RWMH) {
    g_ll_olds.zeros(p, N);
    bud_stats.resize(N);
    for (int n = 0; n < N; ++n) {
      bud_stats[n].resize(ds.resp[n].n_task, ds.resp[n].n_obs, IsEV1);
    }
  }

  arma::imat tauis;
  arma::vec delta;
  if constexpr (HasAttrScreen) {
    tauis.zeros(K, N);
    delta.set_size(K);
    delta.fill(0.5);
  }

  arma::vec tau_prs;
  double pr_mean = 2.0;
  double pr_sd = 2.0;
  arma::vec pricetunes;
  arma::vec stay_prscr;
  if constexpr (HasPriceScreen) {
    tau_prs.set_size(N);
    for (int n = 0; n < N; ++n) {
      tau_prs(n) = (ds.resp[n].maxpaid > 0.0) ? (ds.resp[n].log_maxpaid + 0.1) : 2.0;
    }
    pricetunes.set_size(N);
    pricetunes.fill(0.1);
    stay_prscr.zeros(N);
  }

  arma::mat MU = Bbar;
  arma::mat SIGMA = arma::eye<arma::mat>(p, p);
  arma::mat L = arma::chol(SIGMA);
  MVNPriorCache prior;
  prior.update(MU.row(0).t(), L);

  ULWork ul_work;
  ul_work.init(p, N, Bbar);
  const double a0_prior = A(0, 0);

  // Output containers
  arma::cube thetaDraw(p, N, Rk, arma::fill::zeros);
  arma::mat MUDraw(Rk, p, arma::fill::zeros);
  arma::cube SIGMADraw(p, p, Rk, arma::fill::zeros);
  arma::vec loglike(Rk, arma::fill::zeros);
  arma::vec logpost(Rk, arma::fill::zeros);
  arma::vec rrate(Rk, arma::fill::zeros);
  arma::mat loglikeM;
  if constexpr (HasAttrScreen) loglikeM.zeros(N, Rk);

  arma::icube tauDraw;
  arma::mat deltaDraw;
  if constexpr (HasAttrScreen) {
    tauDraw.zeros(K, N, Rk);
    deltaDraw.zeros(Rk, K);
  }
  arma::mat tau_pr_draw;
  arma::mat pricescreenPriorDraw;
  if constexpr (HasPriceScreen) {
    tau_pr_draw.zeros(N, Rk);
    pricescreenPriorDraw.zeros(Rk, 2);
  }

  // Value-only evaluator (RWMH & tau_pr)
  auto eval_ll = [&](int n, double const* th, RespData const& d) noexcept -> double {
    if constexpr (SSOrder == 1) {
      return vdl_ss_fast(th, d, p);
    } else if constexpr (SSOrder == 2) {
      return vdl_ssQ_fast(th, d, p);
    } else if constexpr (!HasAttrScreen && !HasPriceScreen) {
      if constexpr (IsEV1) return vdl_e_fast(th, d, p);
      else                 return vdl_n_fast(th, d, p);
    } else if constexpr (HasAttrScreen && !HasPriceScreen) {
      if constexpr (IsEV1) return vdl_sr_e_fast(th, tauis.colptr(n), d, p);
      else                 return vdl_sr_n_fast(th, tauis.colptr(n), d, p);
    } else {
      if constexpr (IsEV1) return vdl_srpr_e_fast(th, tauis.colptr(n), tau_prs(n), d, p);
      else                 return vdl_srpr_n_fast(th, tauis.colptr(n), tau_prs(n), d, p);
    }
  };

  // Value + analytical gradient + optional VDBudStats evaluator
  auto eval_ll_grad = [&](int n, double const* th, RespData const& d,
                          double* g, VDBudStats* st) noexcept -> double {
    if constexpr (!HasAttrScreen && !HasPriceScreen) {
      return vd_ll_grad_core<IsEV1, SSOrder>(th, d, p, g, st, [](int) noexcept { return true; });
    } else if constexpr (HasAttrScreen && !HasPriceScreen) {
      int const* taui = tauis.colptr(n);
      return vd_ll_grad_core<IsEV1, 0>(th, d, p, g, st,
                                       [taui, &d](int xp) noexcept { return !d.is_screened(xp, taui); });
    } else {
      int const* taui = tauis.colptr(n);
      const double max_p = std::exp(tau_prs(n));
      return vd_ll_grad_core<IsEV1, 0>(th, d, p, g, st, [taui, max_p, &d](int xp) noexcept {
        return (d.P[xp] <= max_p) && !d.is_screened(xp, taui);
      });
    }
  };

  // Initialize ll_olds, lp_olds, and cached gradients + budget stats
  arma::vec ll_olds(N, arma::fill::zeros);
  arma::vec lp_olds(N, arma::fill::zeros);
  {
    std::vector<double> work(p);
    for (int n = 0; n < N; ++n) {
      if (sampler == SamplerKind::RWMH) {
        ll_olds(n) = eval_ll(n, theta_temp.colptr(n), ds.resp[n]);
      } else {
        ll_olds(n) = eval_ll_grad(n, theta_temp.colptr(n), ds.resp[n],
                                  g_ll_olds.colptr(n), &bud_stats[n]);
      }
      lp_olds(n) = prior.log_density(theta_temp.colptr(n), work.data());
    }
  }

  // Step sizes & tuning settings
  const int hmc_steps = 3;
  const int bud_microsteps = 1;
  const int warmup_barker = (sampler == SamplerKind::HMC)
      ? ((R >= 1000) ? std::min(250, std::max(50, tunestart - 50)) : std::min(50, R / 5))
      : 0;
  const double h_init = (sampler == SamplerKind::RWMH) ? steptunestart
                       : ((sampler == SamplerKind::HMC) ? 0.25 : 0.35);
  const double rr_low  = (sampler == SamplerKind::RWMH) ? 0.60
                       : ((sampler == SamplerKind::HMC) ? 0.25 : 0.38);
  const double rr_high = (sampler == SamplerKind::RWMH) ? 0.80
                       : ((sampler == SamplerKind::HMC) ? 0.40 : 0.55);

  arma::vec tunes(N);
  tunes.fill((sampler == SamplerKind::HMC && warmup_barker > 0) ? 0.35 : h_init);
  arma::vec tunes_bud(N);
  tunes_bud.fill(0.5);
  arma::vec stay(N, arma::fill::zeros);
  arma::vec stay_bud(N, arma::fill::zeros);
  arma::vec stay_total(N, arma::fill::zeros);
  int tunecounter = 0;
  double currentRR = 0.0;

  McmcProgressTimer timer;
  timer.start();

  for (int ir = 0; ir < R; ++ir) {
    if ((ir & 63) == 0) Rcpp::checkUserInterrupt();

    // 1. Individual-level theta_i update
    if (sampler == SamplerKind::RWMH) {
      rwmh_step_fast<true>(ll_olds, lp_olds, theta_temp, ds, prior, stay, tunes, rngs, p, N, cores, eval_ll);
    } else if (sampler == SamplerKind::Barker || (sampler == SamplerKind::HMC && ir < warmup_barker)) {
      barker_step_vd<IsEV1>(ll_olds, lp_olds, theta_temp, g_ll_olds, bud_stats, ds, prior,
                            stay, tunes, stay_bud, tunes_bud, rngs, p, N, cores, bud_microsteps, eval_ll_grad);
    } else {
      hmc_step_vd<IsEV1>(ll_olds, lp_olds, theta_temp, g_ll_olds, bud_stats, ds, prior,
                         stay, tunes, stay_bud, tunes_bud, rngs, p, N, cores, hmc_steps, bud_microsteps, eval_ll_grad);
    }

    // 2. Upper-level hierarchical MVN update
    ULreg_intercept_fast(theta_temp, a0_prior, nu, V, MU, SIGMA, L, ul_work);
    prior.update(MU.row(0).t(), L);

    // 3. Screening updates (begin at ir > 1000)
    if constexpr (HasAttrScreen || HasPriceScreen) {
      if (ir > 1000) {
        if constexpr (HasAttrScreen) {
          draw_vd_tau_fast<IsEV1, HasPriceScreen>(
              ll_olds, tauis, theta_temp,
              HasPriceScreen ? &tau_prs : nullptr,
              *tauconst_ptr, delta, ds, rngs, p, N, cores);
          drawdelta_fast(delta, tauis, K, N);
        }
        if constexpr (HasPriceScreen) {
          taupr_step_fast(
              ll_olds, tau_prs, pr_mean, pr_sd, stay_prscr, pricetunes, ds, rngs, N, cores,
              [&](int n, double cand_pr, RespData const& d) noexcept -> double {
                if constexpr (IsEV1) {
                  return vdl_srpr_e_fast(theta_temp.colptr(n), tauis.colptr(n), cand_pr, d, p);
                } else {
                  return vdl_srpr_n_fast(theta_temp.colptr(n), tauis.colptr(n), cand_pr, d, p);
                }
              });
          ULnormnorm_fast(pr_mean, pr_sd, tau_prs, 0.0, 0.01, 3.0, 3.0);
        }
        // Refresh cached gradients & budget stats after screening updates
        if (sampler != SamplerKind::RWMH) {
          [[maybe_unused]] const int nthreads = std::max(1, cores);
#pragma omp parallel for schedule(static) num_threads(nthreads)
          for (int n = 0; n < N; ++n) {
            ll_olds(n) = eval_ll_grad(n, theta_temp.colptr(n), ds.resp[n],
                                      g_ll_olds.colptr(n), &bud_stats[n]);
          }
        }
      }
    }

    // 4. Transition from Barker warmup to HMC / step-size tuning
    if (sampler == SamplerKind::HMC && warmup_barker > 0 && ir + 1 == warmup_barker) {
      tunes.fill(h_init);
      stay_total += stay;
      stay.fill(0.0);
      stay_bud.fill(0.0);
      tunecounter = 0;
    } else {
      tunecounter += 1;
      if (tunecounter >= tuneinterval) {
        currentRR = arma::mean(stay) / static_cast<double>(tunecounter);
        if (ir >= tunestart && ir < (tunestart + tunelength)) {
          arma::vec rrs = stay / static_cast<double>(tunecounter);
          mh_tuner_band(tunes, rrs, rr_low, rr_high);
          if (sampler != SamplerKind::RWMH) {
            arma::vec rrs_b = stay_bud / static_cast<double>(tunecounter * bud_microsteps);
            mh_tuner_band(tunes_bud, rrs_b, 0.50, 0.70);
          }
          if constexpr (HasPriceScreen) {
            if (ir > 1000 + tuneinterval) {
              arma::vec rrs_pr = stay_prscr / static_cast<double>(tunecounter);
              mh_tuner_band(pricetunes, rrs_pr, 0.60, 0.80);
            }
          }
        }
        stay_total += stay;
        stay.fill(0.0);
        stay_bud.fill(0.0);
        if constexpr (HasPriceScreen) stay_prscr.fill(0.0);
        tunecounter = 0;
      }
    }

    // 5. Progress reporting
    if (ir > 0 && ((ir + 1) % progressinterval == 0)) {
      timer.report(ir, R, currentRR, arma::sum(ll_olds));
    }

    // 6. Store kept draw
    if ((ir + 1) % keep == 0) {
      const int mkeep = (ir + 1) / keep - 1;
      thetaDraw.slice(mkeep) = theta_temp;
      MUDraw.row(mkeep) = MU.row(0);
      SIGMADraw.slice(mkeep) = SIGMA;
      const double sum_ll = arma::sum(ll_olds);
      loglike(mkeep) = sum_ll;
      logpost(mkeep) = sum_ll + arma::sum(lp_olds);
      rrate(mkeep) = currentRR;
      if constexpr (HasAttrScreen) {
        loglikeM.col(mkeep) = ll_olds;
        tauDraw.slice(mkeep) = tauis;
        deltaDraw.row(mkeep) = delta.t();
      }
      if constexpr (HasPriceScreen) {
        tau_pr_draw.col(mkeep) = tau_prs;
        pricescreenPriorDraw(mkeep, 0) = pr_mean;
        pricescreenPriorDraw(mkeep, 1) = pr_sd;
      }
    }
  }

  timer.finish();

  if constexpr (!HasAttrScreen && !HasPriceScreen) {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw") = thetaDraw,
      Rcpp::Named("MUDraw")    = MUDraw,
      Rcpp::Named("SIGMADraw") = SIGMADraw,
      Rcpp::Named("loglike")   = loglike,
      Rcpp::Named("logpost")   = logpost,
      Rcpp::Named("reject")    = rrate,
      Rcpp::Named("RRs")       = stay_total / static_cast<double>(R));
  } else if constexpr (HasAttrScreen && !HasPriceScreen) {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw") = thetaDraw,
      Rcpp::Named("MUDraw")    = MUDraw,
      Rcpp::Named("SIGMADraw") = SIGMADraw,
      Rcpp::Named("tauDraw")   = tauDraw,
      Rcpp::Named("deltaDraw") = deltaDraw,
      Rcpp::Named("loglike")   = loglike,
      Rcpp::Named("loglikeM")  = loglikeM,
      Rcpp::Named("logpost")   = logpost,
      Rcpp::Named("reject")    = rrate,
      Rcpp::Named("RRs")       = stay_total / static_cast<double>(R));
  } else {
    return Rcpp::List::create(
      Rcpp::Named("thetaDraw")         = thetaDraw,
      Rcpp::Named("MUDraw")            = MUDraw,
      Rcpp::Named("SIGMADraw")         = SIGMADraw,
      Rcpp::Named("tauDraw")           = tauDraw,
      Rcpp::Named("deltaDraw")         = deltaDraw,
      Rcpp::Named("tau_pr_draw")       = tau_pr_draw,
      Rcpp::Named("prscreenMuSigDraw") = pricescreenPriorDraw,
      Rcpp::Named("loglike")           = loglike,
      Rcpp::Named("loglikeM")          = loglikeM,
      Rcpp::Named("logpost")           = logpost,
      Rcpp::Named("reject")            = rrate,
      Rcpp::Named("RRs")               = stay_total / static_cast<double>(R));
  }
}

} // namespace ec_fast

#endif // ECHOICE2_ENGINE_MCMC_HPP
