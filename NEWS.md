# *News*

# echoice2 0.4.0

## New features

* Added gradient-based MCMC samplers with hand-derived single-pass analytical
  gradients across all 12 discrete and volumetric choice models
  (`dd_est_hmnl()`, `dd_est_hmnl_screen()`, `vd_est_vdm()`,
  `vd_est_vdm_screen()`, and `vd_est_vdm_ss()`), selectable via the new
  `sampler` argument:
  * `"hmc"` (new default): preconditioned short-trajectory Hamiltonian Monte
    Carlo ($L = 5$ leapfrog steps on full $\theta_i$ for discrete choice;
    two-block Gibbs with $L = 3$ HMC on unconstrained utility/scale parameters
    plus an exact 1D log-budget Metropolis step for volumetric models, warmed up
    with Barker steps).
  * `"barker"`: preconditioned gradient-informed Barker proposal (one gradient
    evaluation per iteration; competitive on discrete choice, though lower
    ESS/s than HMC on volumetric models).
  * `"rwmh"`: classic full-vector random-walk Metropolis-Hastings (the previous
    default in 0.3.0). Note that on EV1 volumetric models with tied
    maximum-spend tasks and small `min_osg`, `"rwmh"` can mix very slowly near
    the budget boundary (requiring hundreds of thousands of iterations to
    converge), whereas `"hmc"` mixes cleanly.
* Added the `min_osg` argument to all volumetric estimation functions
  (`vd_est_vdm()`, `vd_est_vdm_screen()`, `vd_est_vdm_ss()`), imposing a
  minimum outside-good expenditure floor above each respondent's maximum
  observed spend (`E_i > maxspent_i + min_osg`).

## Behaviour changes

* Changed the default sampler from `"rwmh"` to `"hmc"`, delivering roughly
  2x–10x higher upper-level effective sample size per second (and roughly
  3x–8x higher individual-level `theta` ESS/s) across discrete, volumetric,
  Normal, and screening models.
* Volumetric estimators now default to `min_osg = NULL`, which applies a
  scale-invariant outside-good expenditure floor of `0.001 * maxspent_i` (`0`
  if a respondent spent nothing) rather than the unfloored `E_i > maxspent_i`
  boundary used in 0.3.0. This regularizes a non-integrable EV1 likelihood
  boundary pole when a respondent ties their maximum spend across two or more
  tasks and will slightly change volumetric posteriors relative to 0.3.0. Pass
  `min_osg = 0` to recover the unfloored 0.3.0 boundary, or a positive numeric
  scalar for an explicit floor in data currency units.
* Shortened the default step-size adaptation window for `"hmc"` and `"barker"`
  to `tunestart = 300`, `tunelength = 2500` (freezing adaptation at iteration
  2,800), enabling shorter runs with frozen post-burn-in draws; `"rwmh"`
  retains its `tunestart = 500`, `tunelength = 10000` defaults.
* Preserved bitwise cross-core reproducibility (`cores = 1, 2, 4, ...` under
  `set.seed()`) across all three samplers.

## Bug fixes

* Fixed `vd_LL_vdmss()` always calling the linear set-size log-likelihood even
  for quadratic (`order = 2`) set-size fits (added `vdssQ_LL()` / `vdssQ_LLs()`
  dispatch).
* Fixed `ec_demcurve()`, `ec_demcurve_inci()`, and `ec_demcurve_cond_dem()`
  grouping by the observed quantity column `x` and omitting `epsilon_not` when
  calling `dem_fun()`.
* Fixed legacy prediction, screening-probability, and log-likelihood functions
  (`vd_dem_vdm()`, `vd_dem_vdm_screen()`, `vd_dem_vdm_ss()`, `dd_dem()`,
  `dd_dem_sr()`, `ec_screenprob_sr()`, `vd_LL_vdm()`, `vd_LL_vdm_screen()`,
  `vd_LL_vdmss()`, `dd_LL()`, `dd_LL_sr()`) to match respondents by `id`
  instead of position (erroring cleanly on unknown `id`s), preserve input row
  order when rows are unsorted (including `epsilon_not` and `Af` alignment),
  and retain dimensions for single-respondent or single-draw `*_LL_*` calls.
* Fixed `vd_thin_draw()` failing to thin `tau_pr_draw` and `prscreenMuSigDraw`
  (inverted `is.null()` check) as well as `loglikeM`, `burnin_perc = 0`, and
  dimension dropping.
* Fixed `ec_trace_MU()` ignoring its `burnin` argument.

## Internal improvements

* Modularized the C++ backend into `echoice2_core.h`, `echoice2_models.h`,
  `sampler_rwmh.h`, `sampler_barker.h`, `sampler_hmc.h`, and `engine_mcmc.h`,
  replacing 12 duplicated MCMC loops with unified templated engines and
  analytical value-and-gradient kernels with no additional package dependencies.

# echoice2 0.3.0

## Bug fixes (user-visible and posterior-affecting)

* Fixed a double-transpose bug in `lndMvnc()` where the upper-level MVN prior
  density evaluated $(x - \mu)^\top (L L^\top)^{-1} (x - \mu)$ instead of
  $(x - \mu)^\top (L^\top L)^{-1} (x - \mu) = (x - \mu)^\top \Sigma^{-1} (x - \mu)$
  for correlated $\Sigma$. Posterior estimates will change for hierarchical
  models with correlated upper-level covariances.
* Fixed `mh_tuner()` passing `tunes` by value instead of by reference (previously
  a silent no-op), along with resetting `stay_prscr` and gating price-threshold
  tuning to after screening starts (`ir > 1000`). Step sizes now adapt over
  `tunestart:(tunestart + tunelength)` (by default iterations 500 to 10,500; for
  short runs with `R <= 10500`, adaptation continues through `R`, while standard
  runs such as `R = 100000` freeze step sizes after iteration 10,500).
* Fixed `*_LL_*` / `*LLs()` functions returning an extra uninitialized column
  (`N x (R + 1)` instead of `N x R`).
* Fixed `loop_ddrspr_RWMH()` (discrete choice with attribute and price screening)
  using the non-price-screening likelihood during the `theta` MH update.
* Fixed `nalt^2` bitwise XOR typo (instead of `nalt * nalt`) in quadratic
  set-size likelihood and demand simulation (`vdl_ssQ`, `des_dem_vdm_ssq`,
  `der_dem_vdm_ssq`), and fixed `vd_dem_vdm_ss()` for quadratic set-size models
  (missing `out` assignment, `NULL` `sumpxs`, and argument mismatch to
  `der_dem_vdm_ssq`).
* Fixed log-odds underflow (`0 / 0 = NaN`) in conjunctive screening Gibbs draws
  when log-likelihoods are very negative.
* Fixed `ULnormnorm()` conditional mean draw to scale by `prior_sd / sqrt(nu + n)`
  and initialized log-price screening thresholds at `log(maxpaid) + 0.1` instead
  of `maxpaid * 1.1` (previously effectively non-binding on the log-price scale).
* Fixed `loop_ddpr_RWMH()` `maxpaids` parenthesis typo.
* Fixed OpenMP RNG data races across all samplers and demand simulators by using
  per-respondent / per-draw thread-safe Xoshiro256++ streams seeded from R's RNG.
  Results under `set.seed()` are now bitwise reproducible and independent of
  `cores`.

## Performance improvements

* Pre-packed per-respondent zero-copy data structures (`src/echoice2_fast.h`)
  with row-major attribute matrices, precomputed `log(p)`, and sparse CSR/CSC
  attribute screening indices.
* Precomputed the upper-level Cholesky inverse once per MCMC iteration and
  replaced the intercept-only upper-level update with a zero-allocation
  sufficient-statistics draw (`ULreg_intercept_fast`), with explicit Cholesky
  failure checks.
* Replaced full likelihood re-evaluations inside conjunctive screening Gibbs
  sweeps with incremental per-attribute updates (~10x-14x faster screening
  estimation).

# echoice2 0.2.5

## Submission to CRAN

* Removed `stringr` dependency
