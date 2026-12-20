# *News*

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
