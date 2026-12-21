# echoice2 <a href="http://ninohardt.de/echoice2/"><img src="man/figures/echoicelogo.png" align="right" height="139" alt="echoice2 logo" /></a>

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/echoice2)](https://CRAN.R-project.org/package=echoice2)
[![r-universe](https://ninohardt.r-universe.dev/badges/echoice2)](https://ninohardt.r-universe.dev/echoice2)
[![CRAN checks](https://badges.cranchecks.info/worst/echoice2.svg)](https://cran.r-project.org/web/checks/check_results_echoice2.html)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/echoice2)](https://CRAN.R-project.org/package=echoice2)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

## Overview

`echoice2` implements Bayesian choice models with economic foundations in R. It is designed around two core principles:

1. **Tidy, flexible data handling** compatible with `dplyr` and the tidyverse, general enough to support discrete and volumetric choice experiments as well as purchase histories (with varying numbers of tasks per respondent and alternatives per task).
2. **Speed and mixing**, with all core likelihoods, analytical gradients, MCMC samplers (Hamiltonian Monte Carlo by default, plus Barker and random-walk Metropolis-Hastings), and demand simulators written in C++ via [Rcpp](https://www.rcpp.org/) / `RcppArmadillo` and parallelized with [OpenMP](https://www.openmp.org/).

See [NEWS.md](NEWS.md) for the release history and changelog.

## Installation

Install the released version from CRAN:

```r
install.packages("echoice2")
```

Or install pre-built development binaries from [R-universe](https://ninohardt.r-universe.dev/echoice2) (no compiler required):

```r
install.packages("echoice2", repos = c("https://ninohardt.r-universe.dev", "https://cloud.r-project.org"))
```

Or compile the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("ninohardt/echoice2", build_vignettes = TRUE)
```

<details>
<summary>Platform notes for installing from source</summary>

- **Linux:** Should compile out of the box with a standard C++ toolchain.
- **Windows:** Install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) first.
- **macOS:** Install Xcode Command Line Tools. CRAN macOS binaries are compiled without OpenMP; for multi-threaded execution, build from source with an OpenMP-enabled compiler.

</details>

## Implemented Models

| Model family | Variant | Estimation | Demand simulation | Log-likelihood | Errors |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Discrete choice (HMNL)** | Standard | `dd_est_hmnl()` | `dd_dem()` | `dd_LL()` | EV1 |
| | Conjunctive & price screening | `dd_est_hmnl_screen()` | `dd_dem_sr()` | `dd_LL_sr()` | EV1 |
| **Volumetric demand (MDCEV / VDM)** | Standard | `vd_est_vdm()` | `vd_dem_vdm()` | `vd_LL_vdm()` | EV1, Normal |
| | Conjunctive & price screening | `vd_est_vdm_screen()` | `vd_dem_vdm_screen()` | `vd_LL_vdm_screen()` | EV1, Normal |
| | Set-size variation (linear / quadratic) | `vd_est_vdm_ss()` | `vd_dem_vdm_ss()` | `vd_LL_vdmss()` | EV1 |

**Naming convention:**

- `dd_*` — discrete demand (HMNL) functions
- `vd_*` — volumetric demand functions
- `ec_*` — model-agnostic helpers (summaries, diagnostics, demand curves, list-of-lists import)
- `*_est_*` / `*_dem_*` / `*_LL_*` — estimation, demand prediction, and log-likelihood evaluation

## Quick Start

`echoice2` ships with `icecream`, an example dataset from a volumetric conjoint study with 300 respondents:

```r
library(echoice2)

data(icecream)
head(icecream)
#> # A tibble: 6 × 8
#>      id  task   alt     x     p Brand     Flavor      Size 
#>   <int> <int> <int> <dbl> <dbl> <fct>     <fct>       <ord>
#> 1     1     1     1     8 0.998 Store     Neapolitan  16   
#> 2     1     1     2     0 0.748 Store     VanillaBean 16   
#> 3     1     1     3     0 1.25  BenNJerry Oreo        16   
#> 4     1     1     4     0 0.748 BenNJerry Neapolitan  16   
#> 5     1     1     5     0 2.49  HaagenDa  RockyRoad   4    
#> 6     1     1     6     0 1.25  HaagenDa  Oreo        16
```

Input data frames/tibbles must contain:

- `id` (`integer`): respondent identifier
- `task` (`integer`): choice task number
- `alt` (`integer`): alternative index within each task
- `x` (`double`): quantity purchased (or 0/1 indicator for discrete choice)
- `p` (`double`): price
- one or more factor columns defining product attributes

### Estimation

Fit a hierarchical volumetric demand model with `vd_est_vdm()`. All estimation functions default to preconditioned Hamiltonian Monte Carlo (`sampler = "hmc"`), with `"barker"` and `"rwmh"` also available; volumetric estimators also accept `min_osg` to control the minimum outside-good expenditure floor (default `NULL` uses a scale-invariant `0.001 * maxspent`).

```r
set.seed(123)
est_icecream <- icecream %>% vd_est_vdm(R = 10000, cores = 4)
#> Using 4 cores
#>  MCMC in progress 
#> MCMC complete
#>  Total Time Elapsed: 0.53 minutes
```

Summarize upper-level parameter estimates with `ec_estimates_MU()`:

```r
est_icecream %>% ec_estimates_MU()
#> # A tibble: 21 × 12
#>    attribute lvl         par       mean    sd `CI-5%` `CI-95%` sig   model error
#>    <chr>     <chr>       <chr>    <dbl> <dbl>   <dbl>    <dbl> <lgl> <chr> <chr>
#>  1 <NA>      <NA>        int    -3.77   0.269  -4.02   -3.50   TRUE  VD-c… EV1  
#>  2 Brand     BlueBell    Brand… -0.649  0.126  -0.868  -0.458  TRUE  VD-c… EV1  
#>  3 Brand     BlueBunny   Brand… -0.589  0.126  -0.799  -0.388  TRUE  VD-c… EV1  
#>  4 Brand     Breyers     Brand…  0.0594 0.126  -0.120   0.228  FALSE VD-c… EV1  
#>  5 Brand     Dryers      Brand… -0.476  0.128  -0.687  -0.291  TRUE  VD-c… EV1  
#>  6 Brand     HaagenDa    Brand… -0.201  0.129  -0.376  -0.0430 TRUE  VD-c… EV1  
#>  7 Brand     Store       Brand… -0.500  0.135  -0.730  -0.289  TRUE  VD-c… EV1  
#>  8 Flavor    ChocChip    Flavo… -0.121  0.151  -0.364   0.0933 FALSE VD-c… EV1  
#>  9 Flavor    ChocDough   Flavo… -0.272  0.163  -0.548  -0.0190 TRUE  VD-c… EV1  
#> 10 Flavor    CookieCream Flavo… -0.351  0.155  -0.606  -0.0955 TRUE  VD-c… EV1  
#> # ℹ 11 more rows
#> # ℹ 2 more variables: reference_lvl <chr>, parameter <chr>
```

### Demand Prediction

Generate posterior demand draws with `vd_dem_vdm()`. Posterior draws are kept in a single list-column `.demdraws`, letting you aggregate before taking posterior summaries:

```r
dempres_icecream <- icecream %>%
  vd_dem_vdm(est = est_icecream, cores = 4)
#> Using 4 cores

dempres_icecream
#> # A tibble: 39,600 × 9
#>       id  task   alt     x     p Brand     Flavor      Size  .demdraws    
#>  * <int> <int> <int> <dbl> <dbl> <fct>     <fct>       <ord> <list>       
#>  1     1     1     1     8 0.998 Store     Neapolitan  16    <dbl [1,000]>
#>  2     1     1     2     0 0.748 Store     VanillaBean 16    <dbl [1,000]>
#>  3     1     1     3     0 1.25  BenNJerry Oreo        16    <dbl [1,000]>
#>  4     1     1     4     0 0.748 BenNJerry Neapolitan  16    <dbl [1,000]>
#>  5     1     1     5     0 2.49  HaagenDa  RockyRoad   4     <dbl [1,000]>
#>  6     1     1     6     0 1.25  HaagenDa  Oreo        16    <dbl [1,000]>
#>  7     1     1     7     0 1.12  BlueBunny Oreo        16    <dbl [1,000]>
#>  8     1     1     8     0 1.99  BlueBunny Neapolitan  4     <dbl [1,000]>
#>  9     1     1     9     0 0.622 Breyers   RockyRoad   16    <dbl [1,000]>
#> 10     1     1    10     0 3.49  Breyers   Vanilla     4     <dbl [1,000]>
#> # ℹ 39,590 more rows
```

Aggregate (e.g., by respondent `id`) with `ec_dem_aggregate()` and summarize posterior moments and credible intervals with `ec_dem_summarise()`:

```r
dempres_icecream %>%
  ec_dem_aggregate("id") %>%
  ec_dem_summarise()
#> # A tibble: 300 × 6
#>       id .demdraws     `E(demand)` `S(demand)` `CI-5%` `CI-95%`
#>    <int> <list>              <dbl>       <dbl>   <dbl>    <dbl>
#>  1     1 <dbl [1,000]>        38.9       11.6    20.9      59.5
#>  2     2 <dbl [1,000]>       103.        30.0    56.1     155. 
#>  3     3 <dbl [1,000]>        30.3        5.40   21.3      39.0
#>  4     4 <dbl [1,000]>        93.9       31.1    50.0     150. 
#>  5     5 <dbl [1,000]>        33.3       16.7    10.8      64.2
#>  6     6 <dbl [1,000]>        15.3        7.20    5.09     28.1
#>  7     7 <dbl [1,000]>        70.7       14.5    50.1      97.1
#>  8     8 <dbl [1,000]>        50.9       19.0    23.3      84.8
#>  9     9 <dbl [1,000]>        12.5        4.00    6.39     19.8
#> 10    10 <dbl [1,000]>        39.0       10.1    22.6      55.6
#> # ℹ 290 more rows
```

## References

- Allenby, G. M., Hardt, N., & Rossi, P. E. (2019). *Economic Foundations of Conjoint Analysis*. In Handbook of the Economics of Marketing (Vol. 1, pp. 151–192). [doi:10.1016/bs.hem.2019.04.002](https://doi.org/10.1016/bs.hem.2019.04.002)
- Kim, J., Hardt, N., Kim, J. B., & Allenby, G. M. (2022). *Conjunctive screening in volumetric choice*. International Journal of Research in Marketing. [doi:10.1016/j.ijresmar.2022.04.001](https://doi.org/10.1016/j.ijresmar.2022.04.001)
- Hardt, N., & Kurz, P. (2020). *Set-size variation in volumetric choice models*. [doi:10.2139/ssrn.3418383](https://doi.org/10.2139/ssrn.3418383)

## Contributing & Roadmap

**Looking for co-developers!** Issues and pull requests are welcome at [github.com/ninohardt/echoice2](https://github.com/ninohardt/echoice2/issues).

Planned additions include upper-level covariates, effects coding, and continuous attributes.
