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
2. **Speed**, with all core likelihoods, MCMC samplers, and demand simulators written in C++ via [Rcpp](https://www.rcpp.org/) / `RcppArmadillo` and parallelized with [OpenMP](https://www.openmp.org/).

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
| | Set-size variation (linear / quadratic) | `vd_est_vdm_ss()` | `vd_dem_vdm_ss()` | `vd_LL_vdmss()` (linear) | EV1 |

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

Fit a hierarchical volumetric demand model with `vd_est_vdm()` (for production runs, use at least `R = 100000` draws):

```r
set.seed(123)
est_icecream <- icecream %>% vd_est_vdm(R = 10000, cores = 4)
#> Using 4 cores
#>  MCMC in progress 
#> MCMC complete
#>  Total Time Elapsed: 0.10 minutes
```

Summarize upper-level parameter estimates with `ec_estimates_MU()`:

```r
est_icecream %>% ec_estimates_MU()
#> # A tibble: 21 × 12
#>    attribute lvl        par       mean     sd `CI-5%` `CI-95%` sig   model error
#>    <chr>     <chr>      <chr>    <dbl>  <dbl>   <dbl>    <dbl> <lgl> <chr> <chr>
#>  1 <NA>      <NA>       int   -3.33    0.567   -3.69   -2.76   TRUE  VD-c… EV1  
#>  2 Brand     BlueBell   Bran… -0.579   0.151   -0.797  -0.351  TRUE  VD-c… EV1  
#>  3 Brand     BlueBunny  Bran… -0.507   0.125   -0.691  -0.301  TRUE  VD-c… EV1  
#>  4 Brand     Breyers    Bran…  0.00383 0.0881  -0.145   0.150  FALSE VD-c… EV1  
#>  5 Brand     Dryers     Bran… -0.406   0.103   -0.545  -0.239  TRUE  VD-c… EV1  
#>  6 Brand     HaagenDa   Bran… -0.200   0.0677  -0.313  -0.0856 TRUE  VD-c… EV1  
#>  7 Brand     Store      Bran… -0.492   0.133   -0.688  -0.285  TRUE  VD-c… EV1  
#>  8 Flavor    ChocChip   Flav… -0.230   0.104   -0.382  -0.0420 TRUE  VD-c… EV1  
#>  9 Flavor    ChocDough  Flav… -0.372   0.127   -0.566  -0.147  TRUE  VD-c… EV1  
#> 10 Flavor    CookieCre… Flav… -0.431   0.134   -0.648  -0.200  TRUE  VD-c… EV1  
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
#>  1     1 <dbl [1,000]>        39.3       13.6    19.3      64.3
#>  2     2 <dbl [1,000]>       103.        31.6    56.6     156. 
#>  3     3 <dbl [1,000]>        28.6        5.73   19.0      37.9
#>  4     4 <dbl [1,000]>        95.7       35.1    46.0     153. 
#>  5     5 <dbl [1,000]>        34.3       18.9    11.1      76.1
#>  6     6 <dbl [1,000]>        15.7        8.74    5.50     31.5
#>  7     7 <dbl [1,000]>        74.5       21.7    49.2     117. 
#>  8     8 <dbl [1,000]>        52.0       20.6    23.2      93.3
#>  9     9 <dbl [1,000]>        14.9        3.55    9.53     20.7
#> 10    10 <dbl [1,000]>        37.9       10.5    21.3      55.6
#> # ℹ 290 more rows
```

## References

- Allenby, G. M., Hardt, N., & Rossi, P. E. (2019). *Economic Foundations of Conjoint Analysis*. In Handbook of the Economics of Marketing (Vol. 1, pp. 151–192). [doi:10.1016/bs.hem.2019.04.002](https://doi.org/10.1016/bs.hem.2019.04.002)
- Kim, J., Hardt, N., Kim, J. B., & Allenby, G. M. (2022). *Conjunctive screening in volumetric choice*. International Journal of Research in Marketing. [doi:10.1016/j.ijresmar.2022.04.001](https://doi.org/10.1016/j.ijresmar.2022.04.001)
- Hardt, N., & Kurz, P. (2020). *Set-size variation in volumetric choice models*. [doi:10.2139/ssrn.3418383](https://doi.org/10.2139/ssrn.3418383)

## Contributing & Roadmap

**Looking for co-developers!** Issues and pull requests are welcome at [github.com/ninohardt/echoice2](https://github.com/ninohardt/echoice2/issues).

Planned additions include upper-level covariates, effects coding, continuous attributes, and gradient-based MCMC samplers.
