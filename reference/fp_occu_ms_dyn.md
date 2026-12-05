# Fit a dynamic multispecies false-positive occupancy model

Fits the dynamic (multi-season) occupancy model of
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
to several species at once, with the observation model of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md).
The occupancy of each site and species follows a two-state chain over
the seasons; the coefficients of initial occupancy, colonization and
extinction of each species are drawn from normal distributions of the
community, one per coefficient, as the occupancy coefficients of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md).

## Usage

``` r
fp_occu_ms_dyn(
  data,
  psi1 = ~1,
  col = ~1,
  ext = ~1,
  det = ~1,
  fp = ~1,
  random_recorder = !is.null(data$recorder),
  ver = ~1,
  priors = fp_priors(),
  by_species = character(),
  random_fp = FALSE,
  fp_group = NULL,
  random_ver = FALSE,
  centered = "auto",
  centered_occ = "auto",
  chains = 4,
  parallel_chains = chains,
  threads_per_chain = "auto",
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.95,
  seed = NULL,
  refresh = NULL,
  ...
)

# S3 method for class 'fp_occu_ms_dyn'
print(x, digits = 3, ...)

# S3 method for class 'fp_occu_ms_dyn'
summary(object, prob = 0.95, ...)

# S3 method for class 'fp_occu_ms_dyn'
as_draws_df(x, ...)
```

## Arguments

- data:

  An `fp_data` object with species and season columns; see the
  `species`, `season` and `season_covs` arguments of
  [`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md).

- psi1, col, ext:

  One-sided formulas for initial occupancy, colonization and extinction,
  as in
  [`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md):
  `psi1` may use site covariates and covariates of the first season,
  `col` and `ext` site and season covariates. Each coefficient varies by
  species around a community mean. All three keep their intercept.

- det, fp, random_recorder, ver, priors, by_species:

  As in
  [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md);
  `det`, `fp` and `ver` may also use season covariates. The detection
  intercept and the false-positive gap vary by species.

- random_fp, fp_group, random_ver:

  As in
  [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
  with sites in place of site-seasons: the effects belong to each site
  and species (or group of sites and species) and are shared by the
  seasons, as the site effects of
  [`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md).
  `fp_group` names a column of the sites table.

- centered, centered_occ:

  As in
  [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md);
  `centered_occ` applies to the coefficients of initial occupancy,
  colonization and extinction. `"auto"` applies the rule of
  [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
  with the site-seasons in place of the sites (dates filled in by
  [`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md)
  included): both centred with at least 20 species and 100 site-seasons.
  The rule was calibrated on
  [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
  not on this model. With many occasions per species, the centred form
  took 28 leapfrog steps per iteration where the non-centred form took
  812, on 20 simulated species with the design of the `curiango` data
  (`dev/ms-dyn/README.md` in the source repository).

- chains, parallel_chains, threads_per_chain, iter_warmup,
  iter_sampling, adapt_delta, seed, refresh, ...:

  Passed to the sampler, as in
  [`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md).
  The likelihood is summed over sites in parallel on `threads_per_chain`
  threads, each site with all its species and seasons.

- x, object:

  An `fp_occu_ms_dyn` object.

- digits:

  Number of digits to print.

- prob:

  Width of the equal-tailed credible interval.

## Value

An object of class `fp_occu_ms_dyn`, a list with `fit`, `draws`
(readable names: see Details), `stan_data`, `formulas` (`psi1`, `col`,
`ext`, `det`, `fp`, `ver`), `design`, `data`, `by_species`, `random_fp`,
`fp_group`, `random_ver`, `random_recorder`, `priors`, `centered`,
`centered_occ`, `sampler`, `diagnostics` and `call`. Its methods are
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`as_draws_df()`](https://mc-stan.org/posterior/reference/draws_df.html).

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.fp_occu`, as for
[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md).

## Details

**Output names.** The observation model has the names of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md).
The community means of the coefficients are `psi1_<term>`, `col_<term>`
and `ext_<term>`, as in
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md);
their standard deviations among species are `sd_psi1_<term>`,
`sd_col_<term>` and `sd_ext_<term>`; and the coefficients of each
species carry its name in brackets: `psi1_<term>[species]`,
`col_<term>[species]` and `ext_<term>[species]`. All are on the logit
scale; colonization and extinction are probabilities per transition
between consecutive seasons. `log_lik[i]` in the backend fit is the
log-likelihood of one site and species over all its seasons, sites
first.

**Seasons.** As in
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md),
the seasons are those of the data, with the dates between them filled in
when the season column holds dates; site-seasons without data enter only
through the transitions.

**Rare species.** In simulations of 12 species at 80 sites over 5
seasons (`dev/ms-dyn/README.md`), the initial occupancy and colonization
of two rare species with few detections, most of them false positives,
were recovered, but their extinction was shrunk towards the community
mean (bias -0.42 on the logit scale, 90% intervals covering the truth in
83% of fits).

**Outputs.**
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
(one row per site, season and species),
[`fp_richness()`](https://provetelab.org/crywolf/reference/fp_richness.md)
(one row per site-season),
[`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md) and
[simulate()](https://provetelab.org/crywolf/reference/simulate.fp_occu_ms_dyn.md)
run the code of
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
species by species, with the values of each species in the same
posterior draws: the states of each species are drawn over seasons by
forward filtering, backward sampling, so that richness keeps the joint
posterior of the species.
[`simulate_fp_ms_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_ms_dyn.md)
simulates data from known values.

## Experimental

This function is experimental (new after 2.3.0): its arguments, names
and results may change in a minor version. It has the observation
options of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
and both designs (multiple methods and observation confirmation), but
not runs of detections (`markov`) or site effects on true detection
(`random_det`). See
[crywolf-api](https://provetelab.org/crywolf/reference/crywolf-api.md).

## See also

[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md),
[`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md),
[`simulate_fp_ms_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_ms_dyn.md)

## Examples

``` r
# \donttest{
s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 40, nseason = 3, seed = 1)
m <- fp_occu_ms_dyn(s$data, psi1 = ~ x, col = ~ rain, ext = ~ x,
                    chains = 2, threads_per_chain = 1)
#> Parametrization (4 species at 120 site-seasons): centered = FALSE, centered_occ = FALSE; see ?fp_occu_ms_dyn.
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 1 finished in 28.4 seconds.
#> Chain 2 finished in 31.3 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 29.8 seconds.
#> Total execution time: 31.4 seconds.
#> 
m
#> Dynamic multispecies Bayesian false-positive occupancy model (multiple-methods design, experimental)
#> 
#>   initial occupancy: ~x by species
#>   colonization:      ~rain by species
#>   extinction:        ~x by species
#>   true detection:    ~1 (intercept by species)  
#>   false positive:    ~1 (gap by species)   
#>   data:              4 species at 40 sites over 3 seasons, 1920 automated and 160 verified occasions
#> 
#>              variable     mean     sd   lower   upper rhat ess_bulk ess_tail
#>       det_(Intercept)  0.12199 0.3959 -0.6362  0.9998 1.00     1019     1045
#>  verified_(Intercept)  1.54110 0.3142  0.9593  2.1984 1.00     3125     1514
#>            p_verified  0.81909 0.0453  0.7230  0.9001 1.00     3125     1514
#>               p11_ref  0.52911 0.0930  0.3461  0.7310 1.00     1019     1045
#>        fp_(Intercept) -2.60160 0.7014 -4.1323 -1.2456 1.01     1223     1211
#>                fp_gap  2.72359 0.5719  1.6959  4.0909 1.00     1080     1131
#>               p10_ref  0.08220 0.0536  0.0158  0.2235 1.01     1223     1211
#>    sd_det_(Intercept)  0.71200 0.3284  0.3044  1.5623 1.00     1100     1347
#>         sd_log_fp_gap  0.42560 0.3312  0.0221  1.2905 1.01      631      639
#>      psi1_(Intercept)  0.06419 0.5562 -1.0561  1.1850 1.00     1241     1071
#>                psi1_x  0.24645 0.2990 -0.3370  0.8521 1.00     1715     1363
#>   sd_psi1_(Intercept)  1.05151 0.4427  0.3733  2.1053 1.00     1198     1282
#>             sd_psi1_x  0.30833 0.2823  0.0126  1.0571 1.01     1170     1223
#>       col_(Intercept) -1.05007 0.4719 -2.0511 -0.1177 1.00     1667     1330
#>              col_rain -0.00818 0.4150 -0.8204  0.7737 1.00     1632     1232
#>    sd_col_(Intercept)  0.69661 0.4650  0.0526  1.8514 1.00     1071      995
#>           sd_col_rain  0.44637 0.3839  0.0160  1.4171 1.00     1130     1007
#>       ext_(Intercept) -0.86735 0.4060 -1.6430  0.0405 1.00     1180      759
#>                 ext_x  0.39351 0.3628 -0.3034  1.1539 1.00     1664     1079
#>    sd_ext_(Intercept)  0.42520 0.3808  0.0142  1.4642 1.00      966     1127
#>              sd_ext_x  0.37456 0.3393  0.0162  1.3125 1.00      941      983
#> 
#>   Values of each species in summary().
#> 
#>   Sampler: 0 divergent transitions, max R-hat 1.008, min bulk/tail ESS 631/639
head(fp_richness(m))
#>   site          x season       rain richness richness_lower richness_upper
#> 1    1 -0.8103155      1 -0.1645236   3.0145              3              3
#> 2    1 -0.8103155      2 -0.5686687   2.6860              2              3
#> 3    1 -0.8103155      3 -0.5059575   3.1700              2              4
#> 4    2  0.1033276      1 -0.2533617   3.2405              3              4
#> 5    2  0.1033276      2 -0.1351786   3.2905              3              4
#> 6    2  0.1033276      3  1.3430388   2.8790              2              4
#>   richness_psi detected verified
#> 1     1.910628        3        0
#> 2     2.009767        2        0
#> 3     2.041282        4        0
#> 4     2.096274        4        0
#> 5     1.958062        4        0
#> 6     1.907633        4        0
# }
```
