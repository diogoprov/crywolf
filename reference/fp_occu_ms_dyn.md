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
  (centred with at least 20 species and 100 sites), counting for
  `centered` the site-seasons (dates filled in by
  [`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md)
  included) and for `centered_occ` the sites: initial occupancy is
  informed by the first season alone, and colonization and extinction by
  the transitions between seasons. In simulations with 20 species, 80
  sites and 5 seasons, centring the occupancy coefficients as well gave
  divergent transitions in 80 to 95% of the fits, and none without
  (`dev/ms-dyn-sim/README.md` in the source repository). With many
  occasions per species, the centred form took 28 leapfrog steps per
  iteration where the non-centred form took 812, on 20 simulated species
  with the design of the `curiango` data (`dev/ms-dyn/README.md` in the
  source repository).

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
#> Parametrization (4 species at 40 sites and 120 site-seasons): centered = FALSE, centered_occ = FALSE; see ?fp_occu_ms_dyn.
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 1 finished in 26.3 seconds.
#> Chain 2 finished in 27.4 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 26.8 seconds.
#> Total execution time: 27.5 seconds.
#> 
m
#> Dynamic multispecies Bayesian false-positive occupancy model (multiple-methods design, experimental)
#> 
#>   initial occupancy: ~x by species
#>   colonization:      ~rain by species
#>   extinction:        ~x by species
#>   true detection:    ~1 (intercept by species)  
#>   false positive:    ~1 (gap by species)   
#>   data:              4 species at 40 sites over 3 seasons, 1920 automated and 200 verified occasions
#> 
#>              variable    mean     sd    lower  upper  rhat ess_bulk ess_tail
#>       det_(Intercept) -0.2590 0.2934 -0.82838  0.371 1.003      821     1124
#>  verified_(Intercept)  1.1970 0.2566  0.72459  1.718 1.000     2655     1335
#>            p_verified  0.7649 0.0453  0.67362  0.848 1.000     2655     1335
#>               p11_ref  0.4368 0.0703  0.30399  0.592 1.003      821     1124
#>        fp_(Intercept) -3.7389 0.9431 -5.82645 -2.016 1.002     1594     1281
#>                fp_gap  3.4799 0.8972  1.83088  5.431 1.000     1678     1082
#>               p10_ref  0.0332 0.0313  0.00294  0.118 1.002     1594     1281
#>    sd_det_(Intercept)  0.5574 0.2863  0.20052  1.280 1.003      889     1316
#>         sd_log_fp_gap  0.6398 0.4407  0.10201  1.801 1.000     1394     1260
#>      psi1_(Intercept)  0.0485 0.6419 -1.27175  1.257 1.001      974     1130
#>                psi1_x  0.4340 0.3543 -0.27576  1.182 1.002     1485      998
#>   sd_psi1_(Intercept)  1.3124 0.4365  0.64945  2.308 1.001     1279     1367
#>             sd_psi1_x  0.3811 0.3359  0.01650  1.309 1.000      987     1253
#>       col_(Intercept) -0.9943 0.3522 -1.71201 -0.270 0.999     1581     1226
#>              col_rain -0.4784 0.3530 -1.17029  0.176 1.000     1944     1407
#>    sd_col_(Intercept)  0.3580 0.3271  0.00946  1.206 1.001      979      840
#>           sd_col_rain  0.3614 0.3271  0.01139  1.262 1.001     1120      803
#>       ext_(Intercept) -2.0554 0.4987 -3.07679 -1.104 1.001     1489     1204
#>                 ext_x  0.7274 0.5227 -0.43952  1.698 1.000     1394     1088
#>    sd_ext_(Intercept)  0.6250 0.5024  0.02979  1.858 1.003      794     1040
#>              sd_ext_x  0.5564 0.4525  0.01356  1.697 1.001     1002      953
#> 
#>   Values of each species in summary().
#> 
#>   Sampler: 0 divergent transitions, max R-hat 1.003, min bulk/tail ESS 794/803
head(fp_richness(m))
#>   site          x season       rain richness richness_lower richness_upper
#> 1    1 -0.8103155      1 -0.1645236   2.0140              2              2
#> 2    1 -0.8103155      2 -0.5686687   2.0225              2              3
#> 3    1 -0.8103155      3 -0.5059575   2.0880              2              3
#> 4    2  0.1033276      1 -0.2533617   3.0305              2              4
#> 5    2  0.1033276      2 -0.1351786   2.8825              1              4
#> 6    2  0.1033276      3  1.3430388   3.8340              3              4
#>   richness_psi detected verified
#> 1     1.869539        2        0
#> 2     2.427605        2        0
#> 3     2.740139        2        0
#> 4     2.156159        4        0
#> 5     2.404631        1        0
#> 6     2.388682        4        0
# }
```
