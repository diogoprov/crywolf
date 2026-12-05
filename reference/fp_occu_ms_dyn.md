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
  priors = fp_priors(),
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

- det, fp, random_recorder, priors:

  As in
  [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md);
  `det` and `fp` may also use season covariates. The detection intercept
  and the false-positive gap vary by species.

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
`ext`, `det`, `fp`), `design`, `data`, `random_recorder`, `priors`,
`centered`, `centered_occ`, `sampler`, `diagnostics` and `call`. Its
methods are [`print()`](https://rdrr.io/r/base/print.html),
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

## Experimental

This function is experimental (new after 2.3.0): its arguments, names
and results may change in a minor version. It has no
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md),
[`fp_richness()`](https://provetelab.org/crywolf/reference/fp_richness.md),
[`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md) or
[`simulate()`](https://rdrr.io/r/stats/simulate.html) method yet, and
none of the observation options of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
beyond the recorder effect (`by_species`, `random_fp`, `fp_group`,
`random_ver`, `ver`), nor the observation-confirmation design. See
[crywolf-api](https://provetelab.org/crywolf/reference/crywolf-api.md).

## See also

[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md),
[`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md)

## Examples

``` r
# \donttest{
s <- simulate_fp_ms(nspecies = 3, nsite = 40, seed = 1)
# two copies of the same detections as two seasons, to show the call
a <- rbind(transform(s$data$auto, season = 1), transform(s$data$auto, season = 2))
v <- rbind(transform(s$data$verified, season = 1),
           transform(s$data$verified, season = 2))
d <- fp_data(a, s$data$sites, v, season = "season", species = s$data$species)
m <- fp_occu_ms_dyn(d, psi1 = ~ x, random_recorder = FALSE,
                    chains = 2, threads_per_chain = 1)
#> Parametrization (3 species at 80 site-seasons): centered = FALSE, centered_occ = FALSE; see ?fp_occu_ms_dyn.
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 1 finished in 9.7 seconds.
#> Chain 2 finished in 10.0 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 9.9 seconds.
#> Total execution time: 10.2 seconds.
#> 
m
#> Dynamic multispecies Bayesian false-positive occupancy model (experimental)
#> 
#>   initial occupancy: ~x by species
#>   colonization:      ~1 by species
#>   extinction:        ~1 by species
#>   true detection:    ~1 (intercept by species)  
#>   false positive:    ~1 (gap by species) 
#>   data:              3 species at 40 sites over 2 seasons, 2400 automated and 216 verified occasions
#> 
#>              variable     mean     sd   lower   upper  rhat ess_bulk ess_tail
#>       det_(Intercept)  0.05343 0.4695 -0.8916  1.0939 1.003      876     1055
#>  verified_(Intercept)  0.76266 0.1929  0.4014  1.1476 1.000     2994     1317
#>            p_verified  0.68048 0.0415  0.5990  0.7591 1.000     2994     1317
#>               p11_ref  0.51263 0.1087  0.2908  0.7491 1.003      876     1055
#>        fp_(Intercept) -1.90895 0.5987 -3.2681 -0.7486 1.001      842      902
#>                fp_gap  1.96238 0.3750  1.2867  2.9159 0.999      830      759
#>               p10_ref  0.14299 0.0705  0.0367  0.3211 1.001      842      902
#>    sd_det_(Intercept)  0.78416 0.3883  0.2950  1.7753 1.001     1279     1279
#>         sd_log_fp_gap  0.25745 0.2575  0.0149  0.9886 1.001      625     1181
#>      psi1_(Intercept)  0.00158 0.4204 -0.8504  0.8782 1.001     1440     1199
#>                psi1_x -0.90128 0.4226 -1.7780 -0.0633 1.001     1422     1138
#>   sd_psi1_(Intercept)  0.55592 0.4130  0.0255  1.5546 1.003      829      825
#>             sd_psi1_x  0.50863 0.4181  0.0189  1.5821 1.000      817     1182
#>       col_(Intercept) -3.37175 0.9480 -5.1399 -1.4374 1.003     1803     1282
#>    sd_col_(Intercept)  0.85025 0.6698  0.0318  2.4710 1.001     1072      977
#>       ext_(Intercept) -3.40999 0.9258 -5.2238 -1.5656 1.001     1600     1206
#>    sd_ext_(Intercept)  0.81860 0.6487  0.0269  2.4673 1.000      948      993
#> 
#>   Values of each species in summary().
#> 
#>   Sampler: 0 divergent transitions, max R-hat 1.003, min bulk/tail ESS 625/759
# }
```
