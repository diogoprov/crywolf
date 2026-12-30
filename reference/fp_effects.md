# Marginal effect of a covariate

Posterior of the occupancy probability (or the false-positive rate)
along one covariate, with the other covariates of that process held at
their means (numeric) or first level (factors) over the sites.

## Usage

``` r
fp_effects(
  object,
  covariate,
  process = c("occ", "fp"),
  values = NULL,
  transform = NULL,
  prob = 0.95
)

# S3 method for class 'fp_effects'
plot(x, xlab = x$covariate[1], ...)
```

## Arguments

- object:

  An `fp_occu`, `fp_occu_rn` or `fp_occu_ms` object, or, with
  `process = "fp"` only, an `fp_occu_dyn` or `fp_occu_ms_dyn` object
  (see Details).

- covariate:

  Name of a covariate of the process.

- process:

  `"occ"` (default) or `"fp"`.

- values:

  Values of the covariate, on the scale used in the model. The default
  spans its observed range in 100 steps, or takes every level of a
  factor.

- transform:

  Optional function that maps model-scale values to the scale shown on
  the x axis, for covariates standardized or transformed before fitting;
  for a covariate standardized with
  [`base::scale()`](https://rdrr.io/r/base/scale.html),
  `function(z) z * sd(raw) + mean(raw)`.

- prob:

  Width of the credible interval.

- x:

  An `fp_effects` object.

- xlab:

  Label of the x axis.

- ...:

  Unused.

## Value

A data frame of class `fp_effects` with the covariate value (`value`,
model scale), the value shown on the plot (`x`), and the posterior mean
and interval of the probability;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it.

## Details

For a Royle-Nichols model
([`fp_occu_rn()`](https://provetelab.org/crywolf/reference/fp_occu_rn.md)),
the occupancy probability is \\\psi = 1 - e^{-\lambda}\\, computed for
each posterior draw from the covariates of log abundance. With
`random_abund = TRUE` the curve is for a site whose effect on log
abundance is 0, like `psi` in
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md).

For a multispecies model
([`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
and the false-positive rate of
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md))
the curve uses the community-level coefficients (`occ_*` or `fp_*`), not
those of any one species; for fits of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
[`predict.fp_occu_ms()`](https://provetelab.org/crywolf/reference/predict.fp_occu_ms.md)
gives the curve of each species.

Random effects on the false-positive rate (`random_fp`, `fp_group`) are
set to 0 in the curve for `process = "fp"`.

In the dynamic models occupancy changes from season to season through
initial occupancy, colonization and extinction, so there is no single
curve for `process = "occ"`;
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
gives the occupancy probability of each site and season.
`process = "fp"` needs a formula without season covariates
(`season_covs` of
[`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md)).

## See also

[`predict.fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)

## Examples

``` r
# \donttest{
sim <- simulate_fp(nsite = 200, nocc = 10, seed = 1)
m <- fp_occu(sim$data, occ = ~ x, fp = ~ x, random_recorder = FALSE,
             chains = 2, threads_per_chain = 1)
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 2 finished in 23.2 seconds.
#> Chain 1 finished in 23.5 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 23.3 seconds.
#> Total execution time: 23.6 seconds.
#> 
plot(fp_effects(m, "x"))

plot(fp_effects(m, "x", process = "fp"))

# }
```
