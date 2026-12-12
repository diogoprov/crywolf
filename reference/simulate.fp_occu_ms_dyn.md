# Simulate data from a fitted dynamic multispecies model

Generates new detections from an
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
fit, keeping the structure of the original data (sites, seasons,
occasions and their covariates, recorders, which site-seasons were
verified), as
[`simulate.fp_occu_dyn()`](https://provetelab.org/crywolf/reference/simulate.fp_occu_dyn.md)
does for one species. The states of each species are drawn anew over
seasons, from its initial occupancy, colonization and extinction.
**Experimental**, as
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md).

## Usage

``` r
# S3 method for class 'fp_occu_ms_dyn'
simulate(object, nsim = 1, seed = NULL, truth = c("mean", "posterior"), ...)
```

## Arguments

- object:

  An `fp_occu_ms_dyn` object.

- nsim:

  Number of datasets.

- seed:

  Optional integer seed.

- truth:

  Parameter values to simulate from: `"mean"` (default) uses the
  posterior means for every dataset; `"posterior"` uses a different
  random posterior draw for each dataset, which carries the uncertainty
  of the fit into the simulations.

- ...:

  Unused.

## Value

A list of `nsim` elements, each a list with `data` (an `fp_data` object
with the structure, the species and the season columns of the original
data) and `truth`: `pars`, the generating values of each species named
as in
[`simulate.fp_occu_dyn()`](https://provetelab.org/crywolf/reference/simulate.fp_occu_dyn.md)
with the species in brackets (`psi1_(Intercept)[species]`,
`col_(Intercept)[species]`, ...); `z`, the latent states, an array of
sites by seasons by species; `p10_site`, the false-positive rate of each
site-season (rows, site by site with the seasons in order) and species
(columns); and `p10_bar`, its mean for each species. All the species of
a dataset take their values from the same posterior draw (or from the
posterior means).

## See also

[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md),
[`simulate_fp_ms_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_ms_dyn.md)

## Examples

``` r
# \donttest{
s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 40, nseason = 3, seed = 1)
m <- fp_occu_ms_dyn(s$data, chains = 2, threads_per_chain = 1)
#> Parametrization (4 species at 40 sites and 120 site-seasons): centered = FALSE, centered_occ = FALSE; see ?fp_occu_ms_dyn.
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 1 finished in 22.7 seconds.
#> Chain 2 finished in 23.7 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 23.2 seconds.
#> Total execution time: 23.8 seconds.
#> 
new <- simulate(m, nsim = 2, seed = 1)
new[[1]]$truth$pars
#>     psi1_(Intercept)[sp1]      col_(Intercept)[sp1]      ext_(Intercept)[sp1] 
#>                0.98138094               -0.86998980               -1.53783316 
#>      det_(Intercept)[sp1] verified_(Intercept)[sp1]       fp_(Intercept)[sp1] 
#>               -0.16525271                1.21677775               -7.82247578 
#>     psi1_(Intercept)[sp2]      col_(Intercept)[sp2]      ext_(Intercept)[sp2] 
#>               -1.55361533               -0.83538849               -1.81929597 
#>      det_(Intercept)[sp2] verified_(Intercept)[sp2]       fp_(Intercept)[sp2] 
#>               -0.28360936                1.21677775               -2.97359330 
#>     psi1_(Intercept)[sp3]      col_(Intercept)[sp3]      ext_(Intercept)[sp3] 
#>               -0.04134301               -0.76614039               -2.08452952 
#>      det_(Intercept)[sp3] verified_(Intercept)[sp3]       fp_(Intercept)[sp3] 
#>               -0.71516842                1.21677775               -5.44690470 
#>     psi1_(Intercept)[sp4]      col_(Intercept)[sp4]      ext_(Intercept)[sp4] 
#>                0.81736698               -0.86919704               -1.66084031 
#>      det_(Intercept)[sp4] verified_(Intercept)[sp4]       fp_(Intercept)[sp4] 
#>                0.13802264                1.21677775               -9.00687066 
# }
```
