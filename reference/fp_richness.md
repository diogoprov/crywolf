# Species richness of each site from a multispecies model

Counts, for each site, the species of an
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
model that are present, from the posterior of the occupancy state of
every species at the site; for an
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
model, for each site and season. **In development**, as
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md).

## Usage

``` r
fp_richness(object, prob = 0.95, ndraws = NULL, seed = NULL)
```

## Arguments

- object:

  An `fp_occu_ms` or `fp_occu_ms_dyn` object.

- prob:

  Width of the credible intervals.

- ndraws:

  Number of posterior draws to use (all by default).

- seed:

  Optional seed for the choice of draws.

## Value

A data frame, one row per site (per site-season for an `fp_occu_ms_dyn`
model), with the site columns of the data, `richness` (posterior mean
number of species present, with `richness_lower` and `richness_upper`,
quantiles of its posterior distribution), `richness_psi` (expected
number of species from the occupancy covariates alone, before the data
of the site), `detected` (number of species with automated detections)
and `verified` (number of species whose presence a verified detection
proves).

## Details

For each posterior draw, the state of each species at each site is drawn
from its conditional posterior given the data of that species at that
site (as in
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)),
and the richness of the site is the number of species drawn as present.
The species are those of the model: a species never detected anywhere is
not in the list and is not counted.

For an
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
model, the states of each species are drawn jointly over the seasons of
each site, given all its data, by forward filtering, backward sampling,
as in
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md);
`richness_psi` is the expected number of species from initial occupancy
carried forward by colonization and extinction, and the result has one
row per site-season, with the site and season columns and the season
covariates.

## See also

[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md),
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)

## Examples

``` r
# \donttest{
s <- simulate_fp_ms(nspecies = 5, nsite = 60, seed = 1)
m <- fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE,
                chains = 2, threads_per_chain = 1)
#> Parametrization (5 species at 60 sites): centered = FALSE, centered_occ = FALSE; see ?fp_occu_ms.
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 1 finished in 41.8 seconds.
#> Chain 2 finished in 45.3 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 43.6 seconds.
#> Total execution time: 45.4 seconds.
#> 
r <- fp_richness(m)
plot(rowSums(s$truth$z), r$richness)

# }
```
