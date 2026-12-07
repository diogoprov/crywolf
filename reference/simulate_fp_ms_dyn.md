# Simulate data for a dynamic multispecies false-positive occupancy model

Generates one dataset from known parameters for
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md):
several species on the same sites, seasons and occasions, each with its
own initial occupancy, colonization, extinction, true detection and
false positives drawn from distributions of the community, as in the
model. **Experimental**, as
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md).

## Usage

``` r
simulate_fp_ms_dyn(
  nspecies = 5,
  nsite = 100,
  nseason = 5,
  nocc = 4,
  psi1 = 0.4,
  sd_psi1 = 1,
  b_psi1 = 0,
  col = 0.2,
  sd_col = 0.5,
  b_col = 0,
  ext = 0.2,
  sd_ext = 0.5,
  b_ext = 0,
  sd_b = 0.3,
  p11 = 0.5,
  sd_p11 = 0.5,
  p10 = 0.05,
  sd_gap = 0.3,
  r11 = 0.8,
  frac_verified = 0.2,
  nver = 2,
  b_det = 0,
  sd_b_det = 0,
  b_fp = 0,
  sd_b_fp = 0,
  sd_ver = 0,
  ngroup = NULL,
  sd_fp_group = 0,
  sd_fp_site = 0,
  sd_ver_site = 0,
  frac_confirmed = 0,
  psi1_rare = NULL,
  col_rare = NULL,
  seed = NULL
)
```

## Arguments

- nspecies:

  Number of species.

- nsite, nseason, nocc, frac_verified, nver, frac_confirmed:

  As in
  [`simulate_fp_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_dyn.md);
  at least two seasons, so that colonization and extinction enter.

- psi1, col, ext:

  Community mean probabilities of initial occupancy (at the mean of
  `x`), colonization (at the mean of `rain`) and extinction (at the mean
  of `x`).

- sd_psi1, sd_col, sd_ext:

  Standard deviations among species of their logits.

- b_psi1, b_col, b_ext:

  Community mean slopes of initial occupancy on `x`, colonization on
  `rain` and extinction on `x` (logit scale).

- sd_b:

  Standard deviation among species of the three slopes.

- p11, p10, sd_p11, sd_gap:

  As in
  [`simulate_fp_ms()`](https://provetelab.org/crywolf/reference/simulate_fp_ms.md).

- r11:

  Detection probability of the verified method (at
  `verified_(Intercept)` of the community).

- b_det, b_fp:

  Community slopes of true detection and of the false-positive rate on
  `x` (logit scale). 0 by default: no slope.

- sd_b_det, sd_b_fp:

  Standard deviations among species of these slopes. 0 by default:
  shared by the species.

- sd_ver:

  Standard deviation among species of the intercept of the verified
  method. 0 by default: shared.

- ngroup:

  Optional number of groups of sites (column `group` of the sites,
  assigned at random in equal numbers).

- sd_fp_group, sd_fp_site:

  Standard deviations of random effects on the logit of the
  false-positive rate for each group and species (needs `ngroup`) and
  for each site and species. 0 by default.

- sd_ver_site:

  Standard deviation of a random effect on the logit of the verified
  detection probability for each site and species. 0 by default.

- psi1_rare, col_rare:

  Optional initial occupancy and colonization probabilities of the first
  species at the mean of `x` and of `rain`, in place of its draws from
  the community, to make it rare (its slopes and its extinction are
  still drawn).

- seed:

  Optional integer seed.

## Value

A list of class `fp_sim_ms_dyn` with `data` (an `fp_data` object with
the species column `species`, species named `sp1`, `sp2`, ..., the
season column `season`, the season covariate `rain` and, with `ngroup`,
the column `group` of the sites) and `truth`: `pars`, the generating
values named as the output of
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
with `psi1 = ~ x`, `col = ~ rain`, `ext = ~ x`, and `det = ~ x` or
`fp = ~ x` when they have slopes (community values and the values of
each species, `psi1_x[sp1]`, ...); `z`, the latent states, an array of
sites by seasons by species; and `p10_bar`, the mean false-positive rate
of each species over its site-seasons.

## Details

The design comes from
[`simulate_fp_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_dyn.md)
and is shared by the species: the site covariate `x` and the site-season
covariate `rain` (standardized normal draws, `rain` in `season_covs` of
the data), the occasions, which site-seasons are verified and, with
`frac_confirmed > 0`, which automated occasions are checked under the
observation-confirmation design. Each species \\s\\ has initial
occupancy, colonization and extinction coefficients drawn from Normal
distributions of the community: intercepts with means `qlogis(psi1)`,
`qlogis(col)` and `qlogis(ext)` and standard deviations `sd_psi1`,
`sd_col` and `sd_ext`, and slopes (of initial occupancy and extinction
on `x`, of colonization on `rain`) with means `b_psi1`, `b_col` and
`b_ext` and standard deviation `sd_b`. A transition into season \\t\\
uses the covariates of season \\t\\, as in
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md).
True detection and false positives follow
[`simulate_fp_ms()`](https://provetelab.org/crywolf/reference/simulate_fp_ms.md):
true-detection intercept \\\alpha_s = \alpha + \sigma\_\alpha z_s\\ and
gap \\g_s = \mu_g \exp(\sigma_g z_s)\\, with \\z_s\\ standard normal, so
that the false-positive rate of the species at the reference is
\\\mathrm{logit}^{-1}(\alpha_s - g_s)\\. Given its values, the
detections of each species are drawn by the code of
[`simulate.fp_occu_dyn()`](https://provetelab.org/crywolf/reference/simulate.fp_occu_dyn.md).

The observation options of
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
have their own arguments, all off by default: slopes of true detection
and of the false-positive rate on `x` (`b_det`, `b_fp`), which vary by
species with `sd_b_det` and `sd_b_fp` (`by_species = c("det", "fp")`);
an intercept of the verified method that varies by species with `sd_ver`
(`by_species = "ver"`); random effects on the logit of the
false-positive rate for each group of sites and species (`ngroup`,
`sd_fp_group`: `fp_group = "group"`) and for each site and species
(`sd_fp_site`: `random_fp = TRUE`); and a random effect on the logit of
the verified detection probability for each site and species
(`sd_ver_site`: `random_ver = TRUE`). As in the model, these effects
belong to sites and are shared by their seasons. There are no recorders.

## See also

[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md),
[`simulate_fp_ms()`](https://provetelab.org/crywolf/reference/simulate_fp_ms.md),
[`simulate_fp_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_dyn.md)

## Examples

``` r
s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 50, nseason = 3, seed = 1)
s
#> <fp_sim_ms_dyn> 4 species at 50 sites over 3 seasons
#>  species season_1 season_2 season_3    p10
#>      sp1     0.16     0.20     0.32 0.2986
#>      sp2     0.40     0.44     0.46 0.0538
#>      sp3     0.14     0.30     0.46 0.0514
#>      sp4     0.60     0.54     0.50 0.0426
#> <fp_data>
#>   sites:                  50
#>   automated occasions:    2400 (naive occupancy 0.85)
#>   species:                4
#>   verified sites:         26 (272 occasions; verified detections at 22 sites)
#>   site x species known occupied: 45
#>   seasons:                3 (sites with data per season: 50 to 50, median 50)
#>   site covariates:        x 
#>   season covariates:      rain 
#>   by species:
#>  species occasions detections sites_detected naive_occ verified verified_det
#>      sp1       600        214             50      1.00       68           17
#>      sp2       600        118             38      0.76       68           29
#>      sp3       600        132             41      0.82       68           20
#>      sp4       600        160             41      0.82       68           36
# with the observation options of fp_occu_ms_dyn()
s2 <- simulate_fp_ms_dyn(nspecies = 4, nsite = 50, nseason = 3, sd_ver = 0.5,
                         ngroup = 5, sd_fp_group = 0.5, sd_ver_site = 1, seed = 1)
```
