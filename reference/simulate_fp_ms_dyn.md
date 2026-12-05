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
  seed = NULL
)
```

## Arguments

- nspecies:

  Number of species.

- nsite, nseason, nocc, frac_verified, nver:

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

- p11, p10, sd_p11, sd_gap, r11:

  As in
  [`simulate_fp_ms()`](https://provetelab.org/crywolf/reference/simulate_fp_ms.md).

- seed:

  Optional integer seed.

## Value

A list of class `fp_sim_ms_dyn` with `data` (an `fp_data` object with
the species column `species`, species named `sp1`, `sp2`, ..., the
season column `season` and the season covariate `rain`) and `truth`:
`pars`, the generating values named as the output of
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
with `psi1 = ~ x`, `col = ~ rain` and `ext = ~ x` (community values and
the values of each species, `psi1_x[sp1]`, ...); `z`, the latent states,
an array of sites by seasons by species; and `p10_bar`, the
false-positive rate of each species.

## Details

The site covariate `x` and the site-season covariate `rain` are
standardized normal draws, shared by the species; `rain` is returned in
`season_covs` of the data. Each species \\s\\ has initial occupancy,
colonization and extinction coefficients drawn from Normal distributions
of the community: intercepts with means `qlogis(psi1)`, `qlogis(col)`
and `qlogis(ext)` and standard deviations `sd_psi1`, `sd_col` and
`sd_ext`, and slopes (of initial occupancy and extinction on `x`, of
colonization on `rain`) with means `b_psi1`, `b_col` and `b_ext` and
standard deviation `sd_b`. A transition into season \\t\\ uses the
covariates of season \\t\\, as in
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md).
True detection and false positives follow
[`simulate_fp_ms()`](https://provetelab.org/crywolf/reference/simulate_fp_ms.md):
true-detection intercept \\\alpha_s = \alpha + \sigma\_\alpha z_s\\ and
gap \\g_s = \mu_g \exp(\sigma_g z_s)\\, with \\z_s\\ standard normal, so
that the false-positive rate of the species is
\\\mathrm{logit}^{-1}(\alpha_s - g_s)\\. A random subset of site-seasons
is verified, for every species, with detection probability `r11`. There
are no recorders and no detection covariates.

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
#>      sp1     0.50     0.56     0.56 0.0241
#>      sp2     0.72     0.74     0.72 0.0924
#>      sp3     0.74     0.54     0.54 0.0866
#>      sp4     0.42     0.46     0.56 0.1150
#> <fp_data>
#>   sites:                  50
#>   automated occasions:    2400 (naive occupancy 0.89)
#>   species:                4
#>   verified sites:         27 (256 occasions; verified detections at 25 sites)
#>   site x species known occupied: 61
#>   seasons:                3 (sites with data per season: 50 to 50, median 50)
#>   site covariates:        x 
#>   season covariates:      rain 
#>   by species:
#>  species occasions detections sites_detected naive_occ verified verified_det
#>      sp1       600        116             37      0.74       64           28
#>      sp2       600        325             48      0.96       64           28
#>      sp3       600        174             48      0.96       64           29
#>      sp4       600        142             45      0.90       64           23
```
