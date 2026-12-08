# Several species over several seasons: the dynamic multispecies model (experimental)

[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
joins two models of the package. From
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
it takes occupancy that changes over seasons, through colonization and
extinction. From
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
it takes several species at once, each with its own parameters drawn
from distributions of the community. The observation model, with its
false positives and verified occasions, is that of both.

The function is experimental: its arguments, names and results may
change in a minor version (see `?crywolf-api`). It has the observation
options of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
and both designs (multiple methods and observation confirmation). It
does not have runs of detections (`markov`) or site effects on true
detection (`random_det`).

This article describes the model and how to fit it, and then the
simulations that checked it. The fitting code is shown but not run when
the article is built.

## The model

### Occupancy over seasons

Each site i is occupied by species s (z\_{ist} = 1) or not (z\_{ist} =
0) in season t. In the first season, \Pr(z\_{is1} = 1) = \psi\_{1,is}.
In every later season, the state follows a Markov chain:

\Pr(z\_{ist} = 1 \mid z\_{is,t-1} = 0) = \gamma\_{ist}, \qquad
\Pr(z\_{ist} = 0 \mid z\_{is,t-1} = 1) = \epsilon\_{ist},

as in
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
(MacKenzie et al., 2003). The initial occupancy, the colonization and
the extinction have logit-linear predictors, given by the formulas
`psi1`, `col` and `ext`. `psi1` may use site covariates and covariates
of the first season; `col` and `ext` may use site and season covariates.
Colonization and extinction are probabilities per transition between
consecutive seasons.

### Species and community

Each coefficient of the three formulas varies by species. For a
coefficient \beta of species s,

\beta_s \sim \mathrm{Normal}(\mu\_\beta, \sigma\_\beta),

as the occupancy coefficients of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md).
The community mean \mu\_\beta is reported as `psi1_<term>`, `col_<term>`
or `ext_<term>`, its standard deviation among species \sigma\_\beta as
`sd_psi1_<term>`, `sd_col_<term>` or `sd_ext_<term>`, and the
coefficient of each species as `psi1_<term>[species]`, and likewise for
`col` and `ext`. All are on the logit scale. A species with few
detections borrows strength from the others through \mu\_\beta and
\sigma\_\beta, as in the community occupancy models of Dorazio and Royle
(2005).

### Observation

Within a site-season, the observation model is that of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md).
Each species has its own true detection probability p\_{11} and
false-positive rate p\_{10}, drawn from distributions of the community,
and verified occasions settle what was recorded (Miller et al., 2011).
The options of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
are available: `by_species` (slopes and the verified intercept by
species), `fp_group` and `random_fp` (random effects on the
false-positive rate), `random_ver` (a random effect on the verified
detection probability) and the observation-confirmation design. The site
effects belong to each site and species and are shared by the seasons,
as the site effects of
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md);
`fp_group` names a column of the sites table.

The states are summed out by the forward algorithm, site by site, so the
model has no latent discrete parameters for Stan to sample. `log_lik[i]`
in the backend fit is the log-likelihood of one site and species over
all its seasons.

## Fitting

[`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md) takes
the `species` and `season` columns together. As in
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
every recorded occasion appears for every species of the list, with
`y = 0` where the species was not detected. As in
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md),
seasons held as dates are filled in, so that every transition spans one
step; season covariates (`season_covs`) are needed for the transitions
into seasons without data.

The example below uses data simulated by
[`simulate_fp_ms_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_ms_dyn.md):
10 species at 80 sites over 5 seasons, with a site covariate `x` and a
season covariate `rain`.

``` r

s <- simulate_fp_ms_dyn(nspecies = 10, nsite = 80, nseason = 5, nocc = 8,
                        b_psi1 = 0.5, b_col = 0.5, b_ext = -0.5,
                        frac_verified = 0.3, nver = 3, seed = 1)
m <- fp_occu_ms_dyn(s$data, psi1 = ~ x, col = ~ rain, ext = ~ x,
                    threads_per_chain = 1)
m
summary(m)
```

The outputs of
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
work species by species, with the values of each species taken from the
same posterior draws.
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
returns one row per site, season and species.
[`fp_richness()`](https://provetelab.org/crywolf/reference/fp_richness.md)
returns one row per site-season.
[`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md) and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) also accept the
fit. The states of each species are drawn over seasons by forward
filtering, backward sampling, so that richness keeps the joint posterior
of the species.

``` r

head(fp_sites(m))
head(fp_richness(m))
fp_ppc(m, method = "automated")
fp_ppc(m, method = "verified")
```

## Parametrization

As in
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
the species effects can be written in a centred or a non-centred form.
The centred form samples better when the data inform each species well,
and the non-centred form when they do not. `centered` applies to the
observation effects and `centered_occ` to the coefficients of `psi1`,
`col` and `ext`.

With `"auto"`, the default, both follow the rule of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md):
centred with at least 20 species and 100 sites. The two arguments count
different units. The observation effects are informed by every
site-season, so `centered` counts site-seasons. Initial occupancy is
informed by the first season alone, and colonization and extinction by
the transitions between seasons, so `centered_occ` counts sites.

The simulations below led to this rule. A first version counted
site-seasons for both arguments. With 20 species, 80 sites and 5 seasons
(400 site-seasons), it centred the occupancy coefficients too, and most
fits had divergent transitions. We refitted the first 20 datasets of the
two 20-species cells with only the observation effects centred
(`centered = TRUE, centered_occ = FALSE`) and with neither centred.

| Scenario | Parametrization | Fits | Converged | With divergences | Median divergences | Max R-hat | Median of the smallest ESS | Median hours | Coverage |
|:---|:---|---:|:---|:---|---:|---:|---:|---:|---:|
| base | both centred (first rule) | 20 | 20% | 80% | 31 | 1.32 | 303 | 0.57 | 0.95 |
| base | neither centred | 20 | 45% | 0% | 0 | 1.02 | 427 | 0.63 | 0.95 |
| base | observation centred (current rule) | 20 | 95% | 0% | 0 | 1.01 | 707 | 0.54 | 0.95 |
| rare | both centred (first rule) | 20 | 5% | 95% | 17 | 1.34 | 288 | 0.53 | 0.90 |
| rare | neither centred | 20 | 35% | 0% | 0 | 1.03 | 401 | 0.65 | 0.90 |
| rare | observation centred (current rule) | 20 | 75% | 0% | 0 | 1.01 | 538 | 0.56 | 0.91 |

A fit counts as converged with R-hat below 1.01 for every parameter with
a true value and no divergent transitions. Coverage is the share of 95%
intervals that hold the true value, over the community parameters.
Centring the occupancy coefficients caused the divergences: without it,
no fit diverged. Centring the observation effects raised the share of
converged fits from 45% to 95% in the base scenario, and from 35% to 75%
with a rare species. Coverage was about the same in the three forms.
Both arguments also take `TRUE` or `FALSE`, for data that the rule does
not suit.

## Simulations

### Design

Every simulated dataset had 80 sites, 5 seasons, 8 automated occasions
per site-season and 30% of the site-seasons verified with 3 occasions.
The formulas were `psi1 = ~ x`, `col = ~ rain` and `ext = ~ x`. The
community had initial occupancy 0.4 (standard deviation 1 among species
on the logit scale), colonization and extinction 0.2 (standard deviation
0.5), slopes of 0.5, 0.5 and -0.5 (standard deviation 0.3), p\_{11} =
0.5 (standard deviation 0.5), p\_{10} = 0.05 and verified detection
r\_{11} = 0.8.

The cells were:

- 5 and 20 species, with 50 replicates each, in a base scenario and with
  a rare species (the first, with initial occupancy 0.05 and
  colonization 0.02);
- 10 species, with 30 replicates each, one cell per observation option,
  simulated and fitted with it: `fp_group` (“fs”), `fp_group` with
  `random_fp` (“mixed”), the verified intercept by species with
  `random_ver` (“ver”), slopes of detection and of the false-positive
  rate by species (“slopes”), and the observation-confirmation design
  without verified occasions (“confirm”);
- simulation-based calibration (Talts et al., 2018): 200 datasets of 8
  species at 60 sites over 4 seasons, with the community means drawn
  from the priors.

Every fit ran 4 chains of 1000 warm-up and 1000 sampling iterations,
with `adapt_delta = 0.95` and the default parametrization. The
20-species cells are reported with the current rule, from the 20 refits
above. The code is in `dev/ms-dyn-sim/` in the source repository.

### Convergence and time

| Species | Scenario | Fits | Converged | With divergences | Max R-hat | Min bulk ESS | Median hours |
|---:|:---|---:|:---|:---|---:|---:|---:|
| 5 | base | 50 | 86% | 14% | 1.007 | 748 | 0.36 |
| 5 | rare | 50 | 92% | 8% | 1.009 | 830 | 0.41 |
| 10 | confirm | 30 | 83% | 0% | 1.015 | 596 | 1.04 |
| 10 | fs | 30 | 87% | 0% | 1.014 | 426 | 0.57 |
| 10 | mixed | 30 | 67% | 0% | 1.017 | 343 | 0.72 |
| 10 | slopes | 30 | 90% | 0% | 1.015 | 585 | 1.02 |
| 10 | ver | 30 | 70% | 0% | 1.016 | 412 | 0.76 |
| 20 | base | 20 | 95% | 0% | 1.010 | 434 | 0.54 |
| 20 | rare | 20 | 75% | 0% | 1.014 | 328 | 0.56 |

No fit failed. With 5 species, 8 to 14% of the fits had divergent
transitions. With 10 species, none diverged, and the fits that did not
count as converged had R-hat between 1.01 and 1.02. Each fit ran on one
core, with the chains in sequence. The median time per fit ran from 0.36
to 1.04 hours; the 10-species cells with observation options took
longest.

### Recovery

| Species | Scenario | Coverage, community parameters | Largest absolute bias, community | Coverage, species values |
|---:|:---|:---|---:|:---|
| 5 | base | 0.90 to 1.00 | 0.12 | 0.92 to 0.96 |
| 5 | rare | 0.10 to 1.00 | 0.73 | 0.92 to 0.97 |
| 10 | confirm | 0.90 to 1.00 | 0.07 | 0.90 to 0.96 |
| 10 | fs | 0.87 to 1.00 | 0.08 | 0.94 to 0.95 |
| 10 | mixed | 0.83 to 1.00 | 0.10 | 0.92 to 0.96 |
| 10 | slopes | 0.87 to 1.00 | 0.16 | 0.93 to 0.96 |
| 10 | ver | 0.83 to 1.00 | 0.13 | 0.92 to 0.96 |
| 20 | base | 0.85 to 1.00 | 0.05 | 0.92 to 0.96 |
| 20 | rare | 0.45 to 1.00 | 0.26 | 0.92 to 0.97 |

The table gives, for each cell, the range of the 95% coverage over the
community parameters (means and standard deviations among species) and
over the values of each species, pooled over species. The community
means and the values of the species were recovered with small bias in
every cell, including the parameters of each observation option
(`sd_fp_group`, `sd_fp_site`, `sd_verified_site` and the slopes of `det`
and `fp`) and the confirmation design. The low coverages belong to the
standard deviations among species in the rare scenario: that of
colonization with 5 and 20 species, and that of initial occupancy with
20 (coverage 0.75). The next section explains them.

### A rare species

| Species in the community | Parameter                |  Bias | Coverage |
|-------------------------:|:-------------------------|------:|---------:|
|                        5 | col\_(Intercept)\[sp1\]  |  0.14 |     0.94 |
|                        5 | col_rain\[sp1\]          | -0.05 |     0.90 |
|                        5 | det\_(Intercept)\[sp1\]  | -0.05 |     0.92 |
|                        5 | ext\_(Intercept)\[sp1\]  |  0.02 |     0.96 |
|                        5 | ext_x\[sp1\]             |  0.03 |     0.98 |
|                        5 | fp_gap\[sp1\]            | -0.04 |     0.92 |
|                        5 | p10_ref\[sp1\]           |  0.00 |     0.98 |
|                        5 | p11_ref\[sp1\]           | -0.01 |     0.92 |
|                        5 | psi1\_(Intercept)\[sp1\] |  0.13 |     0.96 |
|                        5 | psi1_x\[sp1\]            | -0.06 |     0.96 |
|                       20 | col\_(Intercept)\[sp1\]  |  0.40 |     0.95 |
|                       20 | col_rain\[sp1\]          | -0.14 |     0.95 |
|                       20 | det\_(Intercept)\[sp1\]  | -0.05 |     1.00 |
|                       20 | ext\_(Intercept)\[sp1\]  |  0.01 |     0.95 |
|                       20 | ext_x\[sp1\]             |  0.00 |     0.85 |
|                       20 | fp_gap\[sp1\]            | -0.05 |     0.95 |
|                       20 | p10_ref\[sp1\]           |  0.00 |     0.95 |
|                       20 | p11_ref\[sp1\]           | -0.01 |     1.00 |
|                       20 | psi1\_(Intercept)\[sp1\] |  0.14 |     0.90 |
|                       20 | psi1_x\[sp1\]            |  0.04 |     0.90 |

The parameters of the rare species were recovered with coverage from
0.85 to 1.00. Its colonization intercept was pulled towards the
community, with a bias of 0.14 on the logit scale with 5 species and
0.40 with 20. The simulation drew the rare species outside the community
distribution, so the estimated standard deviation of colonization among
species lay above its generating value (coverage 0.10 with 5 species and
0.45 with 20). That gap concerns the truth used here, not the fit: with
the rare species, the community does vary more than the generating
standard deviation says.

### Simulation-based calibration

| Parameter                | Chi-squared p | Mean rank (of 0 to 99) |
|:-------------------------|--------------:|-----------------------:|
| col\_(Intercept)         |          0.61 |                   49.3 |
| col\_(Intercept)\[sp1\]  |          0.15 |                   49.7 |
| det\_(Intercept)         |          0.38 |                   49.7 |
| ext\_(Intercept)         |          0.71 |                   47.3 |
| ext\_(Intercept)\[sp1\]  |          0.33 |                   50.8 |
| fp_gap                   |          0.13 |                   49.4 |
| p10_ref\[sp1\]           |          0.72 |                   50.9 |
| psi1\_(Intercept)        |          0.69 |                   51.0 |
| psi1\_(Intercept)\[sp1\] |          0.34 |                   47.5 |
| sd_col\_(Intercept)      |          0.44 |                   50.3 |
| sd_det\_(Intercept)      |          0.38 |                   51.0 |
| sd_ext\_(Intercept)      |          0.48 |                   50.3 |
| sd_log_fp_gap            |          0.72 |                   49.9 |
| sd_psi1\_(Intercept)     |          0.11 |                   51.7 |
| verified\_(Intercept)    |          0.90 |                   48.3 |

In simulation-based calibration, the rank of each true value among the
posterior draws is uniform when the model and the sampler are correct.
Of the 200 fits, 0 failed, 5 had divergent transitions and 7 had R-hat
of 1.01 or more. The ranks of the 15 parameters were compatible with
uniformity (chi-squared p from 0.11 to 0.90).

## When to use it

Use
[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
when the same recordings serve several species over several seasons, and
the question is about colonization and extinction. A species with few
detections, fitted alone, carries little information on its colonization
and extinction; in the community model it borrows strength from the
other species, at the cost of being shrunk towards them. Fitting
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
to each season separately ignores that the occupancy of a site in one
season depends on the season before.

The model costs more than
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
with the same number of site-seasons, and its estimates for rare species
are shrunk towards the community. While it is experimental, check
convergence and the posterior predictive checks of each fit, and compare
the species of interest with
[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
fitted to them alone.

## References

Dorazio, R. M., & Royle, J. A. (2005). Estimating size and composition
of biological communities by modeling the occurrence of species.
*Journal of the American Statistical Association*, 100, 389–398.
<https://doi.org/10.1198/016214505000000015>

MacKenzie, D. I., Nichols, J. D., Hines, J. E., Knutson, M. G., &
Franklin, A. B. (2003). Estimating site occupancy, colonization, and
local extinction when a species is detected imperfectly. *Ecology*,
84(8), 2200–2207. <https://doi.org/10.1890/02-3090>

Miller, D. A., Nichols, J. D., McClintock, B. T., Grant, E. H. C.,
Bailey, L. L., & Weir, L. A. (2011). Improving occupancy estimation when
two types of observational error occur: non-detection and species
misidentification. *Ecology*, 92, 1422–1428.
<https://doi.org/10.1890/10-1396.1>

Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A.
(2018). Validating Bayesian inference algorithms with simulation-based
calibration. arXiv:1804.06788.
