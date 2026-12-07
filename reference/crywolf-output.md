# Output names and interpretation

A reference for the parameter names and result fields returned by
crywolf. Use `help("crywolf-output")` to open this page. Coefficients
keep the same names in `as_draws_df(fit)`, `summary(fit)$table`, and
`coef(fit)`.

## Value

None. This page documents the names in crywolf's results and has no
function.

## Stability

From crywolf 1.9.0, the names documented on this page are frozen: the
readable parameter and derived-quantity names, the columns of the
summaries and of the other results described below, and the fields of
the fitted object listed under "Readable draws and raw Stan names". They
change only in a major version, announced in the previous minor version.
New options may add names (as `random_det` added `sd_det_site`) without
changing existing ones. Raw Stan names and the fields of `design` and
`stan_data` are implementation details and are not covered. From 2.0.0
the guarantee extends to arguments, classes and the results of the other
stable functions: see
[crywolf-api](https://provetelab.org/crywolf/reference/crywolf-api.md).

## Coefficient names

Suffixes come from the columns of R's
[`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html):
`(Intercept)` for an intercept, the covariate name for a numeric slope,
factor contrasts such as `habitatforest`, and interaction columns such
as `temp:rh`. They refer to the covariate scale supplied to the fit;
crywolf does not automatically standardize formula covariates.

|  |  |
|----|----|
| Name | Meaning and availability |
| `occ_(Intercept)`, `occ_<term>` | Coefficients of `occ`, on the logit scale of occupancy probability. Always present. |
| `det_(Intercept)`, `det_<term>` | Coefficients of `det`, on the logit scale of automated detection at occupied sites in the Miller design; in the Chambert design, of the true-detection component before combining true and false detections. Always present. |
| `det_y_prev` | Coefficient of the previous automated detection when `markov` is supplied. A log odds change within the same site, not a transition in occupancy. |
| `fp_(Intercept)`, `fp_<term>` | Coefficients of `fp`, on the logit scale of the false-positive probability at unoccupied sites. Present when `fp` is not `NULL`. |
| `verified_(Intercept)`, `verified_<term>` | Coefficients of `ver`, on the logit scale of verified-method detection at occupied sites. Present only when verified occasions enter the fit. |
| `fp_gap` | Positive difference `det_(Intercept) - fp_(Intercept)` on the logit scale. Present when `fp` is not `NULL`. It orders the reference intercepts, not all covariate-specific probabilities. |
| `sd_recorder` | Standard deviation of the recorder random intercept on the detection logit scale, when the recorder effect is enabled. |
| `sd_fp_site` | Standard deviation of the site random intercept on the false-positive logit scale, when `random_fp = TRUE`. |
| `sd_det_site` | Standard deviation of the site random intercept on the true-detection logit scale, when `random_det = TRUE`. |

`coef(fit, "occ")`, `coef(fit, "det")`, and `coef(fit, "fp")` select the
corresponding prefixes. `coef(fit, "fp")` excludes `fp_gap`. `coef(fit)`
returns posterior means of all readable draw variables, including
derived probabilities and standard deviations.

## Derived probabilities in posterior draws

Reference probabilities set design columns other than the intercept to
zero and random effects to zero. This means the reference factor level
under treatment contrasts, and `y_prev = 0` under Markov detection.
Reference values need not describe an observed site.

|  |  |
|----|----|
| Name | Meaning and availability |
| `p11_ref` | Probability of any automated detection at an occupied reference site. In Miller, `plogis(det_(Intercept))`. In Chambert, `1 - (1 - plogis(det_(Intercept))) * (1 - plogis(fp_(Intercept)))`. Always present. |
| `p10_ref` | `plogis(fp_(Intercept))`: false-positive probability at the reference covariates, with zero site effect. Present when `fp` is not `NULL`. |
| `p10_bar` | Average false-positive probability over the fitted data, including fitted site effects. With site-level FP covariates, an unweighted mean over sites; with occasion-level FP covariates, a mean over unchecked automated occasions weighted by their trial counts. Confirmed occasions are excluded from this occasion average. Present when `fp` is not `NULL`. |
| `p_verified` | `plogis(verified_(Intercept))`: verified-method detection probability at reference covariates, not an average over verified occasions. Present only with verified occasions. |

When `fp = NULL`, false-positive probabilities are zero, but `fp_*`,
`p10_ref`, and `p10_bar` are omitted from the readable draws. The
Chambert observation-confirmation design requires a false-positive
process; `fp = NULL` is rejected for that design.

## Posterior summaries and fit diagnostics

`summary(fit)` returns `table`, `prob`, `diagnostics`, and `call`. Its
`table` has one row per readable variable:

|                        |                                                    |
|------------------------|----------------------------------------------------|
| Column                 | Meaning                                            |
| `variable`             | Readable parameter or derived-quantity name.       |
| `mean`, `sd`           | Posterior mean and standard deviation.             |
| `lower`, `upper`       | Equal-tailed credible interval, with width `prob`. |
| `rhat`                 | R-hat for this variable.                           |
| `ess_bulk`, `ess_tail` | Bulk and tail effective sample sizes.              |

`fit$diagnostics` contains `divergences` (total divergent transitions),
`max_treedepth` (the number of transitions reaching the maximum depth,
not the maximum depth observed), `low_ebfmi` (the number of chains with
an E-BFMI below 0.3), `max_rhat` (largest R-hat), `min_ess_bulk`, and
`min_ess_tail` (smallest effective sample sizes). R-hat and the
effective sample sizes are summarized across the readable variables;
`divergences` and `max_treedepth` count sampler transitions.

## Predictions and site estimates

`predict(fit)` appends `estimate`, `lower`, and `upper` to `newdata`:
the posterior mean probability and equal-tailed interval for `process`.
With `summary = FALSE`, it returns a matrix with posterior draws in rows
and prediction rows in columns. These predictions use fixed effects;
site or recorder random effects are not added or integrated out.

[`fp_effects()`](https://provetelab.org/crywolf/reference/fp_effects.md)
returns `covariate`, `process`, `value` (the covariate on the fitting
scale), `x` (its display value after any `transform`), `estimate`,
`lower`, and `upper`, with interval width in attribute `prob`.

[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
retains the input site columns and adds:

|  |  |
|----|----|
| Column | Meaning |
| `psi`, `psi_lower`, `psi_upper` | Posterior mean and interval for occupancy probability given site covariates. |
| `occupied`, `occupied_lower`, `occupied_upper` | Posterior mean and interval of the probability of occupancy conditional on the site's observations and each parameter draw. The interval describes parameter uncertainty in that probability, not an interval for a binary state. |
| `detections` | Number of detections in unchecked automated occasions. Confirmed occasions are excluded. |
| `verified` | Whether occupancy is certain from a verified detection or a confirmed true observation (Chambert). Despite the name, it includes both sources of evidence. |
| `p10` | Posterior mean FP probability including the site's fitted random effect, if any. With occasion-level FP covariates, the trial-weighted average over the site's unchecked automated occasions. Present only with false positives. |

For occasion-level FP covariates, the current implementation returns
`p10 = 0` for a site without unchecked automated occasions; this is an
empty-data convention, not evidence for a zero false-positive rate.

## Checks and threshold sweeps

[`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md) returns
`y` (observed detection counts by retained site), `yrep` (replicated
counts, draws by sites), `fit_obs`, `fit_rep` (discrepancies per draw),
`p_value` (the proportion with `fit_rep > fit_obs`), `site` (retained
identifiers), `method`, and `fit_stat`.

[`fp_prior_predictive()`](https://provetelab.org/crywolf/reference/fp_prior_predictive.md)
has columns `naive_occupancy` (share of all sites with an automated
detection), `automated_rate`, `verified_rate`, `mean_psi` (mean
occupancy probability), and `p10_bar`. Attribute `observed` holds the
first three summaries for the observed data. Each row is one simulated
dataset from the priors.

[`fp_threshold_sweep()`](https://provetelab.org/crywolf/reference/fp_threshold_sweep.md)
has columns `threshold`, `detection_rate` (share of occasions detected),
`parameter` (readable name), `mean`, `lower`, `upper`, `divergences`,
and `max_rhat`. Attribute `prob` holds the interval width. Named
threshold selection adds `threshold_selection` (one row per method) and
`validation_metrics` (one row per candidate score): `threshold`, `tp`,
`fp`, `fn`, `precision`, `recall`, and `f1`; `threshold_selection` also
has `method`. Here `fp` is a false-positive count, not a model
coefficient. See
[`fp_threshold_sweep()`](https://provetelab.org/crywolf/reference/fp_threshold_sweep.md)
for definitions.

## Calibration and simulation

[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
and
[`fp_calibrate_fit()`](https://provetelab.org/crywolf/reference/fp_calibrate_fit.md)
return `cell`, `rep`, `seed`, `model`, `parameter`, `truth`, `mean`,
`lower`, `upper`, `covered`, `divergences`, `max_rhat`, `ok`, and
`seconds`;
[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
adds the columns of its `design`. `ok` records whether fitting returned
a result, not convergence.
[`summary()`](https://rdrr.io/r/base/summary.html) groups by cell, model
and parameter and returns the design columns plus `n` (successful fits),
`failed`, `coverage`, `mc_se` (Monte Carlo standard error of coverage),
`bias`, `rmse`, and `prop_divergent` (fraction of successful fits with
divergences).
[`fp_verification_curve()`](https://provetelab.org/crywolf/reference/fp_verification_curve.md)
returns the calibration object invisibly; its printed curve selects
`model`, `frac_verified`, `coverage`, `mc_se`, and `bias` for `occ_x`.

[`fp_sbc()`](https://provetelab.org/crywolf/reference/fp_sbc.md) returns
`rep`, `parameter`, `truth`, `rank` (number of retained draws below the
true value), `divergences`, and `ok`, with attribute `ndraws`. Its
[`summary()`](https://rdrr.io/r/base/summary.html) returns `parameter`,
`n`, `mean_rank` (mean rank divided by `ndraws`), `p_uniform`
(chi-squared rank-histogram test p-value), and `divergent` (fraction
with divergences); attribute `failed` counts failed replicates. In SBC
only, parameter `log_lik` is the total log likelihood, rather than a
site's contribution.

[`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md)
returns `data` and `truth`. The latter records the generating arguments
(`psi`, `b1`, `p11`, `p10`, `r11`, `sigma_p10`, `p10_conc`,
`conf_effect`, `conf_cor`, `a_bio`, `a_aci`, `sd_recorder`,
`frac_confirmed`), `b0` (occupancy intercept), `regime`,
`conf_cor_realized`, `n_verified_sites`, `z` (binary state by site),
`p10_site`, and `p10_marginal` (mean of `p10_site`). `simulate(fit)`
returns a list of datasets, each with `data` and `truth`; its truth
fields are `pars` (named generating coefficients), `z`, `p10_site`, and
`p10_bar`.

## Multispecies model

[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
gives the community means under the names above (`occ_*`, `det_*`,
`fp_*`, `fp_gap`, which is the median gap among species, and `p11_ref`,
`p10_ref` at the community means), the standard deviations among species
as `sd_occ_<term>`, `sd_det_(Intercept)` and `sd_log_fp_gap` (of the
logarithm of the gap), and the values of each species with its name in
brackets: `occ_<term>[species]`, `det_(Intercept)[species]`,
`fp_gap[species]`, `p11_ref[species]` and `p10_ref[species]`. With
`by_species`, the slopes of each species are `det_<term>[species]` and
`fp_<term>[species]`, with standard deviations `sd_det_<term>` and
`sd_fp_<term>`, and the verified method of each species is
`verified_(Intercept)[species]` and `p_verified[species]`, with standard
deviation `sd_verified_(Intercept)`. The standard deviations of its
random effects are `sd_fp_group` (`fp_group`), `sd_fp_site`
(`random_fp`) and `sd_verified_site` (`random_ver`, on the logit of the
verified detection probability, which `p_verified` then gives at the
median site). It has no `p10_bar`. `log_lik[i]` is the log-likelihood of
unit `i`, site `(i - 1) %/% nspecies + 1` and species
`(i - 1) %% nspecies + 1`.

## Royle-Nichols model

[`fp_occu_rn()`](https://provetelab.org/crywolf/reference/fp_occu_rn.md)
names the coefficients of log abundance `abund_(Intercept)` and
`abund_<term>` (in place of `occ_*`), and those of the logit of the
per-individual detection \\r\\ `det_*`. The false-positive coefficients
are `fp_(Intercept)` and `fp_<term>`, with no gap, and the verified
method is `verified_(Intercept)`, `verified_<term>` and `r_verified`,
its per-individual detection. Derived quantities: `lambda_ref` and
`psi_ref`, the abundance and occupancy at the reference of the
covariates, with \\\psi = 1 - e^{-\lambda}\\; `lambda_bar` and
`psi_bar`, their means over sites; `r_ref` and `p10_ref`. The standard
deviations of the site effects are `sd_det_site`, `sd_abund_site` and
`sd_fp_site`, and that of the recorder effect is `sd_recorder`.
`log_lik[i]` is the log-likelihood of site `i`, with its abundance
summed over 0 to `n_max`.
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
adds `abundance`, `abundance_lower` and `abundance_upper`, the posterior
mean abundance of each site given its data and its interval.

## Dynamic model

[`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
uses the names above, except that the coefficients of initial occupancy
are `psi1_(Intercept)` and `psi1_<term>` (in place of `occ_*`), and adds
the coefficients of colonization, `col_(Intercept)` and `col_<term>`,
and of extinction, `ext_(Intercept)` and `ext_<term>`, on the logit
scale of the probability per transition between consecutive seasons.
`p10_bar` averages over site-seasons in place of sites. `log_lik[i]` is
the log-likelihood of site `i` over all its seasons. The raw Stan names
are `beta[k]`, `beta_col[k]` and `beta_ext[k]`.

Derived quantities, one per season `t` (numbered in the order of the
seasons; [`summary()`](https://rdrr.io/r/base/summary.html) gives the
season of each in its `season` column): `psi_mean[t]`, the occupancy
probability expected from the covariates (initial occupancy carried
forward by colonization and extinction), averaged over sites;
`psi_fs[t]`, the realized occupancy, the share of sites occupied, with
the states drawn from their joint posterior given the data by forward
filtering, backward sampling; `turnover[t]`, for `t >= 2`, the
probability that a site occupied in season `t` was unoccupied in season
`t - 1`, \\\sum_i (1 - \psi\_{i,t-1}) \gamma\_{it} / \sum_i
\psi\_{it}\\, with the expected occupancy \\\psi\\; and, when
colonization and extinction have only an intercept, `psi_eq`, the
equilibrium occupancy \\\gamma / (\gamma + \epsilon)\\. Being
experimental, these names may change in a minor version (see
[crywolf-api](https://provetelab.org/crywolf/reference/crywolf-api.md)).

## Dynamic multispecies model

[`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
(experimental) uses the names of the multispecies model for the
observation model, and for each of initial occupancy, colonization and
extinction the community means `psi1_<term>`, `col_<term>` and
`ext_<term>`, the standard deviations among species `sd_psi1_<term>`,
`sd_col_<term>` and `sd_ext_<term>`, and the values of each species
`psi1_<term>[species]`, `col_<term>[species]` and `ext_<term>[species]`.
`log_lik` has one value per site and species, over all the seasons, the
species varying fastest.
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
returns one row per site, season and species, and
[`fp_richness()`](https://provetelab.org/crywolf/reference/fp_richness.md)
one row per site-season. The raw Stan names are `mu_psi1[k]`,
`sigma_psi1[k]` and `beta_psi1[k, s]`, and likewise for `col` and `ext`.
The standard deviations of the random effects (`sd_fp_group`,
`sd_fp_site`, `sd_verified_site`) are those of
[`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md),
with each effect shared by the seasons of its site.

## Readable draws and raw Stan names

The fitted object contains `draws`, `fit` (the backend fit), `data`,
`formulas`, `markov`, `random_recorder`, `random_fp`, `random_det`,
`priors`, `sampler`, `diagnostics`, `call`, `design`, and `stan_data`.
`sampler` records `chains`, `parallel_chains`, `threads_per_chain`,
`iter_warmup`, `iter_sampling`, and `adapt_delta`.

`as_draws_df(fit)` returns the readable variables above, with posterior
metadata `.chain`, `.iteration`, and `.draw`. The backend's
`fit$fit$draws()` also exposes raw Stan names. Current mappings are:

|  |  |
|----|----|
| Stan name | Readable name |
| `beta[k]` | `occ_<term>` |
| `alpha[k]` | `det_<term>` |
| `gamma0`, `gamma_fp[k]` | `fp_(Intercept)`, `fp_<term>` |
| `delta0`, `delta_s[k]` | `verified_(Intercept)`, `verified_<term>` |
| `r11` | `p_verified` |
| `sigma_u`, `sigma_fp[1]`, `sigma_det[1]` | `sd_recorder`, `sd_fp_site`, `sd_det_site` |

`fp_gap`, `p11_ref`, `p10_ref`, and `p10_bar` keep their names.
`log_lik[i]` is the state-marginalized log likelihood of site `i`, in
input site-table order;
[`loo()`](https://mc-stan.org/loo/reference/loo.html) uses sites as its
pointwise units. It is available from `fit$fit$draws("log_lik")`, not
the readable draws. With a fitted site random effect, state
marginalization does not also integrate that effect out;
[`loo()`](https://mc-stan.org/loo/reference/loo.html) does, by
quadrature (its argument `integrate`). Raw random effects (`u`, `u_raw`,
`e_raw`, `d_raw`) and sampler variable `lp__` are backend outputs, not
additional public coefficient names. `design` and `stan_data` describe
internal encodings; their field names and raw Stan names are
implementation details.

## See also

[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md),
[fp_occu-methods](https://provetelab.org/crywolf/reference/fp_occu-methods.md),
[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md),
[`fp_effects()`](https://provetelab.org/crywolf/reference/fp_effects.md),
[`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md),
[`fp_threshold_sweep()`](https://provetelab.org/crywolf/reference/fp_threshold_sweep.md),
[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md),
[`fp_sbc()`](https://provetelab.org/crywolf/reference/fp_sbc.md)

## Examples

``` r
# \donttest{
sim <- simulate_fp(nsite = 100, nocc = 10, seed = 1)
fit <- fp_occu(sim$data, occ = ~ x, fp = ~ 1, random_recorder = FALSE,
               chains = 2, iter_warmup = 300, iter_sampling = 300,
               threads_per_chain = 1, refresh = 0)
#> Running MCMC with 2 parallel chains, with 1 thread(s) per chain...
#> 
#> Chain 2 finished in 3.9 seconds.
#> Chain 1 finished in 4.9 seconds.
#> 
#> Both chains finished successfully.
#> Mean chain execution time: 4.4 seconds.
#> Total execution time: 5.1 seconds.
#> 
#> Warning: Largest R-hat is 1.012 (> 1.01); run longer chains.
# readable coefficient names, shared by coef(), summary() and the draws
names(coef(fit))
#>  [1] "occ_(Intercept)"      "occ_x"                "det_(Intercept)"     
#>  [4] "verified_(Intercept)" "p_verified"           "p11_ref"             
#>  [7] "fp_(Intercept)"       "fp_gap"               "p10_ref"             
#> [10] "p10_bar"             
summary(fit)$table
#> # A tibble: 10 × 8
#>    variable                mean     sd   lower   upper  rhat ess_bulk ess_tail
#>    <chr>                  <dbl>  <dbl>   <dbl>   <dbl> <dbl>    <dbl>    <dbl>
#>  1 occ_(Intercept)      -0.0261 0.226  -0.467   0.420  0.998     889.     439.
#>  2 occ_x                -1.11   0.290  -1.68   -0.584  1.00      555.     486.
#>  3 det_(Intercept)       0.361  0.0999  0.180   0.557  1.01      790.     378.
#>  4 verified_(Intercept) -0.271  0.292  -0.826   0.302  1.01      446.     445.
#>  5 p_verified            0.434  0.0705  0.304   0.575  1.01      446.     445.
#>  6 p11_ref               0.589  0.0241  0.545   0.636  1.01      790.     378.
#>  7 fp_(Intercept)       -2.90   0.214  -3.35   -2.52   1.01      860.     464.
#>  8 fp_gap                3.26   0.229   2.83    3.73   1.01      746.     320.
#>  9 p10_ref               0.0530 0.0106  0.0339  0.0748 1.01      860.     464.
#> 10 p10_bar               0.0530 0.0106  0.0339  0.0748 1.01      860.     464.
# }
```
